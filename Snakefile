"""
eCLIP/seCLIP Processing Pipeline
=================================
Unified Snakemake pipeline for processing ENCODE eCLIP (paired-end) and
seCLIP (single-end) data. Follows naming conventions from the YeoLab
eCLIP pipeline with modifications:
  - rRNA filtering replaces repeat element filtering
  - Allows 100 multimapping in genome alignment
  - Supports both SE and PE in a single pipeline

Usage:
    snakemake --configfile config/test_seCLIP_TARDBP.yaml -j 16
    snakemake --configfile config/test_eCLIP_AGGF1.yaml -j 16
"""

from pathlib import Path
from collections import OrderedDict
import json
import os
import re

# ---------------------------------------------------------------------------
# Config validation
# ---------------------------------------------------------------------------
assert len(config) > 0, "--configfile is required"

outdir = Path(config["outdir"])
LIBRARY_MODE = config.get("library_mode", "single")  # "single" or "paired"
IS_PAIRED = LIBRARY_MODE == "paired"

# Reference paths (expand ~)
GENOME_STAR_DIR = os.path.expanduser(config["genome_star_dir"])
RRNA_STAR_DIR = os.path.expanduser(config["rrna_star_dir"])
CHROM_SIZES = os.path.expanduser(config["chrom_sizes"])

# Skipper peak calling config
SKIPPER_DIR = os.path.join(os.path.dirname(os.path.abspath(workflow.snakefile)), "tools", "skipper")
SKIPPER_TOOLS = os.path.join(SKIPPER_DIR, "tools")
GFF_FILE = os.path.expanduser(config.get("gff_file", ""))
GFF_SOURCE = config.get("gff_source", "gencode")
GENOME_FA = os.path.expanduser(config.get("genome_fa", ""))
ACCESSION_RANKINGS = config.get("accession_rankings", os.path.join(SKIPPER_DIR, "annotations", "accession_type_ranking.txt"))
GINI_CUTOFF = config.get("gini_cutoff", 0.9)
OVERDISPERSION_MODE = config.get("overdispersion_mode", "input")
INFORMATIVE_READ = config.get("informative_read", 1)
SKIPPER_ENABLED = bool(GFF_FILE and GENOME_FA)

# ---------------------------------------------------------------------------
# Sample metadata
# ---------------------------------------------------------------------------
SAMPLE_DATA = OrderedDict()
FASTQ_PATH = config["data"]["path"]

PAIRED_SAMPLES = {}
for sn, data in config["data"]["samples"].items():
    data["R1"] = os.path.join(FASTQ_PATH, data["R1"])
    if data.get("R2", ""):
        data["R2"] = os.path.join(FASTQ_PATH, data["R2"])
    else:
        data["R2"] = ""
    SAMPLE_DATA[sn] = data

    cell = data["cell"]
    rbp = data["rbp"]
    rep = str(data["rep"])
    treatment = data.get("treatment", "none")
    group = data["group"]
    assert group in ("IP", "input"), f"Invalid group: {group} for sample {sn}"

    key = f"{cell}_{rbp}_{treatment}"
    if key not in PAIRED_SAMPLES:
        PAIRED_SAMPLES[key] = {}
    if rep not in PAIRED_SAMPLES[key]:
        PAIRED_SAMPLES[key][rep] = {}
    assert group not in PAIRED_SAMPLES[key][rep], \
        f"Duplicate {group} for {key} rep{rep}: existing={PAIRED_SAMPLES[key][rep]}, new={sn}"
    PAIRED_SAMPLES[key][rep][group] = sn

# Build IP -> input mapping
IP_SAMPLES = [sn for sn, data in SAMPLE_DATA.items() if data["group"] == "IP"]
INPUT_SAMPLES = [sn for sn, data in SAMPLE_DATA.items() if data["group"] == "input"]

IP2IN = {}
for key in PAIRED_SAMPLES:
    for rep in PAIRED_SAMPLES[key]:
        if "IP" in PAIRED_SAMPLES[key][rep] and "input" in PAIRED_SAMPLES[key][rep]:
            ip_sn = PAIRED_SAMPLES[key][rep]["IP"]
            in_sn = PAIRED_SAMPLES[key][rep]["input"]
            IP2IN[ip_sn] = in_sn

print(f"Library mode: {LIBRARY_MODE}", flush=True)
print(f"Samples: {len(SAMPLE_DATA)} ({len(IP_SAMPLES)} IP, {len(INPUT_SAMPLES)} input)", flush=True)
print(f"IP->Input mapping: {json.dumps(IP2IN, indent=2)}", flush=True)

# ---------------------------------------------------------------------------
# Skipper experiment-level mappings
# ---------------------------------------------------------------------------
# experiment_label = "{cell}_{rbp}" (e.g., "HepG2_TARDBP")
# Maps experiments to their replicate sample names and BAM paths
EXPERIMENTS = {}       # exp_label -> {clip: [sample_names], input: [sample_names]}
EXP_TO_CLIP = {}       # exp_label -> [clip_sample_names]
EXP_TO_INPUT = {}      # exp_label -> [input_sample_names]
SAMPLE_TO_BAM = {}     # sample_name -> BAM path (filled at runtime)

for key in PAIRED_SAMPLES:
    # key = "{cell}_{rbp}_{treatment}"
    parts = key.rsplit("_", 1)
    exp_label = parts[0]  # "{cell}_{rbp}"
    if exp_label not in EXPERIMENTS:
        EXPERIMENTS[exp_label] = {"clip": [], "input": []}
    for rep in sorted(PAIRED_SAMPLES[key]):
        if "IP" in PAIRED_SAMPLES[key][rep]:
            ip_sn = PAIRED_SAMPLES[key][rep]["IP"]
            EXPERIMENTS[exp_label]["clip"].append(ip_sn)
        if "input" in PAIRED_SAMPLES[key][rep]:
            in_sn = PAIRED_SAMPLES[key][rep]["input"]
            EXPERIMENTS[exp_label]["input"].append(in_sn)

for exp_label, reps in EXPERIMENTS.items():
    EXP_TO_CLIP[exp_label] = reps["clip"]
    EXP_TO_INPUT[exp_label] = reps["input"]

# Build sample -> BAM path mapping (deduped BAMs from step91)
for sn in SAMPLE_DATA:
    SAMPLE_TO_BAM[sn] = str(outdir / f"alignment_star/{sn}/{sn}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam")

# Skipper replicate label to BAM (for partition_bam_reads)
CLIP_TO_INPUT = {}  # clip_sample -> input_sample (same as IP2IN)
CLIP_TO_INPUT.update(IP2IN)

# Overdispersion replicate lookup: maps each CLIP replicate to the
# input replicate whose betabinomial model should be used
OVERDISPERSION_LOOKUP = {}
for ip_sn, in_sn in IP2IN.items():
    OVERDISPERSION_LOOKUP[ip_sn] = in_sn if OVERDISPERSION_MODE == "input" else ip_sn

EXPERIMENT_LABELS = list(EXPERIMENTS.keys())
ALL_REPLICATE_LABELS = list(SAMPLE_DATA.keys())

# Skipper expects column names like "{exp}_IP_{n}" and "{exp}_IN_{n}"
# Map our sample names to skipper-compatible names
SAMPLE_TO_SKIPPER_LABEL = {}
for key in PAIRED_SAMPLES:
    parts = key.rsplit("_", 1)
    exp_label = parts[0]
    for rep in sorted(PAIRED_SAMPLES[key]):
        if "IP" in PAIRED_SAMPLES[key][rep]:
            sn = PAIRED_SAMPLES[key][rep]["IP"]
            SAMPLE_TO_SKIPPER_LABEL[sn] = f"{exp_label}_IP_{rep}"
        if "input" in PAIRED_SAMPLES[key][rep]:
            sn = PAIRED_SAMPLES[key][rep]["input"]
            SAMPLE_TO_SKIPPER_LABEL[sn] = f"{exp_label}_IN_{rep}"

# Reverse mapping for R script arguments
SKIPPER_LABEL_TO_SAMPLE = {v: k for k, v in SAMPLE_TO_SKIPPER_LABEL.items()}

# Update OVERDISPERSION_LOOKUP to use skipper labels
OVERDISPERSION_LOOKUP_SKIPPER = {}
for ip_sn, in_sn in IP2IN.items():
    ip_label = SAMPLE_TO_SKIPPER_LABEL[ip_sn]
    in_label = SAMPLE_TO_SKIPPER_LABEL[in_sn]
    OVERDISPERSION_LOOKUP_SKIPPER[ip_label] = in_label if OVERDISPERSION_MODE == "input" else ip_label

if SKIPPER_ENABLED:
    print(f"Skipper peak calling: ENABLED ({len(EXPERIMENT_LABELS)} experiments)", flush=True)
else:
    print("Skipper peak calling: DISABLED (set gff_file and genome_fa in config to enable)", flush=True)


def is_paired(sample: str) -> bool:
    """Check if a sample is paired-end."""
    return SAMPLE_DATA[sample].get("R2", "") != ""


# ---------------------------------------------------------------------------
# Adapter sequences (InvRNA adapters, same as YeoLab pipeline)
# ---------------------------------------------------------------------------
ADAPTERS_R1 = [
    "AGATCGGAAGAGCAC",
    "GATCGGAAGAGCACA",
    "ATCGGAAGAGCACAC",
    "TCGGAAGAGCACACG",
    "CGGAAGAGCACACGT",
    "GGAAGAGCACACGTC",
    "GAAGAGCACACGTCT",
    "AAGAGCACACGTCTG",
    "AGAGCACACGTCTGA",
    "GAGCACACGTCTGAA",
    "AGCACACGTCTGAAC",
    "GCACACGTCTGAACT",
    "CACACGTCTGAACTC",
    "ACACGTCTGAACTCC",
    "CACGTCTGAACTCCA",
    "ACGTCTGAACTCCAG",
    "CGTCTGAACTCCAGT",
    "GTCTGAACTCCAGTC",
    "TCTGAACTCCAGTCA",
    "CTGAACTCCAGTCAC",
]

# R2 adapters for paired-end (reverse complement of standard Illumina)
ADAPTERS_R2 = [
    "AGATCGGAAGAGCGT",
    "GATCGGAAGAGCGTC",
    "ATCGGAAGAGCGTCG",
    "TCGGAAGAGCGTCGT",
    "CGGAAGAGCGTCGTG",
    "GGAAGAGCGTCGTGT",
    "GAAGAGCGTCGTGTA",
    "AAGAGCGTCGTGTAG",
    "AGAGCGTCGTGTAGG",
    "GAGCGTCGTGTAGGG",
]

ADAPTER_ARGS_R1 = " ".join(f"-a {a}" for a in ADAPTERS_R1)
ADAPTER_ARGS_R2 = " ".join(f"-A {a}" for a in ADAPTERS_R2) if IS_PAIRED else ""


# ---------------------------------------------------------------------------
# Target rule
# ---------------------------------------------------------------------------
rule all:
    input:
        # Deduplicated BAMs for all samples
        expand(
            outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam",
            sample=SAMPLE_DATA.keys(),
        ),
        # Strand-specific BigWig for all samples
        [
            outdir / f"alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.norm.{strand}.bw"
            for sample in SAMPLE_DATA
            for strand in ["pos", "neg"]
        ],
        # Skipper peak calling outputs (if enabled)
        *([
            outdir / f"skipper/reproducible_enriched_windows/{exp}.reproducible_enriched_windows.tsv.gz"
            for exp in EXPERIMENT_LABELS
        ] + [
            outdir / f"skipper/finemapping/{exp}.finemapped_windows.bed.gz"
            for exp in EXPERIMENT_LABELS
        ] if SKIPPER_ENABLED else []),
        # MACS3 peak calling (IP vs input, per replicate)
        [
            outdir / f"macs3/{sample}/{sample}_peaks.narrowPeak"
            for sample in IP_SAMPLES
        ],


# ===========================================================================
# RULES
# ===========================================================================

# ---------------------------------------------------------------------------
# Symlink raw FASTQs
# ---------------------------------------------------------------------------
if IS_PAIRED:
    rule link_fastq:
        input:
            r1=lambda wc: SAMPLE_DATA[wc.sample]["R1"],
            r2=lambda wc: SAMPLE_DATA[wc.sample]["R2"],
        output:
            r1=outdir / "reads_raw/{sample}/{sample}.r1.fq.gz",
            r2=outdir / "reads_raw/{sample}/{sample}.r2.fq.gz",
        shell:
            "ln -sf $(readlink -f {input.r1}) {output.r1} && "
            "ln -sf $(readlink -f {input.r2}) {output.r2}"
else:
    rule link_fastq:
        input:
            r1=lambda wc: SAMPLE_DATA[wc.sample]["R1"],
        output:
            r1=outdir / "reads_raw/{sample}/{sample}.r1.fq.gz",
        shell:
            "ln -sf $(readlink -f {input.r1}) {output.r1}"


# ---------------------------------------------------------------------------
# Step 84: UMI extraction (10bp from 5' of R1)
# ---------------------------------------------------------------------------
if IS_PAIRED:
    rule step84_umitools_extract:
        input:
            r1=outdir / "reads_raw/{sample}/{sample}.r1.fq.gz",
            r2=outdir / "reads_raw/{sample}/{sample}.r2.fq.gz",
        output:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fq.gz",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fq.gz",
        log:
            outdir / "reads_clean/{sample}/{sample}.umitools.metrics",
        params:
            bc_pattern="NNNNNNNNNN",
        threads: 1
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            umi_tools extract \
                --random-seed 1 \
                --bc-pattern {params.bc_pattern} \
                --stdin {input.r1} \
                --stdout {output.r1} \
                --read2-in {input.r2} \
                --read2-out {output.r2} \
                --log {log}
            """
else:
    rule step84_umitools_extract:
        input:
            r1=outdir / "reads_raw/{sample}/{sample}.r1.fq.gz",
        output:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fq.gz",
        log:
            outdir / "reads_clean/{sample}/{sample}.umitools.metrics",
        params:
            bc_pattern="NNNNNNNNNN",
        threads: 1
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            umi_tools extract \
                --random-seed 1 \
                --bc-pattern {params.bc_pattern} \
                --stdin {input.r1} \
                --stdout {output.r1} \
                --log {log}
            """


# ---------------------------------------------------------------------------
# Step 85: First cutadapt trim (-O 1)
# ---------------------------------------------------------------------------
if IS_PAIRED:
    rule step85_cutadapt_trim:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fq.gz",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fq.gz",
        output:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTr.fq.gz",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fqTr.fq.gz",
            metrics=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTr.metrics",
        threads: 8
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            cutadapt -O 1 \
                --match-read-wildcards \
                --times 1 \
                -e 0.1 \
                --quality-cutoff 6 \
                -m 18 \
                {adapter_r1} \
                {adapter_r2} \
                -o {{output.r1}} \
                -p {{output.r2}} \
                -j {{threads}} \
                {{input.r1}} {{input.r2}} > {{output.metrics}}
            """.format(adapter_r1=ADAPTER_ARGS_R1, adapter_r2=ADAPTER_ARGS_R2)
else:
    rule step85_cutadapt_trim:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fq.gz",
        output:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTr.fq.gz",
            metrics=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTr.metrics",
        threads: 8
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            cutadapt -O 1 \
                --match-read-wildcards \
                --times 1 \
                -e 0.1 \
                --quality-cutoff 6 \
                -m 18 \
                {adapter_r1} \
                -o {{output.r1}} \
                -j {{threads}} \
                {{input.r1}} > {{output.metrics}}
            """.format(adapter_r1=ADAPTER_ARGS_R1)


# ---------------------------------------------------------------------------
# Step 86: Second cutadapt trim (-O 5)
# ---------------------------------------------------------------------------
if IS_PAIRED:
    rule step86_cutadapt_trim_again:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTr.fq.gz",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fqTr.fq.gz",
        output:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.fq",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fqTrTr.fq",
            metrics=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.metrics",
        threads: 8
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            cutadapt -O 5 \
                --match-read-wildcards \
                --times 1 \
                -e 0.1 \
                --quality-cutoff 6 \
                -m 18 \
                {adapter_r1} \
                {adapter_r2} \
                -o {{output.r1}} \
                -p {{output.r2}} \
                -j {{threads}} \
                {{input.r1}} {{input.r2}} > {{output.metrics}}
            """.format(adapter_r1=ADAPTER_ARGS_R1, adapter_r2=ADAPTER_ARGS_R2)
else:
    rule step86_cutadapt_trim_again:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTr.fq.gz",
        output:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.fq",
            metrics=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.metrics",
        threads: 8
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            cutadapt -O 5 \
                --match-read-wildcards \
                --times 1 \
                -e 0.1 \
                --quality-cutoff 6 \
                -m 18 \
                {adapter_r1} \
                -o {{output.r1}} \
                -j {{threads}} \
                {{input.r1}} > {{output.metrics}}
            """.format(adapter_r1=ADAPTER_ARGS_R1)


# ---------------------------------------------------------------------------
# Step 87: FASTQ sort by read ID
# ---------------------------------------------------------------------------
if IS_PAIRED:
    rule step87_fastq_sort:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.fq",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fqTrTr.fq",
        output:
            tmpdir=temp(directory(outdir / "reads_clean/{sample}_tmp")),
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.sorted.fq.gz",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fqTrTr.sorted.fq.gz",
        resources:
            mem_mb=4 * 1024,
        shell:
            """
            rm -rf {output.tmpdir} && mkdir -p {output.tmpdir} && \
            fastq-sort --id {input.r1} --temporary-directory {output.tmpdir} | gzip > {output.r1} && \
            fastq-sort --id {input.r2} --temporary-directory {output.tmpdir} | gzip > {output.r2}
            """
else:
    rule step87_fastq_sort:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.fq",
        output:
            tmpdir=temp(directory(outdir / "reads_clean/{sample}_tmp")),
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.sorted.fq.gz",
        resources:
            mem_mb=4 * 1024,
        shell:
            """
            rm -rf {output.tmpdir} && mkdir -p {output.tmpdir} && \
            fastq-sort --id {input.r1} --temporary-directory {output.tmpdir} | gzip > {output.r1}
            """


# ---------------------------------------------------------------------------
# Step 88: STAR alignment to rRNA (filter out rRNA reads, keep unmapped)
# ---------------------------------------------------------------------------
if IS_PAIRED:
    rule step88_star_rRNA:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.sorted.fq.gz",
            r2=outdir / "reads_clean/{sample}/{sample}.umi.r2.fqTrTr.sorted.fq.gz",
        output:
            bam=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Aligned.out.bam"),
            unmap_r1=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Unmapped.out.mate1"),
            unmap_r2=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Unmapped.out.mate2"),
        params:
            prefix=lambda wc: str(outdir / f"alignment_star/{wc.sample}/{wc.sample}.umi.r1.fqTrTr.sorted.STAR_rRNA."),
            tmpdir=lambda wc: str(outdir / f"alignment_star/{wc.sample}/_tmpdir_rRNA"),
            index=RRNA_STAR_DIR,
        threads: 8
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            test -d {params.tmpdir} && rm -rf {params.tmpdir} || true
            STAR \
                --alignEndsType EndToEnd \
                --genomeDir {params.index} \
                --genomeLoad NoSharedMemory \
                --outBAMcompression 10 \
                --outFilterMultimapNmax 30 \
                --outFilterMultimapScoreRange 1 \
                --outFilterScoreMin 10 \
                --outFilterType BySJout \
                --outReadsUnmapped Fastx \
                --outSAMattrRGline ID:{wildcards.sample} \
                --outSAMattributes All \
                --outSAMmode Full \
                --outSAMtype BAM Unsorted \
                --outSAMunmapped Within \
                --outStd Log \
                --runMode alignReads \
                --readFilesCommand zcat \
                --runThreadN {threads} \
                --readFilesIn {input.r1} {input.r2} \
                --outTmpDir {params.tmpdir} \
                --outFileNamePrefix {params.prefix} &> {output.bam}.log
            """
else:
    rule step88_star_rRNA:
        input:
            r1=outdir / "reads_clean/{sample}/{sample}.umi.r1.fqTrTr.sorted.fq.gz",
        output:
            bam=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Aligned.out.bam"),
            unmap_r1=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Unmapped.out.mate1"),
        params:
            prefix=lambda wc: str(outdir / f"alignment_star/{wc.sample}/{wc.sample}.umi.r1.fqTrTr.sorted.STAR_rRNA."),
            tmpdir=lambda wc: str(outdir / f"alignment_star/{wc.sample}/_tmpdir_rRNA"),
            index=RRNA_STAR_DIR,
        threads: 8
        resources:
            mem_mb=8 * 1024,
        shell:
            """
            test -d {params.tmpdir} && rm -rf {params.tmpdir} || true
            STAR \
                --alignEndsType EndToEnd \
                --genomeDir {params.index} \
                --genomeLoad NoSharedMemory \
                --outBAMcompression 10 \
                --outFilterMultimapNmax 30 \
                --outFilterMultimapScoreRange 1 \
                --outFilterScoreMin 10 \
                --outFilterType BySJout \
                --outReadsUnmapped Fastx \
                --outSAMattrRGline ID:{wildcards.sample} \
                --outSAMattributes All \
                --outSAMmode Full \
                --outSAMtype BAM Unsorted \
                --outSAMunmapped Within \
                --outStd Log \
                --runMode alignReads \
                --readFilesCommand zcat \
                --runThreadN {threads} \
                --readFilesIn {input.r1} \
                --outTmpDir {params.tmpdir} \
                --outFileNamePrefix {params.prefix} &> {output.bam}.log
            """


# ---------------------------------------------------------------------------
# Step 89: STAR alignment to genome (using rRNA-unmapped reads)
# ---------------------------------------------------------------------------
if IS_PAIRED:
    rule step89_star_genome:
        input:
            r1=outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Unmapped.out.mate1",
            r2=outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Unmapped.out.mate2",
        output:
            bam=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mapped.Aligned.out.bam"),
        params:
            prefix=lambda wc: str(outdir / f"alignment_star/{wc.sample}/{wc.sample}.umi.r1.fq.genome-mapped."),
            tmpdir=lambda wc: str(outdir / f"alignment_star/{wc.sample}/_tmpdir_genome"),
            index=GENOME_STAR_DIR,
        threads: 16
        resources:
            mem_mb=36 * 1024,
        shell:
            """
            test -d {params.tmpdir} && rm -rf {params.tmpdir} || true
            STAR \
                --alignEndsType EndToEnd \
                --genomeDir {params.index} \
                --genomeLoad NoSharedMemory \
                --outBAMcompression 10 \
                --outFilterMultimapNmax 100 \
                --outFilterMultimapScoreRange 1 \
                --outFilterScoreMin 10 \
                --outFilterType BySJout \
                --outReadsUnmapped Fastx \
                --outSAMattrRGline ID:{wildcards.sample} \
                --outSAMattributes All \
                --outSAMmode Full \
                --outSAMtype BAM Unsorted \
                --outSAMunmapped Within \
                --outStd Log \
                --runMode alignReads \
                --runThreadN {threads} \
                --readFilesIn {input.r1} {input.r2} \
                --outTmpDir {params.tmpdir} \
                --outFileNamePrefix {params.prefix} &> {output.bam}.log
            """
else:
    rule step89_star_genome:
        input:
            r1=outdir / "alignment_star/{sample}/{sample}.umi.r1.fqTrTr.sorted.STAR_rRNA.Unmapped.out.mate1",
        output:
            bam=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mapped.Aligned.out.bam"),
        params:
            prefix=lambda wc: str(outdir / f"alignment_star/{wc.sample}/{wc.sample}.umi.r1.fq.genome-mapped."),
            tmpdir=lambda wc: str(outdir / f"alignment_star/{wc.sample}/_tmpdir_genome"),
            index=GENOME_STAR_DIR,
        threads: 16
        resources:
            mem_mb=36 * 1024,
        shell:
            """
            test -d {params.tmpdir} && rm -rf {params.tmpdir} || true
            STAR \
                --alignEndsType EndToEnd \
                --genomeDir {params.index} \
                --genomeLoad NoSharedMemory \
                --outBAMcompression 10 \
                --outFilterMultimapNmax 100 \
                --outFilterMultimapScoreRange 1 \
                --outFilterScoreMin 10 \
                --outFilterType BySJout \
                --outReadsUnmapped Fastx \
                --outSAMattrRGline ID:{wildcards.sample} \
                --outSAMattributes All \
                --outSAMmode Full \
                --outSAMtype BAM Unsorted \
                --outSAMunmapped Within \
                --outStd Log \
                --runMode alignReads \
                --runThreadN {threads} \
                --readFilesIn {input.r1} \
                --outTmpDir {params.tmpdir} \
                --outFileNamePrefix {params.prefix} &> {output.bam}.log
            """


# ---------------------------------------------------------------------------
# Step 90: Sort genome-mapped BAM (name sort then position sort + index)
# ---------------------------------------------------------------------------
rule step90_sort:
    input:
        bam=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mapped.Aligned.out.bam",
    output:
        bam_namesort=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSo.bam"),
        bam_sorted=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.bam"),
        bam_sorted_bai=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.bam.bai"),
    threads: 8
    resources:
        mem_mb=24 * 1024,
    shell:
        """
        samtools sort -m 2G -@ {threads} -n {input.bam} > {output.bam_namesort} && \
        samtools sort -m 2G -@ {threads} {output.bam_namesort} > {output.bam_sorted} && \
        samtools index -@ {threads} {output.bam_sorted}
        """


# ---------------------------------------------------------------------------
# Step 91: UMI deduplication
# ---------------------------------------------------------------------------
rule step91_umitools_dedup:
    input:
        bam=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.bam",
        bai=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.bam.bai",
    output:
        bam=temp(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDup.bam"),
        bam_sorted=protected(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam"),
        bam_sorted_bai=protected(outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam.bai"),
    params:
        prefix=lambda wc: str(outdir / f"alignment_star/{wc.sample}/{wc.sample}.umi.r1.fq.genome-mappedSoSo"),
        paired_flag="--paired" if IS_PAIRED else "",
    threads: 16
    resources:
        mem_mb=48 * 1024,
    shell:
        """
        umi_tools dedup \
            --random-seed 1 \
            --method unique \
            {params.paired_flag} \
            --output-stats {params.prefix} \
            -I {input.bam} \
            -S {output.bam} && \
        samtools sort \
            -m 2G \
            -@ {threads} \
            -o {output.bam_sorted} \
            {output.bam} && \
        samtools index -@ {threads} {output.bam_sorted}
        """


# ---------------------------------------------------------------------------
# Step 94: Strand-specific BigWig
# ---------------------------------------------------------------------------
rule step94_bigwig:
    input:
        bam=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam",
        bai=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam.bai",
    output:
        pos_bw=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.norm.pos.bw",
        neg_bw=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.norm.neg.bw",
    params:
        chrom_sizes=CHROM_SIZES,
        pos_bg=lambda wc: str(outdir / f"alignment_star/{wc.sample}/{wc.sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.norm.pos.bg"),
        neg_bg=lambda wc: str(outdir / f"alignment_star/{wc.sample}/{wc.sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.norm.neg.bg"),
    threads: 1
    resources:
        mem_mb=8 * 1024,
    shell:
        """
        TOTAL=$(samtools view -c -F 4 {input.bam})
        SCALE=$(python3 -c "print(1000000 / $TOTAL)")
        bedtools genomecov -ibam {input.bam} -bg -strand + -scale $SCALE | sort -k1,1 -k2,2n > {params.pos_bg} && \
        bedGraphToBigWig {params.pos_bg} {params.chrom_sizes} {output.pos_bw} && \
        rm -f {params.pos_bg} && \
        bedtools genomecov -ibam {input.bam} -bg -strand - -scale $SCALE | sort -k1,1 -k2,2n > {params.neg_bg} && \
        bedGraphToBigWig {params.neg_bg} {params.chrom_sizes} {output.neg_bw} && \
        rm -f {params.neg_bg}
        """


# ===========================================================================
# SKIPPER PEAK CALLING (beta-binomial enriched windows)
# ===========================================================================
# Based on YeoLab/skipper: https://github.com/YeoLab/skipper
# These rules run only when gff_file and genome_fa are set in config.
# They take deduplicated BAMs from step91 and produce enriched windows +
# fine-mapped binding sites.

if SKIPPER_ENABLED:

    # -----------------------------------------------------------------------
    # Skipper Step 1: Filter GFF annotation
    # -----------------------------------------------------------------------
    rule skipper_filter_gff:
        input:
            gff=GFF_FILE,
            rankings=ACCESSION_RANKINGS,
        output:
            gff_filt=outdir / "skipper/gff/filtered.gff3",
            rankings_filt=outdir / "skipper/gff/filtered_ranks.txt",
        params:
            source=GFF_SOURCE,
        threads: 1
        resources:
            mem_mb=32 * 1024,
        log:
            outdir / "skipper/logs/filter_gff.log",
        shell:
            """
            Rscript --vanilla {SKIPPER_TOOLS}/filter_gff.R \
                {params.source} \
                {input.gff} \
                {input.rankings} \
                {output.gff_filt} \
                {output.rankings_filt} \
            &> {log}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 2: Parse GFF into 100bp tiled windows
    # -----------------------------------------------------------------------
    rule skipper_parse_gff:
        input:
            gff_filt=outdir / "skipper/gff/filtered.gff3",
            rankings=ACCESSION_RANKINGS,
        output:
            partition=outdir / "skipper/annotations/tiled_partition.bed.gz",
            features=outdir / "skipper/annotations/tiled_partition.features.tsv.gz",
        threads: 1
        resources:
            mem_mb=64 * 1024,
        log:
            outdir / "skipper/logs/parse_gff.log",
        shell:
            """
            Rscript --vanilla {SKIPPER_TOOLS}/parse_gff.R \
                {input.gff_filt} \
                {input.rankings} \
                {output.partition} \
                {output.features} \
            &> {log}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 3: Calculate nucleotide content for GC-bias correction
    # -----------------------------------------------------------------------
    rule skipper_calc_nuc:
        input:
            partition=outdir / "skipper/annotations/tiled_partition.bed.gz",
            genome=GENOME_FA,
        output:
            nuc=outdir / "skipper/annotations/tiled_partition.nuc",
        threads: 1
        resources:
            mem_mb=16 * 1024,
        log:
            outdir / "skipper/logs/calc_nuc.log",
        shell:
            """
            bedtools nuc -s \
                -fi {input.genome} \
                -bed {input.partition} \
                | gzip -c \
                > {output.nuc} \
            2> {log}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 4: Count reads per window (crosslink sites)
    # -----------------------------------------------------------------------
    rule skipper_partition_bam_reads:
        input:
            chrom_sizes=CHROM_SIZES,
            bam=lambda wc: SAMPLE_TO_BAM[wc.sample],
            partition=outdir / "skipper/annotations/tiled_partition.bed.gz",
        output:
            counts=outdir / "skipper/counts/vectors/{sample}.counts",
        params:
            uninformative=INFORMATIVE_READ,
            skipper_label=lambda wc: SAMPLE_TO_SKIPPER_LABEL[wc.sample],
        threads: 1
        resources:
            mem_mb=48 * 1024,
        log:
            outdir / "skipper/logs/{sample}.partition_bam_reads.log",
        shell:
            r"""
            samtools view -h -F 256 {input.bam} \
                | bedtools bamtobed -i - \
                | awk '($1 != "chrEBV") && ($4 !~ "/{params.uninformative}$")' \
                | bedtools flank -s -l 1 -r 0 -g {input.chrom_sizes} -i - \
                | bedtools shift -p 1 -m -1 -g {input.chrom_sizes} -i - \
                | LC_ALL=C sort -S 50% -k1,1 -k2,2n \
                | perl -lane 'print if @F==6' \
                | bedtools coverage -counts -s -a {input.partition} -b - \
                | cut -f 7 \
                | awk 'BEGIN {{print "{params.skipper_label}"}} {{print}}' \
            > {output.counts} 2> {log}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 5: Assemble count table per experiment
    # -----------------------------------------------------------------------
    rule skipper_count_table:
        input:
            nuc=outdir / "skipper/annotations/tiled_partition.nuc",
            counts=lambda wc: expand(
                outdir / "skipper/counts/vectors/{sample}.counts",
                sample=EXP_TO_CLIP[wc.experiment] + EXP_TO_INPUT[wc.experiment],
            ),
        output:
            table=outdir / "skipper/counts/tables/{experiment}.tsv.gz",
        threads: 4
        resources:
            mem_mb=4 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.count_table.log",
        shell:
            r"""
            paste <(
                zcat {input.nuc} \
                    | awk -v OFS='\t' 'BEGIN {{print "chr\tstart\tend\tname\tscore\tstrand\tgc"}} NR > 1 {{print $1,$2,$3,$4,$5,$6,$8}}'
            ) {input.counts} \
                | gzip -c \
                > {output.table} \
            2> {log}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 6: Fit beta-binomial model on input replicates
    # -----------------------------------------------------------------------
    # Skipper R scripts write outputs to hardcoded "output/" relative paths.
    # We cd into the skipper dir so those paths land correctly.
    SKIPPER_WORKDIR = str(Path(str(outdir)).resolve() / "skipper")

    rule skipper_fit_input_betabinom:
        input:
            table=outdir / "skipper/counts/tables/{experiment}.tsv.gz",
        output:
            coef=outdir / "skipper/input_model_coef/{experiment}.{input_sample}.tsv",
        params:
            skipper_label=lambda wc: SAMPLE_TO_SKIPPER_LABEL[wc.input_sample],
            table_abs=lambda wc, input: str(Path(str(input.table)).resolve()),
            log_abs=lambda wc: str(Path(str(outdir / f"skipper/logs/{wc.experiment}.{wc.input_sample}.fit_input.log")).resolve()),
            coef_abs=lambda wc: str(Path(str(outdir / f"skipper/input_model_coef/{wc.experiment}.{wc.input_sample}.tsv")).resolve()),
        threads: 4
        resources:
            mem_mb=32 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.{input_sample}.fit_input.log",
        shell:
            """
            mkdir -p {SKIPPER_WORKDIR} && cd {SKIPPER_WORKDIR} && \
            Rscript --vanilla {SKIPPER_TOOLS}/fit_input_betabinom.R \
                {params.table_abs} \
                {wildcards.experiment} \
                {params.skipper_label} \
            &> {params.log_abs} && \
            cp output/secondary_results/input_model_coef/{wildcards.experiment}.{params.skipper_label}.tsv {params.coef_abs}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 7: Fit beta-binomial model on CLIP replicates
    # -----------------------------------------------------------------------
    rule skipper_fit_clip_betabinom:
        input:
            table=outdir / "skipper/counts/tables/{experiment}.tsv.gz",
        output:
            coef=outdir / "skipper/clip_model_coef/{experiment}.{clip_sample}.tsv",
        params:
            skipper_label=lambda wc: SAMPLE_TO_SKIPPER_LABEL[wc.clip_sample],
            table_abs=lambda wc, input: str(Path(str(input.table)).resolve()),
            log_abs=lambda wc: str(Path(str(outdir / f"skipper/logs/{wc.experiment}.{wc.clip_sample}.fit_clip.log")).resolve()),
            coef_abs=lambda wc: str(Path(str(outdir / f"skipper/clip_model_coef/{wc.experiment}.{wc.clip_sample}.tsv")).resolve()),
        threads: 2
        resources:
            mem_mb=32 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.{clip_sample}.fit_clip.log",
        shell:
            """
            mkdir -p {SKIPPER_WORKDIR} && cd {SKIPPER_WORKDIR} && \
            Rscript --vanilla {SKIPPER_TOOLS}/fit_clip_betabinom.R \
                {params.table_abs} \
                {wildcards.experiment} \
                {params.skipper_label} \
            &> {params.log_abs} && \
            cp output/secondary_results/clip_model_coef/{wildcards.experiment}.{params.skipper_label}.tsv {params.coef_abs}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 8: Call enriched windows per CLIP replicate
    # -----------------------------------------------------------------------
    rule skipper_call_enriched_windows:
        input:
            features=outdir / "skipper/annotations/tiled_partition.features.tsv.gz",
            rankings=ACCESSION_RANKINGS,
            table=lambda wc: str(outdir / f"skipper/counts/tables/{wc.experiment}.tsv.gz"),
            parameters=lambda wc: str(outdir / f"skipper/{OVERDISPERSION_MODE}_model_coef/{wc.experiment}.{OVERDISPERSION_LOOKUP[wc.clip_sample]}.tsv"),
        output:
            tested=outdir / "skipper/tested_windows/{experiment}.{clip_sample}.tested_windows.tsv.gz",
            enriched=outdir / "skipper/enriched_windows/{experiment}.{clip_sample}.enriched_windows.tsv.gz",
            feature_summary=outdir / "skipper/enrichment_summaries/{experiment}.{clip_sample}.enriched_window_feature_summary.tsv",
            transcript_summary=outdir / "skipper/enrichment_summaries/{experiment}.{clip_sample}.enriched_window_transcript_summary.tsv",
            gene_summary=outdir / "skipper/enrichment_summaries/{experiment}.{clip_sample}.enriched_window_gene_summary.tsv",
        params:
            input_label=lambda wc: SAMPLE_TO_SKIPPER_LABEL[IP2IN[wc.clip_sample]],
            clip_label=lambda wc: SAMPLE_TO_SKIPPER_LABEL[wc.clip_sample],
            table_abs=lambda wc: str(Path(str(outdir / f"skipper/counts/tables/{wc.experiment}.tsv.gz")).resolve()),
            rankings_abs=str(Path(ACCESSION_RANKINGS).resolve()),
            features_abs=lambda wc: str(Path(str(outdir / "skipper/annotations/tiled_partition.features.tsv.gz")).resolve()),
            params_abs=lambda wc: str(Path(str(outdir / f"skipper/{OVERDISPERSION_MODE}_model_coef/{wc.experiment}.{OVERDISPERSION_LOOKUP[wc.clip_sample]}.tsv")).resolve()),
            log_abs=lambda wc: str(Path(str(outdir / f"skipper/logs/{wc.experiment}.{wc.clip_sample}.call_enriched.log")).resolve()),
        wildcard_constraints:
            clip_sample="|".join(IP_SAMPLES),
        threads: 2
        resources:
            mem_mb=24 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.{clip_sample}.call_enriched.log",
        shell:
            """
            STEM={wildcards.experiment}.{wildcards.clip_sample}
            mkdir -p {SKIPPER_WORKDIR} && cd {SKIPPER_WORKDIR} && \
            Rscript --vanilla {SKIPPER_TOOLS}/call_enriched_windows.R \
                {params.table_abs} \
                {params.rankings_abs} \
                {params.features_abs} \
                {params.params_abs} \
                {params.input_label} \
                {params.clip_label} \
                $STEM \
            &> {params.log_abs} && \
            mkdir -p tested_windows enriched_windows enrichment_summaries && \
            cp output/secondary_results/tested_windows/${{STEM}}.tested_windows.tsv.gz tested_windows/ && \
            cp output/secondary_results/enriched_windows/${{STEM}}.enriched_windows.tsv.gz enriched_windows/ && \
            cp output/secondary_results/enrichment_summaries/${{STEM}}.enriched_window_feature_summary.tsv enrichment_summaries/ && \
            cp output/secondary_results/enrichment_summaries/${{STEM}}.enriched_window_transcript_summary.tsv enrichment_summaries/ && \
            cp output/secondary_results/enrichment_summaries/${{STEM}}.enriched_window_gene_summary.tsv enrichment_summaries/
            """

    # -----------------------------------------------------------------------
    # Skipper Step 9: Check concordance across replicates
    # -----------------------------------------------------------------------
    rule skipper_check_concordance:
        input:
            windows=lambda wc: expand(
                outdir / "skipper/tested_windows/{experiment}.{clip_sample}.tested_windows.tsv.gz",
                experiment=wc.experiment,
                clip_sample=EXP_TO_CLIP[wc.experiment],
            ),
        output:
            pdf=outdir / "skipper/concordance/{experiment}.enrichment_reproducibility.pdf",
            tsv=outdir / "skipper/concordance/{experiment}.enrichment_reproducibility.tsv",
            odds=outdir / "skipper/concordance/{experiment}.odds_data.tsv",
        params:
            tested_abs=lambda wc: str(Path(str(outdir / "skipper/tested_windows")).resolve()),
            log_abs=lambda wc: str(Path(str(outdir / f"skipper/logs/{wc.experiment}.concordance.log")).resolve()),
        threads: 1
        resources:
            mem_mb=8 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.concordance.log",
        shell:
            """
            mkdir -p {SKIPPER_WORKDIR} && cd {SKIPPER_WORKDIR} && \
            Rscript --vanilla {SKIPPER_TOOLS}/check_window_concordance.R \
                {params.tested_abs} \
                {wildcards.experiment} \
            &> {params.log_abs} && \
            mkdir -p concordance && \
            cp output/figures/secondary_figures/enrichment_reproducibility/{wildcards.experiment}.enrichment_reproducibility.pdf concordance/ 2>/dev/null || true && \
            cp output/secondary_results/enrichment_reproducibility/{wildcards.experiment}.enrichment_reproducibility.tsv concordance/ && \
            cp output/secondary_results/enrichment_reproducibility/{wildcards.experiment}.odds_data.tsv concordance/
            """

    # -----------------------------------------------------------------------
    # Skipper Step 10: Identify reproducible enriched windows
    # -----------------------------------------------------------------------
    rule skipper_reproducible_windows:
        input:
            windows=lambda wc: expand(
                outdir / "skipper/enriched_windows/{experiment}.{clip_sample}.enriched_windows.tsv.gz",
                experiment=wc.experiment,
                clip_sample=EXP_TO_CLIP[wc.experiment],
            ),
        output:
            unfiltered=outdir / "skipper/unfiltered_reproducible/{experiment}.unfiltered_reproducible_enriched_windows.tsv.gz",
        params:
            enriched_abs=lambda wc: str(Path(str(outdir / "skipper/enriched_windows")).resolve()),
            log_abs=lambda wc: str(Path(str(outdir / f"skipper/logs/{wc.experiment}.reproducible.log")).resolve()),
        threads: 1
        resources:
            mem_mb=8 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.reproducible.log",
        shell:
            """
            mkdir -p {SKIPPER_WORKDIR} && cd {SKIPPER_WORKDIR} && \
            Rscript --vanilla {SKIPPER_TOOLS}/identify_reproducible_windows.R \
                {params.enriched_abs}/ \
                {wildcards.experiment} \
            &> {params.log_abs} && \
            mkdir -p unfiltered_reproducible && \
            cp output/secondary_results/unfiltered_reproducible_enriched_windows/{wildcards.experiment}.unfiltered_reproducible_enriched_windows.tsv.gz unfiltered_reproducible/
            """

    # -----------------------------------------------------------------------
    # Skipper Step 11: Nucleotide-level coverage for fine-mapping
    # -----------------------------------------------------------------------
    rule skipper_nt_coverage:
        input:
            windows=outdir / "skipper/unfiltered_reproducible/{experiment}.unfiltered_reproducible_enriched_windows.tsv.gz",
            clip_bams=lambda wc: [SAMPLE_TO_BAM[s] for s in EXP_TO_CLIP[wc.experiment]],
            input_bams=lambda wc: [SAMPLE_TO_BAM[s] for s in EXP_TO_INPUT[wc.experiment]],
        output:
            nt_coverage=outdir / "skipper/finemapping/nt_coverage/{experiment}.nt_coverage.bed",
        params:
            chrom_sizes=CHROM_SIZES,
            uninformative=INFORMATIVE_READ,
            nt_census=lambda wc: str(outdir / f"skipper/finemapping/nt_coverage/{wc.experiment}.nt_census.bed"),
            nt_input=lambda wc: str(outdir / f"skipper/finemapping/nt_coverage/{wc.experiment}.nt_input.counts"),
            nt_clip=lambda wc: str(outdir / f"skipper/finemapping/nt_coverage/{wc.experiment}.nt_clip.counts"),
        threads: 6
        resources:
            mem_mb=45 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.nt_coverage.log",
        shell:
            r"""
            zcat {input.windows} \
                | tail -n +2 \
                | sort -k1,1 -k2,2n \
                | awk -v OFS="\t" '{{start = $2-37; if(start < 0) {{start = 0}}; print $1, start, $3+37,$4,$5,$6}}' \
                | bedtools merge -i - -s -c 6 -o distinct \
                | awk -v OFS="\t" '{{for(i=$2;i<$3;i++) {{print $1,i,i+1,"MW:" NR ":" i - $2,0,$4, NR}} }}' \
                > {params.nt_census} 2> {log}

            samtools cat {input.input_bams} \
                | samtools view -b -F 256 - \
                | bedtools intersect -s -wa -abam - -b {params.nt_census} \
                | bedtools bamtobed -i - \
                | awk '($1 != "chrEBV") && ($4 !~ "/{params.uninformative}$")' \
                | bedtools flank -s -l 1 -r 0 -g {params.chrom_sizes} -i - \
                | bedtools shift -p 1 -m -1 -g {params.chrom_sizes} -i - \
                | bedtools sort -i - \
                | bedtools coverage -counts -s -a {params.nt_census} -b - \
                | awk '{{print $NF}}' \
                > {params.nt_input} 2>> {log}

            samtools cat {input.clip_bams} \
                | samtools view -b -F 256 - \
                | bedtools intersect -s -wa -abam - -b {params.nt_census} \
                | bedtools bamtobed -i - \
                | awk '($1 != "chrEBV") && ($4 !~ "/{params.uninformative}$")' \
                | bedtools flank -s -l 1 -r 0 -g {params.chrom_sizes} -i - \
                | bedtools shift -p 1 -m -1 -g {params.chrom_sizes} -i - \
                | bedtools sort -i - \
                | bedtools coverage -counts -s -a {params.nt_census} -b - \
                | awk '{{print $NF}}' \
                > {params.nt_clip} 2>> {log}

            paste {params.nt_census} {params.nt_input} {params.nt_clip} \
                > {output.nt_coverage} 2>> {log}

            rm -f {params.nt_census} {params.nt_input} {params.nt_clip}
            """

    # -----------------------------------------------------------------------
    # Skipper Step 12: Filter reproducible windows by Gini coefficient
    # -----------------------------------------------------------------------
    rule skipper_filter_windows:
        input:
            unfiltered=outdir / "skipper/unfiltered_reproducible/{experiment}.unfiltered_reproducible_enriched_windows.tsv.gz",
            nt_coverage=outdir / "skipper/finemapping/nt_coverage/{experiment}.nt_coverage.bed",
        output:
            filtered=outdir / "skipper/reproducible_enriched_windows/{experiment}.reproducible_enriched_windows.tsv.gz",
            filtered_out=outdir / "skipper/filtered_out_windows/{experiment}.filtered_out_windows.tsv.gz",
        params:
            gini=GINI_CUTOFF,
            unfiltered_abs=lambda wc: str(Path(str(outdir / f"skipper/unfiltered_reproducible/{wc.experiment}.unfiltered_reproducible_enriched_windows.tsv.gz")).resolve()),
            nt_abs=lambda wc: str(Path(str(outdir / f"skipper/finemapping/nt_coverage/{wc.experiment}.nt_coverage.bed")).resolve()),
            log_abs=lambda wc: str(Path(str(outdir / f"skipper/logs/{wc.experiment}.filter_windows.log")).resolve()),
        threads: 1
        resources:
            mem_mb=32 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.filter_windows.log",
        shell:
            """
            mkdir -p {SKIPPER_WORKDIR} && cd {SKIPPER_WORKDIR} && \
            Rscript --vanilla {SKIPPER_TOOLS}/reproducible_windows_filtration.R \
                {params.unfiltered_abs} \
                {params.nt_abs} \
                {params.gini} \
                {wildcards.experiment} \
            &> {params.log_abs} && \
            mkdir -p reproducible_enriched_windows filtered_out_windows && \
            cp output/reproducible_enriched_windows/{wildcards.experiment}.reproducible_enriched_windows.tsv.gz reproducible_enriched_windows/ && \
            (cp output/secondary_results/filtered_out_windows/{wildcards.experiment}.filtered_out_windows.tsv.gz filtered_out_windows/ 2>/dev/null || \
             echo -e "chr\tstart\tend\tname\tscore\tstrand" | gzip > filtered_out_windows/{wildcards.experiment}.filtered_out_windows.tsv.gz)
            """

    # -----------------------------------------------------------------------
    # Skipper Step 13: Fine-map enriched windows to nucleotide resolution
    # -----------------------------------------------------------------------
    rule skipper_finemap:
        input:
            nt_coverage=outdir / "skipper/finemapping/nt_coverage/{experiment}.nt_coverage.bed",
        output:
            finemapped=outdir / "skipper/finemapping/{experiment}.finemapped_windows.bed.gz",
        params:
            nt_abs=lambda wc: str(Path(str(outdir / f"skipper/finemapping/nt_coverage/{wc.experiment}.nt_coverage.bed")).resolve()),
            finemap_dir=lambda wc: str(Path(str(outdir / "skipper/finemapping")).resolve()),
            log_abs=lambda wc: str(Path(str(outdir / f"skipper/logs/{wc.experiment}.finemap.log")).resolve()),
        threads: 4
        resources:
            mem_mb=45 * 1024,
        log:
            outdir / "skipper/logs/{experiment}.finemap.log",
        shell:
            """
            Rscript --vanilla {SKIPPER_TOOLS}/finemap_enriched_windows.R \
                {params.nt_abs} \
                {params.finemap_dir}/ \
                {wildcards.experiment} \
            &> {params.log_abs}
            """


# ===========================================================================
# MACS-RNA STRAND-SPECIFIC PEAK CALLING
# ===========================================================================
# Uses macs-rna (https://github.com/chenkenbio/macs-rna) for strand-specific
# peak calling. Splits BAM by strand, scales to total library size for equal
# sensitivity, then calls peaks per strand.
# --keep-dup all: UMI dedup already done in step91.
# --primary: only primary alignments (skip secondary from multimapping).
# --shift -20 --extsize 40: narrow window around crosslink site.

MACS3_GENOME_SIZE = config.get("macs3_genome_size", "hs")
# FR for paired-end (eCLIP), R for single-end (seCLIP: reverse-strand library)
# eCLIP PE = RF (R1 is reverse strand of transcript), seCLIP SE = F (read is forward strand)
MACS_LIBTYPE = "RF" if IS_PAIRED else "F"
# BAM format — macs-rna internally converts strand-split BAMs to BED
# before calling MACS3 (to avoid MACS3 dropping paired-flag reads)
MACS_FORMAT = "BAM"
# For eCLIP PE, use R2 (crosslink site at R2 start); for seCLIP SE, ignored
MACS_READ = "2" if IS_PAIRED else "1"

rule macs_rna_callpeak:
    input:
        ip_bam=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam",
        ip_bai=outdir / "alignment_star/{sample}/{sample}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam.bai",
        in_bam=lambda wc: outdir / f"alignment_star/{IP2IN[wc.sample]}/{IP2IN[wc.sample]}.umi.r1.fq.genome-mappedSoSo.rmDupSo.bam",
    output:
        peaks=outdir / "macs3/{sample}/{sample}_peaks.narrowPeak",
        fwd_peaks=outdir / "macs3/{sample}/{sample}_fwd_peaks.narrowPeak",
        rev_peaks=outdir / "macs3/{sample}/{sample}_rev_peaks.narrowPeak",
    wildcard_constraints:
        sample="|".join(IP_SAMPLES),
    params:
        outdir=lambda wc: str(outdir / f"macs3/{wc.sample}"),
        genome_size=MACS3_GENOME_SIZE,
        libtype=MACS_LIBTYPE,
        fmt=MACS_FORMAT,
        chrom_sizes=CHROM_SIZES,
        read=MACS_READ,
    threads: 8
    resources:
        mem_mb=16 * 1024,
    log:
        outdir / "macs3/{sample}/{sample}.macs_rna.log",
    shell:
        """
        macs-rna callpeak \
            -t {input.ip_bam} \
            -c {input.in_bam} \
            --libtype {params.libtype} \
            --read {params.read} \
            --primary \
            --n-jobs {threads} \
            --chrom-sizes {params.chrom_sizes} \
            -f {params.fmt} \
            -g {params.genome_size} \
            --nomodel \
            --shift -20 \
            --extsize 40 \
            --keep-dup all \
            --outdir {params.outdir} \
            -n {wildcards.sample} \
            -q 0.05 \
            -B \
        &> {log}
        """
