#!/usr/bin/env python3
"""Generate Snakemake config YAML from ENCODE eCLIP metadata TSV.

Parses the ENCODE_eCLIP.tsv file and generates a config.yaml for the
eCLIP/seCLIP Snakemake pipeline. Supports filtering by experiment accession,
target RBP, and/or biosample.
"""

import argparse
import logging
import os
import re
import sys
import time
from collections import OrderedDict
from typing import Optional

import yaml

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def parse_fastq_field(field: str) -> list[tuple[str, str]]:
    """Parse FASTQ accession field like 'ENCFF208VFO (rep1_1), ENCFF139PUX (rep2_1)'.

    Parameters
    ----------
    field : str
        Raw field value from TSV.

    Returns
    -------
    list[tuple[str, str]]
        List of (accession, rep_info) tuples.
    """
    if not field or field.strip() == "":
        return []
    entries = []
    for item in field.split(","):
        item = item.strip()
        m = re.match(r"(\w+)\s*\(([^)]+)\)", item)
        if m:
            entries.append((m.group(1), m.group(2).strip()))
        elif item:
            entries.append((item.strip(), ""))
    return entries


def parse_tsv(tsv_path: str) -> list[dict]:
    """Parse ENCODE_eCLIP.tsv into list of row dicts.

    Parameters
    ----------
    tsv_path : str
        Path to ENCODE_eCLIP.tsv.

    Returns
    -------
    list[dict]
        List of row dictionaries.
    """
    rows = []
    with open(tsv_path) as f:
        header = f.readline().strip().split("\t")
        for line in f:
            fields = line.strip().split("\t")
            row = {}
            for i, col in enumerate(header):
                row[col] = fields[i] if i < len(fields) else ""
            rows.append(row)
    return rows


def generate_config(
    rows: list[dict],
    fastq_dir: str,
    outdir: str,
    genome_star_dir: str,
    rrna_star_dir: str,
    chrom_sizes: str,
    experiment: Optional[str] = None,
    target: Optional[str] = None,
    biosample: Optional[str] = None,
) -> dict:
    """Generate pipeline config dict from parsed TSV rows.

    Parameters
    ----------
    rows : list[dict]
        Parsed TSV rows.
    fastq_dir : str
        Directory containing FASTQ files.
    outdir : str
        Output directory for pipeline.
    genome_star_dir : str
        Path to STAR genome index.
    rrna_star_dir : str
        Path to STAR rRNA index.
    chrom_sizes : str
        Path to chromosome sizes file.
    experiment : str, optional
        Filter by experiment accession.
    target : str, optional
        Filter by target RBP name.
    biosample : str, optional
        Filter by biosample name.

    Returns
    -------
    dict
        Config dictionary ready for YAML serialization.
    """
    # Filter rows
    filtered = rows
    if experiment:
        filtered = [r for r in filtered if r["experiment_accession"] == experiment]
    if target:
        filtered = [r for r in filtered if r["target"] == target]
    if biosample:
        filtered = [r for r in filtered if r["biosample"] == biosample]

    if not filtered:
        logger.error("No rows match the filter criteria")
        sys.exit(1)

    logger.info(f"Filtered to {len(filtered)} rows")

    # Determine library mode from first row
    library_mode_raw = filtered[0]["library_mode"]
    is_paired = "paired" in library_mode_raw.lower()
    library_mode = "paired" if is_paired else "single"

    # Collect all experiments and their controls
    experiments = {}
    for row in filtered:
        exp_acc = row["experiment_accession"]
        if exp_acc not in experiments:
            experiments[exp_acc] = {
                "target": row["target"],
                "biosample": row["biosample"],
                "control": row["control_experiments"],
                "reps": [],
            }
        experiments[exp_acc]["reps"].append(row)

    # Build sample entries
    samples = OrderedDict()
    seen_controls = {}  # track control samples to avoid duplicates

    for exp_acc, exp_info in experiments.items():
        cell = exp_info["biosample"]
        rbp = exp_info["target"]

        for row in exp_info["reps"]:
            bio_rep = row["bio_reps"]

            # IP sample
            ip_r1_entries = parse_fastq_field(row["ip_R1_fastqs"])
            ip_r2_entries = parse_fastq_field(row.get("ip_R2_fastqs", ""))

            if not ip_r1_entries:
                logger.warning(f"No IP R1 FASTQs for {exp_acc} rep{bio_rep}, skipping")
                continue

            ip_r1_acc = ip_r1_entries[0][0]
            ip_r2_acc = ip_r2_entries[0][0] if ip_r2_entries else ""

            ip_name = f"{cell}_{rbp}_IP_rep{bio_rep}"
            samples[ip_name] = {
                "R1": f"{ip_r1_acc}.fastq.gz",
                "R2": f"{ip_r2_acc}.fastq.gz" if ip_r2_acc else "",
                "cell": cell,
                "rbp": rbp,
                "rep": str(bio_rep),
                "treatment": "none",
                "group": "IP",
            }

            # Input/control sample
            ctrl_r1_entries = parse_fastq_field(row["control_R1_fastqs"])
            ctrl_r2_entries = parse_fastq_field(row.get("control_R2_fastqs", ""))

            if ctrl_r1_entries:
                ctrl_r1_acc = ctrl_r1_entries[0][0]
                ctrl_r2_acc = ctrl_r2_entries[0][0] if ctrl_r2_entries else ""

                in_name = f"{cell}_{rbp}_input_rep{bio_rep}"

                # Check if this control FASTQ was already added under a different rep
                ctrl_key = ctrl_r1_acc
                if ctrl_key in seen_controls:
                    # Reuse existing control but still create the entry for this rep
                    pass

                samples[in_name] = {
                    "R1": f"{ctrl_r1_acc}.fastq.gz",
                    "R2": f"{ctrl_r2_acc}.fastq.gz" if ctrl_r2_acc else "",
                    "cell": cell,
                    "rbp": rbp,
                    "rep": str(bio_rep),
                    "treatment": "none",
                    "group": "input",
                }
                seen_controls[ctrl_key] = in_name

    config = {
        "outdir": outdir,
        "library_mode": library_mode,
        "genome_star_dir": genome_star_dir,
        "rrna_star_dir": rrna_star_dir,
        "chrom_sizes": chrom_sizes,
        "data": {
            "path": fastq_dir,
            "samples": dict(samples),
        },
    }

    return config


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tsv", required=True, help="Path to ENCODE_eCLIP.tsv")
    parser.add_argument("--fastq-dir", required=True, help="Directory containing FASTQ files")
    parser.add_argument("--outdir", required=True, help="Output directory for pipeline results")
    parser.add_argument("--genome-dir", required=True, help="STAR genome index directory")
    parser.add_argument("--rrna-dir", required=True, help="STAR rRNA index directory")
    parser.add_argument("--chrom-sizes", required=True, help="Chromosome sizes file")
    parser.add_argument("--experiment", help="Filter by experiment accession")
    parser.add_argument("--target", help="Filter by target RBP name")
    parser.add_argument("--biosample", help="Filter by biosample name")
    parser.add_argument("-o", "--output", required=True, help="Output YAML path")
    args = parser.parse_args()

    t0 = time.time()
    logger.info(f"Parsing TSV: {args.tsv}")
    rows = parse_tsv(os.path.expanduser(args.tsv))
    logger.info(f"Read {len(rows)} rows")

    config = generate_config(
        rows=rows,
        fastq_dir=args.fastq_dir,
        outdir=args.outdir,
        genome_star_dir=os.path.expanduser(args.genome_dir),
        rrna_star_dir=os.path.expanduser(args.rrna_dir),
        chrom_sizes=os.path.expanduser(args.chrom_sizes),
        experiment=args.experiment,
        target=args.target,
        biosample=args.biosample,
    )

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as f:
        yaml.dump(config, f, default_flow_style=False, sort_keys=False)

    logger.info(f"Config written to {args.output} ({time.time() - t0:.1f}s)")
    logger.info(f"  Samples: {len(config['data']['samples'])}")
    logger.info(f"  Library mode: {config['library_mode']}")


if __name__ == "__main__":
    main()
