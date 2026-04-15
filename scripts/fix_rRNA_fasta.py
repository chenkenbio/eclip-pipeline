#!/usr/bin/env python3
"""Fix malformed rRNA FASTA where sequences are on the same line as headers (tab-separated).

Reads each line, splits on tab: header before tab, sequence after tab.
Writes proper FASTA format with header and sequence on separate lines.
"""

import argparse
import logging
import os
import time

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger(__name__)


def fix_rRNA_fasta(input_path: str, output_path: str) -> int:
    """Fix malformed rRNA FASTA file.

    Parameters
    ----------
    input_path : str
        Path to malformed rRNA FASTA (sequences tab-separated on header line).
    output_path : str
        Path to write corrected FASTA.

    Returns
    -------
    int
        Number of sequences written.
    """
    n_seqs = 0
    with open(input_path) as fin, open(output_path, "w") as fout:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            if "\t" in line:
                header, seq = line.split("\t", 1)
                fout.write(f"{header}\n{seq}\n")
            else:
                # Already proper format or header-only line
                fout.write(f"{line}\n")
            if line.startswith(">"):
                n_seqs += 1
    return n_seqs


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="Input malformed rRNA FASTA")
    parser.add_argument("output", help="Output corrected rRNA FASTA")
    args = parser.parse_args()

    args.input = os.path.expanduser(args.input)
    args.output = os.path.expanduser(args.output)

    t0 = time.time()
    logger.info(f"Fixing rRNA FASTA: {args.input} -> {args.output}")
    n = fix_rRNA_fasta(args.input, args.output)
    logger.info(f"Wrote {n} sequences in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
