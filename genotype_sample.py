#!/usr/bin/env python
"""
Measure the AP2-G insertion for one sample.

The Dd2 AP2-G allele carries a 198 bp insertion that the 3D7-like (African)
allele lacks. Reads are aligned to the Dd2 locus (data/Dd2_ritwik.fasta); this
script counts read depth along the locus (duplicates excluded) and compares the
median depth inside the insertion window with the median depth over the rest of
the locus:

    insertion_to_rest_ratio = insertion_median / rest_median

A ratio near 1 means the insertion is present (Dd2-like); near 0 means it is
absent. analyze.ipynb turns the ratio into allele calls.

Writes a one-row CSV with the columns:
    alignment, contig, contig_length, country, run_accession, type,
    insertion_median, rest_median, insertion_to_rest_ratio, total_median_depth

Example:
    python genotype_sample.py Ghana ERR4593928 \
        --bam ERR4593928_Ghana_to_AP2G_marked.bam \
        --output ERR4593928_Ghana_summary.csv
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import pysam

# Insertion window on the Dd2 locus (0-based, end exclusive). The insertion starts
# after 499 bp shared with 3D7; 50 bp are trimmed from its start and 100 bp from its
# end to avoid edge effects from reads that only partly overlap the insertion.
SHARED_PREFIX = 499
INSERTION_LEN = 198
INSERTION_START = SHARED_PREFIX + 50
INSERTION_END = INSERTION_START + INSERTION_LEN - 100  # exclusive

DEFAULT_REFERENCE = Path(__file__).resolve().parent / "data" / "Dd2_ritwik.fasta"

OUTPUT_COLUMNS = [
    "alignment",
    "contig",
    "contig_length",
    "country",
    "run_accession",
    "type",
    "insertion_median",
    "rest_median",
    "insertion_to_rest_ratio",
    "total_median_depth",
]


def first_contig(path: Path) -> Tuple[str, int]:
    """Return (name, length) of the first record in a FASTA file.
    The name is the first whitespace-delimited token of the header."""
    name: Optional[str] = None
    length = 0
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    break  # only the first record
                name = line[1:].split()[0]
            else:
                length += len(line)
    if name is None:
        raise ValueError(f"No FASTA record found in {path}")
    return name, length


def count_depth(bam_handle: pysam.AlignmentFile, contig: str, length: int) -> np.ndarray:
    """Return total coverage depth (A+C+G+T) across the contig."""
    def no_duplicates(read):
        return not read.is_duplicate

    cov = bam_handle.count_coverage(
        contig=contig,
        start=0,
        end=length,
        quality_threshold=0,
        read_callback=no_duplicates,
    )
    return np.add.reduce(cov)


def summarize_depth_profile(depth: np.ndarray, contig_len: int) -> Dict[str, float]:
    """Median depth in the insertion window, outside it, their ratio, and overall."""
    total_median = float(np.median(depth)) if depth.size else np.nan

    ins_start = min(INSERTION_START, contig_len)
    ins_end = min(max(ins_start, INSERTION_END), contig_len)
    insertion_cov = depth[ins_start:ins_end] if ins_end > ins_start else np.empty(0)
    insertion_median = (
        float(np.median(insertion_cov)) if insertion_cov.size else np.nan
    )
    head = np.arange(0, min(ins_start, contig_len), dtype=int)
    tail = np.arange(ins_end, contig_len, dtype=int)
    rest_indices = (
        np.concatenate((head, tail))
        if head.size and tail.size
        else head if head.size
        else tail
    )
    rest_cov = depth[rest_indices] if rest_indices.size else np.empty(0)
    rest_median = float(np.median(rest_cov)) if rest_cov.size else np.nan

    # rest median should never be zero. If it is, something is very wrong.
    if rest_median == 0:
        print("[ERROR] Rest median coverage is zero; cannot compute insertion/rest ratio.",
              file=sys.stderr)
    ratio = (
        float(insertion_median / rest_median)
        if rest_median and not np.isnan(rest_median) and rest_median > 0
        else np.nan
    )
    return {
        "insertion_median": insertion_median,
        "rest_median": rest_median,
        "insertion_to_rest_ratio": ratio,
        "total_median_depth": total_median,
    }


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("country", help="Country label written to the output")
    parser.add_argument("run_accession", help="ENA run accession")
    parser.add_argument("--bam", required=True,
                        help="Indexed BAM aligned to the Dd2 AP2-G locus (duplicates marked or removed)")
    parser.add_argument("--output", required=True, help="Output CSV path")
    parser.add_argument("--reference", default=str(DEFAULT_REFERENCE),
                        help="Dd2 AP2-G locus FASTA (default: data/Dd2_ritwik.fasta)")
    parser.add_argument("--type-label", default="unfiltered",
                        help="Value for the 'type' column (analyze.ipynb keeps 'unfiltered')")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    bam_path = Path(args.bam)
    if not bam_path.exists():
        parser.error(f"BAM file not found: {bam_path}")

    contig, contig_len = first_contig(Path(args.reference))
    with pysam.AlignmentFile(str(bam_path), "rb") as bam_handle:
        depth = count_depth(bam_handle, contig, contig_len)
    metrics = summarize_depth_profile(depth, contig_len)

    row = {
        "alignment": "Dd2",
        "contig": contig,
        "contig_length": contig_len,
        "country": args.country,
        "run_accession": args.run_accession,
        "type": args.type_label,
        **metrics,
    }
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([row], columns=OUTPUT_COLUMNS).to_csv(output, index=False)
    print(f"[INFO] {args.run_accession}: insertion/rest ratio = "
          f"{metrics['insertion_to_rest_ratio']:.3f} -> {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
