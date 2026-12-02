#!/usr/bin/env python3
"""
Compare the 2-sample test run with the expected allele calls.

    python test/check_results.py [results_dir]     (default: test_outs)

The pipeline reports the AP2-G insertion/rest depth ratio; the allele is called
here with the same rules as analyze.ipynb:
    ratio > 0.5   -> Southeast Asian  (Dd2-like, insertion present)
    ratio <= 0.01 -> African          (3D7-like, insertion absent)
    otherwise     -> Uncertain
analyze.ipynb also drops samples with total median depth < 20; a warning is
printed if a test sample falls below that.

Uses only the Python standard library. Exits with status 1 if any call differs.
"""

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MIN_DEPTH = 20


def ap2g_allele(ratio: float) -> str:
    if ratio > 0.5:
        return "Southeast Asian"
    if ratio <= 0.01:
        return "African"
    return "Uncertain"


def main() -> int:
    results = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "test_outs"
    expected = list(csv.DictReader(open(HERE / "expected_results.tsv"), delimiter="\t"))

    calls_tsv = results / "pfs47_variants" / "pfs47_allele_calls.tsv"
    pfs47 = {}
    if calls_tsv.exists():
        pfs47 = {r["run_accession"]: r["haplotype"]
                 for r in csv.DictReader(open(calls_tsv), delimiter="\t")}

    failed = False
    print(f"{'sample':<12}{'ratio':>7}{'depth':>7}  {'AP2-G allele':<17}{'Pfs47 haplotype':<17}result")
    for exp in expected:
        acc, country = exp["run_accession"], exp["country"].replace(" ", "_")
        summary = results / "summary_stats_ap2-g" / f"{acc}_{country}_summary.csv"
        ratio = depth = float("nan")
        allele = "missing"
        if summary.exists():
            row = next(csv.DictReader(open(summary)))
            ratio = float(row["insertion_to_rest_ratio"])
            depth = float(row["total_median_depth"])
            allele = ap2g_allele(ratio)
        haplotype = pfs47.get(acc, "missing")

        ok = allele == exp["ap2g_allele"] and haplotype == exp["pfs47_haplotype"]
        failed |= not ok
        print(f"{acc:<12}{ratio:>7.2f}{depth:>7.0f}  {allele:<17}{haplotype:<17}"
              f"{'PASS' if ok else 'FAIL (expected ' + exp['ap2g_allele'] + ' / ' + exp['pfs47_haplotype'] + ')'}")
        if depth < MIN_DEPTH:
            print(f"  warning: median depth {depth:.0f} < {MIN_DEPTH}; analyze.ipynb would drop this sample")

    print("\nAll test samples match." if not failed else "\nSome test samples do NOT match.")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
