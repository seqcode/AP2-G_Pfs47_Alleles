#!/usr/bin/env python
"""
Categorize Pfs47 samples into geographic-allele categories from per-sample VCFs.

For each VCF in outs/Pfs47_vcfs (one sample per file, called by bcftools against
data/Pfs47_locus.fasta), this script inspects the diagnostic
SNPs in the 501-590 bp window of the Pfs47 locus and assigns the sample to one of
five categories based on its *homozygous* SNVs:

    African         : no variants in the window
    Southeast Asian : 517C>T, 528C>A, 552A>T
    South Asian     : 517C>T, 552A>T
    South American  : 517C>T, 535C>T, 550T>C, 552A>T
    Other           : in-window SNVs that match no category

Positions are gene-local (1-based within the 1090 bp Pfs47 locus), so they map
directly to the VCF POS column (no coordinate conversion).

Categorization uses only high-confidence homozygous-alt calls. Heterozygous calls
(possible polyclonal / mixed infections) are recorded with their alt-allele fraction
and flagged, but never change the assigned category. The full in-window homozygous
haplotype is written as a single ';'-joined string column so the dataset can later be
clustered / filtered for novel SNPs or haplotypes.

Writes one combined TSV (default outs/pfs47_variants/pfs47_allele_calls.tsv), one row
per sample. Rows already in that file are kept; a re-run sample replaces its old row.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import pandas as pd
import pysam

# --- Diagnostic SNP definitions (1-based positions on Pfs47_locus.fasta) --------

# A SNV is identified by (position, ref_base, alt_base).
SNV = Tuple[int, str, str]

SOUTHEAST_ASIAN: "frozenset[SNV]" = frozenset(
    {(517, "C", "T"), (528, "C", "A"), (552, "A", "T")}
)
SOUTH_ASIAN: "frozenset[SNV]" = frozenset({(517, "C", "T"), (552, "A", "T")})
SOUTH_AMERICAN: "frozenset[SNV]" = frozenset(
    {(517, "C", "T"), (535, "C", "T"), (550, "T", "C"), (552, "A", "T")}
)

# A category matches when its diagnostic set is a subset of the sample's homozygous
# SNVs; on a match the *most specific* (largest) set wins (e.g. 517+552 is South
# Asian, but 517+528+552 is Southeast Asian).
CATEGORY_DEFINITIONS: List[Tuple[str, "frozenset[SNV]"]] = [
    ("Southeast Asian", SOUTHEAST_ASIAN),
    ("South Asian", SOUTH_ASIAN),
    ("South American", SOUTH_AMERICAN),
]

# Union of every diagnostic SNV, and the set of diagnostic positions.
ALL_DEFINING_SNVS: "frozenset[SNV]" = SOUTHEAST_ASIAN | SOUTH_ASIAN | SOUTH_AMERICAN
DEFINING_POSITIONS: "frozenset[int]" = frozenset(pos for pos, _, _ in ALL_DEFINING_SNVS)

WINDOW_START = 501
WINDOW_END = 590  # inclusive

DEFAULT_REFERENCE = "data/Pfs47_locus.fasta"
DEFAULT_VCF_DIR = "outs/Pfs47_vcfs"
DEFAULT_OUTPUT = "outs/pfs47_variants/pfs47_allele_calls.tsv"

VCF_NAME_RE = re.compile(
    r"^(?P<acc>[^_]+)_(?P<country>.+)_to_Pfs47_locus\.vcf(?:\.gz)?$"
)

OUTPUT_COLUMNS = [
    "run_accession",
    "country",
    "vcf_file",
    "haplotype",
    "exact_match",
    "has_extra_in_window",
    "n_hom_snvs_in_window",
    "window_haplotype_hom",
    "defining_snps_present",
    "extra_snps_in_window",
    "n_het_in_window",
    "het_snps_in_window",
    "polyclonal_flag",
    "het_at_defining_position",
    "window_indels",
    "variants_outside_window",
    "note",
]


# --- Rendering helpers ----------------------------------------------------------

def render_snv(pos: int, ref: str, alt: str) -> str:
    return f"{pos}{ref}>{alt}"


def join_snvs(snvs) -> str:
    """Render a collection of (pos, ref, alt) tuples as a ';' string, sorted by position."""
    return ";".join(render_snv(*s) for s in sorted(snvs))


def render_het(het: Tuple[int, str, str, float]) -> str:
    pos, ref, alt, frac = het
    frac_str = f"{frac:.2f}" if frac == frac else "NA"  # `frac == frac` is False for NaN
    return f"{render_snv(pos, ref, alt)}({frac_str})"


def render_variant_with_zyg(variant: Tuple[int, str, str, str]) -> str:
    pos, ref, alt, zyg = variant
    tag = "" if zyg == "hom_alt" else "(het)"
    return f"{render_snv(pos, ref, alt)}{tag}"


# --- Reference sanity check -----------------------------------------------------

def read_single_contig_sequence(path: Path) -> str:
    """Return the concatenated sequence of the first contig in a FASTA file."""
    seq_parts: List[str] = []
    seen_header = False
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if seen_header:
                    break  # only read the first contig
                seen_header = True
                continue
            seq_parts.append(line.strip())
    return "".join(seq_parts)


def check_reference_bases(reference: Path) -> None:
    """Warn if reference bases at diagnostic positions disagree with the SNP table."""
    if not reference.exists():
        print(
            f"[WARN] Reference {reference} not found; skipping base sanity check.",
            file=sys.stderr,
        )
        return
    seq = read_single_contig_sequence(reference)
    mismatches = []
    for pos, ref, _ in sorted(ALL_DEFINING_SNVS):
        actual = seq[pos - 1] if pos <= len(seq) else "?"
        if actual.upper() != ref:
            mismatches.append(f"pos {pos}: expected REF {ref}, reference has {actual}")
    if mismatches:
        print(
            "[WARN] Reference base mismatch -- the diagnostic SNP table may not match "
            "this reference:\n  " + "\n  ".join(mismatches),
            file=sys.stderr,
        )
    else:
        print("[INFO] Reference base check passed for all diagnostic positions.")


# --- VCF parsing ----------------------------------------------------------------

class WindowVariants:
    """Classified variants for one sample, partitioned by genotype and location."""

    def __init__(self) -> None:
        self.hom_snvs: Set[SNV] = set()                          # confident calls
        self.het_snvs: List[Tuple[int, str, str, float]] = []    # pos, ref, alt, alt_frac
        self.indels: List[Tuple[int, str, str, str]] = []        # pos, ref, alt, zygosity
        self.outside: List[Tuple[int, str, str, str]] = []       # pos, ref, alt, zygosity


def alt_fraction(rec) -> float:
    """Alt-allele fraction from INFO/DP4 (valid because these are single-sample VCFs)."""
    dp4 = rec.info.get("DP4")
    if not dp4 or len(dp4) != 4:
        return float("nan")
    total = sum(dp4)
    if total == 0:
        return float("nan")
    return (dp4[2] + dp4[3]) / total


def classify_genotype(gt: Optional[Tuple]) -> Tuple[str, Optional[int]]:
    """Return (zygosity, alt_allele_index): zygosity in hom_alt|het|hom_ref|nocall."""
    if gt is None:
        return "nocall", None
    alleles = [a for a in gt if a is not None]
    if not alleles:
        return "nocall", None
    distinct = set(alleles)
    if distinct == {0}:
        return "hom_ref", None
    if len(distinct) == 1:
        return "hom_alt", next(iter(distinct))  # single, non-ref allele
    # mixed alleles (e.g. 0/1 or 1/2): report the first non-ref allele index
    return "het", next((a for a in sorted(distinct) if a > 0), None)


def extract_window_variants(
    vcf_path: Path,
    window: Tuple[int, int],
    min_depth: int,
    min_qual: float,
) -> WindowVariants:
    wv = WindowVariants()
    start, end = window
    vf = pysam.VariantFile(str(vcf_path))
    try:
        sample_names = list(vf.header.samples)
        if not sample_names:
            raise ValueError("VCF has no sample column")
        sname = sample_names[0]
        for rec in vf:
            # Optional quality / depth filtering (both disabled by default).
            if min_qual and (rec.qual is None or rec.qual < min_qual):
                continue
            dp = rec.info.get("DP")
            if min_depth and (dp is None or dp < min_depth):
                continue
            if not rec.alts:
                continue

            zyg, alt_idx = classify_genotype(rec.samples[sname].get("GT"))
            if zyg in ("hom_ref", "nocall") or alt_idx is None:
                continue
            if alt_idx - 1 >= len(rec.alts):
                continue
            alt = rec.alts[alt_idx - 1]
            if alt in (None, "*", "<*>", "<NON_REF>"):
                continue

            pos = rec.pos  # pysam exposes POS as 1-based
            ref = rec.ref
            is_indel = ("INDEL" in rec.info) or len(ref) != 1 or len(alt) != 1
            in_window = start <= pos <= end

            if not in_window:
                wv.outside.append((pos, ref, alt, zyg))
            elif is_indel:
                wv.indels.append((pos, ref, alt, zyg))
            elif zyg == "hom_alt":
                wv.hom_snvs.add((pos, ref, alt))
            else:  # heterozygous SNV
                wv.het_snvs.append((pos, ref, alt, alt_fraction(rec)))
    finally:
        vf.close()
    return wv


# --- Categorization -------------------------------------------------------------

def categorize(hom_snvs: Set[SNV]) -> Dict[str, object]:
    """Assign a category from the confident (homozygous-alt) in-window SNVs."""
    if not hom_snvs:
        return {
            "haplotype": "African",
            "exact_match": True,
            "extra": set(),
            "ambiguous": False,
        }

    matches = [(name, dset) for name, dset in CATEGORY_DEFINITIONS if dset <= hom_snvs]
    if not matches:
        return {
            "haplotype": "Other",
            "exact_match": False,
            "extra": set(),
            "ambiguous": False,
        }

    max_size = max(len(dset) for _, dset in matches)
    top = [(name, dset) for name, dset in matches if len(dset) == max_size]
    if len(top) > 1:
        # Two non-nested categories match equally well -- genuinely ambiguous.
        return {
            "haplotype": "Other",
            "exact_match": False,
            "extra": set(),
            "ambiguous": True,
        }

    name, dset = top[0]
    extra = set(hom_snvs) - set(dset)
    return {
        "haplotype": name,
        "exact_match": not extra,
        "extra": extra,
        "ambiguous": False,
    }


def parse_vcf_filename(path: Path) -> Tuple[str, str]:
    """Parse '{run_accession}_{Country}_to_Pfs47_locus.vcf' into (accession, country)."""
    match = VCF_NAME_RE.match(path.name)
    if not match:
        print(
            f"[WARN] {path.name} does not match the expected name pattern; "
            "using the file stem as run_accession.",
            file=sys.stderr,
        )
        return path.stem, "unknown"
    return match.group("acc"), match.group("country").replace("_", " ")


def summarize_sample(
    vcf_path: Path,
    window: Tuple[int, int],
    min_depth: int,
    min_qual: float,
) -> Dict[str, object]:
    run_accession, country = parse_vcf_filename(vcf_path)
    wv = extract_window_variants(vcf_path, window, min_depth, min_qual)
    result = categorize(wv.hom_snvs)
    haplotype = result["haplotype"]

    matched_named = haplotype not in ("African", "Other")
    extra = result["extra"] if matched_named else set()
    has_extra = bool(extra)

    defining_present = sorted(s for s in wv.hom_snvs if s in ALL_DEFINING_SNVS)
    het_at_defining = any(
        (pos, ref, alt) in ALL_DEFINING_SNVS for (pos, ref, alt, _) in wv.het_snvs
    )
    het_in_window = bool(wv.het_snvs) or any(zyg == "het" for *_, zyg in wv.indels)

    notes: List[str] = []
    if result["ambiguous"]:
        notes.append("in-window SNVs match multiple categories equally")
    if has_extra:
        notes.append(f"extra in-window homozygous SNVs beyond {haplotype}: {join_snvs(extra)}")
    if het_at_defining:
        het_positions = sorted({pos for (pos, _, _, _) in wv.het_snvs if pos in DEFINING_POSITIONS})
        notes.append(
            "heterozygous call(s) at diagnostic position(s) "
            f"{','.join(str(p) for p in het_positions)} -- could match a richer category "
            "but uncertain (possible polyclonal)"
        )
    elif het_in_window:
        notes.append("heterozygous variant(s) in window (possible polyclonal)")

    return {
        "run_accession": run_accession,
        "country": country,
        "vcf_file": vcf_path.name,
        "haplotype": haplotype,
        "exact_match": bool(result["exact_match"]),
        "has_extra_in_window": has_extra,
        "n_hom_snvs_in_window": len(wv.hom_snvs),
        "window_haplotype_hom": join_snvs(wv.hom_snvs),
        "defining_snps_present": join_snvs(defining_present),
        "extra_snps_in_window": join_snvs(extra) if has_extra else "",
        "n_het_in_window": len(wv.het_snvs),
        "het_snps_in_window": ";".join(render_het(h) for h in sorted(wv.het_snvs)),
        "polyclonal_flag": het_in_window,
        "het_at_defining_position": het_at_defining,
        "window_indels": ";".join(render_variant_with_zyg(i) for i in sorted(wv.indels)),
        "variants_outside_window": ";".join(
            render_variant_with_zyg(v) for v in sorted(wv.outside)
        ),
        "note": "; ".join(notes),
    }


# --- Output ---------------------------------------------------------------------

def write_table(output_path: Path, df: pd.DataFrame, dedup_key: str = "run_accession") -> None:
    """Merge new rows into the output TSV, de-duplicating on run_accession (keep latest)."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.exists():
        existing = pd.read_csv(output_path, sep="\t")
        combined = pd.concat([existing, df], ignore_index=True)
        combined = combined.drop_duplicates(subset=[dedup_key], keep="last")
    else:
        combined = df
    combined = combined.reindex(columns=OUTPUT_COLUMNS)
    combined = combined.sort_values(["haplotype", "run_accession"]).reset_index(drop=True)
    combined.to_csv(output_path, sep="\t", index=False)


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "vcfs",
        nargs="*",
        help="Explicit VCF path(s). If omitted, all *_to_Pfs47_locus.vcf in --vcf-dir are used.",
    )
    parser.add_argument("--vcf-dir", default=None, help="Directory of VCFs (default: outs/Pfs47_vcfs).")
    parser.add_argument("--output", default=None, help="Output TSV (default: outs/pfs47_variants/pfs47_allele_calls.tsv).")
    parser.add_argument("--window-start", type=int, default=WINDOW_START, help="Window start (1-based, inclusive).")
    parser.add_argument("--window-end", type=int, default=WINDOW_END, help="Window end (1-based, inclusive).")
    parser.add_argument("--min-depth", type=int, default=0, help="Minimum INFO/DP to keep a variant (0 = no filter).")
    parser.add_argument("--min-qual", type=float, default=0.0, help="Minimum QUAL to keep a variant (0 = no filter).")
    parser.add_argument("--reference", default=None, help="Pfs47 reference FASTA for the startup base check.")
    parser.add_argument("--base-dir", default=None, help="Project base dir (default: this script's directory).")
    parser.add_argument("--no-ref-check", action="store_true", help="Skip the reference base sanity check.")
    return parser


def main(argv: Optional[List[str]] = None) -> int:
    args = build_arg_parser().parse_args(argv)

    base_dir = Path(args.base_dir) if args.base_dir else Path(__file__).resolve().parent
    vcf_dir = Path(args.vcf_dir) if args.vcf_dir else base_dir / DEFAULT_VCF_DIR
    output = Path(args.output) if args.output else base_dir / DEFAULT_OUTPUT
    reference = Path(args.reference) if args.reference else base_dir / DEFAULT_REFERENCE
    window = (args.window_start, args.window_end)

    if args.vcfs:
        vcf_paths = [Path(v) for v in args.vcfs]
    else:
        vcf_paths = sorted(vcf_dir.glob("*_to_Pfs47_locus.vcf")) + sorted(
            vcf_dir.glob("*_to_Pfs47_locus.vcf.gz")
        )
    if not vcf_paths:
        print(f"[ERROR] No VCFs found (looked in {vcf_dir}).", file=sys.stderr)
        return 1

    if not args.no_ref_check:
        check_reference_bases(reference)

    rows: List[Dict[str, object]] = []
    for vcf_path in vcf_paths:
        if not vcf_path.exists():
            print(f"[WARN] Skipping missing VCF: {vcf_path}", file=sys.stderr)
            continue
        try:
            row = summarize_sample(vcf_path, window, args.min_depth, args.min_qual)
        except Exception as exc:  # keep going if a single VCF is malformed
            print(f"[WARN] Failed to process {vcf_path.name}: {exc}", file=sys.stderr)
            continue
        rows.append(row)
        flags = ""
        if row["has_extra_in_window"]:
            flags += " [+extra]"
        if row["polyclonal_flag"]:
            flags += " [polyclonal]"
        print(f"[INFO] {row['run_accession']} ({row['country']}): {row['haplotype']}{flags}")

    if not rows:
        print("[ERROR] No samples processed.", file=sys.stderr)
        return 1

    df = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    write_table(output, df)
    print(f"[INFO] Wrote {len(df)} sample(s) to {output}.")
    tally = df["haplotype"].value_counts().to_dict()
    print("[INFO] Category counts: " + ", ".join(f"{k}={v}" for k, v in tally.items()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
