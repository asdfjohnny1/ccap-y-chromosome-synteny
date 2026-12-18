#!/usr/bin/env python3
"""
41_ymer_subtraction.py
Method 4: male-specific k-mers.
  focal       abdomen (AB) males, somatic
  background  all females (AB, OO, YO)
  validation  accessory gland (AG) and testis (TE) males
A k-mer is kept if it occurs in at least --min_ab_males AB males and in no
female. tier1_AB_and_gonad: also in AG or TE. tier2_AB_only: otherwise.
Outputs: ymers.fa, ymer_table.tsv, fpr_estimate.txt

Usage:
    python3 41_ymer_subtraction.py --meta 00_metadata/sample_sheet.tsv \
        --kmer_dir 40_method4_kmers/counts --outdir 40_method4_kmers/ymers \
        --min_ab_males 2 --k 31
"""

import argparse
import csv
import os
import sys
from collections import defaultdict


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--meta",         required=True, help="Sample sheet TSV")
    p.add_argument("--kmer_dir",     required=True, help="Dir with per-sample jellyfish k-mer FASTAs")
    p.add_argument("--outdir",       required=True, help="Output directory")
    p.add_argument("--min_ab_males", type=int, default=2,
                   help="Min AB male samples a k-mer must appear in [default 2]")
    p.add_argument("--k",            type=int, default=31, help="k-mer size (label only)")
    p.add_argument("--min_abundance",type=int, default=2, help="Min count used in jellyfish dump")
    return p.parse_args()


# Experiment 2 abdomen samples (all female) have no k-mer counts and are skipped
EXCLUDED_SAMPLE_IDS = {"RN34", "RN35", "RN36"}


def read_sample_sheet(path):
    """Returns dict: tissue_code -> sex -> [sample_id, ...]"""
    samples = {"AB_M": [], "AB_F": [], "AG_M": [], "TE_M": [],
               "OO_F": [], "YO_F": [], "all_F": []}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            sid   = row["sample_id"]
            if sid in EXCLUDED_SAMPLE_IDS:
                continue
            sex   = row.get("sex", "").strip()
            tcode = row.get("tissue_code", row.get("tissue", "")).strip().upper()

            if sex == "F":
                samples["all_F"].append(sid)
            if tcode == "AB":
                if sex == "M": samples["AB_M"].append(sid)
                if sex == "F": samples["AB_F"].append(sid)
            elif tcode == "AG" and sex == "M":
                samples["AG_M"].append(sid)
            elif tcode == "TE" and sex == "M":
                samples["TE_M"].append(sid)
            elif tcode == "OO" and sex == "F":
                samples["OO_F"].append(sid)
            elif tcode == "YO" and sex == "F":
                samples["YO_F"].append(sid)
    return samples


def kmer_fasta_path(kmer_dir, sample_id, min_abundance):
    return os.path.join(kmer_dir, sample_id,
                        f"{sample_id}_kmers_min{min_abundance}.fa")


def load_kmers(fasta_path, sample_id):
    """Load jellyfish dump FASTA -> set of k-mer sequences."""
    kmers = set()
    if not os.path.exists(fasta_path):
        print(f"  WARNING: {fasta_path} not found - skipping {sample_id}",
              file=sys.stderr)
        return kmers
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith(">"):
                kmers.add(line.upper())
    print(f"  {sample_id}: {len(kmers):,} k-mers", file=sys.stderr)
    return kmers


def build_group_sets(kmer_dir, sample_ids, min_abundance, label):
    """Load k-mer sets for a list of samples. Returns list of sets."""
    print(f"\nLoading {label} ({len(sample_ids)} samples)...", file=sys.stderr)
    result = []
    for sid in sample_ids:
        path = kmer_fasta_path(kmer_dir, sid, min_abundance)
        result.append((sid, load_kmers(path, sid)))
    return result  # list of (sample_id, kmer_set)


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    print("=" * 60, file=sys.stderr)
    print(f" Tissue-aware Y-mer subtraction  k={args.k}", file=sys.stderr)
    print(f" min_ab_males={args.min_ab_males}", file=sys.stderr)
    print("=" * 60, file=sys.stderr)

    # Read sample groups from sheet
    groups = read_sample_sheet(args.meta)

    print(f"\nSample groups:", file=sys.stderr)
    for g, ids in groups.items():
        print(f"  {g:8s}: {ids}", file=sys.stderr)

    if not groups["AB_M"]:
        sys.exit("ERROR: No AB male samples found in sample sheet")
    if not groups["all_F"]:
        sys.exit("ERROR: No female samples found in sample sheet")

    # Load k-mer sets per group
    ab_male_sets  = build_group_sets(args.kmer_dir, groups["AB_M"], args.min_abundance, "AB males")
    ag_male_sets  = build_group_sets(args.kmer_dir, groups["AG_M"], args.min_abundance, "AG males")
    te_male_sets  = build_group_sets(args.kmer_dir, groups["TE_M"], args.min_abundance, "TE males")
    all_fem_sets  = build_group_sets(args.kmer_dir, groups["all_F"], args.min_abundance, "all females")

    # Build female union (background to subtract)
    print("\nBuilding female background union...", file=sys.stderr)
    female_union = set()
    for sid, kset in all_fem_sets:
        female_union |= kset
    print(f"  Female union: {len(female_union):,} k-mers", file=sys.stderr)

    # Forward subtraction: AB male k-mers
    print(f"\nCounting k-mer presence across {len(ab_male_sets)} AB males...", file=sys.stderr)
    ab_kmer_count = defaultdict(int)      # kmer -> n AB males with it
    ab_kmer_presence = defaultdict(set)   # kmer -> set of AB male IDs

    for sid, kset in ab_male_sets:
        for kmer in kset:
            ab_kmer_count[kmer] += 1
            ab_kmer_presence[kmer].add(sid)

    # Keep k-mers in >= min_ab_males AB males
    ab_candidates = {k for k, n in ab_kmer_count.items() if n >= args.min_ab_males}
    print(f"  In >= {args.min_ab_males} AB males: {len(ab_candidates):,}", file=sys.stderr)

    # Subtract female union
    ymers = ab_candidates - female_union
    print(f"  After female subtraction (Y-mers): {len(ymers):,}", file=sys.stderr)

    # AG / TE validation presence
    ag_union = set()
    for sid, kset in ag_male_sets: ag_union |= kset

    te_union = set()
    for sid, kset in te_male_sets: te_union |= kset

    ag_te_union = ag_union | te_union

    # Tier each Y-mer
    print("\nTiering Y-mers...", file=sys.stderr)

    def get_tier(kmer):
        in_ag_te = kmer in ag_te_union
        if in_ag_te:
            return "tier1_AB_and_gonad"      # somatic + reproductive tissue
        else:
            return "tier2_AB_only"           # somatic only

    tier_counts = defaultdict(int)

    # Reciprocal subtraction (FPR estimate)
    print("\nReciprocal subtraction (FPR estimate)...", file=sys.stderr)
    ab_female_sets = build_group_sets(args.kmer_dir, groups["AB_F"], args.min_abundance, "AB females (FPR)")

    ab_fem_kmer_count = defaultdict(int)
    for sid, kset in ab_female_sets:
        for kmer in kset:
            ab_fem_kmer_count[kmer] += 1

    # Build male union for subtraction
    male_union = set()
    for sid, kset in ab_male_sets:  male_union |= kset
    for sid, kset in ag_male_sets:  male_union |= kset
    for sid, kset in te_male_sets:  male_union |= kset

    min_fem_reps = max(1, len(ab_female_sets) - 1)
    ab_fem_candidates = {k for k, n in ab_fem_kmer_count.items() if n >= min_fem_reps}
    femers = ab_fem_candidates - male_union

    total_fem_kmers = sum(len(kset) for _, kset in ab_female_sets)
    fpr = len(femers) / max(total_fem_kmers, 1) * 100
    print(f"  Female-specific k-mers: {len(femers):,}  FPR={fpr:.3f}%", file=sys.stderr)

    # Write Y-mer FASTA
    ymer_fa = os.path.join(args.outdir, "ymers.fa")
    with open(ymer_fa, "w") as f:
        for i, kmer in enumerate(sorted(ymers)):
            tier = get_tier(kmer)
            n_ab = ab_kmer_count[kmer]
            f.write(f">ymer_{i+1}_ABmales{n_ab}_{tier}\n{kmer}\n")
    print(f"\n[OK] Y-mer FASTA: {ymer_fa}  ({len(ymers):,})", file=sys.stderr)

    # Write presence/absence table
    all_sample_ids = (groups["AB_M"] + groups["AG_M"] + groups["TE_M"] +
                      groups["AB_F"] + groups["OO_F"] + groups["YO_F"])
    # Build per-sample presence lookup
    all_sets_lookup = {}
    for sid, kset in (ab_male_sets + ag_male_sets + te_male_sets + all_fem_sets):
        all_sets_lookup[sid] = kset

    ymer_table = os.path.join(args.outdir, "ymer_table.tsv")
    with open(ymer_table, "w") as f:
        cols = (["kmer", "tier", "n_ab_males_present",
                 "in_ag_or_te", "absent_all_females"] +
                all_sample_ids)
        f.write("\t".join(cols) + "\n")

        for kmer in sorted(ymers):
            tier = get_tier(kmer)
            tier_counts[tier] += 1
            n_ab       = ab_kmer_count[kmer]
            in_ag_te   = kmer in ag_te_union
            abs_female = kmer not in female_union
            per_sample = [str(int(kmer in all_sets_lookup.get(sid, set())))
                          for sid in all_sample_ids]
            row = ([kmer, tier, str(n_ab),
                    str(in_ag_te).upper(), str(abs_female).upper()] +
                   per_sample)
            f.write("\t".join(row) + "\n")

    print(f"[OK] Y-mer table: {ymer_table}", file=sys.stderr)

    # Write FPR / stats file
    fpr_file = os.path.join(args.outdir, "fpr_estimate.txt")
    with open(fpr_file, "w") as f:
        f.write(f"k_size\t{args.k}\n")
        f.write(f"min_ab_males\t{args.min_ab_males}\n")
        f.write(f"n_ab_male_samples\t{len(groups['AB_M'])}\n")
        f.write(f"n_female_samples\t{len(groups['all_F'])}\n")
        f.write(f"total_ymers\t{len(ymers)}\n")
        f.write(f"tier1_AB_and_gonad\t{tier_counts['tier1_AB_and_gonad']}\n")
        f.write(f"tier2_AB_only\t{tier_counts['tier2_AB_only']}\n")
        f.write(f"total_femers_fpr\t{len(femers)}\n")
        f.write(f"fpr_percent\t{fpr:.4f}\n")
    print(f"[OK] FPR file: {fpr_file}", file=sys.stderr)

    # Summary
    print("\n" + "=" * 60)
    print(" SUMMARY")
    print("=" * 60)
    print(f"  Total Y-mers (AB males >= {args.min_ab_males}, absent all females): {len(ymers):,}")
    print(f"    Tier 1 (AB + AG/TE support): {tier_counts['tier1_AB_and_gonad']:,}")
    print(f"    Tier 2 (AB only):            {tier_counts['tier2_AB_only']:,}")
    print(f"  FPR estimate:                  {fpr:.3f}%")
    print(f"\n  Outputs:")
    print(f"    {ymer_fa}")
    print(f"    {ymer_table}")
    print(f"    {fpr_file}")
    print("=" * 60)


if __name__ == "__main__":
    main()
