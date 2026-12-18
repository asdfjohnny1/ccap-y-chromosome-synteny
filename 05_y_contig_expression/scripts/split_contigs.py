#!/usr/bin/env python3
"""Split scaffolds into contigs at N-runs and check them against published primers.

Contigs are named <scaffold>.<index>, numbered from 0 along each scaffold.
Two split rules are reported (runs of at least N and of more than N); contig
files are written for the first only. Exit status 1 if a check fails.
"""
import argparse
import os
import re
import sys

import ylib

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def split_scaffold(seq, min_n):
    pieces, start = [], 0
    for run in re.finditer("N{%d,}" % min_n, seq):
        if run.start() > start:
            pieces.append((start, run.start()))
        start = run.end()
    if start < len(seq):
        pieces.append((start, len(seq)))
    return pieces


def find_all(seq, query):
    hits, i = [], seq.find(query)
    while i != -1:
        hits.append(i)
        i = seq.find(query, i + 1)
    return hits


def products(seq, forward, reverse, max_size):
    """Exact-match PCR products on either strand as (start, end)."""
    found = []
    for left, right in ((forward, reverse), (reverse, forward)):
        right_rc = revcomp(right)
        lefts = find_all(seq, left)
        if not lefts:
            continue
        rights = find_all(seq, right_rc)
        for a in lefts:
            for b in rights:
                end = b + len(right_rc)
                if b >= a and end - a <= max_size:
                    found.append((a, end))
    return sorted(set(found))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--genome", required=True)
    p.add_argument("--primers", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--report-dir", required=True)
    p.add_argument("--min-n", type=int, default=100)
    p.add_argument("--min-contig", type=int, default=3000)
    p.add_argument("--normaliser", required=True)
    p.add_argument("--moy", required=True, help="scaffold:start-end")
    p.add_argument("--min-pcr-contigs", type=int, default=8)
    p.add_argument("--max-product", type=int, default=20000)
    p.add_argument("--expect-seqs", type=int)
    p.add_argument("--expect-bp", type=int)
    args = p.parse_args()

    primers = ylib.read_tsv(args.primers)
    genome = list(ylib.read_fasta(args.genome))
    total = sum(len(s) for _, s in genome)
    if args.expect_seqs and len(genome) != args.expect_seqs:
        sys.exit(f"[ERROR] {args.genome}: {len(genome)} sequences, expected {args.expect_seqs}")
    if args.expect_bp and total != args.expect_bp:
        sys.exit(f"[ERROR] {args.genome}: {total} bp, expected {args.expect_bp}")

    hits = {r["primer_pair"]: [(name, s, e) for name, seq in genome
                               for s, e in products(seq, r["forward"], r["reverse"], args.max_product)]
            for r in primers}
    moy_scaffold, moy_start, moy_end = ylib.parse_region(args.moy)

    rules = [args.min_n, args.min_n + 1]
    summary, detail, per_scaffold, contigs = [], [], [], {}
    for rule in rules:
        rows = []
        for name, seq in genome:
            pieces = split_scaffold(seq, rule)
            rows += [{"scaffold": name, "start": s, "end": e, "contig": f"{name}.{i}"}
                     for i, (s, e) in enumerate(pieces)]
            per_scaffold.append((rule, name, len(pieces),
                                 sum(e - s >= args.min_contig for s, e in pieces)))
        contigs[rule] = rows
        index = ylib.ContigIndex(rows)
        long_rows = [r for r in rows if r["end"] - r["start"] >= args.min_contig]

        confirmed_contigs, confirmed_pairs = set(), 0
        for r in primers:
            found = []
            for scaffold, s, e in hits[r["primer_pair"]]:
                first = index.locate(scaffold, s)
                if first is not None and first == index.locate(scaffold, e - 1):
                    found.append((first, scaffold, s, e))
            ok = any(f[0] == r["contig"] for f in found)
            if ok:
                confirmed_pairs += 1
                confirmed_contigs.add(r["contig"])
            places = ";".join(f"{c}({sc}:{s}-{e})" for c, sc, s, e in found) or "none"
            detail.append((rule, r["primer_pair"], r["contig"], "yes" if ok else "no", places))

        normaliser_ok = any(r["contig"] == args.normaliser for r in long_rows)
        moy = sorted({c for c in (index.locate(moy_scaffold, moy_start),
                                  index.locate(moy_scaffold, moy_end - 1)) if c})
        named = len({r["contig"] for r in primers})
        summary += [
            (rule, "contigs", len(rows)),
            (rule, f"contigs_at_least_{args.min_contig}bp", len(long_rows)),
            (rule, f"bp_in_contigs_at_least_{args.min_contig}bp",
             sum(r["end"] - r["start"] for r in long_rows)),
            (rule, "primer_pairs_in_named_contig", f"{confirmed_pairs}/{len(primers)}"),
            (rule, "pcr_contigs_recovered", f"{len(confirmed_contigs)}/{named}"),
            (rule, "normaliser_contig_present", "yes" if normaliser_ok else "no"),
            (rule, "moy_contig", ",".join(moy) or "none"),
        ]
        if rule == args.min_n:
            passed = normaliser_ok and len(confirmed_contigs) >= args.min_pcr_contigs

    os.makedirs(args.report_dir, exist_ok=True)
    os.makedirs(args.outdir, exist_ok=True)
    report = os.path.join(args.report_dir, "split_check.tsv")
    ylib.write_tsv(report, ["min_n_run", "check", "value"], summary)
    ylib.write_tsv(os.path.join(args.report_dir, "primer_check.tsv"),
                   ["min_n_run", "primer_pair", "named_contig", "confirmed", "products"], detail)
    ylib.write_tsv(os.path.join(args.report_dir, "contigs_per_scaffold.tsv"),
                   ["min_n_run", "scaffold", "contigs", "contigs_min_length"], per_scaffold)
    for row in summary:
        print(*row, sep="\t")
    if not passed:
        sys.exit(f"[ERROR] Contig checks failed for N-runs >= {args.min_n}; see {report}")

    rows = contigs[args.min_n]
    seqs = dict(genome)
    for filename, minimum in (("contigs_all.fa", 0), ("contigs_min_length.fa", args.min_contig)):
        path = os.path.join(args.outdir, filename)
        with open(path + ".tmp", "w") as out:
            for r in rows:
                if r["end"] - r["start"] >= minimum:
                    seq = seqs[r["scaffold"]][r["start"]:r["end"]]
                    out.write(f">{r['contig']}\n")
                    out.writelines(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80))
        os.replace(path + ".tmp", path)
    ylib.write_tsv(os.path.join(args.outdir, "contigs.sizes"), None,
                   [(r["contig"], r["end"] - r["start"]) for r in rows])
    ylib.write_tsv(os.path.join(args.outdir, "contigs.tsv"),
                   ["contig", "scaffold", "start", "end", "length"],
                   [(r["contig"], r["scaffold"], r["start"], r["end"], r["end"] - r["start"])
                    for r in rows])


if __name__ == "__main__":
    main()
