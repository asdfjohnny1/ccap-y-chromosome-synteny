#!/usr/bin/env python3
"""Assign each contig to Y, X, A (autosomal) or unassigned, and check the calls.

Input is either the R-CQ <name>.overall.tsv table or a published list of
contig <tab> class. Exit status 1 if too few PCR-validated contigs are called Y.
"""
import argparse
import math
import os
import sys

import ylib

# R-CQ contig totals over all curation classes, Rallis et al. 2026 Tables S1 and S7
PUBLISHED_RCQ = {"Y": 104, "X": 126}


def rcq_class(median, y_ln_min, x_ln_max):
    if median in (None, "", "NA"):
        return "unassigned"
    value = float(median)
    log = math.log(value) if value > 0 else float("-inf")
    if log > y_ln_min:
        return "Y"
    return "X" if log < x_ln_max else "A"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--contigs", required=True)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--rcq")
    source.add_argument("--author-calls")
    p.add_argument("--primers", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--min-contig", type=int, default=3000)
    p.add_argument("--y-ln-min", type=float, default=1.0)
    p.add_argument("--x-ln-max", type=float, default=-0.4)
    p.add_argument("--hybrid-scaffold", required=True)
    p.add_argument("--moy", required=True)
    p.add_argument("--min-pcr-contigs", type=int, default=8)
    args = p.parse_args()

    contigs = ylib.read_tsv(args.contigs)
    names = {r["contig"] for r in contigs}
    medians, listed = {}, {}
    if args.rcq:
        medians = {r["CONTIG_ID"]: r["Median"] for r in ylib.read_tsv(args.rcq)}
        unknown = set(medians) - names
    else:
        with ylib.open_text(args.author_calls) as handle:
            for line in handle:
                fields = line.split()
                if len(fields) >= 2 and fields[1] in ("Y", "X", "A"):
                    listed[fields[0]] = fields[1]
        if not listed:
            sys.exit(f"[ERROR] No 'contig <tab> Y|X|A' lines in {args.author_calls}")
        unknown = set(listed) - names
    if unknown:
        sys.exit(f"[ERROR] {len(unknown)} contig names are not in {args.contigs}, "
                 f"e.g. {sorted(unknown)[:3]}")

    calls = {}
    rows = []
    for r in contigs:
        name, length = r["contig"], int(r["length"])
        median = medians.get(name, "NA")
        if args.author_calls:
            # Contigs absent from a published list count as autosomal if long enough
            cls = listed.get(name, "A" if length >= args.min_contig else "unassigned")
        elif length < args.min_contig:
            cls = "unassigned"
        else:
            cls = rcq_class(median, args.y_ln_min, args.x_ln_max)
        calls[name] = cls
        rows.append((name, r["scaffold"], r["start"], r["end"], length, median, cls))

    report = []
    for cls in ("Y", "X", "A", "unassigned"):
        members = [row for row in rows if row[6] == cls]
        hybrid = sum(row[1] == args.hybrid_scaffold for row in members)
        report += [(f"{cls}_contigs", len(members), PUBLISHED_RCQ.get(cls, "")),
                   (f"{cls}_bp", sum(row[4] for row in members), ""),
                   (f"{cls}_contigs_on_{args.hybrid_scaffold}", hybrid, "")]
    pcr = sorted({r["contig"] for r in ylib.read_tsv(args.primers)})
    pcr_y = sum(calls.get(c) == "Y" for c in pcr)
    report.append(("pcr_contigs_called_Y", f"{pcr_y}/{len(pcr)}", ""))
    scaffold, start, end = ylib.parse_region(args.moy)
    for row in rows:
        if row[1] == scaffold and int(row[2]) < end and int(row[3]) > start:
            report.append((f"moy_contig_{row[0]}", row[6], "Y expected"))

    for path in (args.out, args.report):
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    ylib.write_tsv(args.report, ["check", "value", "published_rcq"], report)
    for row in report:
        print(*row, sep="\t")
    if pcr_y < args.min_pcr_contigs:
        sys.exit(f"[ERROR] Only {pcr_y} of {len(pcr)} PCR-validated contigs are called Y; "
                 f"see {args.report}")
    ylib.write_tsv(args.out, ["contig", "scaffold", "start", "end", "length", "rcq_median", "class"],
                   rows)


if __name__ == "__main__":
    main()
