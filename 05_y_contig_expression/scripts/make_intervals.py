#!/usr/bin/env python3
"""Usable length per contig, matched autosomal contigs and intergenic background.

Usable bases are start positions whose read-length k-mer occurs once in the
genome (GenMap bedGraph value 1), contains no N and lies within the contig.
"""
import argparse
import os
import random
import re
import statistics
import sys

import ylib


def unique_starts(bedgraph):
    unique = {}
    with ylib.open_text(bedgraph) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 4 and float(fields[3]) > 0.999:
                unique.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    return unique


def gene_spans(gtf):
    """First to last annotated base of each gene_id, per scaffold."""
    spans = {}
    with ylib.open_text(gtf) as handle:
        for n, line in enumerate(handle):
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(fields) < 9:
                continue
            match = re.search(r'gene_id "([^"]+)"', fields[8])
            key = (fields[0], fields[6], match.group(1) if match else f"line{n}")
            start, end = int(fields[3]) - 1, int(fields[4])
            old = spans.get(key, (start, end))
            spans[key] = (min(start, old[0]), max(end, old[1]))
    by_scaffold = {}
    for (scaffold, _, _), span in spans.items():
        by_scaffold.setdefault(scaffold, []).append(span)
    return by_scaffold


def match_autosomes(y_rows, pool, per_contig, seed):
    """Sample, without replacement, autosomal contigs closest in usable length."""
    rng = random.Random(seed)
    available = sorted(pool, key=lambda r: r["contig"])
    chosen = {}
    for y in sorted(y_rows, key=lambda r: (-r["usable"], r["contig"])):
        nearest = sorted(available, key=lambda r: (abs(r["usable"] - y["usable"]), r["contig"]))
        candidates = nearest[:3 * per_contig]
        picked = rng.sample(candidates, min(per_contig, len(candidates)))
        for r in picked:
            chosen[r["contig"]] = y["contig"]
        available = [r for r in available if r["contig"] not in chosen]
    return chosen


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--calls", required=True)
    p.add_argument("--mappability", required=True)
    p.add_argument("--genome", required=True)
    p.add_argument("--gtf", required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--read-length", type=int, default=150)
    p.add_argument("--n-matched", type=int, default=10)
    p.add_argument("--min-usable", type=int, default=1000)
    p.add_argument("--hybrid-scaffold", required=True)
    p.add_argument("--seed", type=int, default=1)
    args = p.parse_args()
    k = args.read_length

    unique = unique_starts(args.mappability)
    if not unique:
        sys.exit(f"[ERROR] No positions with mappability 1 in {args.mappability}")
    usable = {}
    for scaffold, seq in ylib.read_fasta(args.genome):
        near_n = ylib.merge([(max(0, m.start() - k + 1), m.end())
                             for m in re.finditer("N+", seq)])
        usable[scaffold] = ylib.Intervals(
            ylib.subtract(ylib.merge(unique.get(scaffold, [])), near_n))
    missing = set(unique) - set(usable)
    if missing:
        sys.exit(f"[ERROR] Mappability names absent from the genome: {sorted(missing)[:3]}")

    rows = ylib.read_tsv(args.calls)
    for r in rows:
        r["start"], r["end"] = int(r["start"]), int(r["end"])
        r["usable"] = usable[r["scaffold"]].overlap(r["start"], max(r["start"], r["end"] - k + 1))

    y_rows = [r for r in rows if r["class"] == "Y"]
    pool = [r for r in rows if r["class"] == "A" and r["scaffold"] != args.hybrid_scaffold
            and r["usable"] >= args.min_usable]
    matched = match_autosomes([r for r in y_rows if r["usable"] >= args.min_usable],
                              pool, args.n_matched, args.seed)

    targets = [r for r in rows if r["class"] in ("Y", "X") or r["contig"] in matched]
    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.targets)), exist_ok=True)
    ylib.write_tsv(os.path.join(args.outdir, "usable_bp.tsv"),
                   ["contig", "class", "length", "usable_bp"],
                   [(r["contig"], r["class"], r["length"], r["usable"]) for r in rows])

    genes = gene_spans(args.gtf)
    autosomal = {}
    for r in rows:
        if r["class"] == "A":
            autosomal.setdefault(r["scaffold"], []).append((r["start"], r["end"]))
    intergenic, background_bp = [], 0
    for scaffold in sorted(autosomal):
        gaps = ylib.subtract(ylib.merge(autosomal[scaffold]), ylib.merge(genes.get(scaffold, [])))
        for start, end in gaps:
            intergenic.append((scaffold, start, end))
            background_bp += usable[scaffold].overlap(start, end)
    ylib.write_tsv(os.path.join(args.outdir, "autosome_intergenic.bed"), None, intergenic)
    ylib.write_tsv(os.path.join(args.outdir, "background.tsv"), ["set", "usable_bp"],
                   [("autosome_intergenic", background_bp)])

    ylib.write_tsv(args.targets,
                   ["contig", "scaffold", "start", "end", "class", "length", "usable_bp",
                    "matched_to"],
                   [(r["contig"], r["scaffold"], r["start"], r["end"], r["class"], r["length"],
                     r["usable"], matched.get(r["contig"], "")) for r in targets])
    for cls in ("Y", "X", "A"):
        values = [r["usable"] for r in targets if r["class"] == cls]
        median = statistics.median(values) if values else "NA"
        print(f"{cls}: {len(values)} contigs, median usable bp {median}, "
              f"{sum(v < args.min_usable for v in values)} below {args.min_usable}")


if __name__ == "__main__":
    main()
