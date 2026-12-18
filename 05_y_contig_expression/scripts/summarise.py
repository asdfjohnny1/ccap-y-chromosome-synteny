#!/usr/bin/env python3
"""Normalise counts per usable kb, compare sexes and categorise each target contig.

Densities are non-duplicate pairs per usable kb per million non-duplicate
autosomal pairs, averaged over the libraries of a group.
"""
import argparse
import bisect
import os
import statistics
import sys

import ylib


def mean(values):
    return sum(values) / len(values) if values else float("nan")


def fmt(value):
    return "NA" if value != value else f"{value:.6g}"


def category(usable, male_libs, female_libs, male_mean, female_mean, male_only_junctions, args):
    if usable < args.min_usable:
        return "low_usable_length"
    if male_libs < args.min_libraries:
        return "female_only" if female_libs >= args.min_libraries else "no_signal"
    if female_mean >= args.shared_ratio * male_mean:
        return "both_sexes"
    return "male_spliced" if male_only_junctions else "male_unspliced"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", required=True)
    p.add_argument("--samples", required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--background", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--exclude", default="")
    p.add_argument("--min-usable", type=int, default=1000)
    p.add_argument("--min-fragments", type=int, default=3)
    p.add_argument("--min-libraries", type=int, default=2)
    p.add_argument("--shared-ratio", type=float, default=0.2)
    args = p.parse_args()

    excluded = {x for x in args.exclude.split(",") if x}
    samples = ylib.read_tsv(args.samples)
    missing = [s["sample_id"] for s in samples if not os.path.isfile(
        os.path.join(args.counts, s["sample_id"], "totals.tsv"))]
    if missing:
        sys.exit(f"[ERROR] No counts for {len(missing)} libraries: {','.join(missing)}")
    used = [s for s in samples if s["sample_id"] not in excluded]
    sex = {s["sample_id"]: s["sex"] for s in used}
    tissue = {s["sample_id"]: s["tissue"] for s in used}
    males = [s for s in sex if sex[s] == "M"]
    females = [s for s in sex if sex[s] == "F"]
    others = [s for s in sex if sex[s] not in ("M", "F")]
    if not males or not females:
        sys.exit("[ERROR] The sample sheet needs both M and F libraries")

    targets = ylib.read_tsv(args.targets)
    background_kb = int(ylib.read_tsv(args.background)[0]["usable_bp"]) / 1000

    counts, million, background, junctions, blocks = {}, {}, {}, {}, []
    for s in sex:
        folder = os.path.join(args.counts, s)
        totals = ylib.read_tsv(os.path.join(folder, "totals.tsv"))[0]
        million[s] = int(totals["autosomal_nodup"]) / 1e6
        if million[s] == 0:
            sys.exit(f"[ERROR] {s}: no autosomal pairs")
        background[s] = (int(totals["intergenic_nodup"]) / background_kb / million[s]
                         if background_kb else float("nan"))
        counts[s] = {r["contig"]: r for r in ylib.read_tsv(os.path.join(folder, "counts.tsv"))}
        absent = {t["contig"] for t in targets} - set(counts[s])
        if absent:
            sys.exit(f"[ERROR] {s}: counts lack {len(absent)} target contigs; recount it")
        for r in ylib.read_tsv(os.path.join(folder, "junctions.tsv")):
            key = (r["contig"], int(r["intron_start"]), int(r["intron_end"]), r["motif"])
            junctions.setdefault(key, {})[s] = int(r["fragments_nodup"])
        blocks += ylib.read_tsv(os.path.join(folder, "y_blocks.tsv"))

    contig_class = {t["contig"]: t["class"] for t in targets}
    junction_rows, male_only = [], {}
    for key, by_sample in sorted(junctions.items()):
        m = [by_sample[s] for s in males if s in by_sample]
        f = [by_sample[s] for s in females if s in by_sample]
        supported = sum(m) >= args.min_fragments and len(m) >= args.min_libraries
        if supported and not f:
            male_only[key[0]] = male_only.get(key[0], 0) + 1
        junction_rows.append(key + (contig_class.get(key[0], "NA"), sum(m), len(m), sum(f), len(f),
                                    "yes" if supported and not f else "no"))

    long_rows, summary = [], []
    for t in targets:
        contig, usable = t["contig"], int(t["usable_bp"])
        density = {}
        for s in sex:
            c = counts[s][contig]
            if usable:
                per_kb = int(c["fragments_nodup"]) / (usable / 1000)
                with_dup = int(c["fragments"]) / (usable / 1000)
            else:
                per_kb = with_dup = float("nan")
            density[s] = per_kb / million[s]
            long_rows.append((s, sex[s], tissue[s], contig, t["class"], fmt(usable / 1000),
                              c["fragments"], c["fragments_nodup"], c["spliced_fragments_nodup"],
                              fmt(per_kb), fmt(density[s]), fmt(with_dup / million[s])))

        def group(members):
            return mean([density[s] for s in members])

        male_mean, female_mean = group(males), group(females)
        male_libs = sum(int(counts[s][contig]["fragments_nodup"]) >= args.min_fragments
                        for s in males)
        female_libs = sum(int(counts[s][contig]["fragments_nodup"]) >= args.min_fragments
                          for s in females)
        male_background = mean([background[s] for s in males])
        summary.append((
            contig, t["scaffold"], t["start"], t["end"], t["class"], usable, t["matched_to"],
            fmt(male_mean), fmt(female_mean),
            fmt(group([s for s in males if tissue[s] == "AB"])),
            fmt(group([s for s in females if tissue[s] == "AB"])),
            fmt(group(others)), male_libs, female_libs,
            fmt(female_mean / male_mean if male_mean else float("nan")),
            fmt(male_mean / male_background if male_background else float("nan")),
            male_only.get(contig, 0),
            category(usable, male_libs, female_libs, male_mean, female_mean,
                     male_only.get(contig, 0), args)))

    os.makedirs(args.outdir, exist_ok=True)

    def out(name, header, rows):
        ylib.write_tsv(os.path.join(args.outdir, name), header, rows)

    out("contig_by_library.tsv",
        ["sample", "sex", "tissue", "contig", "class", "usable_kb", "fragments", "fragments_nodup",
         "spliced_fragments_nodup", "per_usable_kb", "per_usable_kb_per_million",
         "per_usable_kb_per_million_with_duplicates"], long_rows)
    header = ["contig", "scaffold", "start", "end", "class", "usable_bp", "matched_to",
              "male_mean", "female_mean", "male_AB_mean", "female_AB_mean", "unsexed_mean",
              "male_libraries_detected", "female_libraries_detected", "female_male_ratio",
              "male_fold_over_intergenic", "male_only_junctions", "category"]
    out("contig_summary.tsv", header, summary)
    out("junction_summary.tsv",
        ["contig", "intron_start", "intron_end", "motif", "class", "male_fragments",
         "male_libraries", "female_fragments", "female_libraries", "male_only_supported"],
        junction_rows)

    block_rows = []
    by_contig = {}
    for r in blocks:
        by_contig.setdefault(r["contig"], []).append(
            (int(r["start"]), int(r["end"]), r["sample"], int(r["fragments_nodup"])))
    for contig, items in sorted(by_contig.items()):
        merged = ylib.merge([(s, e) for s, e, _, _ in items])
        starts = [s for s, _ in merged]
        grouped = [[] for _ in merged]
        for item in items:
            grouped[bisect.bisect_right(starts, item[0]) - 1].append(item)
        for (start, end), inside in zip(merged, grouped):
            row = [contig, start, end]
            for members in (males, females, others):
                hits = [x for x in inside if x[2] in members]
                row += [sum(x[3] for x in hits), len({x[2] for x in hits})]
            block_rows.append(row)
    out("y_block_summary.tsv",
        ["contig", "start", "end", "male_fragments", "male_libraries", "female_fragments",
         "female_libraries", "unsexed_fragments", "unsexed_libraries"], block_rows)

    class_rows = []
    for cls in ("Y", "X", "A"):
        rows = [r for r in summary if r[4] == cls and r[5] >= args.min_usable]
        for label, column in (("male", "male_mean"), ("female", "female_mean")):
            values = [float(r[header.index(column)]) for r in rows]
            class_rows.append((cls, label, len(values),
                               fmt(statistics.median(values)) if values else "NA",
                               fmt(mean([v == 0 for v in values]))))
    out("class_summary.tsv", ["class", "sex", "contigs", "median_density", "fraction_zero"],
        class_rows)

    for cls in ("Y", "X", "A"):
        tally = {}
        for r in summary:
            if r[4] == cls:
                tally[r[-1]] = tally.get(r[-1], 0) + 1
        print(cls, tally)


if __name__ == "__main__":
    main()
