#!/usr/bin/env python3
"""Count uniquely mapped read pairs, introns and covered blocks for one library.

Reads SAM with header from stdin (STAR alignments). Only primary, properly
paired records with MAPQ 255 are used. A pair counts once, in the contig that
holds the start of its leftmost mate. Duplicate-flagged pairs are left out of
the "nodup" counts, the intron counts and the covered blocks.
"""
import argparse
import os
import re
import sys

import ylib

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
# GT-AG, GC-AG and AT-AC introns as read on the forward strand, both orientations
CANONICAL = {"GTAG", "GCAG", "ATAC", "CTAC", "CTGC", "GTAT"}


def alignment_segments(pos, cigar):
    """Split an alignment at introns into [start, end, aligned_bases] segments."""
    segments = [[pos, pos, 0]]
    for length, op in CIGAR.findall(cigar):
        length = int(length)
        if op in "M=X":
            segments[-1][1] += length
            segments[-1][2] += length
        elif op == "D":
            segments[-1][1] += length
        elif op == "N":
            start = segments[-1][1] + length
            segments.append([start, start, 0])
    return segments


def check_header(lengths, star_seen, genome):
    expected = {name: len(seq) for name, seq in genome.items()}
    if lengths != expected:
        sys.exit("[ERROR] BAM reference sequences differ from the genome FASTA")
    if not star_seen:
        sys.exit("[ERROR] No STAR @PG line; MAPQ 255 may not mean uniquely mapped")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", required=True)
    p.add_argument("--genome", required=True)
    p.add_argument("--calls", required=True)
    p.add_argument("--targets", required=True)
    p.add_argument("--intergenic", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--min-anchor", type=int, default=10)
    args = p.parse_args()

    genome = dict(ylib.read_fasta(args.genome))
    calls = ylib.read_tsv(args.calls)
    contig_class = {r["contig"]: r["class"] for r in calls}
    index = ylib.ContigIndex(calls)
    targets = {r["contig"]: r["class"] for r in ylib.read_tsv(args.targets)}
    background = {}
    with open(args.intergenic) as handle:
        for line in handle:
            scaffold, start, end = line.split()
            background.setdefault(scaffold, []).append((int(start), int(end)))
    background = {k: ylib.Intervals(v) for k, v in background.items()}

    counts = {c: [0, 0] for c in targets}            # all pairs, non-duplicate pairs
    spliced = {c: set() for c in targets}
    junctions, blocks = {}, {}
    totals = {"autosomal": 0, "autosomal_nodup": 0, "intergenic": 0, "intergenic_nodup": 0}
    lengths, star_seen, header_checked = {}, False, False

    for line in sys.stdin:
        if line.startswith("@"):
            if line.startswith("@SQ"):
                tags = dict(f.split(":", 1) for f in line.rstrip("\n").split("\t")[1:])
                lengths[tags["SN"]] = int(tags["LN"])
            elif line.startswith("@PG") and "STAR" in line:
                star_seen = True
            continue
        if not header_checked:
            check_header(lengths, star_seen, genome)
            header_checked = True

        f = line.split("\t", 11)
        name, flag, scaffold, pos, mapq, cigar = f[0], int(f[1]), f[2], int(f[3]) - 1, f[4], f[5]
        # keep proper pairs; drop unmapped, QC-failed, secondary and supplementary
        if mapq != "255" or not flag & 0x2 or flag & 0xB04:
            continue
        mate_pos = int(f[7]) - 1
        duplicate = bool(flag & 0x400)
        leftmost = pos < mate_pos or (pos == mate_pos and flag & 0x40)

        if leftmost:
            contig = index.locate(scaffold, pos)
            if contig is not None:
                if contig_class[contig] == "A":
                    totals["autosomal"] += 1
                    totals["autosomal_nodup"] += not duplicate
                    if scaffold in background and background[scaffold].contains(pos):
                        totals["intergenic"] += 1
                        totals["intergenic_nodup"] += not duplicate
                if contig in counts:
                    counts[contig][0] += 1
                    counts[contig][1] += not duplicate

        if duplicate:
            continue
        segments = alignment_segments(pos, cigar)
        for start, end, _ in segments:
            contig = index.locate(scaffold, start)
            if targets.get(contig) == "Y":
                blocks.setdefault(contig, []).append((start, end, name))
        for left, right in zip(segments, segments[1:]):
            intron_start, intron_end = left[1], right[0]
            contig = index.locate(scaffold, intron_start - 1)
            if contig not in targets or contig != index.locate(scaffold, intron_end):
                continue
            if min(left[2], right[2]) < args.min_anchor:
                continue
            seq = genome[scaffold]
            motif = seq[intron_start:intron_start + 2] + seq[intron_end - 2:intron_end]
            if motif not in CANONICAL:
                continue
            junctions.setdefault((contig, intron_start, intron_end, motif), set()).add(name)
            spliced[contig].add(name)

    if not header_checked:
        sys.exit("[ERROR] No alignments received")

    block_rows = []
    for contig, segments in sorted(blocks.items()):
        current = None
        for start, end, name in sorted(segments):
            if current and start <= current[1]:
                current[1] = max(current[1], end)
                current[2].add(name)
            else:
                if current:
                    block_rows.append((args.sample, contig, current[0], current[1], len(current[2])))
                current = [start, end, {name}]
        block_rows.append((args.sample, contig, current[0], current[1], len(current[2])))

    out = os.path.join(args.outdir, args.sample)
    os.makedirs(out, exist_ok=True)
    ylib.write_tsv(os.path.join(out, "counts.tsv"),
                   ["sample", "contig", "class", "fragments", "fragments_nodup",
                    "spliced_fragments_nodup"],
                   [(args.sample, c, targets[c], counts[c][0], counts[c][1], len(spliced[c]))
                    for c in targets])
    ylib.write_tsv(os.path.join(out, "junctions.tsv"),
                   ["sample", "contig", "intron_start", "intron_end", "motif", "fragments_nodup"],
                   [(args.sample,) + key + (len(v),) for key, v in sorted(junctions.items())])
    ylib.write_tsv(os.path.join(out, "y_blocks.tsv"),
                   ["sample", "contig", "start", "end", "fragments_nodup"], block_rows)
    # Written last: its presence marks the library as counted
    ylib.write_tsv(os.path.join(out, "totals.tsv"), ["sample"] + list(totals),
                   [[args.sample] + [int(v) for v in totals.values()]])


if __name__ == "__main__":
    main()
