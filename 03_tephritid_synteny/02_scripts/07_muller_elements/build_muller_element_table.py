#!/usr/bin/env python3
"""
build_muller_element_table.py

Writes protein_id, gene_id, arm and muller_element for each D. melanogaster
protein, from the chromosome arm in the NCBI GFF3:
    X -> A, 2L -> B, 2R -> C, 3L -> D, 3R -> E, 4 -> F
Proteins on Y, the mitochondrion or unplaced scaffolds are dropped.

Usage:
    python3 build_muller_element_table.py <genomic.gff> <out.tsv>
"""

import re
import sys

ARM_TO_ELEMENT = {
    "X": "A", "2L": "B", "2R": "C", "3L": "D", "3R": "E", "4": "F",
}


def seqid_to_arm(gff_path):
    """Map each GFF seqid to its chromosome arm, from the region features."""
    seqid_arm = {}
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "region":
                continue
            attrs = dict(
                kv.split("=", 1) for kv in f[8].split(";") if "=" in kv
            )
            arm = attrs.get("chromosome") or attrs.get("Name")
            if arm and arm in ARM_TO_ELEMENT:
                seqid_arm[f[0]] = arm
    return seqid_arm


def main():
    if len(sys.argv) != 3:
        sys.exit(f"Usage: {sys.argv[0]} <genomic.gff> <out.tsv>")
    gff_path, out_path = sys.argv[1], sys.argv[2]

    seqid_arm = seqid_to_arm(gff_path)
    print(f"[INFO] {len(seqid_arm)} seqids map to a Muller-element arm "
          f"(X/2L/2R/3L/3R/4)", file=sys.stderr)

    dbxref_re = re.compile(r"GeneID:(\d+)")
    seen_proteins = set()
    n_written = 0
    with open(gff_path) as fh, open(out_path, "w") as out:
        out.write("protein_id\tgene_id\tarm\tmuller_element\n")
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            # protein_id lives on the CDS feature, not its parent mRNA --
            # the mRNA line only carries transcript_id (the XM_ accession),
            # not the protein (XP_) accession this table keys on.
            if len(f) < 9 or f[2] != "CDS":
                continue
            arm = seqid_arm.get(f[0])
            if arm is None:
                continue  # Y, mitochondrion, or an unplaced scaffold
            attrs = dict(
                kv.split("=", 1) for kv in f[8].split(";") if "=" in kv
            )
            protein_id = attrs.get("protein_id")
            if not protein_id or protein_id in seen_proteins:
                continue  # a multi-exon CDS is one row per exon -- write each protein once
            seen_proteins.add(protein_id)
            dbxref = attrs.get("Dbxref", "")
            m = dbxref_re.search(dbxref)
            gene_id = m.group(1) if m else attrs.get("Parent", "NA")
            out.write(f"{protein_id}\t{gene_id}\t{arm}\t"
                      f"{ARM_TO_ELEMENT[arm]}\n")
            n_written += 1

    print(f"[OK] {n_written} protein rows written to {out_path}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
