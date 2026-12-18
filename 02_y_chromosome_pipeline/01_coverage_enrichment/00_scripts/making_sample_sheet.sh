#!/usr/bin/env bash
# Builds the shared 00_metadata/sample_sheet.tsv from the sample metadata CSV
# and the nf-core FASTQ sample sheet.

# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

set -euo pipefail


BASE=$PROJECT_ROOT/projects/02_y_chromosome_pipeline/01_coverage_enrichment/00_metadata
NF=$PROJECT_ROOT/Bulk_RNA/data/samplesheet.csv
META=$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/metadata.csv

# Intermediates stay under BASE; the sample sheet is shared by all four methods
OUT=$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/sample_sheet.tsv

# Basic checks

[[ -f "$NF" ]] || { echo "Missing NF file"; exit 1; }
[[ -f "$META" ]] || { echo "Missing META file"; exit 1; }

# Step 1: id, sex, tissue and replicate from the metadata CSV

awk -F',' '
NR==1 {
  for (i=1;i<=NF;i++) {
    if ($i=="id") id=i
    if ($i=="rep") rep=i
    if ($i=="tissue") tissue=i
    if ($i=="sex") sex=i
  }
  next
}
{
  print $id, $sex, $tissue, $rep
}
' OFS=',' "$META" > "$BASE/meta_simple.csv"

# Step 2: join with the FASTQ sample sheet (sample, fastq_1, fastq_2, strandedness)

awk -F',' '
NR==FNR {
  meta[$1]=$0
  next
}
FNR==1 { next }
{
  split(meta[$1], m, ",")

  # m: sample, sex, tissue, rep
  print $1, m[2], m[3], m[4], $2, $3
}
' OFS=',' "$BASE/meta_simple.csv" "$NF" > "$BASE/tmp.csv"

# Step 3: write the TSV
awk -F',' '
BEGIN {
  OFS="\t"
  print "sample_id","sex","tissue","replicate","fastq_R1","fastq_R2"
}
{
  print $1,$2,$3,$4,$5,$6
}
' "$BASE/tmp.csv" > "$OUT"


echo "Created sample sheet:"
echo "$OUT"
