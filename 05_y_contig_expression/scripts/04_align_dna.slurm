#!/bin/bash
#SBATCH --job-name=04_align_dna
#SBATCH --output=logs/slurm/04_align_dna_%A_%a.out
#SBATCH --error=logs/slurm/04_align_dna_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=7-00:00:00
#SBATCH --array=0-1
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Aligns male (task 0) and female (task 1) reads to the contigs with GSNAP, keeps
# uniquely mapped concordant pairs and writes a per-base depth BigWig.

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

SEXES=(male female)
RUNS=("$MALE_DNA" "$FEMALE_DNA")
SEX="${SEXES[$SLURM_ARRAY_TASK_ID]}"
RUN="${RUNS[$SLURM_ARRAY_TASK_ID]}"
R1="$DNA_DIR/fastq/${RUN}_1.fastq.gz"
R2="$DNA_DIR/fastq/${RUN}_2.fastq.gz"
BAM="$DNA_DIR/${SEX}.concordant_uniq.bam"
BIGWIG="$DNA_DIR/${SEX}.bw"

require_file "$GMAP_DIR/${GMAP_DB}.done" "03_gsnap_index.slurm"
require_file "$CHROM_SIZES" "01_split_contigs.slurm"

if [[ -f "$BIGWIG" && -s "$BIGWIG" ]]; then
    echo "[OK] $BIGWIG exists"
    exit 0
fi

TMP="$DNA_DIR/${SEX}.tmp"
mkdir -p "$TMP"

if [[ ! ( -f "$BAM" && -s "$BAM" ) ]]; then
    require_file "$R1" "02_download_dna.slurm"
    require_file "$R2" "02_download_dna.slurm"
    gsnap -D "$GMAP_DIR" -d "$GMAP_DB" -t "$SLURM_CPUS_PER_TASK" --gunzip \
        -A sam --split-output="$TMP/$RUN" "$R1" "$R2"
    UNIQUE="$TMP/${RUN}.concordant_uniq"
    require_file "$UNIQUE" "gsnap --split-output"
    samtools view -b -T "$CONTIG_FA" "$UNIQUE" \
        | samtools sort -@ 4 -m 4G -T "$TMP/sort" -O bam -o "$BAM.tmp" -
    mv "$BAM.tmp" "$BAM"
fi

bedtools genomecov -bga -ibam "$BAM" \
    | LC_ALL=C sort -k1,1 -k2,2n -S 16G -T "$TMP" > "$TMP/depth.bedgraph"
bedGraphToBigWig "$TMP/depth.bedgraph" "$CHROM_SIZES" "$BIGWIG.tmp"
mv "$BIGWIG.tmp" "$BIGWIG"
rm -rf "$TMP"
