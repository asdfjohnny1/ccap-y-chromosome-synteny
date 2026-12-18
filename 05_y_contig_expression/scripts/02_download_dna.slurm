#!/bin/bash
#SBATCH --job-name=02_download_dna
#SBATCH --output=logs/slurm/02_download_dna_%A_%a.out
#SBATCH --error=logs/slurm/02_download_dna_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --array=0-1
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Downloads the male (task 0) and female (task 1) genomic reads used by R-CQ.
# Needs a node with internet access.

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

RUNS=("$MALE_DNA" "$FEMALE_DNA")
RUN="${RUNS[$SLURM_ARRAY_TASK_ID]}"
FASTQ_DIR="$DNA_DIR/fastq"
R1="$FASTQ_DIR/${RUN}_1.fastq.gz"
R2="$FASTQ_DIR/${RUN}_2.fastq.gz"

if [[ -f "$R1" && -s "$R1" && -f "$R2" && -s "$R2" ]]; then
    echo "[OK] $RUN already downloaded"
    exit 0
fi

TMP="$FASTQ_DIR/${RUN}.tmp"
rm -rf "$TMP"
mkdir -p "$TMP"
fasterq-dump "$RUN" --outdir "$TMP" --temp "$TMP" \
    --threads "$SLURM_CPUS_PER_TASK" --split-files --skip-technical
gzip "$TMP/${RUN}_1.fastq" "$TMP/${RUN}_2.fastq"
mv "$TMP/${RUN}_1.fastq.gz" "$R1"
mv "$TMP/${RUN}_2.fastq.gz" "$R2"
rm -rf "$TMP"
