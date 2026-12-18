#!/bin/bash
#SBATCH --job-name=03_gsnap_index
#SBATCH --output=logs/slurm/03_gsnap_index_%j.out
#SBATCH --error=logs/slurm/03_gsnap_index_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Builds the GSNAP index of the contigs.

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

require_file "$CONTIG_FA" "01_split_contigs.slurm"
DONE="$GMAP_DIR/${GMAP_DB}.done"

if [[ -f "$DONE" && -s "$DONE" ]]; then
    echo "[OK] GSNAP index exists"
    exit 0
fi

mkdir -p "$GMAP_DIR"
samtools faidx "$CONTIG_FA"
gmap_build -D "$GMAP_DIR" -d "$GMAP_DB" "$CONTIG_FA"
date > "$DONE"
