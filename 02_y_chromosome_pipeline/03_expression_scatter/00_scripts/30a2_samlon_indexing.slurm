#!/bin/bash
#SBATCH --job-name=03_salmon_index
#SBATCH --output=logs/slurm/30/salmon_%A.out
#SBATCH --error=logs/slurm/30/salmon_%A.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Salmon index of the combined transcriptome.

# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

echo "Starting :) "
module load mamba
module load python/anaconda/2023.07/3.11.4
module load salmon
source "$SLURM_SUBMIT_DIR/00_metadata/approach3_config.sh"
source activate ${ENV}

COMBINED_TXOME="${EXPR_DIR}/assembly/combined_transcriptome.fasta"
SALMON_INDEX="${EXPR_DIR}/salmon_index"

set -euo pipefail

# Create output directory if needed
mkdir -p "$SALMON_INDEX"

# Skip if the index exists
if [[ -f "${SALMON_INDEX}/info.json" ]]; then
    echo "[$(date)] Salmon index already exists: $SALMON_INDEX"
    echo "          Delete it and resubmit if you want to rebuild."
    exit 0
fi

salmon index \
    -t "$COMBINED_TXOME" \
    -i "$SALMON_INDEX" \
    --threads "$SLURM_CPUS_PER_TASK"

echo "Salmon index completed"
date
