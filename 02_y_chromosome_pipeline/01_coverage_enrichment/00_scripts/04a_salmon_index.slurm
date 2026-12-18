#!/bin/bash
#SBATCH --job-name=01_salmon_index
#SBATCH --output=logs/slurm/04/salmon_index_%j.out
#SBATCH --error=logs/slurm/04/salmon_index_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END
#SBATCH --partition=compute

# Salmon index of the female transcriptome.

module load mamba
module load python/anaconda/2023.07/3.11.4
module load salmon
source "$SLURM_SUBMIT_DIR/00_metadata/pipeline_config.sh"
source activate ${ENV}
set -euo pipefail

FEMALE_REF="${REF_DIR}/female_transcriptome.fasta"
SALMON_INDEX="${REF_DIR}/salmon_index"

if [[ ! -s "$FEMALE_REF" ]]; then
    echo "ERROR: Female transcriptome not found at $FEMALE_REF"
    echo "       Run 02_assemble_female_ref.slurm first."
    exit 1
fi

# Skip if the index exists
if [[ -s "${SALMON_INDEX}/info.json" ]]; then
    echo "[$(date)] Salmon index already exists: $SALMON_INDEX"
    exit 0
fi

salmon index \
    -t "$FEMALE_REF" \
    -i "$SALMON_INDEX" \
    --threads "$SLURM_CPUS_PER_TASK"

echo "[$(date)] DONE: Salmon index"
