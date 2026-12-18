#!/bin/bash
#SBATCH --job-name=01_hisat2_index
#SBATCH --output=logs/slurm/03/hisat2_index_%j.out
#SBATCH --error=logs/slurm/03/hisat2_index_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 

# HISAT2 index of the female transcriptome.

echo "Starting :) "

source "$SLURM_SUBMIT_DIR/00_metadata/pipeline_config.sh"
source activate ${ENV}   


FEMALE_REF="${REF_DIR}/female_transcriptome.fasta"
INDEX_PREFIX="${REF_DIR}/hisat2_index/female_transcriptome"

if [[ ! -f "$FEMALE_REF" ]]; then
    echo "ERROR: Female reference not found at $FEMALE_REF"
    echo "       Run 02_assemble_female_ref.slurm first."
    exit 1
fi

mkdir -p "${REF_DIR}/hisat2_index"

# Skip if the index exists
if compgen -G "${INDEX_PREFIX}.*.ht2" > /dev/null; then
    echo "[$(date)] HISAT2 index already exists: ${INDEX_PREFIX}.*.ht2"
    echo "          Delete it and resubmit if you want to rebuild."
    exit 0
fi

echo "[$(date)] Building HISAT2 index from: $FEMALE_REF"
hisat2-build \
    -p 8 \
    "$FEMALE_REF" \
    "$INDEX_PREFIX" \
    2>&1 | tee "${REF_DIR}/hisat2_index_build.log"

echo "[$(date)] Index prefix: $INDEX_PREFIX"
echo "[$(date)] DONE: HISAT2 index complete"
