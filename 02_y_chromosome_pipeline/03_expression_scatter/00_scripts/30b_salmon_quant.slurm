#!/bin/bash
#SBATCH --job-name=03_salmon_quant
#SBATCH --output=logs/slurm/30b/salmon_%A_%a.out
#SBATCH --error=logs/slurm/30b/salmon_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=1-57%57
#SBATCH --time=06:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Salmon quantification of every non-egg sample against the combined transcriptome.

echo "Starting :) "
module load mamba
module load python/anaconda/2023.07/3.11.4
module load salmon
source "$SLURM_SUBMIT_DIR/00_metadata/approach3_config.sh"
source activate ${ENV}

COMBINED_TXOME="${EXPR_DIR}/assembly/combined_transcriptome.fasta"
SALMON_INDEX="${EXPR_DIR}/salmon_index"

set -euo pipefail

# Sanity checks
if [[ ! -f "$COMBINED_TXOME" ]]; then
    echo "ERROR: Combined transcriptome not found at $COMBINED_TXOME"
    echo "       Run 30a_trinity_combined.slurm first."
    exit 1
fi

if [[ ! -d "$SALMON_INDEX" ]]; then
    echo "ERROR: Salmon index not found at $SALMON_INDEX"
    echo "       Run 30a2_samlon_indexing.slurm first."
    exit 1
fi

# Read sample for this array task
# Skip egg samples - they are developmental time-series, not adult sex comparison
mapfile -t SAMPLE_IDS < <(
    awk -F'\t' 'NR>1 && $3!="EG" {print $1}' "$SAMPLE_SHEET"
)

N_SAMPLES=${#SAMPLE_IDS[@]}
if [[ $SLURM_ARRAY_TASK_ID -gt $N_SAMPLES ]]; then
    echo "Array task $SLURM_ARRAY_TASK_ID > sample count ($N_SAMPLES) - exiting"
    exit 0
fi

SAMPLE_ID="${SAMPLE_IDS[$((SLURM_ARRAY_TASK_ID - 1))]}"
SAMPLE_META=$(awk -F'\t' -v s="$SAMPLE_ID" '$1==s {print}' "$SAMPLE_SHEET")
SEX=$(echo    "$SAMPLE_META" | cut -f2)
TISSUE=$(echo "$SAMPLE_META" | cut -f3)

TRIMMED_R1="${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R1_trimmed.fastq.gz"
TRIMMED_R2="${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R2_trimmed.fastq.gz"

echo "========================================"
echo "Sample: $SAMPLE_ID  sex=$SEX  tissue=$TISSUE"
echo "========================================"

if [[ ! -f "$TRIMMED_R1" || ! -f "$TRIMMED_R2" ]]; then
    echo "ERROR: Trimmed FASTQs not found for $SAMPLE_ID"
    exit 1
fi

# Salmon quantification
OUT_DIR="${EXPR_DIR}/quantification/${SAMPLE_ID}"
mkdir -p "$OUT_DIR"

# Skip if already quantified
if [[ -f "${OUT_DIR}/quant.sf" ]]; then
    echo "[$(date)] $SAMPLE_ID already quantified, skipping."
    echo "          Delete ${OUT_DIR}/ and resubmit if you want to redo it."
    exit 0
fi

echo "[$(date)] Running Salmon quant..."

salmon quant \
    -i  "$SALMON_INDEX" \
    -l  A \
    -1  "$TRIMMED_R1" \
    -2  "$TRIMMED_R2" \
    -p  "${SALMON_CPU}" \
    --validateMappings \
    --gcBias \
    --seqBias \
    -o  "$OUT_DIR" \
    2>&1 | tee "${OUT_DIR}/salmon_quant.log"

# Mapping rate check
MAPPING_RATE=$(grep -i "mapping rate" "${OUT_DIR}/salmon_quant.log" \
    | tail -1 | grep -oP '[0-9.]+(?=%)' || echo "unknown")
echo "[$(date)] Mapping rate for $SAMPLE_ID: ${MAPPING_RATE}%"

if [[ "$MAPPING_RATE" != "unknown" ]] && \
   (( $(echo "$MAPPING_RATE < 50" | bc -l 2>/dev/null || echo 0) )); then
    echo "WARNING: Mapping rate < 50% - check library type and QC"
fi

echo "[OK] Output: ${OUT_DIR}/quant.sf"
echo "[$(date)] DONE: $SAMPLE_ID"
