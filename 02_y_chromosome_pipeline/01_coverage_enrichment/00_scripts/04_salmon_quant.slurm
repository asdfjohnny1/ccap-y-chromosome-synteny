#!/bin/bash
#SBATCH --job-name=01_salmon_quant
#SBATCH --output=logs/slurm/04/salmon_%A_%a.out
#SBATCH --error=logs/slurm/04/salmon_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --array=1-57%57
#SBATCH --partition=compute
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# Salmon quantification of each sample against the female transcriptome.
# Needs the index from 04a_salmon_index.slurm.

echo "Starting :) "
module load mamba
module load python/anaconda/2023.07/3.11.4
module load salmon
source "$SLURM_SUBMIT_DIR/00_metadata/pipeline_config.sh"
source activate ${ENV}

SALMON_INDEX="${REF_DIR}/salmon_index"
FEMALE_REF="${REF_DIR}/female_transcriptome.fasta"

mkdir -p "${COVERAGE_DIR}/salmon"

# Sanity checks
if [[ ! -f "$FEMALE_REF" ]]; then
    echo "ERROR: Female transcriptome not found at $FEMALE_REF"
    exit 1
fi

if [[ ! -d "$SALMON_INDEX" ]]; then
    echo "ERROR: Salmon index not found at $SALMON_INDEX"
    echo "       Run 04a_salmon_index.slurm first."
    exit 1
fi

# Read sample for this array task
SAMPLE_LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$SAMPLE_SHEET")
SAMPLE_ID=$(echo "$SAMPLE_LINE" | cut -f1)
SEX=$(echo       "$SAMPLE_LINE" | cut -f2)
TISSUE=$(echo    "$SAMPLE_LINE" | cut -f3)

TRIMMED_R1="$AP_1_DIR/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R1_trimmed.fastq.gz"
TRIMMED_R2="$AP_1_DIR/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R2_trimmed.fastq.gz"

echo "========================================"
echo "Sample: $SAMPLE_ID  sex=$SEX  tissue=$TISSUE"
echo "========================================"

if [[ ! -f "$TRIMMED_R1" || ! -f "$TRIMMED_R2" ]]; then
    echo "ERROR: Trimmed FASTQs not found for $SAMPLE_ID"
    echo "       Expected: $TRIMMED_R1"
    exit 1
fi

# Salmon quantification
OUT_DIR="${COVERAGE_DIR}/salmon/${SAMPLE_ID}"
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
    -p  8 \
    --validateMappings \
    --gcBias \
    --seqBias \
    -o  "$OUT_DIR" \
    2>&1 | tee "${OUT_DIR}/salmon_quant.log"

# Mapping rate check
MAPPING_RATE=$(grep "Mapping rate" "${OUT_DIR}/aux_info/alevin_meta_info.json" 2>/dev/null \
    || grep -i "mapping rate" "${OUT_DIR}/salmon_quant.log" \
    | tail -1 | grep -oP '[0-9.]+(?=%)' || echo "unknown")

echo "[$(date)] Mapping rate for $SAMPLE_ID: ${MAPPING_RATE}%"
echo "[OK] Salmon output: ${OUT_DIR}/quant.sf"
echo "[$(date)] DONE: $SAMPLE_ID"
