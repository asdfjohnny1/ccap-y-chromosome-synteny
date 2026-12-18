#!/bin/bash
#SBATCH --job-name=01_qc_trim
#SBATCH --output=logs/slurm/01/qc_trim_%A_%a.out
#SBATCH --error=logs/slurm/01/qc_trim_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --array=1-57%57 # Number of samples in sample sheet (minus header)
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# FastQC, fastp trimming and FastQC again, one array task per sample.
# Outputs: 01_qc/raw and 01_qc/trimmed/<sample>/
echo "Starting :) "

source "$SLURM_SUBMIT_DIR/00_metadata/pipeline_config.sh"

module load mamba
module load python/anaconda/2023.07/3.11.4
source activate ${ENV}  

module load fastqc 

# Read sample info for this array task
# Skip header line (line 1), grab line SLURM_ARRAY_TASK_ID + 1
SAMPLE_LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$SAMPLE_SHEET")

SAMPLE_ID=$(echo "$SAMPLE_LINE" | cut -f1)
SEX=$(echo       "$SAMPLE_LINE" | cut -f2)
R1=$(echo        "$SAMPLE_LINE" | cut -f5)
R2=$(echo        "$SAMPLE_LINE" | cut -f6)

echo "========================================"
echo "Sample:  $SAMPLE_ID  (sex=$SEX)"
echo "R1:      $R1"
echo "R2:      $R2"
echo "========================================"

OUT_TRIM="${AP_1_DIR}/01_qc/trimmed/${SAMPLE_ID}"
mkdir -p "$OUT_TRIM" "${AP_1_DIR}/01_qc/raw"

# Skip samples that are already trimmed
if [[ -f "${OUT_TRIM}/${SAMPLE_ID}_R1_trimmed.fastq.gz" && -f "${OUT_TRIM}/${SAMPLE_ID}_R2_trimmed.fastq.gz" ]]; then
    echo "[$(date)] $SAMPLE_ID already trimmed, skipping."
    echo "          Delete ${OUT_TRIM}/ and resubmit if you want to redo it."
    exit 0
fi

# FastQC on raw reads
echo "[$(date)] FastQC on raw reads..."

fastqc -t 4 -o "${AP_1_DIR}/01_qc/raw" "$R1" "$R2"

# fastp trimming
echo "[$(date)] fastp trimming..."
fastp \
    --in1  "$R1" \
    --in2  "$R2" \
    --out1 "${OUT_TRIM}/${SAMPLE_ID}_R1_trimmed.fastq.gz" \
    --out2 "${OUT_TRIM}/${SAMPLE_ID}_R2_trimmed.fastq.gz" \
    --json "${OUT_TRIM}/${SAMPLE_ID}_fastp.json" \
    --html "${OUT_TRIM}/${SAMPLE_ID}_fastp.html" \
    --thread 8 \
    --detect_adapter_for_pe \
    --qualified_quality_phred 20 \
    --length_required 50 \
    --correction \
    --overrepresentation_analysis \
    2>&1 | tee "${OUT_TRIM}/${SAMPLE_ID}_fastp.log"

# FastQC on trimmed reads
echo "[$(date)] FastQC on trimmed reads..."
fastqc -t 4 -o "$OUT_TRIM" \
    "${OUT_TRIM}/${SAMPLE_ID}_R1_trimmed.fastq.gz" \
    "${OUT_TRIM}/${SAMPLE_ID}_R2_trimmed.fastq.gz"

echo "[$(date)] DONE: $SAMPLE_ID"

# Summarise afterwards: multiqc $AP_1_DIR/01_qc/ -o $AP_1_DIR/01_qc/multiqc_report/
