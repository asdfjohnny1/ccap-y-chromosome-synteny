#!/bin/bash
#SBATCH --job-name=01_hisat2_align
#SBATCH --output=logs/slurm/03/align_%A_%a.out
#SBATCH --error=logs/slurm/03/align_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --array=1-57%57        
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Aligns every sample to the female transcriptome: paired alignments only, no
# spliced alignment. Output: sorted, indexed BAM per sample.
echo "Starting :) "

source "$SLURM_SUBMIT_DIR/00_metadata/pipeline_config.sh"
source activate ${ENV}  

INDEX_PREFIX="${REF_DIR}/hisat2_index/female_transcriptome"

# Read sample info for this array task
SAMPLE_LINE=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$SAMPLE_SHEET")

SAMPLE_ID=$(echo "$SAMPLE_LINE" | cut -f1)
SEX=$(echo       "$SAMPLE_LINE" | cut -f2)
TISSUE=$(echo    "$SAMPLE_LINE" | cut -f3)

TRIMMED_R1="$AP_1_DIR/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R1_trimmed.fastq.gz"
TRIMMED_R2="$AP_1_DIR/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R2_trimmed.fastq.gz"

OUT_BAM="${ALIGN_DIR}/${SAMPLE_ID}"
mkdir -p "$OUT_BAM"

echo "========================================"
echo "Sample:  $SAMPLE_ID  (sex=$SEX, tissue=$TISSUE)"
echo "========================================"

if [[ ! -f "$TRIMMED_R1" || ! -f "$TRIMMED_R2" ]]; then
    echo "ERROR: Trimmed FASTQs not found for $SAMPLE_ID"
    exit 1
fi

# Skip if already aligned
if [[ -f "${OUT_BAM}/${SAMPLE_ID}_sorted.bam.bai" && -f "${OUT_BAM}/${SAMPLE_ID}_flagstat.txt" ]]; then
    echo "[$(date)] $SAMPLE_ID already aligned, skipping."
    echo "          Delete ${OUT_BAM}/ and resubmit if you want to redo it."
    exit 0
fi

echo "[$(date)] Running HISAT2 alignment..."

hisat2 \
    -p "${HISAT2_CPU}" \
    -x "$INDEX_PREFIX" \
    -1 "$TRIMMED_R1" \
    -2 "$TRIMMED_R2" \
    --no-spliced-alignment \
    --no-mixed \
    --no-discordant \
    --rg-id "${SAMPLE_ID}" \
    --rg "SM:${SAMPLE_ID}" \
    --rg "PL:ILLUMINA" \
    --rg "LB:${SAMPLE_ID}" \
    2>"${OUT_BAM}/${SAMPLE_ID}_hisat2.log" \
| samtools sort \
    -@ 4 \
    -o "${OUT_BAM}/${SAMPLE_ID}_sorted.bam"

# Index BAM
echo "[$(date)] Indexing BAM..."
samtools index "${OUT_BAM}/${SAMPLE_ID}_sorted.bam"

# Alignment stats
echo "[$(date)] Flagstat..."
samtools flagstat \
    "${OUT_BAM}/${SAMPLE_ID}_sorted.bam" \
    > "${OUT_BAM}/${SAMPLE_ID}_flagstat.txt"

echo "--- Alignment summary for $SAMPLE_ID ---"
cat "${OUT_BAM}/${SAMPLE_ID}_hisat2.log"
echo ""
cat "${OUT_BAM}/${SAMPLE_ID}_flagstat.txt"

echo "[$(date)] DONE: $SAMPLE_ID"
echo "BAM: ${OUT_BAM}/${SAMPLE_ID}_sorted.bam"
