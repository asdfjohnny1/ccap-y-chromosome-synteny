#!/bin/bash
#SBATCH --job-name=03_trinity_combined
#SBATCH --output=logs/slurm/30/trinity_combined_%j.out
#SBATCH --error=logs/slurm/30/trinity_combined_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=60
#SBATCH --mem=450G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Method 3: Trinity assembly of the non-egg samples, male and female, so that
# Y-linked transcripts are in the reference.

echo "Starting :) "
module load mamba
module load python/anaconda/2023.07/3.11.4
source "$SLURM_SUBMIT_DIR/00_metadata/approach3_config.sh"
source activate ${TRINITY_ENV}

which Trinity
Trinity --version

COMBINED_TXOME="${EXPR_DIR}/assembly/combined_transcriptome.fasta"

mkdir -p "${EXPR_DIR}/assembly/trinity_combined"

# Skip if already built
if [[ -f "$COMBINED_TXOME" ]]; then
    echo "[$(date)] Combined transcriptome already exists: $COMBINED_TXOME"
    echo "          Delete it and resubmit if you want to rebuild."
    exit 0
fi

# Collect ALL trimmed FASTQs
echo "[$(date)] Collecting FASTQs from sample sheet..."

LEFT_FILES=()
RIGHT_FILES=()

while IFS=$'\t' read -r sample_id sex tissue replicate r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue
    # Skip egg samples (developmental series, not adult sex comparison)
    [[ "$tissue" == "EG" ]] && continue
    TRIMMED_R1="${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${sample_id}/${sample_id}_R1_trimmed.fastq.gz"
    TRIMMED_R2="${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${sample_id}/${sample_id}_R2_trimmed.fastq.gz"
    if [[ -f "$TRIMMED_R1" && -f "$TRIMMED_R2" ]]; then
        LEFT_FILES+=("$TRIMMED_R1")
        RIGHT_FILES+=("$TRIMMED_R2")
        echo "  Added: $sample_id ($sex, $tissue)"
    else
        echo "  WARNING: FASTQs not found for $sample_id - skipping"
    fi
done < "$SAMPLE_SHEET"

echo "[$(date)] Total samples: ${#LEFT_FILES[@]}"

LEFT_CSV=$(IFS=','; echo "${LEFT_FILES[*]}")
RIGHT_CSV=$(IFS=','; echo "${RIGHT_FILES[*]}")

# Trinity assembly
echo "[$(date)] Starting Trinity combined assembly..."

Trinity \
    --seqType        fq \
    --max_memory     "${TRINITY_MAX_MEM}" \
    --left           "$LEFT_CSV" \
    --right          "$RIGHT_CSV" \
    --CPU            "${TRINITY_CPU}" \
    --output         "${EXPR_DIR}/assembly/trinity_combined/" \
    --no_normalize_reads \
    --no_super_reads \
    2>&1 | tee "${EXPR_DIR}/assembly/trinity_combined.log"

# Copy final assembly
ASSEMBLY="${EXPR_DIR}/assembly/trinity_combined/Trinity.fasta"

if [[ -f "$ASSEMBLY" ]]; then
    cp "$ASSEMBLY" "$COMBINED_TXOME"
    echo "[OK] Combined transcriptome: $COMBINED_TXOME"
    echo ""
    echo "NEXT: sbatch 00_scripts/30a2_samlon_indexing.slurm"
else
    echo "ERROR: Trinity.fasta not found. Check ${EXPR_DIR}/assembly/trinity_combined.log"
    exit 1
fi
