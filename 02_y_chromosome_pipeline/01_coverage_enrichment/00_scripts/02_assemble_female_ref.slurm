#!/bin/bash
#SBATCH --job-name=01_trinity_female
#SBATCH --output=logs/slurm/02/trinity_%j.out
#SBATCH --error=logs/slurm/02/trinity_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=400G
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 

# Trinity de novo assembly of the female trimmed reads, the Method 1 reference.
# Male reads are left out so that Y-linked transcripts are absent from it.

echo "Starting :) "

source "$SLURM_SUBMIT_DIR/00_metadata/pipeline_config.sh"

module load mamba
module load python/anaconda/2023.07/3.11.4
module load bowtie2/2.5.4
source activate ${TRINITY_ENV}

FINAL_REF="${REF_DIR}/female_transcriptome.fasta"

# Skip if the assembly exists
if [[ -f "$FINAL_REF" ]]; then
    echo "[$(date)] Female reference already exists: $FINAL_REF"
    echo "          Delete it and resubmit if you want to rebuild."
    exit 0
fi

# Collect all female trimmed FASTQs
# Pool all female samples
echo "[$(date)] Collecting female sample FASTQs..."

LEFT_FILES=()    # R1
RIGHT_FILES=()   # R2

while IFS=$'\t' read -r sample_id sex tissue replicate r1 r2; do
    [[ "$sample_id" == "sample_id" ]] && continue   # skip header
    if [[ "$sex" == "F" ]]; then
        TRIMMED_R1="$AP_1_DIR/01_qc/trimmed/${sample_id}/${sample_id}_R1_trimmed.fastq.gz"
        TRIMMED_R2="$AP_1_DIR/01_qc/trimmed/${sample_id}/${sample_id}_R2_trimmed.fastq.gz"
        if [[ -f "$TRIMMED_R1" && -f "$TRIMMED_R2" ]]; then
            LEFT_FILES+=("$TRIMMED_R1")
            RIGHT_FILES+=("$TRIMMED_R2")
            echo "  Added female sample: $sample_id"
        else
            echo "  WARNING: trimmed FASTQs not found for $sample_id - skipping"
        fi
    fi
done < "$SAMPLE_SHEET"

if [[ ${#LEFT_FILES[@]} -eq 0 ]]; then
    echo "ERROR: No female trimmed FASTQs found. Check sample sheet and 01_qc/trimmed/"
    exit 1
fi

# Join with commas for Trinity input
LEFT_CSV=$(IFS=','; echo "${LEFT_FILES[*]}")
RIGHT_CSV=$(IFS=','; echo "${RIGHT_FILES[*]}")

echo "[$(date)] Female R1 files: $LEFT_CSV"
echo "[$(date)] Female R2 files: $RIGHT_CSV"

# Run Trinity
mkdir -p "${REF_DIR}/trinity_female"

echo "[$(date)] Starting Trinity assembly..."
Trinity \
    --seqType fq \
    --max_memory "${TRINITY_MAX_MEM}" \
    --left  "$LEFT_CSV" \
    --right "$RIGHT_CSV" \
    --CPU   "${TRINITY_CPU}" \
    --output "${REF_DIR}/trinity_female/" 


# Summarize assembly stats
echo "[$(date)] Assembly stats..."
ASSEMBLY="${REF_DIR}/trinity_female/Trinity.fasta"

if [[ -f "$ASSEMBLY" ]]; then
    # Basic stats via TrinityStats (comes with Trinity)
    TrinityStats.pl "$ASSEMBLY" > "${REF_DIR}/trinity_female_stats.txt" 2>&1 || true
    echo "[OK] Assembly: $ASSEMBLY"
    echo "[OK] Stats:    ${REF_DIR}/trinity_female_stats.txt"
    grep -E "Total|N50|median" "${REF_DIR}/trinity_female_stats.txt" || true
else
    echo "ERROR: Trinity assembly not found at $ASSEMBLY"
    exit 1
fi

# Copy final assembly to reference directory
cp "$ASSEMBLY" "${REF_DIR}/female_transcriptome.fasta"
echo "[$(date)] Reference copied to: ${REF_DIR}/female_transcriptome.fasta"

echo "[$(date)] DONE: Female reference assembly complete"
