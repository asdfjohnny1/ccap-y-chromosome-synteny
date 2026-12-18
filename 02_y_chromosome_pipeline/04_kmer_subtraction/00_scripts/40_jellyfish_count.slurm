#!/bin/bash
#SBATCH --job-name=04_jellyfish_count
#SBATCH --output=logs/slurm/40/jellyfish_%A_%a.out
#SBATCH --error=logs/slurm/40/jellyfish_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=150G
#SBATCH --array=1-27%27     # 27 samples (AB+AG+TE+OO+YO minus RN34/35/36), 27 running at once
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Jellyfish canonical k-mer counts, one array task per non-egg sample (AB, AG, TE,
# OO, YO, less EXCLUDE_SAMPLES; 27 samples).


source "$SLURM_SUBMIT_DIR/00_metadata/approach4_config.sh"
module load mamba 
module load python/anaconda/2023.07/3.11.4
source activate ${TRINITY_ENV}


set -euo pipefail

mkdir -p "${KMER_DIR}/counts"

# Samples to count
mapfile -t SAMPLE_IDS < <(
    awk -F'\t' -v excl="$EXCLUDE_SAMPLES" \
        'NR>1 && $3!="EG" && $1 !~ ("^(" excl ")$") {print $1}' "$SAMPLE_SHEET"
)

N_SAMPLES=${#SAMPLE_IDS[@]}
if [[ $SLURM_ARRAY_TASK_ID -gt $N_SAMPLES ]]; then
    echo "Array task $SLURM_ARRAY_TASK_ID > number of samples ($N_SAMPLES) - exiting"
    exit 0
fi

SAMPLE_ID="${SAMPLE_IDS[$((SLURM_ARRAY_TASK_ID - 1))]}"

# Get sex and tissue for this sample
SAMPLE_META=$(awk -F'\t' -v s="$SAMPLE_ID" '$1==s {print}' "$SAMPLE_SHEET")
SEX=$(echo "$SAMPLE_META"    | cut -f2)
TISSUE=$(echo "$SAMPLE_META" | cut -f3)

TRIMMED_R1="${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R1_trimmed.fastq.gz"
TRIMMED_R2="${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R2_trimmed.fastq.gz"

OUT_DIR="${KMER_DIR}/counts/${SAMPLE_ID}"
mkdir -p "$OUT_DIR"

echo "========================================"
echo "Sample: $SAMPLE_ID  sex=$SEX  tissue=$TISSUE"
echo "k=$KMER_K  min_abundance=$KMER_MIN_ABUNDANCE"
echo "========================================"

if [[ ! -f "$TRIMMED_R1" || ! -f "$TRIMMED_R2" ]]; then
    echo "ERROR: Trimmed FASTQs not found for $SAMPLE_ID"
    echo "       Expected: $TRIMMED_R1"
    exit 1
fi

# Skip if already counted
if [[ -f "${OUT_DIR}/${SAMPLE_ID}_kmers_min${KMER_MIN_ABUNDANCE}.fa" ]]; then
    echo "[$(date)] $SAMPLE_ID already counted, skipping."
    echo "          Delete ${OUT_DIR}/ and resubmit if you want to redo it."
    exit 0
fi

# jellyfish count
echo "[$(date)] Counting k-mers..."
jellyfish count \
    -t  8 \
    -m  "${KMER_K}" \
    -s  "${JELLYFISH_MEM}" \
    -C  \
    -o  "${OUT_DIR}/${SAMPLE_ID}_mer_counts.jf" \
    <(zcat "$TRIMMED_R1") \
    <(zcat "$TRIMMED_R2")

# histogram (useful for QC - shows coverage distribution)
echo "[$(date)] Generating histogram..."
jellyfish histo \
    -t 8 \
    -o "${OUT_DIR}/${SAMPLE_ID}.histo" \
    "${OUT_DIR}/${SAMPLE_ID}_mer_counts.jf"

# dump (only k-mers with count >= min_abundance)
echo "[$(date)] Dumping k-mers (min count = ${KMER_MIN_ABUNDANCE})..."
jellyfish dump \
    -L "${KMER_MIN_ABUNDANCE}" \
    -o "${OUT_DIR}/${SAMPLE_ID}_kmers_min${KMER_MIN_ABUNDANCE}.fa" \
    "${OUT_DIR}/${SAMPLE_ID}_mer_counts.jf"

TOTAL=$(grep -c "^>" "${OUT_DIR}/${SAMPLE_ID}_kmers_min${KMER_MIN_ABUNDANCE}.fa" || echo 0)
echo "[$(date)] Total distinct k-mers (>= ${KMER_MIN_ABUNDANCE}): $TOTAL"

echo -e "sample_id\tsex\ttissue\ttotal_kmers" \
    > "${OUT_DIR}/${SAMPLE_ID}_kmer_stats.tsv"
echo -e "${SAMPLE_ID}\t${SEX}\t${TISSUE}\t${TOTAL}" \
    >> "${OUT_DIR}/${SAMPLE_ID}_kmer_stats.tsv"

echo "[$(date)] DONE: $SAMPLE_ID"
echo ""
echo "When ALL tasks complete:"
echo "  sbatch 41_ymer_subtraction.slurm"
