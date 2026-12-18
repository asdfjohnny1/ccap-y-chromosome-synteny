#!/bin/bash
#SBATCH --job-name=07_count_rna
#SBATCH --output=logs/slurm/07_count_rna_%A_%a.out
#SBATCH --error=logs/slurm/07_count_rna_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --array=1-57%10
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Counts uniquely mapped RNA-seq pairs, introns and covered blocks for one library
# per array task (task N is row N of the sample sheet).

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

require_file "$SAMPLE_SHEET" "sample sheet"
require_file "$CALLS_TSV" "05_rcq_calls.slurm"
require_file "$TARGETS_TSV" "06_intervals.slurm"
require_file "$INTERGENIC_BED" "06_intervals.slurm"

SAMPLE=$(awk -F'\t' -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1 {print $1}' "$SAMPLE_SHEET")
if [[ -z "$SAMPLE" ]]; then
    echo "[ERROR] No sample in row $SLURM_ARRAY_TASK_ID of $SAMPLE_SHEET" >&2
    exit 1
fi
BAM="$BAM_DIR/${SAMPLE}${BAM_SUFFIX}"
require_file "$BAM" "nf-core/rnaseq"

# A library is recounted when the calls, intervals or anchor length change
TOTALS="$COUNT_DIR/$SAMPLE/totals.tsv"
KEY_FILE="$COUNT_DIR/$SAMPLE/inputs.cksum"
KEY=$({ cat "$CALLS_TSV" "$TARGETS_TSV" "$INTERGENIC_BED"; echo "$MIN_ANCHOR"; } | cksum)
if [[ -f "$TOTALS" && -s "$TOTALS" && -f "$KEY_FILE" && "$(cat "$KEY_FILE")" == "$KEY" ]]; then
    echo "[OK] $SAMPLE already counted"
    exit 0
fi

# MAPQ 255 (unique in STAR), proper pairs, no secondary or supplementary records
samtools view -h -@ 2 -q 255 -f 2 -F 0xB04 "$BAM" \
    | python3 "$SCRIPT_DIR/count_rna.py" \
        --sample "$SAMPLE" --genome "$GENOME_FA" --calls "$CALLS_TSV" \
        --targets "$TARGETS_TSV" --intergenic "$INTERGENIC_BED" \
        --outdir "$COUNT_DIR" --min-anchor "$MIN_ANCHOR"
echo "$KEY" > "$KEY_FILE"
