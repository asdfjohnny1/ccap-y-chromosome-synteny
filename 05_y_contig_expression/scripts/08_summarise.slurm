#!/bin/bash
#SBATCH --job-name=08_summarise
#SBATCH --output=logs/slurm/08_summarise_%j.out
#SBATCH --error=logs/slurm/08_summarise_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Normalises the counts, compares male and female libraries and draws the figures.

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

require_file "$TARGETS_TSV" "06_intervals.slurm"
require_file "$BACKGROUND_TSV" "06_intervals.slurm"

python3 "$SCRIPT_DIR/summarise.py" \
    --counts "$COUNT_DIR" --samples "$SAMPLE_SHEET" --targets "$TARGETS_TSV" \
    --background "$BACKGROUND_TSV" --outdir "$RESULTS_DIR" \
    --exclude "$EXCLUDE_LIBRARIES" --min-usable "$MIN_USABLE_BP" \
    --min-fragments "$MIN_FRAGMENTS" --min-libraries "$MIN_LIBRARIES" \
    --shared-ratio "$SHARED_RATIO"

Rscript "$SCRIPT_DIR/plot_y_expression.R" "$RESULTS_DIR" "$HYBRID_SCAFFOLD" \
    "$MOY_REGION" "$MIN_USABLE_BP" "$SHARED_RATIO"
