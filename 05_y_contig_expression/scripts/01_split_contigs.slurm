#!/bin/bash
#SBATCH --job-name=01_split_contigs
#SBATCH --output=logs/slurm/01_split_contigs_%j.out
#SBATCH --error=logs/slurm/01_split_contigs_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Splits the EGII-3.2.1 scaffolds into contigs at N-runs and checks the contigs
# against the published PCR primers and the R-CQ normaliser contig.

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

require_file "$GENOME_FA" "EGII-3.2.1 genome"
require_file "$PRIMERS" "primer table of this stage"

if [[ -f "$CONTIGS_TSV" && -s "$CONTIGS_TSV" ]]; then
    echo "[OK] Contigs exist: $CONTIGS_TSV"
    exit 0
fi

python3 "$SCRIPT_DIR/split_contigs.py" \
    --genome "$GENOME_FA" --primers "$PRIMERS" \
    --outdir "$CONTIG_DIR" --report-dir "$RESULTS_DIR/checks" \
    --min-n "$MIN_N_RUN" --min-contig "$MIN_CONTIG_BP" \
    --normaliser "$NORMALISER" --moy "$MOY_REGION" \
    --min-pcr-contigs "$MIN_PCR_CONTIGS" \
    --expect-seqs "$GENOME_SEQS" --expect-bp "$GENOME_BP"
