#!/bin/bash
#SBATCH --job-name=05_rcq_calls
#SBATCH --output=logs/slurm/05_rcq_calls_%j.out
#SBATCH --error=logs/slurm/05_rcq_calls_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Calls Y, X and autosomal contigs with R-CQ, or converts a published list when
# AUTHOR_CALLS is set, and checks the calls against the PCR-validated contigs.

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

require_file "$CONTIGS_TSV" "01_split_contigs.slurm"

if [[ -n "$AUTHOR_CALLS" ]]; then
    require_file "$AUTHOR_CALLS" "published contig list"
    SOURCE=(--author-calls "$AUTHOR_CALLS")
else
    require_file "$DNA_DIR/male.bw" "04_align_dna.slurm"
    require_file "$DNA_DIR/female.bw" "04_align_dna.slurm"
    require_file "$CONTIG_MIN_FA" "01_split_contigs.slurm"
    require_file "$RCQ_PL" "00_setup.sh"
    RCQ_DIR="$WORK_DIR/rcq"
    mkdir -p "$RCQ_DIR"
    if [[ ! ( -f "$RCQ_DIR/rcq.done" && -s "$RCQ_DIR/rcq.done" ) ]]; then
        # R-CQ writes its tables into the working directory
        cd "$RCQ_DIR"
        perl "$RCQ_PL" \
            -male_depth "$DNA_DIR/male.bw" -female_depth "$DNA_DIR/female.bw" \
            -autosome "$NORMALISER" -genome_fasta "$CONTIG_MIN_FA" \
            -window_size "$RCQ_WINDOW" -outfile rcq
        require_file "$RCQ_DIR/rcq.overall.tsv" "R-CQ.pl"
        EXPECTED=$(grep -c '^>' "$CONTIG_MIN_FA")
        FOUND=$(($(wc -l < "$RCQ_DIR/rcq.overall.tsv") - 1))
        if [[ "$FOUND" -ne "$EXPECTED" ]]; then
            echo "[ERROR] R-CQ reported $FOUND of $EXPECTED contigs" >&2
            exit 1
        fi
        date > "$RCQ_DIR/rcq.done"
    fi
    SOURCE=(--rcq "$RCQ_DIR/rcq.overall.tsv")
fi

python3 "$SCRIPT_DIR/classify_contigs.py" "${SOURCE[@]}" \
    --contigs "$CONTIGS_TSV" --primers "$PRIMERS" \
    --out "$CALLS_TSV" --report "$RESULTS_DIR/checks/calls_check.tsv" \
    --min-contig "$MIN_CONTIG_BP" --y-ln-min "$Y_LN_MIN" --x-ln-max="$X_LN_MAX" \
    --hybrid-scaffold "$HYBRID_SCAFFOLD" --moy "$MOY_REGION" \
    --min-pcr-contigs "$MIN_PCR_CONTIGS"
