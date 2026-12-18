#!/bin/bash
#SBATCH --job-name=06_intervals
#SBATCH --output=logs/slurm/06_intervals_%j.out
#SBATCH --error=logs/slurm/06_intervals_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Finds uniquely mappable positions with GenMap, picks autosomal contigs matched
# to the Y contigs on usable length and defines the intergenic background.

source "${SLURM_SUBMIT_DIR:-$PWD}/00_metadata/config.sh"
module load mamba
source activate "$ENV"
set -euo pipefail

require_file "$CALLS_TSV" "05_rcq_calls.slurm"
require_file "$GENOME_FA" "EGII-3.2.1 genome"
require_file "$GENOME_GTF" "EGII-3.2.1 annotation"

GM="$WORK_DIR/genmap"
FASTA="$GM/genome.fa"
BEDGRAPH="$GM/unique_k${READ_LENGTH}.bedgraph"
mkdir -p "$GM"

if [[ ! ( -f "$BEDGRAPH" && -s "$BEDGRAPH" ) ]]; then
    if [[ ! ( -f "$GM/index.done" && -s "$GM/index.done" ) ]]; then
        gzip -cd "$GENOME_FA" > "$FASTA"
        # genmap index requires a folder that does not exist yet
        rm -rf "$GM/index"
        genmap index -F "$FASTA" -I "$GM/index"
        date > "$GM/index.done"
    fi
    genmap map -K "$READ_LENGTH" -E 0 -I "$GM/index" -O "$GM/partial" \
        -bg -T "$SLURM_CPUS_PER_TASK"
    mv "$GM/partial.bedgraph" "$BEDGRAPH"
fi

python3 "$SCRIPT_DIR/make_intervals.py" \
    --calls "$CALLS_TSV" --mappability "$BEDGRAPH" \
    --genome "$GENOME_FA" --gtf "$GENOME_GTF" \
    --targets "$TARGETS_TSV" --outdir "$INTERVAL_DIR" \
    --read-length "$READ_LENGTH" --n-matched "$N_MATCHED" \
    --min-usable "$MIN_USABLE_BP" --hybrid-scaffold "$HYBRID_SCAFFOLD" --seed "$SEED"
