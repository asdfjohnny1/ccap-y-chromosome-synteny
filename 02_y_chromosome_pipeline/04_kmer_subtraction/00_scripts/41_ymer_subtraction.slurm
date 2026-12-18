#!/bin/bash
#SBATCH --job-name=04_ymer_subtract
#SBATCH --output=logs/slurm/41/ymer_subtract_%j.out
#SBATCH --error=logs/slurm/41/ymer_subtract_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=650G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute
#SBATCH --partition=hmem
#SBATCH --qos=hmem
# Male-specific k-mers: present in abdomen males and absent from all females.
# Presence in accessory gland or testis sets the tier.


source "$SLURM_SUBMIT_DIR/00_metadata/approach4_config.sh"
module load mamba
module load python/anaconda/2023.07/3.11.4
source activate ${TRINITY_ENV}

set -euo pipefail

mkdir -p "${KMER_DIR}/ymers"

# Skip if already done
if [[ -f "${KMER_DIR}/ymers/ymers.fa" ]]; then
    echo "[$(date)] Y-mer subtraction already done: ${KMER_DIR}/ymers/ymers.fa"
    echo "          Delete it and resubmit if you want to redo it."
    exit 0
fi

echo "========================================================"
echo " Approach 4: Tissue-aware Y-mer subtraction"
echo " Focal:      AB males (somatic)"
echo " Background: all females (AB + OO + YO)"
echo " Validation: AG + TE males (gonad signal)"
echo " k=${KMER_K}  min_ab_males=${KMER_MIN_MALES}"
echo "========================================================"

# Verify at least one AB male k-mer file exists before submitting
AB_CHECK=$(awk -F"\t" '$3=="AB" && $2=="M" {print $1}' "$SAMPLE_SHEET" | head -1 || true)
if [[ -z "$AB_CHECK" ]]; then
    echo "ERROR: No AB male samples found in sample sheet"
    echo "       Check that tissue_code column contains 'AB'"
    exit 1
fi

echo "[$(date)] Running tissue-aware Y-mer subtraction..."

python3 "$SLURM_SUBMIT_DIR/00_scripts/41_ymer_subtraction.py" \
    --meta         "$SAMPLE_SHEET" \
    --kmer_dir     "${KMER_DIR}/counts" \
    --outdir       "${KMER_DIR}/ymers" \
    --min_ab_males "${KMER_MIN_MALES}" \
    --k            "${KMER_K}" \
    --min_abundance "${KMER_MIN_ABUNDANCE}" \
    2>&1 | tee "${KMER_DIR}/ymers/ymer_subtraction.log"

echo "[$(date)] DONE"
echo ""
echo "Key outputs:"
echo "  ${KMER_DIR}/ymers/ymers.fa          - Y-mer FASTA (tier-labelled headers)"
echo "  ${KMER_DIR}/ymers/ymer_table.tsv    - per-k-mer tissue presence table"
echo "  ${KMER_DIR}/ymers/fpr_estimate.txt  - false positive rate estimate"
echo ""
echo "Tier guide:"
echo "  tier1_AB_and_gonad = AB male + AG/TE signal (strongest)"
echo "  tier2_AB_only      = AB male somatic only"
