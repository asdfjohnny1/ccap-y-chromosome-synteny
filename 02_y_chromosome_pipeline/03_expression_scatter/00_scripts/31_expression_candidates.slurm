#!/bin/bash
#SBATCH --job-name=expr_03_candidates
#SBATCH --output=logs/slurm/31/expr_candidates_%j.out
#SBATCH --error=logs/slurm/31/expr_candidates_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Runs 31_expression_candidates.R (Method 3 candidate calling).

module load mamba
module load python/anaconda/2023.07/3.11.4
module load R
module load gcc
source "$SLURM_SUBMIT_DIR/00_metadata/approach3_config.sh"
source activate ${ENV}

set -euo pipefail

# Install R packages if needed
Rscript - << 'REOF'
pkgs <- c("optparse","dplyr","tidyr","ggplot2","readr","tximport","DESeq2")
missing <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]
if (length(missing) > 0) {
  if (!requireNamespace("BiocManager", quietly=TRUE))
    install.packages("BiocManager", repos="https://cloud.r-project.org")
  BiocManager::install(missing, ask=FALSE)
}
REOF

Rscript $SLURM_SUBMIT_DIR/00_scripts/31_expression_candidates.R \
    --quant_dir    "${EXPR_DIR}/quantification" \
    --meta         "${SAMPLE_SHEET}" \
    --outdir       "${EXPR_DIR}" \
    --candidates_dir "${CANDIDATES_DIR}" \
    --min_male_tpm "${MIN_MALE_TPM_EXPR}" \
    --max_female_tpm "${MAX_FEMALE_TPM_EXPR}" \
    --log2fc       "${LOG2FC_EXPR}"

echo "[$(date)] DONE"
