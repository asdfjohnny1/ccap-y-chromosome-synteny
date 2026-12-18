#!/bin/bash
#SBATCH --job-name=01_mf_ratio_R
#SBATCH --output=logs/slurm/05/mf_ratio_%j.out
#SBATCH --error=logs/slurm/05/mf_ratio_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Runs 05_mf_ratio_analysis.R (Method 1 candidate calling).

echo "Starting :) "
source "$SLURM_SUBMIT_DIR/00_metadata/approach1_config.sh"
source activate ${ENV}

module load R
module load gcc

# Install R packages if needed
$RSCRIPT - << 'REOF'
pkgs <- c("optparse","dplyr","tidyr","ggplot2","readr","tximport","DESeq2","ggrepel")
missing <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]
if (length(missing) > 0) {
  if (!requireNamespace("BiocManager", quietly=TRUE))
    install.packages("BiocManager", repos="https://cloud.r-project.org")
  BiocManager::install(missing, ask=FALSE)
}
REOF

$RSCRIPT "$SLURM_SUBMIT_DIR/00_scripts/05_mf_ratio_analysis.R" \
    --salmon_dir   "${COVERAGE_DIR}/salmon" \
    --meta         "${METADATA_CSV}" \
    --outdir       "${AP1_CANDIDATES_DIR}" \
    --candidates_dir "${CANDIDATES_DIR}" \
    --mf_low       "${MF_RATIO_LOW}" \
    --mf_high      "${MF_RATIO_HIGH}" \
    --min_male_count 10 \
    --log2fc       "${LOG2FC_THRESHOLD}"

echo "[$(date)] DONE"
