#!/bin/bash
#SBATCH --job-name=02_snp_sexlink
#SBATCH --output=logs/slurm/23/snp_sexlink_%j.out
#SBATCH --error=logs/slurm/23/snp_sexlink_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=50G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Runs 23_snp_sexlink_analysis.R (Method 2 candidate calling).

source "$SLURM_SUBMIT_DIR/00_metadata/approach2_config.sh"
source activate ${ENV}
module load R gcc


# Install R packages if needed
Rscript - << 'REOF'
pkgs <- c("optparse","dplyr","tidyr","ggplot2","readr","vcfR")
missing <- pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]
if (length(missing) > 0) {
  if (!requireNamespace("BiocManager", quietly=TRUE))
    install.packages("BiocManager", repos="https://cloud.r-project.org")
  BiocManager::install(missing, ask=FALSE)
  # vcfR from CRAN if not in Bioc
  if ("vcfR" %in% missing)
    install.packages("vcfR", repos="https://cloud.r-project.org")
}
REOF

Rscript $SLURM_SUBMIT_DIR/00_scripts/23_snp_sexlink_analysis.R \
    --fst_file       "${SNP_DIR}/fst/male_vs_female_fst.weir.fst" \
    --het_male       "${SNP_DIR}/heterozygosity/males_hwe.hwe" \
    --het_female     "${SNP_DIR}/heterozygosity/females_hwe.hwe" \
    --geno_table     "${SNP_DIR}/vcf_filtered/genotype_table.tsv" \
    --meta           "${SAMPLE_SHEET}" \
    --outdir         "${SNP_DIR}" \
    --candidates_dir "${CANDIDATES_DIR}" \
    --fst_percentile "${FST_TOP_PERCENTILE}" \
    --min_het_male   "${MIN_HET_MALE}" \
    --max_het_female "${MAX_HET_FEMALE}" \
    --min_called_male "${MIN_CALLED_MALE}" \
    --min_snps       "${MIN_SNPS_PER_TRANSCRIPT}"

echo "[$(date)] DONE"
