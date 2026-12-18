#!/bin/bash
#SBATCH --job-name=02_fst_het_scan
#SBATCH --output=logs/slurm/22/fst_het_%j.out
#SBATCH --error=logs/slurm/22/fst_het_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=50G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Per-SNP Weir and Cockerham FST (abdomen males vs females) and per-site
# heterozygosity in each sex with VCFtools, plus a genotype table.

source "$SLURM_SUBMIT_DIR/00_metadata/approach2_config.sh"
source activate ${ENV}
module load vcftools bcftools

set -euo pipefail


FINAL_VCF="${SNP_DIR}/vcf_filtered/all_AB_snps_final.vcf.gz"
MALE_POP="${SNP_DIR}/vcf_filtered/males_popfile.txt"
FEMALE_POP="${SNP_DIR}/vcf_filtered/females_popfile.txt"

mkdir -p "${SNP_DIR}/fst" \
         "${SNP_DIR}/heterozygosity"

if [[ ! -f "$FINAL_VCF" ]]; then
    echo "ERROR: Final VCF not found at $FINAL_VCF"
    echo "       Run 21_gatk_joint_genotype.slurm first."
    exit 1
fi

echo "========================================"
echo " Approach 2: FST + heterozygosity scans"
echo "========================================"

# Option A: Weir-Cockerham FST (male vs female)
echo "[$(date)] Computing per-SNP FST (Weir & Cockerham)..."

vcftools \
    --gzvcf "$FINAL_VCF" \
    --weir-fst-pop "$MALE_POP" \
    --weir-fst-pop "$FEMALE_POP" \
    --out "${SNP_DIR}/fst/male_vs_female_fst" \
    2>&1 | tee "${SNP_DIR}/fst/vcftools_fst.log"

# VCFtools output: male_vs_female_fst.weir.fst
# Columns: CHROM POS WEIR_AND_COCKERHAM_FST
FST_FILE="${SNP_DIR}/fst/male_vs_female_fst.weir.fst"

if [[ -f "$FST_FILE" ]]; then
    N_SNPS=$(wc -l < "$FST_FILE")
    echo "[OK] FST file: $FST_FILE ($((N_SNPS - 1)) SNPs)"
    echo "     FST distribution (rough):"
    awk 'NR>1 && $3!="nan" {
        if($3>=0.8) high++;
        else if($3>=0.5) mid++;
        else if($3>=0.2) low++;
        else bg++;
    } END {
        print "  FST >= 0.8 (sex-fixed):      " high+0
        print "  FST 0.5-0.8 (sex-diverged):  " mid+0
        print "  FST 0.2-0.5 (moderate):      " low+0
        print "  FST < 0.2 (autosomal):       " bg+0
    }' "$FST_FILE"
else
    echo "WARNING: FST output file not found. Check VCFtools log."
fi

# Option B: Per-site heterozygosity in males
echo ""
echo "[$(date)] Computing per-site heterozygosity in males..."

vcftools \
    --gzvcf "$FINAL_VCF" \
    --keep  "$MALE_POP" \
    --hardy \
    --out "${SNP_DIR}/heterozygosity/males_hwe" \
    2>&1 | tee "${SNP_DIR}/heterozygosity/vcftools_het_males.log"

# Per-site heterozygosity in females
echo "[$(date)] Computing per-site heterozygosity in females..."

vcftools \
    --gzvcf "$FINAL_VCF" \
    --keep  "$FEMALE_POP" \
    --hardy \
    --out "${SNP_DIR}/heterozygosity/females_hwe" \
    2>&1 | tee "${SNP_DIR}/heterozygosity/vcftools_het_females.log"

# VCFtools --hardy output: *.hwe
# Columns: CHR POS OBS(HOM1/HET/HOM2) E(HOM1/HET/HOM2) ChiSq_HWE P_HWE P_HET_DEFICIT P_HET_EXCESS

echo "[OK] Male HWE:   ${SNP_DIR}/heterozygosity/males_hwe.hwe"
echo "[OK] Female HWE: ${SNP_DIR}/heterozygosity/females_hwe.hwe"

# Per-individual heterozygosity (QC check)
echo "[$(date)] Per-individual heterozygosity (QC)..."

vcftools \
    --gzvcf "$FINAL_VCF" \
    --het \
    --out "${SNP_DIR}/heterozygosity/per_individual_het" \
    2>&1 | tee "${SNP_DIR}/heterozygosity/vcftools_per_ind.log"

# Per-sample allele depth at each SNP (for genotype pattern analysis)
# Genotype table (GT, DP, GQ, AD)
echo "[$(date)] Extracting genotype table for R analysis..."

gatk VariantsToTable \
    -V "$FINAL_VCF" \
    -F CHROM -F POS \
    -GF GT -GF DP -GF GQ -GF AD \
    -O "${SNP_DIR}/vcf_filtered/genotype_table.tsv" \
    2>&1 | tee "${SNP_DIR}/vcf_filtered/variants_to_table.log" || \
bcftools query \
    -f '%CHROM\t%POS[\t%GT\t%DP\t%GQ\t%AD]\n' \
    "$FINAL_VCF" \
    > "${SNP_DIR}/vcf_filtered/genotype_table.tsv"

echo "[OK] Genotype table: ${SNP_DIR}/vcf_filtered/genotype_table.tsv"

echo "[$(date)] DONE: FST and heterozygosity scans complete"
echo ""
echo "NEXT: sbatch 23_snp_sexlink_analysis.slurm"
