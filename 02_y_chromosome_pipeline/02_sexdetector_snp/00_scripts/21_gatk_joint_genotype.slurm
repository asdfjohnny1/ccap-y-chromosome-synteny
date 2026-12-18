#!/bin/bash
#SBATCH --job-name=02_gatk_joint
#SBATCH --output=logs/slurm/21/gatk_joint_%j.out
#SBATCH --error=logs/slurm/21/gatk_joint_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=150G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Joint genotyping of the abdomen GVCFs: GenomicsDBImport in batches (CombineGVCFs
# stalls on a 251k-contig transcriptome), GenotypeGVCFs, SNP hard filters and
# male/female split. GATK's warning about the number of intervals is expected.

source "$SLURM_SUBMIT_DIR/00_metadata/approach2_config.sh"
source activate ${ENV}
module load gatk samtools bcftools

set -euo pipefail

# Same reference as the haplotype calling step
REFERENCE="$FEMALE_REF"

echo "========================================"
echo " Approach 2: GATK joint genotyping"
echo " Reference: $REFERENCE"
echo "========================================"

mkdir -p "${SNP_DIR}/gatk_joint" \
         "${SNP_DIR}/vcf_filtered"

# Collect all AB GVCFs (excluding EXCLUDE_AB_SAMPLES)
# Column 3 = tissue in your sample sheet
mapfile -t AB_SAMPLES < <(
    awk -F'\t' -v excl="$EXCLUDE_AB_SAMPLES" \
        'NR>1 && $3=="AB" && $1 !~ ("^(" excl ")$") {print $1}' "$SAMPLE_SHEET"
)

GVCF_ARGS=""
for sid in "${AB_SAMPLES[@]}"; do
    GVCF="${SNP_DIR}/gatk_gvcf/${sid}.g.vcf.gz"
    if [[ -f "$GVCF" ]]; then
        GVCF_ARGS+=" -V $GVCF"
        echo "  Found GVCF: $sid"
    else
        echo "  WARNING: GVCF missing for $sid"
    fi
done

if [[ -z "$GVCF_ARGS" ]]; then
    echo "ERROR: No GVCFs found in ${SNP_DIR}/gatk_gvcf/"
    exit 1
fi

# Generate intervals list (one line per transcript)
# Required by GenomicsDBImport - lists all contigs to process
INTERVALS="${SNP_DIR}/gatk_joint/intervals.list"
if [[ ! -f "$INTERVALS" ]]; then
    echo "[$(date)] Generating intervals list..."
    grep "^>" "$REFERENCE" | sed 's/>//' | awk '{print $1}' > "$INTERVALS"
    echo "[OK] Intervals: $(wc -l < $INTERVALS) transcripts"
fi

# Step 1: GenomicsDBImport
GENOMICS_DB="${SNP_DIR}/gatk_joint/genomicsdb"

if [[ ! -d "$GENOMICS_DB" ]]; then
    echo "[$(date)] Running GenomicsDBImport..."
    gatk --java-options "-Xmx${GATK_MEM}" GenomicsDBImport \
        $GVCF_ARGS \
        --genomicsdb-workspace-path "$GENOMICS_DB" \
        -L "$INTERVALS" \
        --reader-threads 4 \
        --batch-size 2500  \
        --merge-contigs-into-num-partitions 10 \
        --tmp-dir /tmp \
        2>&1 | tee "${SNP_DIR}/gatk_joint/genomicsdb_import.log"
    echo "[OK] GenomicsDB: $GENOMICS_DB"
else
    echo "[OK] GenomicsDB already exists - skipping import"
fi

# Step 2: GenotypeGVCFs from database
RAW_VCF="${SNP_DIR}/gatk_joint/all_AB_raw.vcf.gz"

if [[ ! -f "$RAW_VCF" ]]; then
    echo "[$(date)] GenotypeGVCFs..."
    gatk --java-options "-Xmx${GATK_MEM}" GenotypeGVCFs \
        -R "$REFERENCE" \
        -V "gendb://${GENOMICS_DB}" \
        -O "$RAW_VCF" \
        --sample-ploidy 2 \
        --tmp-dir /tmp \
        2>&1 | tee "${SNP_DIR}/gatk_joint/genotype_gvcfs.log"
    echo "[OK] Raw VCF: $RAW_VCF"
else
    echo "[OK] Raw VCF already exists - skipping"
fi

# Step 3: Select SNPs only
SNPS_VCF="${SNP_DIR}/gatk_joint/all_AB_snps_raw.vcf.gz"

if [[ ! -f "$SNPS_VCF" ]]; then
    echo "[$(date)] Selecting SNPs..."
    gatk SelectVariants \
        -R "$REFERENCE" \
        -V "$RAW_VCF" \
        --select-type-to-include SNP \
        -O "$SNPS_VCF"
    echo "[OK] Raw SNPs: $SNPS_VCF"
fi

# Step 4: Hard filters (RNA-seq appropriate)
FILTERED_VCF="${SNP_DIR}/vcf_filtered/all_AB_snps_filtered.vcf.gz"
PASS_VCF="${SNP_DIR}/vcf_filtered/all_AB_snps_PASS.vcf.gz"
FINAL_VCF="${SNP_DIR}/vcf_filtered/all_AB_snps_final.vcf.gz"

if [[ ! -f "$FINAL_VCF" ]]; then
    echo "[$(date)] Applying hard filters..."
    gatk VariantFiltration \
        -R "$REFERENCE" \
        -V "$SNPS_VCF" \
        -O "$FILTERED_VCF" \
        --filter-expression "QD < 2.0"              --filter-name "QD2" \
        --filter-expression "FS > 30.0"             --filter-name "FS30" \
        --filter-expression "MQ < 40.0"             --filter-name "MQ40" \
        --filter-expression "MQRankSum < -12.5"     --filter-name "MQRankSum" \
        --filter-expression "ReadPosRankSum < -8.0" --filter-name "ReadPosRankSum" \
        2>&1 | tee "${SNP_DIR}/vcf_filtered/filter.log"

    gatk SelectVariants \
        -R "$REFERENCE" \
        -V "$FILTERED_VCF" \
        --exclude-filtered \
        -O "$PASS_VCF"

    gatk VariantFiltration \
        -R "$REFERENCE" \
        -V "$PASS_VCF" \
        -O "$FINAL_VCF" \
        --genotype-filter-expression "DP < ${MIN_SNP_DP}" \
        --genotype-filter-name "LowDP" \
        --genotype-filter-expression "GQ < ${MIN_SNP_GQ}" \
        --genotype-filter-name "LowGQ" \
        --set-filtered-genotype-to-no-call

    TOTAL_PASS=$(gatk CountVariants -V "$FINAL_VCF" 2>/dev/null \
        | grep -oP '\d+' | head -1 || echo "?")
    echo "[OK] Final PASS SNPs: $TOTAL_PASS"
fi

# Step 5: Split by sex + write popfiles
# Column 3 = tissue, column 2 = sex in your sample sheet
echo "[$(date)] Splitting VCF by sex..."

MALE_ARGS=$(awk -F'\t' -v excl="$EXCLUDE_AB_SAMPLES" \
    'NR>1 && $3=="AB" && $2=="M" && $1 !~ ("^(" excl ")$") {printf "-sn %s ", $1}' "$SAMPLE_SHEET")
FEMALE_ARGS=$(awk -F'\t' -v excl="$EXCLUDE_AB_SAMPLES" \
    'NR>1 && $3=="AB" && $2=="F" && $1 !~ ("^(" excl ")$") {printf "-sn %s ", $1}' "$SAMPLE_SHEET")

gatk SelectVariants -R "$REFERENCE" -V "$FINAL_VCF" \
    $MALE_ARGS \
    -O "${SNP_DIR}/vcf_filtered/AB_males.vcf.gz"

gatk SelectVariants -R "$REFERENCE" -V "$FINAL_VCF" \
    $FEMALE_ARGS \
    -O "${SNP_DIR}/vcf_filtered/AB_females.vcf.gz"

# Population files for VCFtools FST
awk -F'\t' -v excl="$EXCLUDE_AB_SAMPLES" \
    'NR>1 && $3=="AB" && $2=="M" && $1 !~ ("^(" excl ")$") {print $1}' "$SAMPLE_SHEET" \
    > "${SNP_DIR}/vcf_filtered/males_popfile.txt"
awk -F'\t' -v excl="$EXCLUDE_AB_SAMPLES" \
    'NR>1 && $3=="AB" && $2=="F" && $1 !~ ("^(" excl ")$") {print $1}' "$SAMPLE_SHEET" \
    > "${SNP_DIR}/vcf_filtered/females_popfile.txt"

echo "[OK] Male VCF:   ${SNP_DIR}/vcf_filtered/AB_males.vcf.gz"
echo "[OK] Female VCF: ${SNP_DIR}/vcf_filtered/AB_females.vcf.gz"

# Basic VCF stats
bcftools stats "$FINAL_VCF" \
    > "${SNP_DIR}/vcf_filtered/vcf_stats.txt" 2>/dev/null || true
grep "^SN" "${SNP_DIR}/vcf_filtered/vcf_stats.txt" 2>/dev/null || true

echo "[$(date)] DONE: Joint genotyping complete"
