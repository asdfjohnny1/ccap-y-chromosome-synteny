#!/bin/bash
#SBATCH --job-name=02_gatk_haplotype
#SBATCH --output=logs/slurm/20/gatk_hc_%A_%a.out
#SBATCH --error=logs/slurm/20/gatk_hc_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=12:00:00
#SBATCH --array=1-9%9            # one task per abdomen sample used (6 female, 3 male)
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Method 2: GATK HaplotypeCaller (GVCF mode) on each abdomen sample.
# Abdomen is somatic and the only tissue with both sexes.
# Needs the trimmed reads and female transcriptome from Method 1; uses its
# HISAT2 BAMs when present, otherwise aligns with STAR.


module load gatk STAR samtools picard mamba
module load OpenJDK/jdk-23.0.2

source "$SLURM_SUBMIT_DIR/00_metadata/approach2_config.sh"
source activate ${ENV}

set -euo pipefail
# Method 1 female transcriptome, to which the HISAT2 BAMs were aligned.
# Trinity IDs differ between assemblies, so the combined assembly cannot replace it.
if [[ -f "$FEMALE_REF" ]]; then
    REFERENCE="$FEMALE_REF"
    echo "[INFO] Using female transcriptome: $REFERENCE"
else
    echo "ERROR: No reference transcriptome found."
    echo "       Run 02_assemble_female_ref.slurm first."
    exit 1
fi

# Index reference if needed
DICT="${REFERENCE%.fasta}.dict"
FAI="${REFERENCE}.fai"

if [[ ! -f "$FAI" ]]; then
    echo "[$(date)] Indexing reference with samtools..."
    samtools faidx "$REFERENCE"
fi

# The array tasks share one sequence dictionary; the lock stops them building it at once
DICT_LOCK="${DICT}.lock"
(
    flock -x 200
    if [[ ! -f "$DICT" ]]; then
        echo "[$(date)] Creating sequence dictionary with Picard..."
        picard CreateSequenceDictionary \
            R="$REFERENCE" \
            O="$DICT"
    fi
) 200>"$DICT_LOCK"


# Collect AB samples only (excluding EXCLUDE_AB_SAMPLES)
mapfile -t AB_SAMPLES < <(
    awk -F'\t' -v excl="$EXCLUDE_AB_SAMPLES" \
        'NR>1 && $3=="AB" && $1 !~ ("^(" excl ")$") {print $1}' "$SAMPLE_SHEET"
)

N_AB=${#AB_SAMPLES[@]}
if [[ $SLURM_ARRAY_TASK_ID -gt $N_AB ]]; then
    echo "Array task $SLURM_ARRAY_TASK_ID > AB sample count ($N_AB) - exiting"
    exit 0
fi

SAMPLE_ID="${AB_SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"
SEX=$(awk -F'\t' -v s="$SAMPLE_ID" '$1==s {print $2}' "$SAMPLE_SHEET")

echo "========================================"
echo "Sample: $SAMPLE_ID  sex=$SEX  (AB)"
echo "========================================"

# Replace the BAM @SQ header with the reference's
REF="${PROJECT_DIR}/01_coverage_enrichment/02_reference/female_transcriptome.fasta"
ALIGN_DIR="${PROJECT_DIR}/01_coverage_enrichment/03_alignments"

BAM="${ALIGN_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_sorted.bam"
if [[ -s "$BAM" && ! -s "${ALIGN_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_reheadered.bam" ]]; then
    echo "Processing $SAMPLE_ID..."

    # Generate correct @SQ header from reference
    samtools dict "$REF" > /tmp/${SAMPLE_ID}_ref.dict

    # Merge existing header with reference @SQ lines and reheader
    samtools view -H "$BAM" | grep -v "^@SQ" > /tmp/${SAMPLE_ID}_header.sam
    cat /tmp/${SAMPLE_ID}_header.sam /tmp/${SAMPLE_ID}_ref.dict > /tmp/${SAMPLE_ID}_newheader.sam

    samtools reheader /tmp/${SAMPLE_ID}_newheader.sam "$BAM" \
        > "${ALIGN_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_reheadered.bam"
    samtools index "${ALIGN_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_reheadered.bam"

    echo "[OK] $SAMPLE_ID reheadered"
fi

# Source BAM: Method 1 HISAT2 if present, otherwise STAR
HISAT_BAM="${ALIGN_DIR}/${SAMPLE_ID}/${SAMPLE_ID}_reheadered.bam"
STAR_BAM="${SNP_DIR}/star_align/${SAMPLE_ID}/${SAMPLE_ID}_Aligned.sortedByCoord.out.bam"
GATK_BAM="${SNP_DIR}/gatk_ready/${SAMPLE_ID}/${SAMPLE_ID}_gatk_ready.bam"

mkdir -p "${SNP_DIR}/gatk_ready/${SAMPLE_ID}" \
         "${SNP_DIR}/gatk_gvcf"

# Prepare BAM for GATK (add read groups, mark duplicates)
# GATK requires read groups; HISAT2/STAR BAMs may not have them properly set

if [[ ! -f "$GATK_BAM" ]]; then

    # Choose source BAM
    echo "[DEBUG] Looking for BAM: $HISAT_BAM"
echo "[DEBUG] Exists: $(test -f $HISAT_BAM && echo YES || echo NO)"

    if [[ -f "$HISAT_BAM" ]]; then
        SRC_BAM="$HISAT_BAM"
        echo "[INFO] Reusing HISAT2 BAM from Approach 1: $SRC_BAM"
    else
        echo "[$(date)] Running STAR alignment for $SAMPLE_ID..."
        # One shared STAR index, built under a lock
        STAR_INDEX="${SNP_DIR}/star_index"
        (
            flock -x 200
            if [[ ! -s "${STAR_INDEX}/SA" ]]; then
                mkdir -p "$STAR_INDEX"
                STAR \
                    --runMode genomeGenerate \
                    --genomeDir "$STAR_INDEX" \
                    --genomeFastaFiles "$REFERENCE" \
                    --genomeSAindexNbases 11 \
                    --runThreadN 8
            fi
        ) 200>"${SNP_DIR}/star_index.lock"
        mkdir -p "${SNP_DIR}/star_align/${SAMPLE_ID}"
        STAR \
            --runThreadN 8 \
            --genomeDir "$STAR_INDEX" \
            --readFilesIn \
                ${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R1_trimmed.fastq.gz \
                ${PROJECT_DIR}/01_coverage_enrichment/01_qc/trimmed/${SAMPLE_ID}/${SAMPLE_ID}_R2_trimmed.fastq.gz \
            --readFilesCommand zcat \
            --outSAMtype BAM SortedByCoordinate \
            --outSAMattributes NH HI AS NM MD \
            --outFileNamePrefix "${SNP_DIR}/star_align/${SAMPLE_ID}/${SAMPLE_ID}_" \
            --twopassMode Basic \
            --outFilterMultimapNmax 1 \
            --alignSJoverhangMin 8 \
            --alignSJDBoverhangMin 1
        SRC_BAM="$STAR_BAM"
        samtools index "$SRC_BAM"
    fi

    echo "[$(date)] Adding read groups and marking duplicates..."

    # Add read groups (required by GATK)
    RG_BAM="${SNP_DIR}/gatk_ready/${SAMPLE_ID}/${SAMPLE_ID}_rg.bam"
# Sequence dictionary, under the same lock
DICT="${REFERENCE%.fasta}.dict"
DICT_LOCK="${DICT}.lock"
(
    flock -x 200
    if [[ ! -f "$DICT" ]]; then
        picard CreateSequenceDictionary R="$REFERENCE" O="$DICT"
    fi
) 200>"$DICT_LOCK"


# Add read groups using samtools (preserves @SQ header correctly)
RG_BAM="${SNP_DIR}/gatk_ready/${SAMPLE_ID}/${SAMPLE_ID}_rg.bam"
samtools addreplacerg \
    -r "ID:${SAMPLE_ID}\tLB:${SAMPLE_ID}\tPL:ILLUMINA\tPU:${SAMPLE_ID}\tSM:${SAMPLE_ID}" \
    -w \
    -o "$RG_BAM" \
    "$SRC_BAM"
samtools index "$RG_BAM"

    # Mark duplicates
    picard MarkDuplicates \
        I="$RG_BAM" \
        O="$GATK_BAM" \
        M="${SNP_DIR}/gatk_ready/${SAMPLE_ID}/${SAMPLE_ID}_dup_metrics.txt" \
        CREATE_INDEX=true\
    ASSUME_SORT_ORDER=coordinate

    rm -f "$RG_BAM"
    echo "[OK] GATK-ready BAM: $GATK_BAM"

else
    echo "[OK] GATK-ready BAM already exists - skipping prep"
fi

# GATK SplitNCigarReads (RNA-seq specific)
# Splits reads that span splice junctions - required before HaplotypeCaller
# on RNA-seq data
SPLIT_BAM="${SNP_DIR}/gatk_ready/${SAMPLE_ID}/${SAMPLE_ID}_split.bam"

if [[ ! -f "$SPLIT_BAM" ]]; then
    echo "[$(date)] SplitNCigarReads..."
    gatk SplitNCigarReads \
        -R "$REFERENCE" \
        -I "$GATK_BAM" \
        -O "$SPLIT_BAM" \
        --tmp-dir /tmp
    echo "[OK] Split BAM: $SPLIT_BAM"
else
    echo "[OK] Split BAM already exists - skipping"
fi

# GATK HaplotypeCaller in GVCF mode
GVCF_OUT="${SNP_DIR}/gatk_gvcf/${SAMPLE_ID}.g.vcf.gz"

if [[ ! -f "$GVCF_OUT" ]]; then
    echo "[$(date)] Running HaplotypeCaller (GVCF mode)..."
    gatk --java-options "-Xmx${GATK_MEM}" HaplotypeCaller \
        -R "$REFERENCE" \
        -I "$SPLIT_BAM" \
        -O "$GVCF_OUT" \
        --emit-ref-confidence GVCF \
        --dont-use-soft-clipped-bases \
        --standard-min-confidence-threshold-for-calling 20 \
        --tmp-dir /tmp \
        2>&1 | tee "${SNP_DIR}/gatk_gvcf/${SAMPLE_ID}_hc.log"
    echo "[OK] GVCF: $GVCF_OUT"
else
    echo "[OK] GVCF already exists - skipping"
fi

echo "[$(date)] DONE: $SAMPLE_ID"
echo ""
