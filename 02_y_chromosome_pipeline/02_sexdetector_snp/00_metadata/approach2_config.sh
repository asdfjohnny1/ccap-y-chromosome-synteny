# Method 2 settings: SNP sex linkage (FST, heterozygosity, male-only presence).
# Set PROJECT_ROOT to the directory holding the project.
export PROJECT_ROOT="/path/to/your/project"


source "$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/master_config.sh"

# Approach 2 directories
AP2_DIR="${PROJECT_DIR}/02_sexdetector_snp"
SNP_DIR="${AP2_DIR}/20_method2_snp"
AP2_CANDIDATES_DIR="${AP2_DIR}/05_candidates"

# Reference
# Method 2 genotypes against the Method 1 female transcriptome (FEMALE_REF)
FEMALE_REF="${PROJECT_DIR}/01_coverage_enrichment/02_reference/female_transcriptome.fasta"

# Sample exclusions
# Experiment 2 abdomen samples (all female) have no recorded mating status and are
# left out of Method 2, giving 6 female and 3 male abdomen samples.
EXCLUDE_AB_SAMPLES="RN34|RN35|RN36"

# GATK
GATK="$ENV/bin/gatk"
PICARD="$ENV/bin/picard"
BCFTOOLS="$ENV/bin/bcftools"
STAR="$ENV/bin/STAR"
GATK_CPU=8
GATK_MEM="48g"              # Java heap - lower-case g required by GATK
ALIGN_DIR="${PROJECT_DIR}/01_coverage_enrichment/03_alignments"
# SNP filtering thresholds
MIN_SNP_DP=10               # Min read depth per sample at a SNP site
MIN_SNP_GQ=20               # Min genotype quality score

# FST scan (Option A)
FST_TOP_PERCENTILE=5        # Top X% FST SNPs flagged as sex-differentiated
                            # Lower = more stringent (fewer candidates)

# Heterozygosity scan (Option B: duplication/gametolog signal)
MIN_HET_MALE=0.6            # Min fraction of males het at a site to flag it
                            # With 3 males: 0.6 means >= 2/3 must be het
MAX_HET_FEMALE=0.2          # Max fraction of females het at a site to flag it
                            # With 6 females (post EXCLUDE_AB_SAMPLES above):
                            # 0.2 means <= 1/6 can be het

# Hemizygous presence scan (Option C: male-only absence signal)
MIN_CALLED_MALE=3           # Min males with a called genotype for a site to
                            # count as hemizygous presence (females must have
                            # zero calls at that site)

# Transcript-level calling
MIN_SNPS_PER_TRANSCRIPT=2   # Min flagged SNPs needed to score a transcript
                            # Increase to 3+ for stricter calling
