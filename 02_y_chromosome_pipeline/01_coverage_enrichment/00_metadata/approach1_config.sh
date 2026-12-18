# Method 1 settings: coverage and M:F ratio on a female-only transcriptome.
# Set PROJECT_ROOT to the directory holding the project.
export PROJECT_ROOT="/path/to/your/project"


source "$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/master_config.sh"

# Approach 1 directories
AP1_DIR="${PROJECT_DIR}/01_coverage_enrichment"
REF_DIR="${AP1_DIR}/02_reference"
ALIGN_DIR="${AP1_DIR}/03_alignments"
COVERAGE_DIR="${AP1_DIR}/04_coverage"

# Method 1 candidate output directory
AP1_CANDIDATES_DIR="${AP1_DIR}/05_candidates"

# Assembly
TRINITY_MAX_MEM="350G"
TRINITY_CPU=16

# Alignment
HISAT2_CPU=8

# Coverage / M:F ratio thresholds
MF_RATIO_LOW=1.5            # Min M:F ratio to flag enrichment
MF_RATIO_HIGH=1.8           # Above this, check for repeat artifacts
MF_DUPLICATION_EXPECTED=1.5 # Expected ratio for autosome->Y duplication
MIN_MALE_TPM=5.0            # Min male expression to consider
MAX_FEMALE_TPM=0.5          # Max female TPM for "male-only" flag
LOG2FC_THRESHOLD=1.0        # log2(M/F) threshold for male-biased
