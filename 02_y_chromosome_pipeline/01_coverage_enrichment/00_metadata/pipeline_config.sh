# Paths, tools and thresholds for the Method 1 job scripts.
# Set PROJECT_ROOT to the directory holding the project.
export PROJECT_ROOT="/path/to/your/project"


# Paths
WORKING_DIRECTORY="$PROJECT_ROOT/projects/02_y_chromosome_pipeline"
AP_1_DIR="${WORKING_DIRECTORY}/01_coverage_enrichment"
AP_0_DIR="${WORKING_DIRECTORY}/00_metadata"

SAMPLE_SHEET="$AP_0_DIR/sample_sheet.tsv"
REF_DIR="$AP_1_DIR/02_reference"
ALIGN_DIR="$AP_1_DIR/03_alignments"
COVERAGE_DIR="$AP_1_DIR/04_coverage"
CANDIDATES_DIR="$AP_1_DIR/final_candidates"
INTEGRATION_DIR="$AP_1_DIR/90_integration"
LOG_DIR="$AP_1_DIR/logs/slurm"
# Tool paths (conda environment)

ENV="/path/to/your/envs/y_chromosome_env"
TRINITY_ENV="/path/to/your/envs/trinity_env"

FASTP="$ENV/bin/fastp"
TRINITY="$TRINITY_ENV/bin/Trinity"
HISAT2="$ENV/bin/hisat2"
HISAT2_BUILD="$ENV/bin/hisat2-build"
SAMTOOLS="$ENV/bin/samtools"
FEATURECOUNTS="$ENV/bin/featureCounts"
RSCRIPT="$ENV/bin/Rscript"

# SLURM defaults

PARTITION="compute"             # <-- change to your partition name
EMAIL="${SLURM_EMAIL:-your.email@example.com}"  # set your email here

# Assembly settings
TRINITY_MAX_MEM="350G"           # RAM for Trinity (increase for larger datasets)
TRINITY_CPU=16

# Alignment settings
HISAT2_CPU=8

# Coverage thresholds (Approach 1)
MF_RATIO_LOW=1.5                # Min M:F coverage ratio to flag as enriched
MF_RATIO_HIGH=1.8               # Upper range (>1.8 may indicate repeat artifacts)
MF_DUPLICATION_EXPECTED=1.5     # Expected ratio for autosome->Y duplicates
MIN_MALE_TPM=5.0                # Minimum male expression to consider
MAX_FEMALE_TPM=0.5              # Max female expression for "male-only" flag
LOG2FC_THRESHOLD=1.0            # log2(M/F) threshold for male-biased
