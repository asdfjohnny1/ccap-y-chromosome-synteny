# Paths, tools and SLURM settings shared by the four methods.
# Set PROJECT_ROOT to the directory holding the project.
export PROJECT_ROOT="/path/to/your/project"


# Core paths
WORKING_DIRECTORY="$PROJECT_ROOT/projects/02_y_chromosome_pipeline"
PROJECT_DIR="${WORKING_DIRECTORY}"

SAMPLE_SHEET="${PROJECT_DIR}/00_metadata/sample_sheet.tsv"
METADATA_CSV="${PROJECT_DIR}/00_metadata/metadata.csv"
CANDIDATES_DIR="${PROJECT_DIR}/05_integration/final_candidates"
INTEGRATION_DIR="${PROJECT_DIR}/05_integration"
LOG_DIR="${PROJECT_DIR}/logs/slurm"

# Conda environments
ENV="/path/to/your/envs/y_chromosome_env"
TRINITY_ENV="/path/to/your/envs/trinity_env"

# Tool paths
FASTP="$ENV/bin/fastp"
HISAT2="$ENV/bin/hisat2"
HISAT2_BUILD="$ENV/bin/hisat2-build"
SAMTOOLS="$ENV/bin/samtools"
FEATURECOUNTS="$ENV/bin/featureCounts"
RSCRIPT="$ENV/bin/Rscript"
TRINITY="$TRINITY_ENV/bin/Trinity"

# SLURM defaults
PARTITION="compute"
EMAIL="${SLURM_EMAIL:-your.email@example.com}"  # set your email here
