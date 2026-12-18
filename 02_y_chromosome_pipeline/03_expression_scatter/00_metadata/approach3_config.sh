# Method 3 settings: tissue-aware expression scatter (Salmon TPM).
# Set PROJECT_ROOT to the directory holding the project.
export PROJECT_ROOT="/path/to/your/project"


source "$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/master_config.sh"

# Approach 3 directories
AP3_DIR="${PROJECT_DIR}/03_expression_scatter"
EXPR_DIR="${AP3_DIR}/30_method3_expression"
AP3_CANDIDATES_DIR="${AP3_DIR}/05_candidates"

# Tools
SALMON="$ENV/bin/salmon"
SALMON_CPU=8

# Combined transcriptome
# Assembled from the non-egg samples of both sexes, so Y-linked transcripts are present
COMBINED_TXOME="${EXPR_DIR}/assembly/combined_transcriptome.fasta"
SALMON_INDEX="${EXPR_DIR}/salmon_index"

# Trinity settings (only used if combined transcriptome needs building)
TRINITY_MAX_MEM="350G"
TRINITY_CPU=16

# Expression thresholds
# Calls compare abdomen (AB) males with females; AG and testis (TE) set the tier

MIN_MALE_TPM_EXPR=5.0       # Min mean AB male TPM to consider a transcript
MAX_FEMALE_TPM_EXPR=1.0     # Max female TPM across ALL female tissues for
                            # "male-only" call (conservative: any female tissue)
LOG2FC_EXPR=1.0             # log2FC(AB male / AB female) threshold
