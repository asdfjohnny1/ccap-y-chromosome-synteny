# Method 4 settings: male-specific k-mer subtraction.
# Set PROJECT_ROOT to the directory holding the project.
export PROJECT_ROOT="/path/to/your/project"


source "$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/master_config.sh"

# Approach 4 directories
AP4_DIR="${PROJECT_DIR}/04_kmer_subtraction"
KMER_DIR="${AP4_DIR}/40_method4_kmers"
AP4_CANDIDATES_DIR="${AP4_DIR}/05_candidates"

# Sample exclusions
# Experiment 2 abdomen samples (all female) are left out of the female background
EXCLUDE_SAMPLES="RN34|RN35|RN36"

# Tools
JELLYFISH="$ENV/bin/jellyfish"
ABYSS="$ENV/bin/abyss-pe"
BLAST="$ENV/bin/blastx"
MINIMAP2="$ENV/bin/minimap2"
PYTHON="$ENV/bin/python3"

# k-mer counting
KMER_K=31                   # k-mer size
KMER_MIN_ABUNDANCE=2        # Min jellyfish count to retain a k-mer
                            # Filters single-occurrence sequencing errors
JELLYFISH_MEM="1G"         # the initial hash size - number of slots not RAM - 1G = 1 billion k-mers
                            

# Y-mer subtraction
# Focal = AB (abdomen) males only - somatic tissue, cleanest Y signal
# Background = ALL females (AB + OO + YO) - conservative
# Validation = AG + TE males - flags k-mers also in male-specific tissues

KMER_MIN_MALES=2            # A k-mer must appear in >= this many AB males
                            # With 3 AB males, 2 = present in 2/3 or 3/3
                            # Set to 3 for stricter (all 3 males required)

# Assembly of Y-mers into contigs
ABYSS_CPU=8
ABYSS_K="${KMER_K}"         # ABySS k should match jellyfish k

# BLAST annotation
BLAST_DB="$PROJECT_ROOT/databases/uniprot_sprot"
                            # set to your local BLAST database
BLAST_CPU=8
BLAST_EVALUE="1e-5"
