# Paths and settings shared by every script in this stage.
# Set PROJECT_ROOT and ENV before running.
export PROJECT_ROOT="/path/to/your/project"
ENV="/path/to/your/envs/y_contig_expression_env"

# This stage and the repository, found from the location of this file
STAGE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO_DIR="$(dirname "$STAGE_DIR")"

SCRIPT_DIR="${STAGE_DIR}/scripts"
WORK_DIR="${STAGE_DIR}/work"
RESULTS_DIR="${STAGE_DIR}/results"

# Genome and annotation used for the RNA-seq alignments
GENOME_FA="${PROJECT_ROOT}/Genomes/Long_Read/long_read_egii321/GCA_905071925.1_genomic.fna.gz"
GENOME_GTF="${PROJECT_ROOT}/Genomes/Long_Read/long_read_egii321/GCA_905071925.1_genomic.gtf.gz"
GENOME_SEQS=71
GENOME_BP=471266829

# STAR alignments from the nf-core/rnaseq run, and sample sex and tissue
BAM_DIR="${PROJECT_ROOT}/Bulk_RNA/results/results_long_read_genome/star_salmon"
BAM_SUFFIX=".markdup.sorted.bam"
SAMPLE_SHEET="${REPO_DIR}/02_y_chromosome_pipeline/00_metadata/sample_sheet.tsv"
EXCLUDE_LIBRARIES="RN34,RN35,RN36"   # contaminated experiment 2 abdomen libraries

# Contig reconstruction (Rallis et al. 2026)
MIN_N_RUN=100                         # shortest N-run that separates two contigs
MIN_CONTIG_BP=3000
NORMALISER="CAJHJT010000034.1.84"     # autosomal contig used by R-CQ
HYBRID_SCAFFOLD="CAJHJT010000023.1"   # Scaffold_3, holding X and Y contigs
MOY_REGION="CAJHJT010000023.1:14105517-14117937"
PRIMERS="${STAGE_DIR}/00_metadata/rallis2026_primers.tsv"
MIN_PCR_CONTIGS=8                     # PCR-validated contigs that must be recovered

# Contig calls: a published list (contig <tab> Y, X or A), or empty to run R-CQ
AUTHOR_CALLS=""
MALE_DNA="ERR4026336"
FEMALE_DNA="ERR4026337"
RCQ_PL="${PROJECT_ROOT}/Applications/R-CQ/R-CQ.pl"
RCQ_WINDOW=100
Y_LN_MIN=1                            # Y if ln(median R-CQ) is above this
X_LN_MAX=-0.4                         # X if ln(median R-CQ) is below this

# Intervals
READ_LENGTH=150
N_MATCHED=10                          # autosomal contigs sampled per Y contig
MIN_USABLE_BP=1000                    # contigs with less are not classified
SEED=1

# Expression categories
MIN_ANCHOR=10                         # aligned bp required on each side of an intron
MIN_FRAGMENTS=3
MIN_LIBRARIES=2
SHARED_RATIO=0.2                      # female/male density at or above this is shared signal

# Files passed between steps
CONTIG_DIR="${WORK_DIR}/contigs"
CONTIGS_TSV="${CONTIG_DIR}/contigs.tsv"
CONTIG_FA="${CONTIG_DIR}/contigs_all.fa"
CONTIG_MIN_FA="${CONTIG_DIR}/contigs_min_length.fa"
CHROM_SIZES="${CONTIG_DIR}/contigs.sizes"
DNA_DIR="${WORK_DIR}/dna"
GMAP_DIR="${WORK_DIR}/gmap"
GMAP_DB="egii_contigs"
CALLS_TSV="${RESULTS_DIR}/contig_calls.tsv"
INTERVAL_DIR="${WORK_DIR}/intervals"
TARGETS_TSV="${RESULTS_DIR}/target_contigs.tsv"
BACKGROUND_TSV="${INTERVAL_DIR}/background.tsv"
INTERGENIC_BED="${INTERVAL_DIR}/autosome_intergenic.bed"
COUNT_DIR="${WORK_DIR}/counts"

# require_file <path> <what produces it>
require_file() {
    if [[ ! -s "$1" ]]; then
        echo "[ERROR] Required input not found or empty: $1 ($2)" >&2
        exit 1
    fi
}
