#!/bin/bash
#SBATCH --job-name=dscaff_pseudochromosomes
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/dscaff_pipeline_%j.out
#SBATCH --error=logs/dscaff_pipeline_%j.err
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END

# dScaff scaffolding of C. capitata EGII-3.2.1 into chromosome-like groups using
# related genomes as references.
# Submit from the dScaff project directory, which must contain logs/.

set -euo pipefail

# Setup working directories

# Project directory, exported for the generated scripts
export PROJECT_ROOT="/path/to/your/project"

PARENT_DIR=$PROJECT_ROOT

# Main dScaff project directory
WORKING_DIR=${PARENT_DIR}/projects/01_pseudo_chromosomes/dScaff

mkdir -p ${WORKING_DIR}/scripts
cd ${WORKING_DIR}


# Install dependencies

module load python/anaconda/2023.07/3.11.4

# Create conda environment (skip if it already exists from a previous run)
if ! conda env list | grep -q "dscaff_env"; then
    conda create -n dscaff_env -y \
      -c conda-forge \
      -c bioconda \
      ncbi-datasets-cli \
      blast \
      seqkit \
      samtools \
      git \
      unzip
else
    echo "dscaff_env already exists, skipping creation"
fi

source activate dscaff_env

# Quick tool checks
datasets --help
blastn -version
seqkit version

### -----------------------------------------------------------------------------------------
# Download reference genomes from NCBI

cat > ${WORKING_DIR}/scripts/download_dscaff_references.sh <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

# Download genome FASTA + GFF files for dScaff reference species

WORKING_DIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/dScaff"
REF_DIR="${WORKING_DIR}/references"

mkdir -p "${REF_DIR}"
cd "${REF_DIR}"

# Helper: download from NCBI Datasets

download_ncbi_ref () {
    local species="$1"
    local outname="$2"

    echo
    echo "============================================================"
    echo "NCBI: ${species}"
    echo "Output: ${outname}"
    echo "============================================================"

    mkdir -p "${outname}"

    if datasets download genome taxon "${species}" \
        --annotated \
        --assembly-level chromosome \
        --include genome,gff3,gtf,cds,protein,seq-report \
        --filename "${outname}/${outname}.zip" \
        --no-progressbar
    then
        unzip -o "${outname}/${outname}.zip" -d "${outname}" >/dev/null
        echo "Finished NCBI: ${species}"
    else
        echo "FAILED NCBI: ${species}"
    fi
}

# Helper: download genome + GFF pair from Zenodo

download_zenodo_pair () {
    local outname="$1"
    local fasta_file="$2"
    local gff_file="$3"

    echo
    echo "============================================================"
    echo "Zenodo: ${outname}"
    echo "============================================================"

    mkdir -p "${outname}/zenodo"

    wget -c \
        -O "${outname}/zenodo/${fasta_file}" \
        "https://zenodo.org/records/13928607/files/${fasta_file}?download=1"

    wget -c \
        -O "${outname}/zenodo/${gff_file}" \
        "https://zenodo.org/records/13928607/files/${gff_file}?download=1"

    # Standard names for the later dScaff input-generation script
    ln -sf "zenodo/${fasta_file}" "${outname}/${outname}_genomic.fna"
    ln -sf "zenodo/${gff_file}"   "${outname}/genomic.gff"

    echo "Finished Zenodo: ${outname}"
}

# NCBI references

download_ncbi_ref "Bactrocera dorsalis"      "B_dorsalis"
download_ncbi_ref "Bactrocera correcta"      "B_correcta"
download_ncbi_ref "Drosophila melanogaster"  "D_melanogaster"

# Zenodo tephritid genome resource

download_zenodo_pair "C_capitata_zenodo" \
    "Ccapitata_DDBJ_100Ngaps.fa" \
    "Ccapitata_DDBJ_100Ngaps.gff"

download_zenodo_pair "C_quilicii_zenodo" \
    "Cquilicii_DDBJ_100Ngaps.fa" \
    "Cquilicii_DDBJ_100Ngaps.gff"

download_zenodo_pair "Z_cucurbitae_zenodo" \
    "Zcucurbitae_DDBJ_100Ngaps.fa" \
    "Zcucurbitae_DDBJ_100Ngaps.gff"

# Check which references are usable

echo
echo "============================================================"
echo "Checking genome FASTA + GFF availability"
echo "============================================================"

for sp in \
    B_dorsalis \
    B_correcta \
    D_melanogaster \
    C_capitata_zenodo \
    C_quilicii_zenodo \
    Z_cucurbitae_zenodo
do
    echo
    echo "------------------------------------------------------------"
    echo "${sp}"

    REF="${REF_DIR}/${sp}"

    GENOME=$(find "${REF}" -type f \( -name "*genomic.fna" -o -name "*.fa" \) | head -n 1 || true)
    GFF=$(find "${REF}" -type f -name "*.gff" | head -n 1 || true)

    echo "Genome: ${GENOME:-MISSING}"
    echo "GFF:    ${GFF:-MISSING}"

    if [[ -n "${GENOME}" && -n "${GFF}" ]]; then
        echo "Status: usable"
    else
        echo "Status: NOT usable"
    fi
done

echo
echo "Download/check complete."
EOF

chmod +x ${WORKING_DIR}/scripts/download_dscaff_references.sh
bash ${WORKING_DIR}/scripts/download_dscaff_references.sh


# Install dScaff

mkdir -p ${WORKING_DIR}/software
cd ${WORKING_DIR}/software

if [[ ! -d dScaff ]]; then
    git clone https://github.com/A-Ionascu/dScaff.git
else
    echo "dScaff already cloned at ${WORKING_DIR}/software/dScaff, skipping"
fi

cd dScaff
chmod +x dScaff.sh


# Prepare medfly assembly

mkdir -p ${WORKING_DIR}/medfly_genome
cd ${WORKING_DIR}/medfly_genome

# Remove very small scaffolds (<10 kb)
seqkit seq -m 10000 \
${PARENT_DIR}/Genomes/Long_Read/long_read_egii321/GCA_905071925.1_genomic.fna.gz \
> medfly_long_min10kb.fa

# Index FASTA
samtools faidx medfly_long_min10kb.fa


# Generate dScaff-compatible annotation inputs

# dScaff needs ref_gene.fna and ncbi_dataset.tsv, built here from each GFF

module load gffread/0.12.7


# Build dScaff inputs (ref_gene.fna, ncbi_dataset.tsv) for each reference
cat > ${WORKING_DIR}/scripts/make_dscaff_dataset.sh <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

module load gffread/0.12.7 || true
module load bedtools

PROJECT_DIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/dScaff"

make_inputs () {
    REF_NAME="$1"

    echo "============================================================"
    echo "Making dScaff inputs for ${REF_NAME}"
    echo "============================================================"

    REF_DIR="${PROJECT_DIR}/references/${REF_NAME}"
    OUT_DIR="${REF_DIR}/dscaff_input"

    mkdir -p "${OUT_DIR}"

    # -L follows symlinks, needed for Zenodo standardised links
GENOME=$(find -L "${REF_DIR}" \
    -path "${REF_DIR}/dscaff_input" -prune -o \
    -type f \( -name "*DDBJ_100Ngaps.fa" -o -name "*genomic.fna" -o -name "*.fna" -o -name "*.fa" \) \
    -print | head -n 1 || true)

    GFF=$(find -L "${REF_DIR}" \
    -path "${REF_DIR}/dscaff_input" -prune -o \
    -type f \( -name "genomic.gff" -o -name "*.gff" -o -name "*.gff3" \) \
    -print | head -n 1 || true)


    if [[ -z "${GENOME}" ]]; then
        echo "ERROR: genome FASTA not found for ${REF_NAME}"
        exit 1
    fi

    if [[ -z "${GFF}" ]]; then
        echo "ERROR: GFF not found for ${REF_NAME}"
        exit 1
    fi

    echo "Genome: ${GENOME}"
    echo "GFF:    ${GFF}"

    echo "Feature types in GFF:"
    awk -F'\t' '$0 !~ /^#/ {print $3}' "${GFF}" | sort | uniq -c | sort -nr | head -n 20 || true

    # Accept gene-style annotations from NCBI and transcript-style annotations from Zenodo
    awk -F'\t' '
    BEGIN { OFS="\t" }
    $0 !~ /^#/ && ($3 == "gene" || $3 == "mRNA" || $3 == "transcript") {
        id="NA";
        name="NA";

        n=split($9, a, ";");
        for (i=1; i<=n; i++) {
            if (a[i] ~ /^ID=/) {
                id=a[i];
                sub(/^ID=/, "", id);
            }
            if (a[i] ~ /^Name=/) {
                name=a[i];
                sub(/^Name=/, "", name);
            }
            if (a[i] ~ /^gene=/) {
                name=a[i];
                sub(/^gene=/, "", name);
            }
            if (a[i] ~ /^Parent=/ && id == "NA") {
                id=a[i];
                sub(/^Parent=/, "", id);
            }
        }

        if (id != "NA") {
            print id, $1, $4, $5, $7, name;
        }
    }
    ' "${GFF}" > "${OUT_DIR}/genes_from_gff.tsv"

    # Match Zenodo C. capitata scaffold names to the FASTA:
# GFF uses Scaffold_*
# FASTA uses ScaffoldCc_*
if [[ "${REF_NAME}" == "C_capitata_zenodo" ]]; then
    awk -F'\t' 'BEGIN{OFS="\t"} {
        if ($2 ~ /^Scaffold_/) {
            sub(/^Scaffold_/, "ScaffoldCc_", $2)
        }
        print
    }' "${OUT_DIR}/genes_from_gff.tsv" > "${OUT_DIR}/genes_from_gff.fixed.tsv"

    mv "${OUT_DIR}/genes_from_gff.fixed.tsv" "${OUT_DIR}/genes_from_gff.tsv"
fi

    # Match Zenodo C. quilicii scaffold names to the FASTA:
# GFF uses Scaffold_*
# FASTA uses ScaffoldCq_*
if [[ "${REF_NAME}" == "C_quilicii_zenodo" ]]; then
    awk -F'\t' 'BEGIN{OFS="\t"} {
        if ($2 ~ /^Scaffold_/) {
            sub(/^Scaffold_/, "ScaffoldCq_", $2)
        }
        print
    }' "${OUT_DIR}/genes_from_gff.tsv" > "${OUT_DIR}/genes_from_gff.fixed.tsv"

    mv "${OUT_DIR}/genes_from_gff.fixed.tsv" "${OUT_DIR}/genes_from_gff.tsv"
fi

    N_FEATURES=$(wc -l < "${OUT_DIR}/genes_from_gff.tsv")
    echo "Parsed gene/transcript features: ${N_FEATURES}"

    if [[ "${N_FEATURES}" -eq 0 ]]; then
        echo "ERROR: no gene/mRNA/transcript features parsed from ${GFF}"
        exit 1
    fi

    awk -F'\t' '
    BEGIN { OFS="\t" }
    {
        start0=$3-1;
        if (start0 < 0) start0=0;
        print $2, start0, $4;
    }
    ' "${OUT_DIR}/genes_from_gff.tsv" > "${OUT_DIR}/genes.bed"

    bedtools getfasta \
        -fi "${GENOME}" \
        -bed "${OUT_DIR}/genes.bed" \
        -fo "${OUT_DIR}/ref_gene.fna"

    {
        echo -e "scaf\tstart\tstop\tchr\tstrand\tgene\tlocus"

        awk -F'\t' '
        BEGIN { OFS="\t" }
        {
            gene_id=$1
            locus=$2
            start0=$3-1
            stop=$4
            strand=$5

            if (start0 < 0) start0=0

            print locus, start0, stop, "chromosome", strand, gene_id, locus
        }
        ' "${OUT_DIR}/genes_from_gff.tsv"
    } > "${OUT_DIR}/ncbi_dataset.tsv"

    echo "Created:"
    echo "${OUT_DIR}/ref_gene.fna"
    echo "${OUT_DIR}/ncbi_dataset.tsv"

        echo "Created:"
    echo "${OUT_DIR}/ref_gene.fna"
    echo "${OUT_DIR}/ncbi_dataset.tsv"

    echo "Gene FASTA count:"
    grep -c "^>" "${OUT_DIR}/ref_gene.fna" || true

    echo "First FASTA headers:"
    awk '/^>/ {print; n++} n==3 {exit}' "${OUT_DIR}/ref_gene.fna"

    echo "Dataset first lines:"
    awk 'NR <= 3 {print}' "${OUT_DIR}/ncbi_dataset.tsv"

    echo "Dataset column count:"
    awk -F'\t' 'NR==1 {print NF; exit}' "${OUT_DIR}/ncbi_dataset.tsv"
}

make_inputs "B_dorsalis"
make_inputs "D_melanogaster"
make_inputs "C_capitata_zenodo"
make_inputs "C_quilicii_zenodo"
make_inputs "Z_cucurbitae_zenodo"
EOF

chmod +x ${WORKING_DIR}/scripts/make_dscaff_dataset.sh

bash ${WORKING_DIR}/scripts/make_dscaff_dataset.sh


# Check generated dScaff inputs

for sp in B_dorsalis D_melanogaster C_capitata_zenodo C_quilicii_zenodo Z_cucurbitae_zenodo
do
    echo "=================================================="
    echo "$sp"
    echo "=================================================="

    grep -c "^>" \
    $PROJECT_ROOT/projects/01_pseudo_chromosomes/dScaff/references/${sp}/dscaff_input/ref_gene.fna

    head \
    $PROJECT_ROOT/projects/01_pseudo_chromosomes/dScaff/references/${sp}/dscaff_input/ncbi_dataset.tsv
done


# Run dScaff

cat > ${WORKING_DIR}/scripts/run_dscaff.sh <<'EOF'
#!/usr/bin/env bash
#SBATCH --job-name=dscaff_medfly
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/dscaff_medfly_%x_%j.out
#SBATCH --error=logs/dscaff_medfly_%x_%j.err
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END

set -euo pipefail

module load python/anaconda/2023.07/3.11.4
module load R

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate dscaff_env

PROJECT_DIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/dScaff"
DSCAFF_DIR="${PROJECT_DIR}/software/dScaff"
MEDFLY_ASSEMBLY="${PROJECT_DIR}/medfly_genome/medfly_long_min10kb.fa"

mkdir -p "${PROJECT_DIR}/logs"
mkdir -p "${PROJECT_DIR}/dscaff_runs"

which Rscript
which blastn
which makeblastdb

run_dscaff () {
    REF_NAME="$1"

    echo "============================================================"
    echo "Running dScaff for ${REF_NAME}"
    echo "============================================================"

    REF_DIR="${PROJECT_DIR}/references/${REF_NAME}"
    RUN_DIR="${PROJECT_DIR}/dscaff_runs/${REF_NAME}"

    QUERY="${REF_DIR}/dscaff_input/ref_gene.fna"
    DATASET="${REF_DIR}/dscaff_input/ncbi_dataset.tsv"

    if [[ ! -f "${QUERY}" ]]; then
        echo "ERROR: missing query file: ${QUERY}"
        exit 1
    fi

    if [[ ! -f "${DATASET}" ]]; then
        echo "ERROR: missing dataset file: ${DATASET}"
        exit 1
    fi

    mkdir -p "${RUN_DIR}"

    ln -sf "${MEDFLY_ASSEMBLY}" "${RUN_DIR}/medfly.fa"
    ln -sf "${QUERY}" "${RUN_DIR}/ref_gene.fna"
    ln -sf "${DATASET}" "${RUN_DIR}/ref_dataset.tsv"

    cd "${DSCAFF_DIR}"

    rm -rf assembly_database queries tmp medfly
    rm -f *.fasta *.fa *.csv *.tsv *.blast *.out 2>/dev/null || true

    bash dScaff.sh \
        -a "${RUN_DIR}/medfly.fa" \
        -q "${RUN_DIR}/ref_gene.fna" \
        -d "${RUN_DIR}/ref_dataset.tsv" \
        -gq \
        -kb \
        > "${PROJECT_DIR}/logs/${REF_NAME}.log" \
        2> "${PROJECT_DIR}/logs/${REF_NAME}.err"

    mkdir -p "${RUN_DIR}/output"

    if [[ -d "${DSCAFF_DIR}/tmp" ]]; then
        cp -r "${DSCAFF_DIR}/tmp" "${RUN_DIR}/output/"
    fi

    if [[ -d "${DSCAFF_DIR}/queries" ]]; then
        cp -r "${DSCAFF_DIR}/queries" "${RUN_DIR}/output/"
    fi

    if [[ -d "${DSCAFF_DIR}/assembly_database" ]]; then
        cp -r "${DSCAFF_DIR}/assembly_database" "${RUN_DIR}/output/"
    fi

    find "${RUN_DIR}/output" -type f | sort > "${RUN_DIR}/output_files.txt"

    echo "Finished ${REF_NAME}"
}


run_dscaff "B_dorsalis"
run_dscaff "D_melanogaster"
run_dscaff "C_capitata_zenodo"
run_dscaff "C_quilicii_zenodo"
run_dscaff "Z_cucurbitae_zenodo"

echo "All dScaff runs finished."
EOF

# Submit SLURM job

chmod +x ${WORKING_DIR}/scripts/run_dscaff.sh

# Run inline; the whole pipeline is one job
(cd "${WORKING_DIR}" && mkdir -p logs && bash scripts/run_dscaff.sh)

# Remove dScaff's working files; results are in dscaff_runs/<species>/output/
cd ${WORKING_DIR}/software/dScaff
rm -rf assembly_database queries tmp medfly
rm -f *.fasta *.fa *.csv *.tsv *.blast *.out

# Inspect outputs

find $PROJECT_ROOT/projects/01_pseudo_chromosomes/dScaff/dscaff_runs -type f | sort
