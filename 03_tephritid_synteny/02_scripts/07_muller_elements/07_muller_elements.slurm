#!/bin/bash
#SBATCH --job-name=07_muller_elements
#SBATCH --output=logs/slurm/07/muller_elements_%j.out
#SBATCH --error=logs/slurm/07/muller_elements_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# 07_muller_elements.slurm
#
# Muller element (A-F) of each C. capitata chromosome in Deschepper 2024 and
# EGII-3.2.1, from tblastn of D. melanogaster proteins (method of Hemmer & Blackmon
# 2024). Needs the downloaded genomes and scaffold_chromosome_lookup.tsv.

module load mamba
module load python/anaconda/2023.07/3.11.4
module load R
module load gcc
module load ncbi-blast/2.16.0+
source activate /path/to/your/envs/tephritid_synteny_env
set -euo pipefail

SCRIPT_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/02_scripts/07_muller_elements"
GENOME_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes"
OUT_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/muller_elements"
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUT_DIR}" "${PROJECT_ROOT}/projects/03_tephritid_synteny/logs/slurm/07"

# Step 1: locate D. melanogaster GFF3 + protein FASTA
# File names vary between NCBI releases, so they are located by pattern
DMEL_DIR=$(find "${GENOME_DIR}/Dmelanogaster_GCF_000001215.4" \
    -type d -name "GCF_000001215.4" | head -1)
if [[ -z "$DMEL_DIR" ]]; then
    echo "ERROR: D. melanogaster download not found under ${GENOME_DIR}/Dmelanogaster_GCF_000001215.4" >&2
    echo "       Run 01_download_tephritid_genomes.sh first." >&2
    exit 1
fi

DMEL_GFF=$(find "${DMEL_DIR}" -type f \( -name "genomic.gff" -o -name "*.gff" -o -name "*.gff3" \) | head -1)
DMEL_PROTEIN=$(find "${DMEL_DIR}" -type f \( -name "protein.faa" -o -name "*_protein.faa" \) | head -1)

if [[ -z "$DMEL_GFF" || -z "$DMEL_PROTEIN" ]]; then
    echo "ERROR: Could not find D. melanogaster GFF3 and/or protein FASTA under ${DMEL_DIR}" >&2
    echo "       GFF found:    ${DMEL_GFF:-<none>}" >&2
    echo "       Protein found: ${DMEL_PROTEIN:-<none>}" >&2
    exit 1
fi
echo "[OK] D. melanogaster GFF3:    ${DMEL_GFF}"
echo "[OK] D. melanogaster protein: ${DMEL_PROTEIN}"

DESC="${GENOME_DIR}/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa"
EGII="${GENOME_DIR}/Ccapitata_GCA_905071925.1_EGII3.2.1/ncbi_dataset/data/GCA_905071925.1/GCA_905071925.1_EGII-3.2.1_genomic.fna"
CHROM_LOOKUP="$PROJECT_ROOT/projects/03_tephritid_synteny/ccap_synteny/scaffold_chromosome_lookup.tsv"

for f in "$DESC" "$EGII" "$CHROM_LOOKUP"; do
    if [[ ! -s "$f" ]]; then
        echo "ERROR: Required input not found or empty: $f" >&2
        if [[ "$f" == "$CHROM_LOOKUP" ]]; then
            echo "       Run 02_ccap_full_synteny_pipeline.slurm first." >&2
        else
            echo "       Run 01_download_tephritid_genomes.sh first." >&2
        fi
        exit 1
    fi
done
[[ -f "${DESC}.fai" ]] || samtools faidx "$DESC"
[[ -f "${EGII}.fai" ]] || samtools faidx "$EGII"

# Step 2: D. melanogaster gene -> Muller element table
DMEL_TABLE="${OUT_DIR}/dmel_gene_muller_element.tsv"
# A header-only table does not count as done
if [[ -f "$DMEL_TABLE" && -s "$DMEL_TABLE" && $(wc -l < "$DMEL_TABLE") -gt 1 ]]; then
    echo "[OK] Muller-element table already exists - skipping"
else
    echo "[$(date)] Building D. melanogaster Muller-element table..."
    python3 "${SCRIPT_DIR}/build_muller_element_table.py" "$DMEL_GFF" "$DMEL_TABLE"
fi

# Step 3: BLAST database + tblastn, once per genome
declare -A GENOME_FA=( ["Deschepper_2024"]="$DESC" ["EGII_3.2.1"]="$EGII" )
declare -A GENOME_HITS

for genome_label in "Deschepper_2024" "EGII_3.2.1"; do
    FA="${GENOME_FA[$genome_label]}"
    BLASTDB="${OUT_DIR}/blastdb/${genome_label}"

    if [[ ( -s "${BLASTDB}.nsq" ) || ( -s "${BLASTDB}.00.nsq" ) ]]; then
        echo "[OK] ${genome_label} BLAST database already exists - skipping"
    else
        echo "[$(date)] Building BLAST database from ${genome_label}..."
        mkdir -p "${OUT_DIR}/blastdb"
        makeblastdb -in "$FA" -dbtype nucl -out "$BLASTDB" -parse_seqids
    fi

    HITS="${OUT_DIR}/dmel_vs_${genome_label}.tblastn.tsv"
    HITS_DONE="${HITS}.done"
    GENOME_HITS[$genome_label]="$HITS"
    # The .done marker is written only after tblastn finishes, so output from
    # an interrupted run is never reused.
    if [[ -s "$HITS" && -f "$HITS_DONE" ]]; then
        echo "[OK] ${genome_label} tblastn output already exists - skipping"
    else
        echo "[$(date)] Running tblastn (D. melanogaster proteins vs ${genome_label})..."
        tblastn -query "$DMEL_PROTEIN" -db "$BLASTDB" \
            -evalue 1e-10 -max_target_seqs 5 -num_threads "$THREADS" \
            -outfmt 6 -out "${HITS}.tmp"
        mv "${HITS}.tmp" "$HITS"
        touch "$HITS_DONE"
        echo "[OK] $(wc -l < "$HITS") hit rows, $(cut -f1 "$HITS" | sort -u | wc -l) query proteins with hits, written to ${HITS}"
    fi
done

# Step 4: two plots per genome -- muller_element_analysis.R (percentage
# composition per chromosome) and muller_paint_plot.R (physical position
# along each chromosome).
for genome_label in "Deschepper_2024" "EGII_3.2.1"; do
    echo ""
    echo "[$(date)] Muller element assignment + plot (${genome_label})..."
    Rscript "${SCRIPT_DIR}/muller_element_analysis.R" \
        --dmel_table "$DMEL_TABLE" \
        --blast "${GENOME_HITS[$genome_label]}" \
        --fai "${GENOME_FA[$genome_label]}.fai" \
        --chrom_lookup "$CHROM_LOOKUP" \
        --genome_label "$genome_label" \
        --outdir "$OUT_DIR"

    echo "[$(date)] Muller element physical-position plot (${genome_label})..."
    Rscript "${SCRIPT_DIR}/muller_paint_plot.R" \
        --dmel_table "$DMEL_TABLE" \
        --blast "${GENOME_HITS[$genome_label]}" \
        --fai "${GENOME_FA[$genome_label]}.fai" \
        --chrom_lookup "$CHROM_LOOKUP" \
        --genome_label "$genome_label" \
        --outdir "$OUT_DIR"
done

# Step 5: R - combine both genomes into one two-panel figure
echo ""
echo "[$(date)] Combining both genomes' histograms..."
Rscript "${SCRIPT_DIR}/combine_muller_plots.R" \
    --hits "${OUT_DIR}/muller_element_hits_by_chromosome_Deschepper_2024.tsv,${OUT_DIR}/muller_element_hits_by_chromosome_EGII_3.2.1.tsv" \
    --labels "Deschepper_2024,EGII_3.2.1" \
    --outdir "$OUT_DIR"

echo "[$(date)] Combining both genomes' painting plots..."
Rscript "${SCRIPT_DIR}/combine_muller_paint_plots.R" \
    --positions "${OUT_DIR}/muller_element_painting_positions_Deschepper_2024.tsv,${OUT_DIR}/muller_element_painting_positions_EGII_3.2.1.tsv" \
    --lengths "${OUT_DIR}/muller_element_painting_chrom_lengths_Deschepper_2024.tsv,${OUT_DIR}/muller_element_painting_chrom_lengths_EGII_3.2.1.tsv" \
    --labels "Deschepper_2024,EGII_3.2.1" \
    --outdir "$OUT_DIR"

echo ""
echo "==========================================="
echo " DONE"
echo "  Element calls:    ${OUT_DIR}/muller_element_calls_<genome>.tsv"
echo "  Full hit tables:  ${OUT_DIR}/muller_element_hits_by_chromosome_<genome>.tsv"
echo "  Per-genome plots: ${OUT_DIR}/plots/muller_element_histogram_<genome>.png"
echo "  Combined plot:    ${OUT_DIR}/plots/muller_element_histogram_combined.png"
echo "  Painting plots:   ${OUT_DIR}/plots/muller_element_painting_<genome>.png"
echo "  Combined painting: ${OUT_DIR}/plots/muller_element_painting_combined.png"
echo "==========================================="
