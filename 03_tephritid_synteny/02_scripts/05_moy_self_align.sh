#!/bin/bash
#SBATCH --job-name=05_moy_self_align
#SBATCH --output=logs/slurm/05/moy_self_align_%j.out
#SBATCH --error=logs/slurm/05/moy_self_align_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# 05_moy_self_align.sh
# Extracts every region MoY maps to in Deschepper 2024 and EGII-3.2.1 and aligns
# the regions to each other and to MoY, to separate paralogues from repeats.
# Needs the marker mappings from 02_ccap_full_synteny_pipeline.slurm.


module load mamba
module load python/anaconda/2023.07/3.11.4
module load R
module load gcc
source activate /path/to/your/envs/tephritid_synteny_env

set -euo pipefail

DESC_FA="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa"
EGII_FA="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Ccapitata_GCA_905071925.1_EGII3.2.1/ncbi_dataset/data/GCA_905071925.1/GCA_905071925.1_EGII-3.2.1_genomic.fna"
DESC_TSV="$PROJECT_ROOT/projects/03_tephritid_synteny/chromosome_markers/mapping/markers_vs_Deschepper.tsv"
EGII_TSV="$PROJECT_ROOT/projects/03_tephritid_synteny/chromosome_markers/mapping/markers_vs_EGII_3.2.1.tsv"
OUT_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/chromosome_markers/MoY_self_align"
MOY_FA="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/results/tier1_candidate_speudochromosome/known_Y_sequences.fasta"

mkdir -p "${OUT_DIR}"

for f in "$DESC_TSV" "$EGII_TSV" "$MOY_FA"; do
    if [[ ! -s "$f" ]]; then
        echo "[ERROR] Required input not found or empty: $f" >&2
        exit 1
    fi
done

FLANK=5000   # bp either side of each hit to extract

# Step 1: Extract MoY hit regions from Deschepper with flanking sequence
echo "[$(date)] Step 1: Extracting MoY hit regions..."

REGIONS_FA="${OUT_DIR}/moy_regions.fasta"

if [[ -f "$REGIONS_FA" && -s "$REGIONS_FA" ]]; then
    echo "  [SKIP] Already exists: $(grep -c '^>' "$REGIONS_FA") regions"
else
    [[ ! -f "${DESC_FA}.fai" ]] && samtools faidx "$DESC_FA"

    > "$REGIONS_FA"

    # grep exits 1 when a genome has no MoY hit
    grep "^MoY" "$DESC_TSV" | while read -r gene scaffold start end mapq; do
        SCAF_LEN=$(grep -m1 "^${scaffold}	" "${DESC_FA}.fai" | cut -f2 || true)
        if [[ -z "$SCAF_LEN" ]]; then
            echo "  [WARNING] Scaffold ${scaffold} not found in ${DESC_FA}.fai -- skipping" >&2
            continue
        fi
        EXTRACT_START=$(( start > FLANK ? start - FLANK : 1 ))
        EXTRACT_END=$(( end + FLANK < SCAF_LEN ? end + FLANK : SCAF_LEN ))
        REGION_NAME="Deschepper_${scaffold}:${start}-${end}_mapq${mapq}"
        samtools faidx "$DESC_FA" "${scaffold}:${EXTRACT_START}-${EXTRACT_END}" \
            | sed "1s/.*/>${REGION_NAME}/" >> "$REGIONS_FA"
        echo "  [Deschepper] ${REGION_NAME}"
    done || true

    # Extract from EGII-3.2.1
    [[ ! -f "${EGII_FA}.fai" ]] && samtools faidx "$EGII_FA"
    grep "^MoY" "$EGII_TSV" | while read -r gene scaffold start end mapq; do
        SCAF_LEN=$(grep -m1 "^${scaffold}	" "${EGII_FA}.fai" | cut -f2 || true)
        if [[ -z "$SCAF_LEN" ]]; then
            echo "  [WARNING] Scaffold ${scaffold} not found in ${EGII_FA}.fai -- skipping" >&2
            continue
        fi
        EXTRACT_START=$(( start > FLANK ? start - FLANK : 1 ))
        EXTRACT_END=$(( end + FLANK < SCAF_LEN ? end + FLANK : SCAF_LEN ))
        REGION_NAME="EGII_${scaffold}:${start}-${end}_mapq${mapq}"
        samtools faidx "$EGII_FA" "${scaffold}:${EXTRACT_START}-${EXTRACT_END}" \
            | sed "1s/.*/>${REGION_NAME}/" >> "$REGIONS_FA"
        echo "  [EGII] ${REGION_NAME}"
    done || true

    N_REGIONS=$(grep -c '^>' "$REGIONS_FA" || true)
    echo "[OK] Extracted ${N_REGIONS} regions → ${REGIONS_FA}"
    if [[ "$N_REGIONS" -eq 0 ]]; then
        echo "[ERROR] No MoY hits found in either ${DESC_TSV} or ${EGII_TSV} -- nothing to align." >&2
        echo "        Check that 02_ccap_full_synteny_pipeline.slurm actually mapped MoY (search" >&2
        echo "        those two files for a line starting with 'MoY')." >&2
        exit 1
    fi
fi

# Step 2: All-vs-all self alignment of extracted regions
echo ""
echo "[$(date)] Step 2: All-vs-all self alignment..."

SELF_PAF="${OUT_DIR}/moy_regions_self.paf"

if [[ -f "$SELF_PAF" && -s "$SELF_PAF" ]]; then
    echo "  [SKIP] Already exists: $(wc -l < "$SELF_PAF") alignments"
else
    minimap2 \
        -x asm5 \
        -c \
        --cs \
        -t 4 \
        "$REGIONS_FA" \
        "$REGIONS_FA" \
        2>"${OUT_DIR}/minimap2_self.log" \
    | grep -v "^#" \
    > "$SELF_PAF"

    echo "[OK] Self alignments: $(wc -l < $SELF_PAF)"
fi

# Step 3: Also align original MoY sequence vs all extracted regions
echo ""
echo "[$(date)] Step 3: MoY query vs all hit regions..."
MOY_VS_REGIONS="${OUT_DIR}/moy_vs_regions.paf"
MOY_VS_DESC="${OUT_DIR}/moy_vs_deschepper.paf"
MOY_VS_EGII="${OUT_DIR}/moy_vs_egii.paf"
DESC_REGIONS_FA="${OUT_DIR}/deschepper_regions.fasta"
EGII_REGIONS_FA="${OUT_DIR}/egii_regions.fasta"

awk '/^>Deschepper/{p=1} /^>EGII/{p=0} p' "$REGIONS_FA" > "$DESC_REGIONS_FA"
awk '/^>EGII/{p=1} /^>Deschepper/{p=0} p' "$REGIONS_FA" > "$EGII_REGIONS_FA"
echo "  Deschepper regions: $(grep -c '^>' $DESC_REGIONS_FA)"
echo "  EGII regions: $(grep -c '^>' $EGII_REGIONS_FA)"

# Step 3a: MoY vs Deschepper regions only
if [[ -f "$MOY_VS_DESC" && -s "$MOY_VS_DESC" ]]; then
    echo "  [SKIP] Deschepper alignments already exist: $(wc -l < "$MOY_VS_DESC")"
else
    samtools faidx "$MOY_FA" "MoY_maleness_on_Y" \
    | minimap2 -x splice -c --cs -t 4 \
        "$DESC_REGIONS_FA" \
        - 2>"${OUT_DIR}/minimap2_desc.log" > "$MOY_VS_DESC"
    echo "  Deschepper alignments: $(wc -l < $MOY_VS_DESC)"
fi

# Step 3b: MoY vs EGII regions only
if [[ -f "$MOY_VS_EGII" && -s "$MOY_VS_EGII" ]]; then
    echo "  [SKIP] EGII alignments already exist: $(wc -l < "$MOY_VS_EGII")"
else
    samtools faidx "$MOY_FA" "MoY_maleness_on_Y" \
    | minimap2 -x splice -c --cs -t 4 \
        "$EGII_REGIONS_FA" \
        - 2>"${OUT_DIR}/minimap2_egii.log" > "$MOY_VS_EGII"
    echo "  EGII alignments: $(wc -l < $MOY_VS_EGII)"
fi

# Combine
awk '{print $0"\tDeschepper"}' "$MOY_VS_DESC" > "$MOY_VS_REGIONS"
awk '{print $0"\tEGII"}'       "$MOY_VS_EGII" >> "$MOY_VS_REGIONS"

# Step 4: Summary
echo ""
echo "[$(date)] Step 4: Alignment summary..."

echo ""
echo "=== Self alignment summary (excluding self-hits) ==="
echo "Format: query -> target | identity% | query_cov% | aln_len"
awk '$1 != $6 {
    identity = $10/$11 * 100
    qcov     = ($4-$3) / $2 * 100
    printf "%-60s -> %-60s | %6.1f%% id | %6.1f%% qcov | %d bp\n",
        $1, $6, identity, qcov, $11
}' "$SELF_PAF" | sort -t'|' -k2 -rn

echo ""
echo "=== MoY query vs each hit region ==="
awk '{
    identity = $10/$11 * 100
    qcov     = ($4-$3) / $2 * 100
    printf "Target: %-60s | %6.1f%% id | %6.1f%% qcov | %d bp aln | mapq=%s\n",
        $6, identity, qcov, $11, $12
}' "$MOY_VS_REGIONS" | sort -t'|' -k3 -rn

# Step 5: R summary plot
echo ""
echo "[$(date)] Step 5: Dot plot of self alignments..."

Rscript "${SLURM_SUBMIT_DIR:-$PWD}/02_scripts/05_moy_dotplot.R" "$OUT_DIR"

echo ""
echo "[$(date)] DONE"
echo "Outputs in: ${OUT_DIR}/"
echo "  moy_regions.fasta          - extracted genomic regions"
echo "  moy_regions_self.paf       - all-vs-all alignment"
echo "  moy_vs_regions.paf         - MoY query vs each region"
echo "  moy_alignment_dotplot.pdf  - identity dot plot"
