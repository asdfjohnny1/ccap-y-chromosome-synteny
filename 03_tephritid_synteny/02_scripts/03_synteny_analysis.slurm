#!/bin/bash
#SBATCH --job-name=03_tephritid_synteny
#SBATCH --output=logs/03_synteny_%j.out
#SBATCH --error=logs/03_synteny_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# 03_synteny_analysis.slurm
# Ribbon plot across the tephritid assemblies in GENOMES (minimap2 and NGenomeSyn,
# Li et al. 2023). Autosomes grey, X blue, Y orange.

set -euo pipefail

module load mamba
module load python/anaconda/2023.07/3.11.4
source activate  /path/to/your/envs/tephritid_synteny_env

GENOME_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes"
OUT_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/synteny"
mkdir -p "${OUT_DIR}/paf" "${OUT_DIR}/ngenomesyn" "${OUT_DIR}/plots"
LOG_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/logs"
mkdir -p "$LOG_DIR"

THREADS="${SLURM_CPUS_PER_TASK}"

# Order determines top-to-bottom layout. Each entry:
# "label|fasta_path|X_chr_pattern|Y_chr_pattern" (grep patterns against the
# FAI; leave empty if not known).
declare -a GENOMES=(
    "Ccap_2.1|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Ccapitata_GCF_000347755.3_Ccap2.1/ncbi_dataset/data/GCF_000347755.3/GCF_000347755.3_Ccap_2.1_genomic.fna||"
    "Ccap_EGII|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Ccapitata_GCA_905071925.1_EGII3.2.1/ncbi_dataset/data/GCA_905071925.1/GCA_905071925.1_EGII-3.2.1_genomic.fna||"
    "Ccap_Desc|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa||"
    "Bdorsalis_T2T|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Bdorsalis_T2T_GWHFHGK_2025/GWHFHGK00000000.fasta|GWHFHGK00000006|GWHFHGK00000008"
    "Bdorsalis|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Bdorsalis_GCF_023373825.1/ncbi_dataset/data/GCF_023373825.1/GCF_023373825.1_ASM2337382v1_genomic.fna||"
    "Boleae|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Boleae_GCF_042242935.1/ncbi_dataset/data/GCF_042242935.1/GCF_042242935.1_idBacOlea1_genomic.fna|NC_091541|NC_091542"
    "Cquilicii|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Cquilicii_Deschepper2024/Cquilicii_DDBJ_100Ngaps.fa||"
    "Zcucurbitae_NCBI|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Zcucurbitae_GCF_028554725.1/ncbi_dataset/data/GCF_028554725.1/GCF_028554725.1_idZeuCucr1.2_genomic.fna||"
    "Zcucurbitae_Desc|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Zcucurbitae_Deschepper2024/Zcucurbitae_DDBJ_100Ngaps.fa||"
    "Bzonata|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Bzonata_GCA_043005645.1/ncbi_dataset/data/GCA_043005645.1/GCA_043005645.1_Bz_01_genomic.fna||"
    "Blatifrons|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Blatifrons_GCF_001853355.1/ncbi_dataset/data/GCF_001853355.1/GCF_001853355.1_ASM185335v1_genomic.fna||"
    "Bcucurbitae|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Bcucurbitae_GCF_000806345.2/ncbi_dataset/data/GCF_000806345.2/GCF_000806345.2_ASM80634v2_genomic.fna||"
    "Aludens|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Aludens_GCF_028408465.1/ncbi_dataset/data/GCF_028408465.1/GCF_028408465.1_idAnaLude1.1_genomic.fna|NC_071503|NC_071504"
    "Aobliqua|$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Aobliqua_GCF_027943255.1/ncbi_dataset/data/GCF_027943255.1/GCF_027943255.1_idAnaObli1_1.0_genomic.fna||"
)

# Minimum scaffold length to include (reduces noise from tiny scaffolds)
MIN_SCAFFOLD_LEN=1000000   # 1 Mb

# Minimum alignment length for synteny links
MIN_ALIGN_LEN=50000        # 50 kb

# Step 1: Validate all FASTA files exist
echo "[$(date)] Step 1: Validating input files..."

VALID_GENOMES=()
for entry in "${GENOMES[@]}"; do
    IFS='|' read -r label fasta x_pat y_pat <<< "$entry"
    if [[ -f "$fasta" ]]; then
        echo "  [OK] ${label}: ${fasta}"
        VALID_GENOMES+=("${entry}")
    else
        # Try to find the FASTA in the directory
        FOUND=$(find "$(dirname "$fasta")" -name "*.fna" -o -name "*.fa" -o -name "*.fasta" \
            2>/dev/null | grep -v "_from_genomic" | head -1 || true)
        if [[ -n "$FOUND" ]]; then
            NEW_ENTRY="${label}|${FOUND}|${x_pat}|${y_pat}"
            VALID_GENOMES+=("${NEW_ENTRY}")
            echo "  [OK] ${label}: ${FOUND}"
        else
            echo "  [SKIP] ${label}: not found at ${fasta}"
        fi
    fi
done

N_VALID=${#VALID_GENOMES[@]}
echo "[INFO] ${N_VALID} valid assemblies"

if [[ $N_VALID -lt 2 ]]; then
    echo "ERROR: Need at least 2 assemblies - run 01_download_tephritid_genomes.sh first"
    exit 1
fi

# Step 2: Filter FASTAs to major scaffolds only
echo ""
echo "[$(date)] Step 2: Filtering to major scaffolds (>= ${MIN_SCAFFOLD_LEN} bp)..."

FILTERED_FASTAS=()
FILTERED_LABELS=()
FILTERED_X=()
FILTERED_Y=()

for entry in "${VALID_GENOMES[@]}"; do
    IFS='|' read -r label fasta x_pat y_pat <<< "$entry"

    FILTERED_FA="${OUT_DIR}/filtered/${label}_filtered.fa"
    mkdir -p "${OUT_DIR}/filtered"

    if [[ -f "$FILTERED_FA" && -s "$FILTERED_FA" ]]; then
        echo "  ${label}: filtered FASTA already exists"
    else
        # Index if needed
        [[ ! -f "${fasta}.fai" ]] && samtools faidx "$fasta"

        # Extract scaffolds above minimum length
        awk -v min="$MIN_SCAFFOLD_LEN" '$2 >= min {print $1}' "${fasta}.fai" \
        | while read -r scaf; do
            samtools faidx "$fasta" "$scaf"
        done > "$FILTERED_FA"

        samtools faidx "$FILTERED_FA"
        N=$(wc -l < "${FILTERED_FA}.fai")
        TOTAL=$(awk '{s+=$2} END{print s}' "${FILTERED_FA}.fai")
        echo "  ${label}: ${N} scaffolds, ${TOTAL} bp"
    fi

    FILTERED_FASTAS+=("$FILTERED_FA")
    FILTERED_LABELS+=("$label")
    FILTERED_X+=("$x_pat")
    FILTERED_Y+=("$y_pat")
done

# Step 3: Pairwise minimap2 alignments between adjacent species
echo ""
echo "[$(date)] Step 3: Pairwise minimap2 alignments..."

for ((i=0; i<${#FILTERED_FASTAS[@]}-1; i++)); do
    j=$((i+1))
    LABEL_A="${FILTERED_LABELS[$i]}"
    LABEL_B="${FILTERED_LABELS[$j]}"
    FA_A="${FILTERED_FASTAS[$i]}"
    FA_B="${FILTERED_FASTAS[$j]}"
    PAF="${OUT_DIR}/paf/${LABEL_A}_vs_${LABEL_B}.paf"

    echo "  ${LABEL_A} vs ${LABEL_B}..."

    if [[ -f "$PAF" && -s "$PAF" ]]; then
        echo "    Already exists: $(wc -l < $PAF) alignments"
    else
        minimap2 \
            -x asm5 \
            -t "$THREADS" \
            --secondary=no \
            "$FA_A" "$FA_B" \
            > "$PAF" \
            2>"${OUT_DIR}/paf/${LABEL_A}_vs_${LABEL_B}.log"
        echo "    Alignments: $(wc -l < $PAF)"
    fi
done

# Step 4: Build NGenomeSyn input files (.len per genome, .link per adjacent
# pair, .conf tying them together).
echo ""
echo "[$(date)] Step 4: Building NGenomeSyn input files..."

NGEN_DIR="${OUT_DIR}/ngenomesyn"
mkdir -p "$NGEN_DIR"

# Build one .len file per genome with chromosome colours embedded
for ((i=0; i<${#FILTERED_FASTAS[@]}; i++)); do
    LABEL="${FILTERED_LABELS[$i]}"
    FA="${FILTERED_FASTAS[$i]}"
    X_PAT="${FILTERED_X[$i]}"
    Y_PAT="${FILTERED_Y[$i]}"
    LEN_FILE="${NGEN_DIR}/${LABEL}.len"

    > "$LEN_FILE"
    while read -r scaf length _rest; do
        if [[ -n "$Y_PAT" ]] && echo "$scaf" | grep -q "$Y_PAT"; then
            echo -e "${scaf}\t1\t${length}\tfill=#E69F00"   # orange = Y
        elif [[ -n "$X_PAT" ]] && echo "$scaf" | grep -q "$X_PAT"; then
            echo -e "${scaf}\t1\t${length}\tfill=#56B4E9"   # blue = X
        else
            echo -e "${scaf}\t1\t${length}\tfill=#AAAAAA"   # grey = autosomal
        fi
    done < "${FA}.fai" >> "$LEN_FILE"
    echo "  ${LABEL}.len: $(wc -l < $LEN_FILE) chromosomes"
done

# Build one .link file per adjacent pair
for ((i=0; i<${#FILTERED_FASTAS[@]}-1; i++)); do
    j=$((i+1))
    LABEL_A="${FILTERED_LABELS[$i]}"
    LABEL_B="${FILTERED_LABELS[$j]}"
    PAF="${OUT_DIR}/paf/${LABEL_A}_vs_${LABEL_B}.paf"
    LINK_FILE="${NGEN_DIR}/${LABEL_A}_vs_${LABEL_B}.link"

    # PAF: qname qlen qstart qend strand tname tlen tstart tend
    # NGenomeSyn link: chrA startA endA chrB startB endB
    awk -v minlen="$MIN_ALIGN_LEN" \
    'BEGIN{OFS="\t"}
     {
       alen = ($9 > $8) ? $9-$8 : $8-$9
       if (alen >= minlen)
           print $6, $8, $9, $1, $3, $4
     }' "$PAF" > "$LINK_FILE"
    echo "  ${LABEL_A}_vs_${LABEL_B}.link: $(wc -l < $LINK_FILE) links"
done

# Step 5: Build NGenomeSyn configuration file
echo ""
echo "[$(date)] Step 5: Building NGenomeSyn configuration file..."

CONF_FILE="${NGEN_DIR}/ngenomesyn.conf"
> "$CONF_FILE"

# Global section
cat >> "$CONF_FILE" << 'CONFHDR'
SetParaFor = global
CONFHDR

# Add each genome
for ((i=0; i<${#FILTERED_FASTAS[@]}; i++)); do
    LABEL="${FILTERED_LABELS[$i]}"
    N=$((i+1))
    echo "GenomeInfoFile${N}=${NGEN_DIR}/${LABEL}.len" >> "$CONF_FILE"
done

# Add each link file
LINK_IDX=1
for ((i=0; i<${#FILTERED_FASTAS[@]}-1; i++)); do
    j=$((i+1))
    LABEL_A="${FILTERED_LABELS[$i]}"
    LABEL_B="${FILTERED_LABELS[$j]}"
    A=$((i+1)); B=$((j+1))
    echo "LinkFileRef${A}VsRef${B}=${NGEN_DIR}/${LABEL_A}_vs_${LABEL_B}.link" >> "$CONF_FILE"
    LINK_IDX=$((LINK_IDX+1))
done

# Genome display settings - show names, scale chromosomes
for ((i=0; i<${#FILTERED_FASTAS[@]}; i++)); do
    N=$((i+1))
    LABEL="${FILTERED_LABELS[$i]}"
    cat >> "$CONF_FILE" << CONF
SetParaFor = Genome${N}
ChrNameShow=0
GenomeName=${LABEL}
GenomeNameColor=black
ChrWidth=15
ChrSpacing=5
CONF
done

# Link display settings
for ((i=0; i<${#FILTERED_FASTAS[@]}-1; i++)); do
    N=$((i+1))
    cat >> "$CONF_FILE" << CONF
SetParaFor = Link${N}
fill-opacity=0.5
CONF
done

echo "  Config file: ${CONF_FILE}"
echo "  Contents:"
cat "$CONF_FILE"

# Step 6: Run NGenomeSyn v1.43 (configuration file, not flags; output is SVG).
echo ""
echo "[$(date)] Step 6: Generating ribbon plot with NGenomeSyn..."

NGENOMESYN="$PROJECT_ROOT/Applications/NGenomeSyn/bin/NGenomeSyn"
CONF_FILE="${OUT_DIR}/ngenomesyn/ngenomesyn.conf"
SVG_OUT="${OUT_DIR}/plots/tephritid_synteny"

if [[ ! -x "$NGENOMESYN" ]]; then
    echo "[ERROR] NGenomeSyn not found or not executable: $NGENOMESYN" >&2
    echo "        This is installed by 00_setup_environments.sh - run that first." >&2
    exit 1
fi

"${NGENOMESYN}" \
    -InConf "${CONF_FILE}" \
    -OutPut "${SVG_OUT}" \
    2>&1 | tee "${OUT_DIR}/plots/ngenomesyn.log"

if [[ -f "${SVG_OUT}.svg" ]]; then
    echo "[OK] SVG: ${SVG_OUT}.svg"

    # Post-process SVG: scale to fit screen, apply Okabe-Ito ribbon colours, add legend
    python3 << PYEOF
import re

svg_in  = "${SVG_OUT}.svg"
svg_out = "${SVG_OUT}_final.svg"

svg = open(svg_in).read()

# Okabe-Ito palette for ribbons (8 colours)
OI = [
    (0,   114, 178),   # blue
    (230, 159,   0),   # orange
    (0,   158, 115),   # green
    (86,  180, 233),   # sky blue
    (213,  94,   0),   # vermillion
    (204, 121, 167),   # pink
    (240, 228,  66),   # yellow
    (0,     0,   0),   # black
]

# Collect unique ribbon colours in order of appearance
seen, seen_set = [], set()
for m in re.finditer(r'fill: rgb\(([^)]+)\)', svg):
    c = m.group(1).strip()
    if c not in seen_set:
        seen.append(c)
        seen_set.add(c)

# Map old colours to OI
colour_map = {old: f"{OI[i % len(OI)][0]},{OI[i % len(OI)][1]},{OI[i % len(OI)][2]}"
              for i, old in enumerate(seen)}

# Apply colour replacements
for old, new in colour_map.items():
    svg = svg.replace(f"fill: rgb({old})", f"fill: rgb({new})")
    svg = svg.replace(f"stroke: rgb({old})", f"stroke: rgb({new})")

# Get original dimensions
m = re.search(r'<svg height="(\d+)" width="(\d+)"', svg)
orig_h, orig_w = (int(m.group(1)), int(m.group(2))) if m else (2630, 1420)

# Scale to 900px height, preserving aspect ratio via viewBox
new_h = 900
new_w = int(orig_w * new_h / orig_h)
svg = svg.replace(
    f'<svg height="{orig_h}" width="{orig_w}"',
    f'<svg height="{new_h}" width="{new_w}" viewBox="0 0 {orig_w} {orig_h}"',
    1
)

# Add legend in original coordinate space (bottom right)
lx, ly = orig_w - 280, orig_h - 140
legend_items = [
    ("#AAAAAA", "Autosomal / unclassified"),
    ("#56B4E9", "X chromosome"),
    ("#E69F00", "Y chromosome"),
]
legend = '\n\t<!-- Legend -->\n'
legend += f'\t<rect x="{lx-10}" y="{ly-28}" width="270" height="125" fill="white" stroke="#CCCCCC" stroke-width="1" rx="4"/>\n'
legend += f'\t<text x="{lx}" y="{ly-10}" font-family="Arial" font-size="14" font-weight="bold" fill="black">Chromosome type</text>\n'
for i, (col, lbl) in enumerate(legend_items):
    y = ly + 12 + i * 30
    legend += f'\t<rect x="{lx}" y="{y}" width="20" height="16" fill="{col}" stroke="#888" stroke-width="0.5"/>\n'
    legend += f'\t<text x="{lx+28}" y="{y+13}" font-family="Arial" font-size="13" fill="black">{lbl}</text>\n'

svg = svg.replace('</svg>', legend + '</svg>', 1)

with open(svg_out, 'w') as f:
    f.write(svg)

print(f"[OK] Final SVG: {svg_out}")
print(f"     Scaled: {orig_w}x{orig_h} -> {new_w}x{new_h}px")
print(f"     {len(colour_map)} ribbon colours replaced with Okabe-Ito palette")
PYEOF

    if command -v inkscape &>/dev/null; then
        inkscape --export-type=pdf \
            --export-filename="${SVG_OUT}_final.pdf" \
            "${SVG_OUT}_final.svg" 2>/dev/null && \
            echo "[OK] PDF: ${SVG_OUT}_final.pdf"
    fi
else
    echo "[WARNING] No SVG found - check ${OUT_DIR}/plots/ngenomesyn.log"
fi

echo ""
echo "[$(date)] DONE"
echo ""
echo "Key outputs:"
echo "  Pairwise PAF:   ${OUT_DIR}/paf/"
echo "  NGenomeSyn:     ${OUT_DIR}/ngenomesyn/"
echo "  Plot:           ${OUT_DIR}/plots/tephritid_synteny_final.svg (and .pdf if inkscape is available)"
echo ""
echo "Chromosome colours in plot:"
echo "  Grey   = autosomal / unclassified"
echo "  Blue   = X chromosome (B. oleae NC_091541.1, A. ludens NC_071503.1)"
echo "  Orange = Y chromosome (B. dorsalis T2T GWHFHGK00000008.1, B. oleae NC_091542.1, A. ludens NC_071504.1)"
