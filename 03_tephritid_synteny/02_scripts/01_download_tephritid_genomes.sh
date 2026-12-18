#!/usr/bin/env bash


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

module load mamba
module load python/anaconda/2023.07/3.11.4
source activate  /path/to/your/envs/tephritid_synteny_env
set -euo pipefail

# 01_download_tephritid_genomes.sh
# Downloads tephritid assemblies from NCBI, Zenodo and CNCB, and D. melanogaster
# as the Muller-element reference. Needs internet access. The B. correcta and
# A. fraterculus accessions are unconfirmed.

OUTDIR="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes"
mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

# Helper: download from NCBI datasets
download_ncbi () {
    local ACCESSION="$1"
    local DIRNAME="$2"
    local DESC="$3"
    # Optional 4th arg: extra --include values (e.g. "protein"), appended to
    # the default set below.
    local EXTRA_INCLUDE="${4:-}"
    local INCLUDE="genome,gff3,seq-report"
    [[ -n "${EXTRA_INCLUDE}" ]] && INCLUDE="${INCLUDE},${EXTRA_INCLUDE}"

    echo ""
    echo "--- ${DESC} (${ACCESSION}) ---"
    mkdir -p "${DIRNAME}"
    cd "${DIRNAME}"

    if [[ -f "downloaded.flag" ]]; then
        echo "  Already downloaded"
        cd "${OUTDIR}"
        return 0
    fi

    if datasets download genome accession "${ACCESSION}" \
        --include "${INCLUDE}" \
        --filename "${ACCESSION}.zip" 2>&1 | tail -3; then
        unzip -o "${ACCESSION}.zip" -d . && rm "${ACCESSION}.zip"
        touch "downloaded.flag"
        JSONL=$(find . -name "sequence_report.jsonl" 2>/dev/null | head -1 || true)
        if [[ -f "$JSONL" ]]; then
            python3 << PYEOF
import json
with open("${JSONL}") as f:
    assembled = [(r.get('refseqAccession', r.get('genbankAccession','?')),
                  r.get('sequenceName','?'),
                  r.get('length',0),
                  r.get('role','?'))
                 for line in f
                 for r in [json.loads(line)]
                 if r.get('role') == 'assembled-molecule']
print(f"  {len(assembled)} assembled sequences")
for acc, name, length, role in assembled[:8]:
    print(f"    {acc}  {name}  {length:,} bp")
if len(assembled) > 8:
    print(f"    ... and {len(assembled)-8} more")
PYEOF
        fi
    else
        echo "  WARNING: Download failed for ${ACCESSION} - skipping"
    fi
    cd "${OUTDIR}"
}

# Helper: download single file from URL
download_file () {
    local URL="$1"
    local OUTFILE="$2"
    if [[ ! -s "${OUTFILE}" ]]; then
        wget -c "${URL}" -O "${OUTFILE}" 2>&1 | tail -1
        [[ "${OUTFILE}" == *.fa || "${OUTFILE}" == *.fasta || "${OUTFILE}" == *.fna ]] && \
            samtools faidx "${OUTFILE}" 2>/dev/null || true
    else
        echo "  Already exists: ${OUTFILE}"
    fi
}

# CERATITIS
echo ""
echo "========================================"
echo " Ceratitis"
echo "========================================"

download_ncbi "GCF_000347755.3" \
    "Ccapitata_GCF_000347755.3_Ccap2.1" \
    "C. capitata Ccap2.1 (Papanicolaou et al. 2016)"

download_ncbi "GCA_905071925.1" \
    "Ccapitata_GCA_905071925.1_EGII3.2.1" \
    "C. capitata EGII-3.2.1 long-read"

echo ""
echo "--- C. capitata Deschepper et al. 2024 ---"
mkdir -p "Ccapitata_Deschepper2024"
cd "Ccapitata_Deschepper2024"
download_file "https://zenodo.org/records/13928607/files/Ccapitata_DDBJ_100Ngaps.fa" \
    "Ccapitata_DDBJ_100Ngaps.fa"
download_file "https://zenodo.org/records/13928607/files/Ccapitata_DDBJ_100Ngaps.gff" \
    "Ccapitata_DDBJ_100Ngaps.gff"
cd "${OUTDIR}"

echo ""
echo "--- C. quilicii Deschepper et al. 2024 ---"
mkdir -p "Cquilicii_Deschepper2024"
cd "Cquilicii_Deschepper2024"
download_file "https://zenodo.org/records/13928607/files/Cquilicii_DDBJ_100Ngaps.fa" \
    "Cquilicii_DDBJ_100Ngaps.fa"
download_file "https://zenodo.org/records/13928607/files/Cquilicii_DDBJ_100Ngaps.gff" \
    "Cquilicii_DDBJ_100Ngaps.gff"
cd "${OUTDIR}"

# ZEUGODACUS / BACTROCERA
echo ""
echo "========================================"
echo " Zeugodacus / Bactrocera"
echo "========================================"

download_ncbi "GCF_028554725.1" \
    "Zcucurbitae_GCF_028554725.1" \
    "Z. cucurbitae chromosome-level (NCBI)"

echo ""
echo "--- Z. cucurbitae Deschepper et al. 2024 ---"
mkdir -p "Zcucurbitae_Deschepper2024"
cd "Zcucurbitae_Deschepper2024"
download_file "https://zenodo.org/records/13928607/files/Zcucurbitae_DDBJ_100Ngaps.fa" \
    "Zcucurbitae_DDBJ_100Ngaps.fa"
download_file "https://zenodo.org/records/13928607/files/Zcucurbitae_DDBJ_100Ngaps.gff" \
    "Zcucurbitae_DDBJ_100Ngaps.gff"
cd "${OUTDIR}"

download_ncbi "GCF_023373825.1" \
    "Bdorsalis_GCF_023373825.1" \
    "B. dorsalis Jiang et al. 2022 (no Y)"

echo ""
echo "--- B. dorsalis T2T (Wu et al. 2025, X+Y) ---"
echo "    CNCB: GWHFHGK00000000.1"
mkdir -p "Bdorsalis_T2T_GWHFHGK_2025"
cd "Bdorsalis_T2T_GWHFHGK_2025"
if [[ ! -f "GWHFHGK00000000.fasta" ]]; then
    wget -c \
        "https://download.cncb.ac.cn/gwh/Animals/Bactrocera_dorsalis_Bdo_T2T_GWHFHGK00000000.1/GWHFHGK00000000.1.genome.fasta.gz" \
        -O GWHFHGK00000000.fasta.gz
    gunzip GWHFHGK00000000.fasta.gz
    samtools faidx GWHFHGK00000000.fasta
    wget -c \
        "https://download.cncb.ac.cn/gwh/Animals/Bactrocera_dorsalis_Bdo_T2T_GWHFHGK00000000.1/GWHFHGK00000000.1.gff.gz" \
        -O GWHFHGK00000000.gff.gz 2>/dev/null \
        && gunzip GWHFHGK00000000.gff.gz || echo "  GFF not available from CNCB"
    echo "  Y: GWHFHGK00000008.1 (7.18 Mb)"
else
    echo "  Already exists"
fi
cd "${OUTDIR}"

download_ncbi "GCF_042242935.1" \
    "Boleae_GCF_042242935.1" \
    "B. oleae Hansen et al. 2026 (X+Y)"

download_ncbi "GCA_043005645.1" \
    "Bzonata_GCA_043005645.1" \
    "B. zonata Deschepper et al. 2024"

download_ncbi "GCF_016617805.1" \
    "Btryoni_GCF_016617805.1" \
    "B. tryoni Gilchrist et al. 2014"

download_ncbi "GCF_000806345.2" \
    "Bcucurbitae_GCF_000806345.2" \
    "B. cucurbitae Sim & Geib 2017"

download_ncbi "GCF_001853355.1" \
    "Blatifrons_GCF_001853355.1" \
    "B. latifrons USDA-ARS"

# B. correcta - accession unconfirmed, attempt download
download_ncbi "GCF_032628855.1" \
    "Bcorrecta_GCF_032628855.1" \
    "B. correcta Guo et al. 2023 (accession unconfirmed)" || \
    echo "  Skipping B. correcta - verify accession at NCBI"

# ANASTREPHA
echo ""
echo "========================================"
echo " Anastrepha"
echo "========================================"

download_ncbi "GCF_028408465.1" \
    "Aludens_GCF_028408465.1" \
    "A. ludens Congrains et al. 2024 (X+Y annotated)"

download_ncbi "GCF_027943255.1" \
    "Aobliqua_GCF_027943255.1" \
    "A. obliqua Sim et al. 2024 (X identified)"

# A. fraterculus - accession unconfirmed, attempt download
download_ncbi "GCF_037036145.1" \
    "Afraterculus_GCF_037036145.1" \
    "A. fraterculus Rivarola et al. 2025 (accession unconfirmed)" || \
    echo "  Skipping A. fraterculus - verify accession at NCBI"

# RHAGOLETIS
echo ""
echo "========================================"
echo " Rhagoletis"
echo "========================================"

download_ncbi "GCF_001687245.2" \
    "Rzephyria_GCF_001687245.2" \
    "R. zephyria"

# D. melanogaster outgroup for Muller-element labels (includes the protein FASTA)
echo ""
echo "========================================"
echo " Outgroup (Muller element reference)"
echo "========================================"

download_ncbi "GCF_000001215.4" \
    "Dmelanogaster_GCF_000001215.4" \
    "D. melanogaster (release 6, dm6) -- Muller element A-F reference" \
    "protein"

# Index and summarise
echo ""
echo "========================================"
echo " Indexing all FASTAs..."
echo "========================================"
find "${OUTDIR}" -type f \( -name "*.fa" -o -name "*.fna" -o -name "*.fasta" \) \
    ! -name "*_from_genomic*" \
| while read -r fa; do
    [[ ! -f "${fa}.fai" ]] && samtools faidx "$fa" 2>/dev/null || true
done

echo ""
echo "========================================"
echo " Summary"
echo "========================================"
find "${OUTDIR}" -type f \( -name "*.fa" -o -name "*.fna" -o -name "*.fasta" \) \
    ! -name "*_from_genomic*" \
| sort \
| while read -r fa; do
    FAI="${fa}.fai"
    if [[ -f "$FAI" ]]; then
        TOTAL=$(awk '{s+=$2} END{print s}' "$FAI")
        NSEQ=$(wc -l < "$FAI")
        DIRNAME=$(basename "$(dirname "$fa")")
        printf "  %-55s %d bp (%d seqs)\n" "${DIRNAME}" "${TOTAL}" "${NSEQ}"
    fi
done

echo ""
echo "Confirmed sex chromosome annotations:"
echo "  B. dorsalis T2T - GWHFHGK00000008.1 = Y (7.18 Mb)"
echo "  B. oleae        - NC_091541.1 = X, NC_091542.1 = Y (6.03 Mb)"
echo "  A. ludens       - NC_071503.1 = X, NC_071504.1 = Y"
echo ""
