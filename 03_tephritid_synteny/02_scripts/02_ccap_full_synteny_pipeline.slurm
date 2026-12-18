#!/bin/bash
#SBATCH --job-name=02_ccap_synteny_full
#SBATCH --output=logs/slurm/02_ccap_synteny_full_%j.out
#SBATCH --error=logs/slurm/02_ccap_synteny_full_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# 02_ccap_full_synteny_pipeline.slurm
# Part 1 sources C. capitata marker genes, maps them to three assemblies
# (Ccap_2.1, EGII-3.2.1, Deschepper 2024) and draws a marker ideogram.
# Part 2 aligns the assemblies pairwise and draws a ribbon plot with the markers.
# Chromosome 1 is the X/Y pair; chromosomes 2-6 are autosomes.
# Marker tiers: A direct accession, A-coord GeneID and coordinate, B unverified
# NCBI search hit. Citation tags are listed in REFERENCES.md.
# Inputs: genome FASTAs, RagTag output, known_Y_sequences.fasta, NCBI access.
# Outputs: chromosome_markers/ and ccap_synteny/

module load mamba
module load python/anaconda/2023.07/3.11.4
module load R
module load gcc
source activate /path/to/your/envs/tephritid_synteny_env
set -euo pipefail

THREADS="${SLURM_CPUS_PER_TASK}"
GENOME_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes"

# Three Ccap genome assemblies - defined once, used by both parts
CCAP21="${GENOME_DIR}/Ccapitata_GCF_000347755.3_Ccap2.1/ncbi_dataset/data/GCF_000347755.3/GCF_000347755.3_Ccap_2.1_genomic.fna"
EGII="${GENOME_DIR}/Ccapitata_GCA_905071925.1_EGII3.2.1/ncbi_dataset/data/GCA_905071925.1/GCA_905071925.1_EGII-3.2.1_genomic.fna"
DESC="${GENOME_DIR}/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa"


# PART 1 - chromosome marker sourcing + per-genome mapping

MARKER_OUT_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/chromosome_markers"

mkdir -p "${MARKER_OUT_DIR}/sequences" "${MARKER_OUT_DIR}/mapping" "${MARKER_OUT_DIR}/logs"

PROVISIONAL_MANIFEST="${MARKER_OUT_DIR}/sequences/PROVISIONAL_MARKERS.txt"
> "$PROVISIONAL_MANIFEST"

# Step 1a: TIER A - direct GenBank accession downloads
# Format: accession|gene|chr|colour
echo "[$(date)] PART 1 / Step 1a: Tier A - direct accession downloads..."

declare -a TIER_A=(
    "Y15373.1|CtxA2|Chr1_X|#56B4E9"
    "Y15374.1|CtxC1|Chr1_X|#56B4E9"
    "Y15375.1|CtxC2_CtxD|Chr1_X|#56B4E9"
    "L34403|ctxA_orig|Chr1_X|#56B4E9"
    "L76300|ctxC_orig|Chr1_X|#56B4E9"
    "X51342|Ccs36|Chr5|#0072B2"
    "MK330842|MoY|ChrY|#E69F00"
    "NM_001279408.1|Cctra2|unconfirmed|#999999"
    "FJ480224.1|Ccace2|unconfirmed|#999999"
    "Y08911|S15|Chr6|#D55E00"
    "Y08912|S16|Chr6|#D55E00"
    "Y08913|S18|Chr6|#D55E00"
    "Y08914|S19|Chr6|#D55E00"
)

for entry in "${TIER_A[@]}"; do
    IFS='|' read -r acc gene chr colour <<< "$entry"
    OUTFA="${MARKER_OUT_DIR}/sequences/${gene}.fasta"

    # Done only if the file holds sequence, not just a header line
    if [[ -f "$OUTFA" ]] && [[ -n "$(grep -v '^>' "$OUTFA" 2>/dev/null | tr -d '[:space:]')" ]]; then
        echo "  [SKIP] ${gene} (${acc}) already downloaded"
        continue
    fi

    echo "  Downloading ${gene} (${acc})..."
    for attempt in 1 2 3; do
        curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${acc}&rettype=fasta&retmode=text" \
            > "$OUTFA"
        [[ -n "$(grep -v '^>' "$OUTFA" 2>/dev/null | tr -d '[:space:]')" ]] && break
        echo "    [RETRY ${attempt}/3] No sequence content in response for ${acc}"
        sleep 2
    done

    if [[ -n "$(grep -v '^>' "$OUTFA" 2>/dev/null | tr -d '[:space:]')" ]]; then
        sed -i "1s/.*/>${gene} ${acc} ${chr}-linked/" "$OUTFA"
        echo "    [OK] $(grep -c '^>' "$OUTFA") sequences, $(wc -c < "$OUTFA") bytes"
    else
        echo "    [WARNING] Download failed for ${acc} after 3 attempts - check network access"
        rm -f "$OUTFA"
    fi
done

# Tier A-coord: markers extracted from Ccap_2.1 by GeneID coordinate
echo ""
echo "[$(date)] PART 1 / Step 1b: Tier A-coord - direct coordinate extraction (35 genes + 1 whole-scaffold)..."
samtools faidx "$CCAP21"

# tsl (temperature-sensitive lethal) = LysRS (GeneID 101451416) -- Aumann2025. Right arm, t.c.59B-61C = s.g.77A/B. Causative SNP H516Y.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_LysRS.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376419.1:531944-534818" \
        | sed "1s/.*/\>tsl_LysRS GeneID:101451416 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_LysRS.fasta"
    echo "  [OK] tsl_LysRS extracted"
fi

# wp (white pupae), GeneID 101451947 (Davydova2026)
if [[ ! -f "${MARKER_OUT_DIR}/sequences/wp.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376417.1:233383-254250" \
        | sed "1s/.*/\>wp GeneID:101451947 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/wp.fasta"
    echo "  [OK] wp extracted"
fi

# white, GeneID 101458180 (Meccariello2024)
if [[ ! -f "${MARKER_OUT_DIR}/sequences/white.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376314.1:276303-288572" \
        | sed "1s/.*/\>white GeneID:101458180 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/white.fasta"
    echo "  [OK] white extracted"
fi

# Pgd (6-phosphogluconate dehydrogenase) (GeneID 101451876) -- Scott1993 (band 5L/68B) + GeneID recovered post-hoc.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Pgd.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376293.1:2885846-2890317" \
        | sed "1s/.*/\>Pgd GeneID:101451876 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Pgd.fasta"
    echo "  [OK] Pgd extracted"
fi

# Zw (G6PD), GeneID 101453374 (Scott1993)
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Zw.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376340.1:355320-366580" \
        | sed "1s/.*/\>Zw GeneID:101453374 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Zw.fasta"
    echo "  [OK] Zw extracted"
fi

# Sxl, GeneID 101454489 (GariouPapalexiou2002)
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Sxl.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376340.1:727961-782842" \
        | sed "1s/.*/\>Sxl GeneID:101454489 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Sxl.fasta"
    echo "  [OK] Sxl extracted"
fi

# Ccdor (deep orange, Vps18), GeneID 101455883 (Sollazzo2024); not LOC101455833
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Ccdor.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376419.1:1314115-1317691" \
        | sed "1s/.*/\>Ccdor GeneID:101455883 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Ccdor.fasta"
    echo "  [OK] Ccdor extracted"
fi

# Cctra (transformer), GeneID 101456163, chromosome 6 (Meccariello2024)
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Cctra.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378561.1:3732265-3735505" \
        | sed "1s/.*/\>Cctra GeneID:101456163 Chr6-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Cctra.fasta"
    echo "  [OK] Cctra extracted"
fi

# Ccdsx (doublesex, DsxM isoform), GeneID 101461992 (Saccone2008); no chromosome stated
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Ccdsx.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376261.1:1548052-1674139" \
        | sed "1s/.*/\>Ccdsx GeneID:101461992 unconfirmed-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Ccdsx.fasta"
    echo "  [OK] Ccdsx extracted"
fi

# nanos, GeneID 101451248 (Meccariello2024); no chromosome stated
if [[ ! -f "${MARKER_OUT_DIR}/sequences/nanos.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376403.1:145652-151401" \
        | sed "1s/.*/\>nanos GeneID:101451248 unconfirmed-linked/" \
        > "${MARKER_OUT_DIR}/sequences/nanos.fasta"
    echo "  [OK] nanos extracted"
fi

# vasa (germline determinant) (GeneID 101456741) -- Meccariello2024. Chromosome not stated.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/vasa.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376383.1:197450-223994" \
        | sed "1s/.*/\>vasa GeneID:101456741 unconfirmed-linked/" \
        > "${MARKER_OUT_DIR}/sequences/vasa.fasta"
    echo "  [OK] vasa extracted"
fi

# zpg (germline determinant) (GeneID 101449162) -- Meccariello2024. Chromosome not stated.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/zpg.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376375.1:2138040-2139704" \
        | sed "1s/.*/\>zpg GeneID:101449162 unconfirmed-linked/" \
        > "${MARKER_OUT_DIR}/sequences/zpg.fasta"
    echo "  [OK] zpg extracted"
fi

# Ccper (period), GeneID 101453268 (Mazzotta2005); no chromosome stated
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Ccper.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376293.1:3120947-3144756" \
        | sed "1s/.*/\>Ccper GeneID:101453268 unconfirmed-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Ccper.fasta"
    echo "  [OK] Ccper extracted"
fi

# Ccace2 by GeneID coordinate, a position check against accession FJ480224.1
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Ccace2_coord.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376295.1:691974-872514" \
        | sed "1s/.*/\>Ccace2_coord GeneID:101457905 unconfirmed-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Ccace2_coord.fasta"
    echo "  [OK] Ccace2_coord extracted"
fi

# peroxiredoxin 1 (LOC101452328), Sollazzo2023 in situ band 5R/78C
if [[ ! -f "${MARKER_OUT_DIR}/sequences/peroxiredoxin1.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376419.1:887082-891626" \
        | sed "1s/.*/\>peroxiredoxin1 GeneID:101452328 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/peroxiredoxin1.fasta"
    echo "  [OK] peroxiredoxin1 extracted"
fi

# slipper ortholog (LOC101460262), Sollazzo2023. In Ccap_2.1 it and several other
# tsl-region candidates lie on scaffolds other than that of tsl.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/slipper.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376264.1:1548577-1562462" \
        | sed "1s/.*/\>slipper GeneID:101460262 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/slipper.fasta"
    echo "  [OK] slipper extracted"
fi

# LOC101458763 (tsl-region candidate, Sollazzo2023, ISH-confirmed); not on the tsl scaffold
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101458763.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378534.1:371002-554113" \
        | sed "1s/.*/\>tsl_cand_LOC101458763 GeneID:101458763 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101458763.fasta"
    echo "  [OK] tsl_cand_LOC101458763 extracted"
fi

# LOC101458006 (tsl-region candidate, Sollazzo2023, ISH-confirmed); not on the tsl scaffold
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101458006.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378582.1:996328-1007242" \
        | sed "1s/.*/\>tsl_cand_LOC101458006 GeneID:101458006 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101458006.fasta"
    echo "  [OK] tsl_cand_LOC101458006 extracted"
fi

# LOC101461787 (tsl-region candidate, Sollazzo2023, ISH-confirmed); not on the tsl scaffold
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101461787.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376401.1:239053-242035" \
        | sed "1s/.*/\>tsl_cand_LOC101461787 GeneID:101461787 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101461787.fasta"
    echo "  [OK] tsl_cand_LOC101461787 extracted"
fi

# LOC101455536 (tsl-region candidate, Sollazzo2023, ISH-confirmed); on the tsl scaffold
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101455536.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376419.1:1295940-1311753" \
        | sed "1s/.*/\>tsl_cand_LOC101455536 GeneID:101455536 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101455536.fasta"
    echo "  [OK] tsl_cand_LOC101455536 extracted"
fi

# LOC101463496 (tsl-region candidate, Sollazzo2023, ISH-confirmed); not on the tsl scaffold
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101463496.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378574.1:687618-700859" \
        | sed "1s/.*/\>tsl_cand_LOC101463496 GeneID:101463496 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101463496.fasta"
    echo "  [OK] tsl_cand_LOC101463496 extracted"
fi

# LOC101450909 (tsl-region candidate, Sollazzo2023, ISH-confirmed); not on the tsl scaffold
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101450909.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378534.1:2885-14649" \
        | sed "1s/.*/\>tsl_cand_LOC101450909 GeneID:101450909 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101450909.fasta"
    echo "  [OK] tsl_cand_LOC101450909 extracted"
fi

# LOC101457538 (tsl-region candidate, Sollazzo2023, ISH-confirmed) -- same scaffold as Zw/Sxl.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101457538.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376340.1:88685-93630" \
        | sed "1s/.*/\>tsl_cand_LOC101457538 GeneID:101457538 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101457538.fasta"
    echo "  [OK] tsl_cand_LOC101457538 extracted"
fi

# LOC101451089 (tsl-region candidate, Sollazzo2023, ISH-confirmed); not on the tsl scaffold
if [[ ! -f "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101451089.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378534.1:56281-57695" \
        | sed "1s/.*/\>tsl_cand_LOC101451089 GeneID:101451089 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/tsl_cand_LOC101451089.fasta"
    echo "  [OK] tsl_cand_LOC101451089 extracted"
fi

# pis ortholog (LOC101448597), Sollazzo2023: orthology only, no in situ support
if [[ ! -f "${MARKER_OUT_DIR}/sequences/pis.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378574.1:685157-687344" \
        | sed "1s/.*/\>pis GeneID:101448597 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/pis.fasta"
    echo "  [OK] pis extracted"
fi

# wds / "will die slowly" ortholog (LOC105664430) -- Sollazzo2023, orthology/text-mining only.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/wds.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378534.1:127350-129012" \
        | sed "1s/.*/\>wds GeneID:105664430 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/wds.fasta"
    echo "  [OK] wds extracted"
fi

# sbr / nuclear RNA export factor 1 ortholog (LOC101458215) -- Sollazzo2023, orthology/text-mining only.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/sbr.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378534.1:230559-257646" \
        | sed "1s/.*/\>sbr GeneID:101458215 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/sbr.fasta"
    echo "  [OK] sbr extracted"
fi

# LOC101455833: Nup214 in RefSeq, vacuolar-protein-sorting-related in Sollazzo2024;
# distinct from Ccdor
if [[ ! -f "${MARKER_OUT_DIR}/sequences/LOC101455833.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378542.1:3365401-3372108" \
        | sed "1s/.*/\>LOC101455833 GeneID:101455833 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/LOC101455833.fasta"
    echo "  [OK] LOC101455833 extracted"
fi

# Adh1, Adh2 and Gld are not fetched: their GeneIDs map to ScaffoldCc_2, not Chr2

# Hsp70 (heat shock protein 70) (GeneID 101450095) -- GariouPapalexiou2002 (band 3L/24C), independently
# cross-checked by Drosopoulou2017; GeneID/coordinate found via NCBI db=gene symbol search.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Hsp70.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376475.1:195567-197888" \
        | sed "1s/.*/\>Hsp70 GeneID:101450095 Chr3-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Hsp70.fasta"
    echo "  [OK] Hsp70 extracted"
fi

# Sod2 (superoxide dismutase 2) (GeneID 101455598) -- GariouPapalexiou2002 (band 4L/42B) for the chromosome;
# GeneID/coordinate found via NCBI db=gene symbol search, clean unambiguous symbol match.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Sod2.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378583.1:3608026-3609360" \
        | sed "1s/.*/\>Sod2 GeneID:101455598 Chr4-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Sod2.fasta"
    echo "  [OK] Sod2 extracted"
fi

# rb (ruby eye) (GeneID 101448367) -- Kerremans1994 (t.c. map 46A-50A, a DIFFERENT, non-interconvertible band
# system from s.g. bands used elsewhere). GeneID found via NCBI db=gene symbol search -- official symbol 'rb',
# alias Ap3b2, matching the known cross-dipteran identity of 'ruby' as an AP-3 complex subunit.
if [[ ! -f "${MARKER_OUT_DIR}/sequences/rb.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019376419.1:309273-314308" \
        | sed "1s/.*/\>rb GeneID:101448367 Chr5-linked/" \
        > "${MARKER_OUT_DIR}/sequences/rb.fasta"
    echo "  [OK] rb extracted"
fi

# Sod1, GeneID 101451855 (GariouPapalexiou2002)
if [[ ! -f "${MARKER_OUT_DIR}/sequences/Sod1.fasta" ]]; then
    samtools faidx "$CCAP21" "NW_019378585.1:8650567-8652092" \
        | sed "1s/.*/\>Sod1 GeneID:101451855 Chr6-linked/" \
        > "${MARKER_OUT_DIR}/sequences/Sod1.fasta"
    echo "  [OK] Sod1 extracted"
fi

# RHG cluster (hid, grim, reaper, sickle), Papanicolaou2016: whole scaffold, with
# no gene coordinate; extracted only if the scaffold is present
if grep -q "^NW_004523691[[:space:]]" "${CCAP21}.fai" 2>/dev/null; then
    if [[ ! -f "${MARKER_OUT_DIR}/sequences/RHG_cluster.fasta" ]]; then
        samtools faidx "$CCAP21" "NW_004523691" \
            | sed "1s/.*/\>RHG_cluster NW_004523691 Chr6-linked (whole scaffold, no gene-level coordinate)/" \
            > "${MARKER_OUT_DIR}/sequences/RHG_cluster.fasta"
        echo "  [OK] RHG_cluster extracted (whole scaffold)"
    fi
else
    echo "  [WARNING] NW_004523691 not found in current Ccap_2.1 .fai -- NOT extracting RHG_cluster."
    echo "            This accession is from Papanicolaou2016's own genome release; if the assembly"
    echo "            has been re-scaffolded/renamed since, re-derive this scaffold name before"
    echo "            hardcoding a replacement here."
fi

# Tier B: top NCBI nuccore hit for each gene name, logged for manual checking
echo ""
echo "[$(date)] PART 1 / Step 1e: Tier B - PROVISIONAL esearch fallback (manual verification required)..."

declare -a TIER_B=(
    "Ache|Chr2"
    "beta_tub|Chr2"
    "dp_dark_pupae|Chr3"
    "d4|Chr3"
    "P3|Chr3"
    "R1|Chr3"
    "R4|Chr3"
    "DHR3|Chr4"
    "EcR|Chr4"
    "P2|Chr4"
    "R3|Chr4"
    "e2|Chr4"
    "we|Chr5"
    "or_gene|Chr5"
    "ye|Chr5"
    "Ccs38|Chr5"
    "Vg1|Chr5"
    "Vg2|Chr5"
    "CcPS2a|Chr5"
    "dl|Chr5"
    "e1|Chr5"
    "Ccshi|Chr5"
    "st|Chr6"
    "prm|Chr6"
    "Hsp83|Chr6"
    "Hsp23|Chr6"
    "Hsp26|Chr6"
    "Hsp27|Chr6"
    "C1|Chr6"
    "C4|Chr6"
    "Paramyosin|Chr6"
    "S1|Chr6"
    "d3|Chr6"
    "ds2|Chr6"
    "R2|Chr6"
    "ds1|Chr6"
    "d2|Chr6"
    "P1|Chr6"
    "CcGm2|ChrY"
)

PROVISIONAL_LOG="${MARKER_OUT_DIR}/logs/tier_b_provisional_fetches.log"
> "$PROVISIONAL_LOG"

for entry in "${TIER_B[@]}"; do
    IFS='|' read -r gene chr <<< "$entry"
    OUTFA="${MARKER_OUT_DIR}/sequences/PROVISIONAL_${gene}.fasta"

    if [[ -f "$OUTFA" && -s "$OUTFA" ]]; then
        echo "  [SKIP] PROVISIONAL_${gene} already fetched - re-check ${PROVISIONAL_LOG} before trusting it"
        echo "$gene" >> "$PROVISIONAL_MANIFEST"
        continue
    fi

    echo "  [PROVISIONAL] Searching NCBI nuccore for: ${gene} AND Ceratitis capitata[Organism]"
    SEARCH_JSON=$(curl -s -G "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi" \
        --data-urlencode "db=nuccore" \
        --data-urlencode "term=${gene}[Gene Name] AND Ceratitis capitata[Organism]" \
        --data-urlencode "retmax=1" \
        --data-urlencode "sort=relevance" \
        --data-urlencode "retmode=json")
    # NCBI allows 3 requests per second without an API key
    sleep 0.4

    TOP_ID=$(echo "$SEARCH_JSON" | python3 -c "
import sys, json
try:
    d = json.load(sys.stdin)
    ids = d['esearchresult']['idlist']
    print(ids[0] if ids else '')
except Exception:
    print('')
" 2>/dev/null)

    if [[ -z "$TOP_ID" ]]; then
        echo "    [WARNING] No nuccore hit for ${gene} - excluded, not fabricated"
        echo "${gene}: NO HIT (query: ${gene}[Gene Name] AND Ceratitis capitata[Organism])" >> "$PROVISIONAL_LOG"
        continue
    fi

    curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${TOP_ID}&rettype=fasta&retmode=text" \
        > "$OUTFA"
    sleep 0.4

    # A failed request returns JSON, so only FASTA responses are kept
    if [[ -s "$OUTFA" ]] && head -c1 "$OUTFA" | grep -q '^>'; then
        DEFLINE=$(head -1 "$OUTFA")
        echo "    [OK] fetched nuccore:${TOP_ID} - VERIFY BEFORE USE"
        echo "    Definition line: ${DEFLINE}"
        echo "${gene}: nuccore:${TOP_ID} - ${DEFLINE}" >> "$PROVISIONAL_LOG"
        sed -i "1s/.*/>PROVISIONAL_${gene} nuccore:${TOP_ID} ${chr}-linked UNVERIFIED/" "$OUTFA"
        echo "$gene" >> "$PROVISIONAL_MANIFEST"
    else
        BADCONTENT=$(head -c 200 "$OUTFA" 2>/dev/null | tr -d '\n')
        echo "    [WARNING] efetch for nuccore:${TOP_ID} did not return FASTA - discarding"
        echo "    Response was: ${BADCONTENT}"
        echo "${gene}: efetch FAILED (nuccore:${TOP_ID}) -- non-FASTA response: ${BADCONTENT}" >> "$PROVISIONAL_LOG"
        rm -f "$OUTFA"
    fi
done

echo ""
echo "[INFO] Provisional (Tier B) fetch log: ${PROVISIONAL_LOG}"
echo "[INFO] Provisional gene manifest:      ${PROVISIONAL_MANIFEST}"
echo "[ACTION REQUIRED] Review ${PROVISIONAL_LOG} and confirm each fetched record"
echo "                  is genuinely the gene it claims to be before citing"
echo "                  its mapped position anywhere outside this exploratory plot."

# Y candidates: representative transcript of each strict locus, taken from the
# female transcriptome
echo ""
echo "[$(date)] PART 1 / Step 1f: Tier Y-candidate - this project's own strict integration candidates..."

STRICT_TSV="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/05_integration/results/final_candidates_strict.tsv"
FEMALE_TXOME="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/01_coverage_enrichment/02_reference/female_transcriptome.fasta"

if [[ ! -s "$STRICT_TSV" ]]; then
    echo "  [WARNING] ${STRICT_TSV} not found or empty -- run 02_y_chromosome_pipeline"
    echo "            through 05_integration first. No Y-candidate marker(s) added this run."
else
    samtools faidx "$FEMALE_TXOME"
    LOCUS_COL=$(head -1 "$STRICT_TSV" | tr '\t' '\n' | grep -n "^locus_id$" | cut -d: -f1)
    REP_COL=$(head -1 "$STRICT_TSV" | tr '\t' '\n' | grep -n "^representative_transcript_id$" | cut -d: -f1)
    if [[ -z "$LOCUS_COL" || -z "$REP_COL" ]]; then
        echo "  [WARNING] locus_id/representative_transcript_id column not found in ${STRICT_TSV}"
    else
        N_Y_CANDIDATES=0
        while IFS=$'\t' read -r locus_id transcript_id; do
            [[ -z "$transcript_id" ]] && continue
            SAFE_NAME="y_candidate_$(echo "$locus_id" | tr -c 'A-Za-z0-9' '_')"
            OUTFA="${MARKER_OUT_DIR}/sequences/${SAFE_NAME}.fasta"
            if [[ ! -f "$OUTFA" ]]; then
                if samtools faidx "$FEMALE_TXOME" "$transcript_id" \
                    | sed "1s/.*/>${SAFE_NAME} ${transcript_id} locus:${locus_id} Y-candidate (this project's own integration pipeline)/" \
                    > "$OUTFA" && [[ -s "$OUTFA" ]]; then
                    echo "  [OK] ${SAFE_NAME} extracted (${transcript_id}, locus ${locus_id})"
                    N_Y_CANDIDATES=$((N_Y_CANDIDATES + 1))
                else
                    echo "  [WARNING] ${transcript_id} not found in ${FEMALE_TXOME} -- skipped"
                    rm -f "$OUTFA"
                fi
            else
                N_Y_CANDIDATES=$((N_Y_CANDIDATES + 1))
            fi
        done < <(awk -F'\t' -v lc="$LOCUS_COL" -v rc="$REP_COL" \
                      'NR>1 && $rc!="" {print $lc"\t"$rc}' "$STRICT_TSV")
        echo "[INFO] Tier Y-candidate markers staged: ${N_Y_CANDIDATES}"
    fi
fi

# Combine the marker sequences, excluding the combined file itself
shopt -s nullglob
FASTA_FILES=()
for f in "${MARKER_OUT_DIR}/sequences/"*.fasta; do
    [[ "$(basename "$f")" == "all_markers.fasta" ]] && continue
    FASTA_FILES+=("$f")
done
shopt -u nullglob
if [[ ${#FASTA_FILES[@]} -eq 0 ]]; then
    echo "  [WARNING] No marker sequence files found in ${MARKER_OUT_DIR}/sequences/ -- nothing to combine"
    > "${MARKER_OUT_DIR}/sequences/all_markers.fasta"
else
    cat "${FASTA_FILES[@]}" > "${MARKER_OUT_DIR}/sequences/all_markers.fasta"
fi
N_MARKERS=$(grep -c '^>' "${MARKER_OUT_DIR}/sequences/all_markers.fasta" 2>/dev/null || echo 0)
echo ""
echo "[INFO] Total marker sequences (all tiers, chorion cluster counted once per member): ${N_MARKERS}"

# Step 2: minimap2 splice mapping to all three genomes
# Sole mapping method used throughout (no BLAST step).
echo ""
echo "[$(date)] PART 1 / Step 2: Mapping markers to all three genomes..."

declare -A GENOMES_MARKER=(
    ["Ccap2.1"]="${CCAP21}"
    ["EGII_3.2.1"]="${EGII}"
    ["Deschepper"]="${DESC}"
)

ALL_MARKERS_FASTA="${MARKER_OUT_DIR}/sequences/all_markers.fasta"

for genome_label in "Ccap2.1" "EGII_3.2.1" "Deschepper"; do
    FA="${GENOMES_MARKER[$genome_label]}"
    HITS="${MARKER_OUT_DIR}/mapping/markers_vs_${genome_label}.tsv"

    # Reuse a mapping only if it is newer than the marker FASTA
    if [[ -f "$HITS" && -s "$HITS" && "$HITS" -nt "$ALL_MARKERS_FASTA" ]]; then
        echo "  [SKIP] ${genome_label} mapping exists and is up to date"
        continue
    fi

    echo "  Mapping to ${genome_label}..."
    [[ ! -f "${FA}.fai" ]] && samtools faidx "$FA"

    minimap2 -a -x splice -t "$THREADS" \
        "$FA" "$ALL_MARKERS_FASTA" \
        2>"${MARKER_OUT_DIR}/mapping/minimap2_${genome_label}.log" \
    | samtools view -F 4 \
    | awk 'BEGIN{OFS="\t"} {print $1,$3,$4,$4+length($10),$5}' \
    > "$HITS"

    echo "    Hits: $(wc -l < "$HITS")"
    echo "    Scaffolds:"
    awk '{print "      "$2}' "$HITS" | sort -u
done

# Step 3: Summary table
echo ""
echo "[$(date)] PART 1 / Step 3: Summary of marker positions across genomes..."

ALL_GENE_NAMES=(
    CtxA2 CtxC1 CtxC2_CtxD ctxA_orig ctxC_orig \
    Ccs36 MoY Cctra2 Ccace2 S15 \
    S16 S18 S19 tsl_LysRS wp \
    white Pgd Zw Sxl Ccdor \
    Cctra Ccdsx nanos vasa zpg \
    Ccper Ccace2_coord peroxiredoxin1 slipper tsl_cand_LOC101458763 \
    tsl_cand_LOC101458006 tsl_cand_LOC101461787 tsl_cand_LOC101455536 tsl_cand_LOC101463496 tsl_cand_LOC101450909 \
    tsl_cand_LOC101457538 tsl_cand_LOC101451089 pis wds sbr \
    LOC101455833 RHG_cluster \
    Hsp70 Sod2 rb Sod1 PROVISIONAL_Ache \
    PROVISIONAL_beta_tub PROVISIONAL_dp_dark_pupae PROVISIONAL_d4 PROVISIONAL_P3 PROVISIONAL_R1 \
    PROVISIONAL_R4 PROVISIONAL_DHR3 PROVISIONAL_EcR PROVISIONAL_P2 PROVISIONAL_R3 \
    PROVISIONAL_e2 PROVISIONAL_we PROVISIONAL_or_gene PROVISIONAL_ye PROVISIONAL_Ccs38 \
    PROVISIONAL_Vg1 PROVISIONAL_Vg2 PROVISIONAL_CcPS2a PROVISIONAL_dl PROVISIONAL_e1 \
    PROVISIONAL_Ccshi PROVISIONAL_st PROVISIONAL_prm PROVISIONAL_Hsp83 PROVISIONAL_Hsp23 \
    PROVISIONAL_Hsp26 PROVISIONAL_Hsp27 PROVISIONAL_C1 PROVISIONAL_C4 PROVISIONAL_Paramyosin \
    PROVISIONAL_S1 PROVISIONAL_d3 PROVISIONAL_ds2 PROVISIONAL_R2 PROVISIONAL_ds1 \
    PROVISIONAL_d2 PROVISIONAL_P1 PROVISIONAL_CcGm2
)

# Y-candidate markers vary between runs
for _fa in "${MARKER_OUT_DIR}"/sequences/y_candidate_*.fasta; do
    [[ -f "$_fa" ]] || continue
    ALL_GENE_NAMES+=("$(basename "$_fa" .fasta)")
done

echo -e "Gene\tCcap2.1_scaffold:pos\tEGII_scaffold:pos\tDeschepper_scaffold:pos" \
    > "${MARKER_OUT_DIR}/marker_positions_summary.tsv"

for gene in "${ALL_GENE_NAMES[@]}"; do
    C21=$(awk -v g="$gene" '$1==g {print $2":"$3}' \
        "${MARKER_OUT_DIR}/mapping/markers_vs_Ccap2.1.tsv" 2>/dev/null | head -1 || true)
    EG=$(awk -v g="$gene" '$1==g {print $2":"$3}' \
        "${MARKER_OUT_DIR}/mapping/markers_vs_EGII_3.2.1.tsv" 2>/dev/null | head -1 || true)
    DE=$(awk -v g="$gene" '$1==g {print $2":"$3}' \
        "${MARKER_OUT_DIR}/mapping/markers_vs_Deschepper.tsv" 2>/dev/null | head -1 || true)

    echo -e "${gene}\t${C21:-not_mapped}\t${EG:-not_mapped}\t${DE:-not_mapped}" \
        >> "${MARKER_OUT_DIR}/marker_positions_summary.tsv"
done

column -t "${MARKER_OUT_DIR}/marker_positions_summary.tsv"

# Step 4: R - single-genome (Deschepper) ideogram with all markers
echo ""
echo "[$(date)] PART 1 / Step 4: R ideogram with chromosome markers..."

Rscript - << 'REOF'
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(stringr); library(patchwork)
})

OUT_DIR  <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/03_tephritid_synteny/chromosome_markers")
DESC_FAI <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/03_tephritid_synteny/genomes/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa.fai")

Y_SCAFFOLD <- "ScaffoldCc_5__1_contigs__length_63380341"
X_SCAFFOLD <- "ScaffoldCc_2__1_contigs__length_122778147"

provisional_genes <- tryCatch(
  readLines(file.path(OUT_DIR, "sequences", "PROVISIONAL_MARKERS.txt")),
  error = function(e) character(0)
)
provisional_genes <- paste0("PROVISIONAL_", provisional_genes)

MARKER_META <- tibble(
  gene = c(
    "CtxA2", "CtxC1", "CtxC2_CtxD", "ctxA_orig",
    "ctxC_orig", "Ccs36", "MoY", "Cctra2",
    "Ccace2", "S15", "S16", "S18",
    "S19", "tsl_LysRS", "wp", "white",
    "Pgd", "Zw", "Sxl", "Ccdor",
    "Cctra", "Ccdsx", "nanos", "vasa",
    "zpg", "Ccper", "Ccace2_coord", "peroxiredoxin1",
    "slipper", "tsl_cand_LOC101458763", "tsl_cand_LOC101458006", "tsl_cand_LOC101461787",
    "tsl_cand_LOC101455536", "tsl_cand_LOC101463496", "tsl_cand_LOC101450909", "tsl_cand_LOC101457538",
    "tsl_cand_LOC101451089", "pis", "wds", "sbr",
    "LOC101455833", "RHG_cluster", "Hsp70", "Sod2",
    "rb", "Sod1", "PROVISIONAL_Ache", "PROVISIONAL_beta_tub",
    "PROVISIONAL_dp_dark_pupae", "PROVISIONAL_d4", "PROVISIONAL_P3", "PROVISIONAL_R1",
    "PROVISIONAL_R4", "PROVISIONAL_DHR3", "PROVISIONAL_EcR", "PROVISIONAL_P2",
    "PROVISIONAL_R3", "PROVISIONAL_e2", "PROVISIONAL_we", "PROVISIONAL_or_gene",
    "PROVISIONAL_ye", "PROVISIONAL_Ccs38", "PROVISIONAL_Vg1", "PROVISIONAL_Vg2",
    "PROVISIONAL_CcPS2a", "PROVISIONAL_dl", "PROVISIONAL_e1", "PROVISIONAL_Ccshi",
    "PROVISIONAL_st", "PROVISIONAL_prm", "PROVISIONAL_Hsp83", "PROVISIONAL_Hsp23",
    "PROVISIONAL_Hsp26", "PROVISIONAL_Hsp27", "PROVISIONAL_C1", "PROVISIONAL_C4",
    "PROVISIONAL_Paramyosin", "PROVISIONAL_S1", "PROVISIONAL_d3", "PROVISIONAL_ds2",
    "PROVISIONAL_R2", "PROVISIONAL_ds1", "PROVISIONAL_d2", "PROVISIONAL_P1",
    "PROVISIONAL_CcGm2"
  ),
  chr_confirmed = c(
    "Chr1_X", "Chr1_X", "Chr1_X", "Chr1_X",
    "Chr1_X", "Chr5", "ChrY", "unconfirmed",
    "unconfirmed", "Chr6", "Chr6", "Chr6",
    "Chr6", "Chr5", "Chr5", "Chr5",
    "Chr5", "Chr5", "Chr5", "Chr5",
    "Chr6", "unconfirmed", "unconfirmed", "unconfirmed",
    "unconfirmed", "unconfirmed", "unconfirmed", "Chr5",
    "Chr5", "Chr5", "Chr5", "Chr5",
    "Chr5", "Chr5", "Chr5", "Chr5",
    "Chr5", "Chr5", "Chr5", "Chr5",
    "Chr5", "Chr6", "Chr3", "Chr4",
    "Chr5", "Chr6", "Chr2", "Chr2",
    "Chr3", "Chr3", "Chr3", "Chr3",
    "Chr3", "Chr4", "Chr4", "Chr4",
    "Chr4", "Chr4", "Chr5", "Chr5",
    "Chr5", "Chr5", "Chr5", "Chr5",
    "Chr5", "Chr5", "Chr5", "Chr5",
    "Chr6", "Chr6", "Chr6", "Chr6",
    "Chr6", "Chr6", "Chr6", "Chr6",
    "Chr6", "Chr6", "Chr6", "Chr6",
    "Chr6", "Chr6", "Chr6", "Chr6",
    "ChrY"
  ),
  colour = c(
    "#56B4E9", "#56B4E9", "#56B4E9", "#56B4E9",
    "#56B4E9", "#0072B2", "#E69F00", "#999999",
    "#999999", "#D55E00", "#D55E00", "#D55E00",
    "#D55E00", "#0072B2", "#0072B2", "#0072B2",
    "#0072B2", "#0072B2", "#0072B2", "#0072B2",
    "#D55E00", "#999999", "#999999", "#999999",
    "#999999", "#999999", "#999999", "#0072B2",
    "#0072B2", "#0072B2", "#0072B2", "#0072B2",
    "#0072B2", "#0072B2", "#0072B2", "#0072B2",
    "#0072B2", "#0072B2", "#0072B2", "#0072B2",
    "#0072B2", "#D55E00", "#CC79A7", "#009E73",
    "#0072B2", "#D55E00", "#F0E442", "#F0E442",
    "#CC79A7", "#CC79A7", "#CC79A7", "#CC79A7",
    "#CC79A7", "#009E73", "#009E73", "#009E73",
    "#009E73", "#009E73", "#0072B2", "#0072B2",
    "#0072B2", "#0072B2", "#0072B2", "#0072B2",
    "#0072B2", "#0072B2", "#0072B2", "#0072B2",
    "#D55E00", "#D55E00", "#D55E00", "#D55E00",
    "#D55E00", "#D55E00", "#D55E00", "#D55E00",
    "#D55E00", "#D55E00", "#D55E00", "#D55E00",
    "#D55E00", "#D55E00", "#D55E00", "#D55E00",
    "#E69F00"
  )
) %>%
  mutate(is_provisional = gene %in% provisional_genes)
# Chromosome arm (L or R) cited for each Tier B gene. A gene with no mapped
# sequence is drawn at an arbitrary point on that arm, not at a coordinate.
BAND_ARM <- tibble(
  gene = c(
    "PROVISIONAL_Ache", "PROVISIONAL_beta_tub", "PROVISIONAL_dp_dark_pupae", "PROVISIONAL_d4",
    "PROVISIONAL_P3", "PROVISIONAL_R1", "PROVISIONAL_R4", "PROVISIONAL_DHR3",
    "PROVISIONAL_EcR", "PROVISIONAL_P2", "PROVISIONAL_R3", "PROVISIONAL_e2",
    "PROVISIONAL_we", "PROVISIONAL_or_gene", "PROVISIONAL_ye", "PROVISIONAL_Ccs38",
    "PROVISIONAL_Vg1", "PROVISIONAL_Vg2", "PROVISIONAL_CcPS2a", "PROVISIONAL_dl",
    "PROVISIONAL_e1", "PROVISIONAL_Ccshi", "PROVISIONAL_st", "PROVISIONAL_prm",
    "PROVISIONAL_Hsp83", "PROVISIONAL_Hsp23", "PROVISIONAL_Hsp26", "PROVISIONAL_Hsp27",
    "PROVISIONAL_C1", "PROVISIONAL_C4", "PROVISIONAL_Paramyosin", "PROVISIONAL_S1",
    "PROVISIONAL_d3", "PROVISIONAL_ds2", "PROVISIONAL_R2", "PROVISIONAL_ds1",
    "PROVISIONAL_d2", "PROVISIONAL_P1", "PROVISIONAL_CcGm2"
  ),
  arm = c(
    NA, NA, "R", "L",
    "L", "L", "L", "L",
    "R", "L", "L", "R",
    NA, NA, NA, "L",
    "L", "L", "L", "L",
    "L", NA, "L", NA,
    "R", "L", "L", "L",
    "L", "L", "L", "L",
    "L", "L", "L", "R",
    "R", "R", NA
  )
)

# Scaffold labels: Cc_1 Chr3 (Hsp70), Cc_2 Chr1/X (ceratotoxins), Cc_3 Chr6,
# Cc_4 Chr5, Cc_5 Y (synteny to the EGII-3.2.1 MoY scaffold), Cc_6 Chr4.
# Cc_7 is unlabelled.
classify <- function(scaffold) {
  case_when(
    scaffold == Y_SCAFFOLD                    ~ "ChrY",
    scaffold == X_SCAFFOLD                    ~ "Chr1_X",
    grepl("^ScaffoldCc_1_", scaffold)         ~ "Chr3",
    grepl("^ScaffoldCc_3_", scaffold)         ~ "Chr6",
    grepl("^ScaffoldCc_4_", scaffold)         ~ "Chr5",
    grepl("^ScaffoldCc_6_", scaffold)         ~ "Chr4",
    TRUE                                      ~ NA_character_
  )
}

chrom_order <- c(Chr1_X=1, Chr2=2, Chr3=3, Chr4=4, Chr5=5, Chr6=6, ChrY=7)

fai <- read_tsv(DESC_FAI,
                col_names=c("scaffold","length","offset","bases","bytes"),
                show_col_types=FALSE) %>%
  select(scaffold, length) %>%
  mutate(chr_label=classify(scaffold)) %>%
  filter(!is.na(chr_label))

chrom_bars <- fai %>%
  group_by(chr_label) %>%
  summarise(total_length=sum(length), .groups="drop") %>%
  mutate(chrom_order=chrom_order[chr_label]) %>%
  arrange(chrom_order)

scaf_to_chrom <- fai %>%
  select(scaffold, chr_label) %>%
  mutate(chrom_order=chrom_order[chr_label])

# One best-mapq hit per gene. Below LOW_MAPQ_THRESHOLD a position is flagged;
# below DROP_MAPQ_THRESHOLD it is not drawn.
LOW_MAPQ_THRESHOLD <- 20
DROP_MAPQ_THRESHOLD <- 5

dropped_low_mapq <- read_tsv(
  file.path(OUT_DIR, "mapping/markers_vs_Deschepper.tsv"),
  col_names=c("gene","scaffold","start","end","mapq"),
  show_col_types=FALSE) %>%
  group_by(gene) %>% slice_max(mapq, n=1, with_ties=FALSE) %>% ungroup() %>%
  filter(mapq < DROP_MAPQ_THRESHOLD)
if (nrow(dropped_low_mapq) > 0) {
  cat("[INFO] Dropped from the Deschepper ideogram entirely (best available mapq < ",
      DROP_MAPQ_THRESHOLD, ", not just flagged low-confidence):\n", sep="")
  print(dropped_low_mapq %>% select(gene, scaffold, mapq))
}

markers_desc <- read_tsv(
  file.path(OUT_DIR, "mapping/markers_vs_Deschepper.tsv"),
  col_names=c("gene","scaffold","start","end","mapq"),
  show_col_types=FALSE) %>%
  filter(mapq >= DROP_MAPQ_THRESHOLD) %>%
  mutate(midpoint=(start+end)/2) %>%
  group_by(gene) %>%
  slice_max(mapq, n=1, with_ties=FALSE) %>%
  ungroup() %>%
  left_join(scaf_to_chrom, by="scaffold") %>%
  filter(!is.na(chr_label)) %>%
  inner_join(MARKER_META, by="gene") %>%
  mutate(confidence = case_when(
    mapq < LOW_MAPQ_THRESHOLD  ~ "Low-confidence position (best available mapq < 20)",
    is_provisional             ~ "Provisional (sequence found, unverified)",
    TRUE                       ~ "Confirmed"
  ))

cat("[INFO] Markers mapped to Deschepper:\n")
print(markers_desc %>% select(gene, chr_label, chr_confirmed, midpoint, mapq, confidence))

# Tier B genes with no mapped sequence are placed on their cited arm. Selection is
# by name prefix, as is_provisional covers only genes with a fetched sequence.
band_only_desc <- MARKER_META %>%
  filter(str_starts(gene, "PROVISIONAL_")) %>%
  anti_join(markers_desc, by="gene") %>%
  inner_join(BAND_ARM, by="gene") %>%
  left_join(chrom_bars, by=c("chr_confirmed"="chr_label")) %>%
  filter(!is.na(total_length)) %>%
  arrange(chr_confirmed, arm, gene) %>%
  group_by(chr_confirmed, arm) %>%
  # Genes sharing an arm are spread so each is visible; the spread is not positional
  mutate(rank_in_group = row_number(), n_in_group = n()) %>%
  ungroup() %>%
  mutate(arm_base = case_when(arm == "L" ~ 0.08, arm == "R" ~ 0.58, TRUE ~ 0.35),
         arm_span = if_else(arm %in% c("L","R"), 0.34, 0.30),
         spread    = if_else(n_in_group > 1, (rank_in_group - 1) / (n_in_group - 1), 0.5),
         midpoint  = total_length * (arm_base + spread * arm_span),
         chr_label = chr_confirmed,
         mapq = NA_real_,
         confidence = "Band-only (estimated from citation, no sequence)")

cat("\n[INFO] Band-only genes (no sequence, positioned by cited arm/chromosome):\n")
print(band_only_desc %>% select(gene, chr_label, arm, midpoint))

all_markers_desc <- bind_rows(
  markers_desc %>% select(gene, chr_label, midpoint, mapq, colour, confidence),
  band_only_desc %>% select(gene, chr_label, midpoint, mapq, colour, confidence)
) %>%
  mutate(chrom_order = chrom_order[chr_label],
         label_text = str_remove(gene, "^PROVISIONAL_"),
         label_text = case_when(
           confidence == "Band-only (estimated from citation, no sequence)"       ~ paste0(label_text, "*"),
           confidence == "Low-confidence position (best available mapq < 20)"      ~ paste0(label_text, "~"),
           TRUE                                                                    ~ label_text
         ))

# Legend: chromosome colour and confidence line style
chr_colours <- c(
  Chr1_X = "#56B4E9", Chr2 = "#F0E442", Chr3 = "#CC79A7",
  Chr4   = "#009E73", Chr5 = "#0072B2", Chr6 = "#D55E00",
  ChrY   = "#E69F00"
)
chr_display_labels <- c(
  Chr1_X="Proto Chr 1 (X)", Chr2="Proto Chr 2", Chr3="Proto Chr 3",
  Chr4="Proto Chr 4", Chr5="Proto Chr 5", Chr6="Proto Chr 6", ChrY="Proto Chr Y"
)

confidence_levels <- c("Confirmed", "Low-confidence position (best available mapq < 20)",
                        "Provisional (sequence found, unverified)",
                        "Band-only (estimated from citation, no sequence)")

p <- ggplot() +
  geom_rect(data=chrom_bars,
            aes(xmin=0, xmax=total_length/1e6,
                ymin=chrom_order-0.4, ymax=chrom_order+0.4,
                fill=chr_label),
            color="grey30", linewidth=0.4) +
  scale_fill_manual(values=chr_colours, name="Chromosome",
                     breaks=names(chr_display_labels), labels=chr_display_labels) +
  {if (nrow(all_markers_desc) > 0)
    geom_segment(data=all_markers_desc,
                 aes(x=midpoint/1e6, xend=midpoint/1e6,
                     y=chrom_order-0.4, yend=chrom_order+0.4,
                     linetype=factor(confidence, levels=confidence_levels)),
                 color="grey10", linewidth=1.4, alpha=0.9)} +
  {if (nrow(all_markers_desc) > 0)
    ggrepel::geom_label_repel(
      data=all_markers_desc,
      aes(x=midpoint/1e6, y=chrom_order+0.4, label=label_text),
      color="black",
      size=2.6, fontface="bold", fill=alpha("white",0.85),
      nudge_y=0.2, segment.size=0.3, max.overlaps=Inf, show.legend=FALSE, seed=1,
      direction="y", box.padding=0.3, min.segment.length=0)} +
  scale_linetype_manual(values=setNames(c("solid","longdash","dashed","dotted"), confidence_levels),
                         drop=FALSE, name="Confidence") +
  scale_y_continuous(breaks=chrom_bars$chrom_order,
                     labels=chr_display_labels[chrom_bars$chr_label],
                     expand=expansion(add=0.8)) +
  labs(title="C. capitata Deschepper 2024 - chromosome-mapped genes from literature review",
       subtitle="Long-dash (~) = best available mapping quality < 20, position unreliable even though a sequence was mapped; dashed = Tier B sequence found but unverified; dotted (*) = no sequence at all, positioned only by the arm (L/R) stated in its source citation. Genes with mapq < 5 are dropped entirely rather than shown -- see console output. See tier_b_provisional_fetches.log.",
       x="Position (Mb)", y=NULL) +
  theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold", size=12),
        plot.subtitle=element_text(size=9, color="grey30"),
        panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank(),
        axis.text.y=element_text(size=11, face="bold"),
        legend.position="right")

ggsave(file.path(OUT_DIR, "deschepper_chromosome_markers.pdf"),
       p, width=15, height=8)
ggsave(file.path(OUT_DIR, "deschepper_chromosome_markers.png"),
       p, width=15, height=8, dpi=180)

cat("\n[OK] Ideogram with chromosome markers saved to", OUT_DIR, "\n")

REOF

# Step 5: table of the literature genes and whether each mapped in this run
echo ""
echo "[$(date)] PART 1 / Step 5: Building gene selection audit table..."

python3 << PYEOF
import os
import glob

MARKER_OUT_DIR = "${MARKER_OUT_DIR}"

# (gene, chromosome, tier, sequence basename or None, static note)
# (gene, chromosome, tier, sequence basename or None, note).
# EXCLUDED entries are not single genes or have no accession.
GENES = [
    ("CtxA2 (ceratotoxin)", "Chr1_X", "TIER_A", "CtxA2",
     "Papanicolaou2016. Part of the 7-gene ceratotoxin family; scaffold 23/NW_004523725 per that paper."),
    ("CtxC1 (ceratotoxin)", "Chr1_X", "TIER_A", "CtxC1",
     "Papanicolaou2016. Same family as CtxA2."),
    ("CtxC2/CtxD (ceratotoxin, shared accession)", "Chr1_X", "TIER_A", "CtxC2_CtxD",
     "Papanicolaou2016. Single accession covers both CtxC2 and CtxD per the source paper's text."),
    ("ctxA (original 1990s clone)", "Chr1_X", "TIER_A", "ctxA_orig",
     "Independently verified by direct NCBI efetch (definition line: 'ceratotoxin (CtxA) mRNA'). A DIFFERENT, earlier-named paralog from CtxA2 above -- both real, both kept, not merged (see CAVEATS in the script header)."),
    ("ctxC (original 1990s clone)", "Chr1_X", "TIER_A", "ctxC_orig",
     "Independently verified by direct NCBI efetch (definition line: 'ceratotoxin C (CtxC) mRNA'). Different paralog from CtxC1/CtxC2/CtxD above."),
    ("Ccs36 (chorion gene)", "Chr5", "TIER_A", "Ccs36",
     "Konsolaki1990. NOTE: the paper's second cited accession, X51343, is the Drosophila virilis homolog, not a second C. capitata sequence -- deliberately excluded."),
    ("MoY (Maleness-on-the-Y)", "ChrY", "TIER_A", "MoY",
     "Meccariello2019, 12kb genomic region. A second accession (MK165756.1, CDS only, used by Perrotta2023) exists but is not fetched separately here to avoid double-counting the same gene."),
    ("Cctra2 (transformer-2)", "unconfirmed", "TIER_A", "Cctra2",
     "Perrotta2023/Salvemini2009. mRNA-only accession, no chromosome stated in any source read."),
    ("Ccace2 (acetylcholinesterase, G328A resistance)", "unconfirmed", "TIER_A", "Ccace2",
     "Elfekih2014. GeneID/coordinate also known (see TIER_A_COORD note) but chromosome NUMBER itself is unresolved -- NCBI marks the scaffold 'Un' (unplaced)."),
    ("S15 (chorion protein s15)", "Chr6", "TIER_A", "S15",
     "GariouPapalexiou2002 (band 88B); accession independently verified against NCBI's own definition line, 'chorion protein s15' (not a ribosomal-protein gene, despite the S-prefix naming convention)."),
    ("S16 (chorion protein s16)", "Chr6", "TIER_A", "S16",
     "Same correction as S15. A second deposit (Y09040) has the same definition line -- possible allelic variant, not fetched separately."),
    ("S18 (chorion protein s18)", "Chr6", "TIER_A", "S18",
     "Same correction as S15."),
    ("S19 (chorion protein s19)", "Chr6", "TIER_A", "S19",
     "Same correction as S15."),
    ("tsl (temperature-sensitive lethal) = LysRS", "Chr5", "TIER_A_COORD", "tsl_LysRS",
     "Aumann2025. Right arm, t.c.59B-61C = s.g.77A/B. Causative SNP H516Y."),
    ("wp (white pupae)", "Chr5", "TIER_A_COORD", "wp",
     "Davydova2026 GeneID ('MFS transporter aka wp Exon 3'). A second, independent coordinate exists in the EGII-3.2.1 assembly (scaffold5:61,551,139, Sollazzo2023) -- not the same coordinate space, not used here since this pipeline's CCAP21 variable is Ccap_2.1."),
    ("w / white (w+)", "Chr5", "TIER_A_COORD", "white",
     "Meccariello2024 GeneID + chromosome-5 restatement. Original clone accession EMBL X89933 (Zwiebel1995) also exists; this coordinate is independently sourced, not derived from that accession."),
    ("Pgd (6-phosphogluconate dehydrogenase)", "Chr5", "TIER_A_COORD", "Pgd",
     "Scott1993 (band 5L/68B) + GeneID recovered post-hoc via NCBI symbol search."),
    ("Zw / G6PD (glucose-6-phosphate dehydrogenase)", "Chr5", "TIER_A_COORD", "Zw",
     "Scott1993 (band 5R/79C) + Sollazzo2023 independent EGII-3.2.1 coordinate (67,751,599, different assembly, not used here) + this GeneID/coordinate, post-hoc via symbol search."),
    ("Sxl (Sex-lethal)", "Chr5", "TIER_A_COORD", "Sxl",
     "GariouPapalexiou2002 (band 5R/79B, secondary citation) + GeneID recovered post-hoc. Same scaffold as Zw above."),
    ("Ccdor (deep orange)", "Chr5", "TIER_A_COORD", "Ccdor",
     "Sollazzo2024 (band s.g.77B) + GeneID recovered post-hoc (alias Vps18). Same scaffold as tsl/LysRS -- consistent with the paper's own statement that Ccdor sits 'in the area where tsl is expected'. Do NOT confuse with LOC101455833 (Nup214-annotated gene) below, despite similar numbers."),
    ("Cctra (transformer) - MASTER SEX-DETERMINATION GENE", "Chr6", "TIER_A_COORD", "Cctra",
     "Meccariello2024 states directly: 'Cctra, chromosome 6, GeneID_101456163'. This is the single most consequential correction from the whole v2 re-mining process -- Cctra sat unlocalized through several pipeline steps before this was found."),
    ("Ccdsx (doublesex), DsxM isoform", "unconfirmed", "TIER_A_COORD", "Ccdsx",
     "Saccone2008 (gene identity only, no location). GeneID/coordinate recovered post-hoc via symbol search; chromosome not stated by any source."),
    ("nanos (germline determinant)", "unconfirmed", "TIER_A_COORD", "nanos",
     "Meccariello2024 (GeneID stated for a Cas9-promoter construct). Chromosome not stated."),
    ("vasa (germline determinant)", "unconfirmed", "TIER_A_COORD", "vasa",
     "Meccariello2024. Chromosome not stated."),
    ("zpg (germline determinant)", "unconfirmed", "TIER_A_COORD", "zpg",
     "Meccariello2024. Chromosome not stated."),
    ("Ccper (period)", "unconfirmed", "TIER_A_COORD", "Ccper",
     "Mazzotta2005 (gene identity only). GeneID/coordinate recovered post-hoc; chromosome not stated. Same scaffold as Pgd above."),
    ("Ccace2 (coordinate cross-check)", "unconfirmed", "TIER_A_COORD", "Ccace2_coord",
     "Same gene as the Ccace2 TIER_A accession above (FJ480224.1) -- this is its GeneID-derived coordinate, kept as a second sequence for a within-genome position cross-check, not a different gene."),
    ("peroxiredoxin 1 (LOC101452328)", "Chr5", "TIER_A_COORD", "peroxiredoxin1",
     "Sollazzo2023 (ISH-confirmed band 5R/78C -- the one gene of a 10-gene ISH panel whose position didn't match the paper's predicted assembly order, flagged by the paper itself). Same scaffold as tsl/LysRS and Ccdor -- consistent clustering."),
    ("slipper ortholog (LOC101460262)", "Chr5", "TIER_A_COORD", "slipper",
     "Sollazzo2023 (ISH-confirmed, part of the same 10-gene tsl-region panel; also one of 32 DE genes wild-type vs tsl-mutant). CAVEAT: this scaffold (NW_019376264.1) differs from tsl/LysRS's own scaffold (NW_019376419.1) in the Ccap_2.1 assembly -- the source paper worked from a different assembly (GCA_905071925.1/EGII-3.2.1) where these apparently cluster together; that clustering doesn't fully carry over to Ccap_2.1's own scaffolding. Not reconciled further here -- flagged, not silently assumed."),
    ("LOC101458763 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101458763",
     "Sollazzo2023, ISH-confirmed (band not text-extractable, figure-only). CAVEAT: different scaffold from tsl itself in Ccap_2.1 -- see slipper's note above, same caveat applies."),
    ("LOC101458006 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101458006",
     "Sollazzo2023, ISH-confirmed. Same cross-scaffold caveat as LOC101458763."),
    ("LOC101461787 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101461787",
     "Sollazzo2023, ISH-confirmed. Same cross-scaffold caveat."),
    ("LOC101455536 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101455536",
     "Sollazzo2023, ISH-confirmed. Same scaffold as tsl/LysRS/Ccdor/peroxiredoxin1 -- consistent clustering here, unlike some of the others in this batch."),
    ("LOC101463496 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101463496",
     "Sollazzo2023, ISH-confirmed. Cross-scaffold caveat applies."),
    ("LOC101450909 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101450909",
     "Sollazzo2023, ISH-confirmed. Cross-scaffold caveat applies."),
    ("LOC101457538 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101457538",
     "Sollazzo2023, ISH-confirmed. Same scaffold as Zw/Sxl (NW_019376340.1)."),
    ("LOC101451089 (tsl-region candidate)", "Chr5", "TIER_A_COORD", "tsl_cand_LOC101451089",
     "Sollazzo2023, ISH-confirmed. Cross-scaffold caveat applies."),
    ("pis / phosphatidylinositol synthase ortholog (LOC101448597)", "Chr5", "TIER_A_COORD", "pis",
     "Sollazzo2023, identified by orthology/text-mining (not individually ISH-confirmed, weaker evidence than the panel above). Same scaffold as LOC101463496."),
    ("wds / 'will die slowly' ortholog (LOC105664430)", "Chr5", "TIER_A_COORD", "wds",
     "Sollazzo2023, orthology/text-mining only."),
    ("sbr / nuclear RNA export factor 1 ortholog (LOC101458215)", "Chr5", "TIER_A_COORD", "sbr",
     "Sollazzo2023, orthology/text-mining only."),
    ("LOC101455833 (near Ccdor, NOT the same gene)", "Chr5", "TIER_A_COORD", "LOC101455833",
     "Sollazzo2024 describes this as 'vacuolar-protein-sorting-related'; NCBI's current RefSeq annotation instead labels GeneID 101455833 as 'nuclear pore complex protein Nup214' -- an annotation-description discrepancy, not resolved further here. Numerically similar to but confirmed distinct from Ccdor/Vps18 (GeneID 101455883)."),
    ("RHG cluster: hid, grim, reaper, sickle", "Chr6", "TIER_A_COORD", "RHG_cluster",
     "Papanicolaou2016, comparative synteny (scaffold 2, ~2.9x larger than the Drosophila 3L/75C orthologous region). CAVEAT: this accession is from Papanicolaou2016's own genome release and its presence in the specific Ccap_2.1/GCF_000347755.3 FASTA this pipeline uses has not been separately confirmed -- check the assembly's .fai for this scaffold name before relying on the extraction; if absent, the assembly version may have been re-scaffolded/renamed since that paper. No specific gene-level coordinate available, only the whole-scaffold accession -- extracted as the full scaffold if present, which will be a broad marker rather than a tight one."),
    ("Adh1/Adh2/Gld (alcohol dehydrogenase x2, glucose dehydrogenase)", "Chr2", "EXCLUDED", None,
     "GariouPapalexiou2002 secondary citation + NCBI db=gene symbol search identified candidate GeneIDs for these three, but direct minimap2 mapping of each GeneID's own sequence against Deschepper2024 places all three on ScaffoldCc_2 (mapq 60) -- the same scaffold five independently-cited ceratotoxin genes confirm is Chr1(X). The modern NCBI-annotated genes of these names are evidently not the classical paper's Chr2 loci."),
    ("Hsp70 (heat shock protein 70)", "Chr3", "TIER_A_COORD", "Hsp70",
     "GariouPapalexiou2002 (band 3L/24C), independently cross-checked by Drosopoulou2017's C. fasciventris comparison; GeneID/coordinate found via NCBI db=gene symbol search."),
    ("Sod2 (superoxide dismutase 2)", "Chr4", "TIER_A_COORD", "Sod2",
     "GariouPapalexiou2002 (band 4L/42B) for the chromosome; GeneID/coordinate found via NCBI db=gene symbol search -- official symbol 'Sod2', clean unambiguous match."),
    ("rb (ruby eye)", "Chr5", "TIER_A_COORD", "rb",
     "Kerremans1994 (t.c. map, a different band system from s.g. bands used elsewhere) for the chromosome; GeneID/coordinate found via NCBI db=gene symbol search -- official symbol 'rb', matching the known cross-dipteran AP-3-subunit identity of 'ruby'."),
    ("Sod1 (superoxide dismutase 1)", "Chr6", "TIER_A_COORD", "Sod1",
     "GariouPapalexiou2002 (band 6R/99A) for the chromosome; GeneID/coordinate found via NCBI db=gene symbol search -- official symbol 'Sod1', clean unambiguous match. Chr6 already had ample evidence; added as a bonus."),
    ("Ache (acetylcholinesterase, possibly distinct from Ccace2)", "Chr2", "TIER_B", "PROVISIONAL_Ache",
     "GariouPapalexiou2002, cited to unpublished data ('Scott, unpublished'). Flag: may or may not be the same paralog as Ccace2 above -- insects often carry ace1/ace2 paralogs; not assumed same or different."),
    ("beta-tub", "Chr2", "TIER_B", "PROVISIONAL_beta_tub",
     "GariouPapalexiou2002, cited to unpublished data."),
    ("dp (dark pupae)", "Chr3", "TIER_B", "PROVISIONAL_dp_dark_pupae",
     "Kerremans1994, coarse location only (right arm of Chr3, cited secondarily, not on file). GeneID 101452627 is NOT used here: direct NCBI esummary shows it resolves to an unrelated gene ('transcription factor Dp'/TFDP), not the classical dark-pupae mutant."),
    ("d4", "Chr3", "TIER_B", "PROVISIONAL_d4",
     "Zacharopoulou1992, anonymous clone, band 3L/23A."),
    ("P3", "Chr3", "TIER_B", "PROVISIONAL_P3",
     "Zacharopoulou1992, anonymous clone, band 3L/37AB."),
    ("R1 (two-site marker, also 5L)", "Chr3", "TIER_B", "PROVISIONAL_R1",
     "Zacharopoulou1992, RFLP marker, band 3L/30C (also hybridizes at 5L/72B)."),
    ("R4 (two-site marker, also 5L)", "Chr3", "TIER_B", "PROVISIONAL_R4",
     "Zacharopoulou1992, RFLP marker, band 3L/30C (also hybridizes at 5L/64C)."),
    ("DHR3", "Chr4", "TIER_B", "PROVISIONAL_DHR3",
     "GariouPapalexiou2002, secondary citation, band 4L/44B."),
    ("EcR (Ecdysone receptor)", "Chr4", "TIER_B", "PROVISIONAL_EcR",
     "GariouPapalexiou2002, secondary citation, band 4R/53B."),
    ("P2", "Chr4", "TIER_B", "PROVISIONAL_P2",
     "Zacharopoulou1992, anonymous clone, band 4L/42D."),
    ("R3", "Chr4", "TIER_B", "PROVISIONAL_R3",
     "Zacharopoulou1992, RFLP marker, band 4L/49A."),
    ("e2", "Chr4", "TIER_B", "PROVISIONAL_e2",
     "Zacharopoulou1992, anonymous clone, band 4R/57-58."),
    ("we (white eye, classical mutant)", "Chr5", "TIER_B", "PROVISIONAL_we",
     "Kerremans1994, t.c. map 46A-50A. Possibly but not confirmed the same locus as 'white'/w above -- flagged, not merged."),
    ("or (orange-red eye)", "Chr5", "TIER_B", "PROVISIONAL_or_gene",
     "Kerremans1994, t.c. map 46A-50A."),
    ("ye (yellow body)", "Chr5", "TIER_B", "PROVISIONAL_ye",
     "Kerremans1994, t.c. map 50C/D-52C."),
    ("Ccs38 (chorion gene)", "Chr5", "TIER_B", "PROVISIONAL_Ccs38",
     "Zacharopoulou1992/Vlachou1997, band 5L/70B (same cluster as Ccs36, which has an accession)."),
    ("Vg1 (vitellogenin)", "Chr5", "TIER_B", "PROVISIONAL_Vg1",
     "Rina1991 (abstract only)/Zacharopoulou1992, band 5L/72A."),
    ("Vg2 (vitellogenin)", "Chr5", "TIER_B", "PROVISIONAL_Vg2",
     "Same as Vg1."),
    ("CcPS2-alpha / PS2a (integrin)", "Chr5", "TIER_B", "PROVISIONAL_CcPS2a",
     "Zacharopoulou1992/GariouPapalexiou2002, band 5L/64B."),
    ("dl", "Chr5", "TIER_B", "PROVISIONAL_dl",
     "Zacharopoulou1992, anonymous clone, band 5L/72B."),
    ("e1 (two-site marker, Chr5+Chr6)", "Chr5", "TIER_B", "PROVISIONAL_e1",
     "Zacharopoulou1992, anonymous clone, band 5L/72C (also 6R/100BC)."),
    ("Ccshi (shibire)", "Chr5", "TIER_B", "PROVISIONAL_Ccshi",
     "Sollazzo2023, mapped downstream of Zw by ISH (band not given in text), then ruled OUT as the tsl gene itself (no polymorphisms found)."),
    ("st", "Chr6", "TIER_B", "PROVISIONAL_st",
     "GariouPapalexiou2002, secondary citation, band 6L/83A."),
    ("prm (protamine)", "Chr6", "TIER_B", "PROVISIONAL_prm",
     "GariouPapalexiou2002, ambiguous citation (ref #16). Not among the 5 chorion-locus accessions verified above (those all resolve to s15/s16x2/s18/s19, not protamine) -- genuinely unresolved."),
    ("Hsp83", "Chr6", "TIER_B", "PROVISIONAL_Hsp83",
     "GariouPapalexiou2002, secondary citation, band 6R/94C."),
    ("Hsp23", "Chr6", "TIER_B", "PROVISIONAL_Hsp23",
     "GariouPapalexiou2002, secondary citation, band 6L/81A."),
    ("Hsp26", "Chr6", "TIER_B", "PROVISIONAL_Hsp26",
     "Same citation as Hsp23."),
    ("Hsp27", "Chr6", "TIER_B", "PROVISIONAL_Hsp27",
     "Same citation as Hsp23."),
    ("C1 (chorion cDNA)", "Chr6", "TIER_B", "PROVISIONAL_C1",
     "Zacharopoulou1992/Vlachou1997, band 6L/88B (original clone from Tolias et al. 1990, not in library)."),
    ("C4 (chorion cDNA)", "Chr6", "TIER_B", "PROVISIONAL_C4",
     "Same as C1."),
    ("Paramyosin gene", "Chr6", "TIER_B", "PROVISIONAL_Paramyosin",
     "Vlachou1997, band 6L/88B, same site as C1/C4."),
    ("S1", "Chr6", "TIER_B", "PROVISIONAL_S1",
     "Zacharopoulou1992, anonymous clone, band 6L/89B."),
    ("d3", "Chr6", "TIER_B", "PROVISIONAL_d3",
     "Zacharopoulou1992, anonymous clone, band 6L/90B."),
    ("ds2", "Chr6", "TIER_B", "PROVISIONAL_ds2",
     "Zacharopoulou1992, anonymous clone, band 6L/90C."),
    ("R2", "Chr6", "TIER_B", "PROVISIONAL_R2",
     "Zacharopoulou1992, anonymous clone, band 6L/92A."),
    ("ds1", "Chr6", "TIER_B", "PROVISIONAL_ds1",
     "Zacharopoulou1992, RFLP marker, band 6R/94A."),
    ("d2", "Chr6", "TIER_B", "PROVISIONAL_d2",
     "Zacharopoulou1992, anonymous clone, band 6R/97A."),
    ("P1", "Chr6", "TIER_B", "PROVISIONAL_P1",
     "Zacharopoulou1992, anonymous clone, band 6R/100B."),
    ("CcGm2 (candidate Y-linked, not confirmed = MoY)", "ChrY", "TIER_B", "PROVISIONAL_CcGm2",
     "Salvemini2014, transcript-level evidence (SSH), no accession found. Predates MoY discovery (2014 vs 2019) -- not assumed to be the same locus as MoY."),
    ("wp-linked SNP marker (TaqMan AHMSY8D)", "Chr5", "EXCLUDED", None,
     "Sim2017. A diagnostic SNP marker, not a gene -- scaffold NW_004523946.1:1,353,742 (a third, different coordinate space from both wp entries above)."),
    ("D53 chromosomal inversion (VIENNA-8 GSS)", "Chr5", "EXCLUDED", None,
     "Sollazzo2023, structural rearrangement, not a gene."),
    ("T(X;5) reciprocal translocation", "Chr1_X_Chr5", "EXCLUDED", None,
     "Caceres2023, structural (Cc TX IPCL-3 D53- GSS strain), not a gene."),
    ("Y;A translocation breakpoint (VIENNA GSS)", "Chr5", "EXCLUDED", None,
     "Augustinos2017, structural (t.c. 52A/58B), not a gene."),
    ("Male-determining factor 'M' (pre-MoY, historical)", "ChrY", "EXCLUDED", None,
     "Willhoeft1996-2, deletion-mapped region (~15% of Y long arm), superseded in molecular detail by MoY above -- not fetched as a separate sequence."),
    ("pY56/pY114/pY115 (Y-specific repetitive clones)", "ChrY", "EXCLUDED", None,
     "Anleitner1992, repetitive elements (not single-copy genes); no specific accessions captured in the v2 extraction."),
    ("Odorant-binding protein family (48 genes)", "unconfirmed", "EXCLUDED", None,
     "TorresHuerta2025/Siciliano2014. Individual accessions exist per-gene in those papers' supplementary tables but were not extracted individually in the v2 pipeline -- aggregate only, not fetchable as a single entity."),
]

# Y candidates staged in step 1f
for _fa in sorted(glob.glob(f"{MARKER_OUT_DIR}/sequences/y_candidate_*.fasta")):
    _basename = os.path.splitext(os.path.basename(_fa))[0]
    with open(_fa) as _f:
        _defline = _f.readline().strip().lstrip(">")
    GENES.append((
        f"Y-candidate ({_defline})" if _defline else f"Y-candidate ({_basename})",
        "ChrY_candidate", "TIER_Y_CANDIDATE", _basename,
        "This project's own 02_y_chromosome_pipeline/05_integration strict M1+M2+M3 "
        "candidate, not prior literature -- see that pipeline's final_candidates_strict.tsv."
    ))

def fasta_exists(basename):
    if basename is None:
        return False
    path = f"{MARKER_OUT_DIR}/sequences/{basename}.fasta"
    return os.path.exists(path) and os.path.getsize(path) > 0

def mapped_hits(basename):
    """genome_label -> best mapq for this gene's fasta id."""
    if basename is None:
        return {}
    result = {}
    for genome_label, fname in [
        ("Ccap2.1",    f"{MARKER_OUT_DIR}/mapping/markers_vs_Ccap2.1.tsv"),
        ("EGII_3.2.1", f"{MARKER_OUT_DIR}/mapping/markers_vs_EGII_3.2.1.tsv"),
        ("Deschepper", f"{MARKER_OUT_DIR}/mapping/markers_vs_Deschepper.tsv"),
    ]:
        best_mapq = None
        try:
            with open(fname) as f:
                for line in f:
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 5:
                        continue
                    if p[0] == basename:
                        mapq = int(p[4])
                        if best_mapq is None or mapq > best_mapq:
                            best_mapq = mapq
        except FileNotFoundError:
            pass
        if best_mapq is not None:
            result[genome_label] = best_mapq
    return result

rows = []
for gene, chrom, tier, basename, note in GENES:
    if tier == "EXCLUDED":
        status, reason = "NOT USED", note
    else:
        fetched = fasta_exists(basename)
        hits = mapped_hits(basename)
        if not fetched:
            status = "NOT USED"
            reason = "expected to be fetched but sequence file missing — check the fetch step's log"
        elif not hits:
            status = "NOT USED"
            reason = "sequence fetched but did not map to any of the 3 genomes (check minimap2 log)"
        else:
            status = "USED"
            reason = f"mapped in {len(hits)}/3 genomes (best mapq: " + \
                      ", ".join(f"{g}={q}" for g, q in hits.items()) + ")"
        if tier == "TIER_B":
            reason = "[PROVISIONAL — unverified accession, see tier_b_provisional_fetches.log] " + reason
    rows.append((gene, chrom, tier, status, reason))

audit_path = f"{MARKER_OUT_DIR}/gene_selection_audit.tsv"
with open(audit_path, "w") as f:
    f.write("Gene\tChromosome\tTier\tStatus\tReason\n")
    for gene, chrom, tier, status, reason in rows:
        f.write(f"{gene}\t{chrom}\t{tier}\t{status}\t{reason}\n")

n_used     = sum(1 for r in rows if r[3] == "USED")
n_not_used = sum(1 for r in rows if r[3] == "NOT USED")
n_gap      = sum(1 for r in rows if r[3].startswith("NOT ATTEMPTED"))

print(f"[INFO] Gene selection audit written to {audit_path}")
print(f"[INFO] {len(rows)} genes from the literature review master table:")
print(f"         USED (mapped in >=1 genome this run): {n_used}")
print(f"         NOT USED (excluded or failed to map):  {n_not_used}")
print(f"         GAPS (never attempted, needs follow-up): {n_gap}")
print()
for gene, chrom, tier, status, reason in rows:
    mark = "OK" if status == "USED" else ("!!" if status.startswith("NOT ATTEMPTED") else "--")
    print(f"  [{mark}] {gene} ({chrom}) - {status}: {reason}")
PYEOF

echo ""
echo "[$(date)] PART 1 DONE"
echo "Outputs in: ${MARKER_OUT_DIR}/"
echo "  sequences/all_markers.fasta            - all marker sequences (all tiers)"
echo "  sequences/PROVISIONAL_MARKERS.txt      - gene names fetched via Tier B (unverified)"
echo "  logs/tier_b_provisional_fetches.log    - what Tier B actually fetched - REVIEW THIS"
echo "  mapping/markers_vs_*.tsv               - positions in each genome"
echo "  marker_positions_summary.tsv           - cross-genome summary table"
echo "  gene_selection_audit.tsv               - every literature-review gene: used/not used and why"
echo "  deschepper_chromosome_markers.pdf/png  - ideogram with marker ticks"


# PART 2 - three-genome synteny ribbon plot + marker overlay

SYNTENY_OUT_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/ccap_synteny"
KNOWN_Y="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/results/tier1_candidate_speudochromosome/known_Y_sequences.fasta"
NGENOMESYN="$PROJECT_ROOT/Applications/NGenomeSyn/bin/NGenomeSyn"

if [[ ! -s "$KNOWN_Y" ]]; then
    echo "[ERROR] KNOWN_Y not found or empty: $KNOWN_Y"
    echo "        This is produced by 02_y_chromosome_pipeline/06_pseudochrom_enrichment"
    echo "        (finding_y_chr_genes_pseudo_chromosomes.slurm), not 05_integration."
    echo "        Run that stage before PART 2 of this script."
    exit 1
fi

mkdir -p "${SYNTENY_OUT_DIR}/filtered" "${SYNTENY_OUT_DIR}/paf" \
         "${SYNTENY_OUT_DIR}/ngenomesyn" "${SYNTENY_OUT_DIR}/plots" \
         "${SYNTENY_OUT_DIR}/known_y_mapping"

RAGTAG_DIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag"
PSEUDO_FA="${RAGTAG_DIR}/ragtag_runs/all_scaffolds/B_dorsalis_T2T/ragtag.scaffold.fasta"
PSEUDO_LABEL="Ccap_PseudoChr"

# Genome paths and labels for the pairwise-alignment/ribbon step
declare -A GENOMES_SYNTENY=(
    ["Ccap_2.1"]="${CCAP21}"
    ["EGII_3.2.1"]="${EGII}"
    ["Deschepper_2024"]="${DESC}"
    ["Ccap_PseudoChr"]="${PSEUDO_FA}"
)

# Order for the plot (top to bottom)
GENOME_ORDER=("Ccap_2.1" "EGII_3.2.1" "Deschepper_2024")

# Each genome needs its own scaffold-size threshold -- a chromosome-scale
# assembly and two fragmented ones can't share one.
declare -A MIN_SCAFFOLD_PER_GENOME=(
    ["Ccap_2.1"]=1000000        # 1 Mb -- unplaced-scaffold assembly, no chromosome-scale contigs to isolate
    ["EGII_3.2.1"]=1000000      # 1 Mb -- same
    ["Deschepper_2024"]=20000000  # 20 Mb -- chromosome-scale; isolates the 7 real pseudo-chromosomes
)
MIN_ALIGN=50000        # 50 kb

# Step 1: Filter to major scaffolds
echo ""
echo "[$(date)] PART 2 / Step 1: Filtering scaffolds (per-genome threshold)..."

for label in "${GENOME_ORDER[@]}"; do
    FA="${GENOMES_SYNTENY[$label]}"
    FILTERED="${SYNTENY_OUT_DIR}/filtered/${label}.fa"
    THIS_MIN="${MIN_SCAFFOLD_PER_GENOME[$label]}"

    # Rebuilt each run so that a threshold change takes effect
    [[ ! -f "${FA}.fai" ]] && samtools faidx "$FA"

    awk -v min="$THIS_MIN" '$2 >= min {print $1}' "${FA}.fai" \
    | while read -r scaf; do
        samtools faidx "$FA" "$scaf"
    done > "$FILTERED"

    # Catches an empty filtered FASTA here with a clear message, instead of
    # an opaque samtools error later.
    if [[ ! -s "$FILTERED" ]]; then
        echo "  [ERROR] ${label}: no scaffold >= ${THIS_MIN} bp -- filtered FASTA would be empty."
        echo "          Lower MIN_SCAFFOLD_PER_GENOME[\"${label}\"] in this script (currently ${THIS_MIN})."
        echo "          Largest scaffolds actually present in ${FA}.fai:"
        sort -k2,2 -rn "${FA}.fai" | head -5 | awk '{print "            "$1" ("$2" bp)"}' || true
        exit 1
    fi

    samtools faidx "$FILTERED"
    N=$(wc -l < "${FILTERED}.fai")
    TOTAL=$(awk '{s+=$2} END{print s}' "${FILTERED}.fai")
    echo "  ${label}: ${N} scaffolds >= $(numfmt --to=iec "$THIS_MIN")b, $(echo "$TOTAL" | numfmt --to=iec)b total"
done

# Step 2: Pairwise minimap2 alignments (adjacent pairs)
echo ""
echo "[$(date)] PART 2 / Step 2: Pairwise alignments..."

for ((i=0; i<${#GENOME_ORDER[@]}-1; i++)); do
    j=$((i+1))
    LA="${GENOME_ORDER[$i]}"
    LB="${GENOME_ORDER[$j]}"
    PAF="${SYNTENY_OUT_DIR}/paf/${LA}_vs_${LB}.paf"
    FA_LA="${SYNTENY_OUT_DIR}/filtered/${LA}.fa"
    FA_LB="${SYNTENY_OUT_DIR}/filtered/${LB}.fa"

    # Reuse a PAF only if it is newer than both inputs
    if [[ -f "$PAF" && -s "$PAF" && "$PAF" -nt "$FA_LA" && "$PAF" -nt "$FA_LB" ]]; then
        echo "  [SKIP] ${LA} vs ${LB}: $(wc -l < "$PAF") alignments (up to date)"
        continue
    fi

    echo "  ${LA} vs ${LB}..."
    minimap2 \
        -x asm5 \
        -t "$THREADS" \
        --secondary=no \
        "${SYNTENY_OUT_DIR}/filtered/${LA}.fa" \
        "${SYNTENY_OUT_DIR}/filtered/${LB}.fa" \
        > "$PAF" \
        2>"${SYNTENY_OUT_DIR}/paf/${LA}_vs_${LB}.log"
    echo "    Alignments: $(wc -l < "$PAF")"
done

# Step 3: Map known Y sequences to all three assemblies
echo ""
echo "[$(date)] PART 2 / Step 3: Mapping known Y sequences..."

for label in "${GENOME_ORDER[@]}"; do
    FA="${SYNTENY_OUT_DIR}/filtered/${label}.fa"
    HITS="${SYNTENY_OUT_DIR}/known_y_mapping/${label}_known_y.tsv"

    # Reuse hits only if newer than the genome
    if [[ -f "$HITS" && -s "$HITS" && "$HITS" -nt "$FA" ]]; then
        echo "  [SKIP] ${label} known Y mapping (up to date)"
        continue
    fi

    minimap2 \
        -a -x asm5 \
        -t "$THREADS" \
        "$FA" "$KNOWN_Y" \
        2>"${SYNTENY_OUT_DIR}/known_y_mapping/${label}_minimap2.log" \
    | samtools view -F 4 \
    | awk 'BEGIN{OFS="\t"} {print $1,$3,$4,$4+length($10),$5}' \
    > "$HITS"

    echo "  ${label}: $(wc -l < "$HITS") known Y hits"
    if [[ -s "$HITS" ]]; then
        echo "    Scaffolds hit:"
        awk '{print "    "$2}' "$HITS" | sort -u
    fi
done

# Step 3b: chromosome label per scaffold. Deschepper scaffolds are labelled
# directly. EGII-3.2.1 and then Ccap_2.1 scaffolds take the label covering most
# of their classified aligned length, if it reaches MIN_CHROM_VOTE_SHARE.
# The labels colour both the genome bars and the ribbons.
echo ""
echo "[$(date)] PART 2 / Step 3b: Deriving per-scaffold chromosome identity (Deschepper -> EGII -> Ccap_2.1)..."

CHROM_LOOKUP="${SYNTENY_OUT_DIR}/scaffold_chromosome_lookup.tsv"

python3 << PYEOF
MIN_CHROM_VOTE_SHARE = 0.5
MIN_ALIGN_FOR_VOTE = 1000   # bp -- drop negligible/spurious alignments before voting

CHR_COLOUR = {
    "Chr1_X": "#56B4E9", "Chr2": "#F0E442", "Chr3": "#CC79A7",
    "Chr4": "#009E73", "Chr5": "#0072B2", "Chr6": "#D55E00", "ChrY": "#E69F00",
}

DESC_Y_SCAFFOLD = "ScaffoldCc_5__1_contigs__length_63380341"
DESC_X_SCAFFOLD = "ScaffoldCc_2__1_contigs__length_122778147"

def classify_deschepper_scaffold(scaffold):
    """Chromosome label of a Deschepper scaffold; Cc_7 is unlabelled."""
    if scaffold == DESC_Y_SCAFFOLD: return "ChrY"
    if scaffold == DESC_X_SCAFFOLD: return "Chr1_X"
    if scaffold.startswith("ScaffoldCc_1_"): return "Chr3"
    if scaffold.startswith("ScaffoldCc_3_"): return "Chr6"
    if scaffold.startswith("ScaffoldCc_4_"): return "Chr5"
    if scaffold.startswith("ScaffoldCc_6_"): return "Chr4"
    return None

desc_fai = "${SYNTENY_OUT_DIR}/filtered/Deschepper_2024.fa.fai"
desc_chrom = {}
with open(desc_fai) as f:
    for line in f:
        scaf = line.split('\t')[0]
        c = classify_deschepper_scaffold(scaf)
        if c:
            desc_chrom[scaf] = c

def majority_vote(paf_path, ref_chrom_lookup, min_share=MIN_CHROM_VOTE_SHARE):
    """Label each PAF target scaffold from the labelled query scaffolds aligned to
    it, weighted by aligned length (columns: 0 qname, 5 tname, 7-8 target span)."""
    totals = {}
    try:
        with open(paf_path) as f:
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 11:
                    continue
                qname, tname = p[0], p[5]
                tstart, tend = int(p[7]), int(p[8])
                alen = abs(tend - tstart)
                if alen < MIN_ALIGN_FOR_VOTE:
                    continue
                chrom = ref_chrom_lookup.get(qname)
                if chrom is None:
                    continue
                totals.setdefault(tname, {}).setdefault(chrom, 0)
                totals[tname][chrom] += alen
    except FileNotFoundError:
        print(f"  [WARNING] {paf_path} not found -- skipping this propagation hop")
        return {}
    result = {}
    for t, chrom_lens in totals.items():
        total = sum(chrom_lens.values())
        best_chrom, best_len = max(chrom_lens.items(), key=lambda kv: kv[1])
        if total > 0 and best_len / total >= min_share:
            result[t] = best_chrom
    return result

egii_chrom = majority_vote("${SYNTENY_OUT_DIR}/paf/EGII_3.2.1_vs_Deschepper_2024.paf", desc_chrom)
ccap_chrom = majority_vote("${SYNTENY_OUT_DIR}/paf/Ccap_2.1_vs_EGII_3.2.1.paf", egii_chrom)

with open("${CHROM_LOOKUP}", "w") as out:
    out.write("genome\tscaffold\tchrom\tcolour\n")
    for scaf, chrom in sorted(desc_chrom.items()):
        out.write(f"Deschepper_2024\t{scaf}\t{chrom}\t{CHR_COLOUR[chrom]}\n")
    for scaf, chrom in sorted(egii_chrom.items()):
        out.write(f"EGII_3.2.1\t{scaf}\t{chrom}\t{CHR_COLOUR[chrom]}\n")
    for scaf, chrom in sorted(ccap_chrom.items()):
        out.write(f"Ccap_2.1\t{scaf}\t{chrom}\t{CHR_COLOUR[chrom]}\n")

print(f"  Deschepper_2024: {len(desc_chrom)} scaffolds directly classified")
print(f"  EGII_3.2.1: {len(egii_chrom)} of the scaffolds aligning to a classified Deschepper "
      f"scaffold reached >= {MIN_CHROM_VOTE_SHARE:.0%} vote share")
print(f"  Ccap_2.1: {len(ccap_chrom)} of the scaffolds aligning to a classified EGII_3.2.1 "
      f"scaffold reached >= {MIN_CHROM_VOTE_SHARE:.0%} vote share")
print(f"  Lookup written to ${CHROM_LOOKUP}")
print("  [NOTE] A scaffold absent from this lookup is not misclassified -- it simply has no")
print("         alignment evidence (yet) reaching the vote-share threshold for any chromosome,")
print("         and will render as an unclassified (grey) genome-bar segment / ribbon below.")
PYEOF

# Step 4: Build NGenomeSyn input files
echo ""
echo "[$(date)] PART 2 / Step 4: Building NGenomeSyn input files..."

CONF_FILE="${SYNTENY_OUT_DIR}/ngenomesyn/ccap_synteny.conf"
> "$CONF_FILE"
echo "SetParaFor = global" >> "$CONF_FILE"

for ((i=0; i<${#GENOME_ORDER[@]}; i++)); do
    LABEL="${GENOME_ORDER[$i]}"
    FA="${SYNTENY_OUT_DIR}/filtered/${LABEL}.fa"
    LEN_FILE="${SYNTENY_OUT_DIR}/ngenomesyn/${LABEL}.len"
    HITS="${SYNTENY_OUT_DIR}/known_y_mapping/${LABEL}_known_y.tsv"
    N=$((i+1))

    # .len file with each scaffold coloured by chromosome. Outside Deschepper, an
    # unlabelled scaffold with a known-Y hit is orange.
    > "$LEN_FILE"

    if [[ -s "$HITS" ]]; then
        Y_SCAFFOLDS=$(awk '{print $2}' "$HITS" | sort -u | tr '\n' '|' | sed 's/|$//')
    else
        Y_SCAFFOLDS=""
    fi

    awk -F'\t' -v g="$LABEL" -v yset="$Y_SCAFFOLDS" '
        BEGIN { if (yset != "") { n = split(yset, ys, "|"); for (i=1;i<=n;i++) is_y[ys[i]]=1 } }
        NR==FNR { if ($1==g) fill[$2]=$4; next }
        {
            scaf=$1; len=$2
            if (scaf in fill)                                  f = fill[scaf]
            else if (g != "Deschepper_2024" && scaf in is_y)    f = "#E69F00"
            else                                                f = "#CCCCCC"
            print scaf"\t1\t"len"\tfill="f
        }
    ' "$CHROM_LOOKUP" "${FA}.fai" >> "$LEN_FILE"

    echo "  ${LABEL}.len: $(wc -l < "$LEN_FILE") scaffolds"
    echo "GenomeInfoFile${N}=${SYNTENY_OUT_DIR}/ngenomesyn/${LABEL}.len" >> "$CONF_FILE"
done

# Add link files
for ((i=0; i<${#GENOME_ORDER[@]}-1; i++)); do
    j=$((i+1))
    LA="${GENOME_ORDER[$i]}"
    LB="${GENOME_ORDER[$j]}"
    PAF="${SYNTENY_OUT_DIR}/paf/${LA}_vs_${LB}.paf"
    LINK="${SYNTENY_OUT_DIR}/ngenomesyn/${LA}_vs_${LB}.link"
    A=$((i+1)); B=$((j+1))

    # PAF: target in cols 6,8,9 - query in cols 1,3,4
    awk -v min="$MIN_ALIGN" \
        'BEGIN{OFS="\t"} {
            alen = ($9>$8) ? $9-$8 : $8-$9
            if (alen >= min) print $6,$8,$9,$1,$3,$4
        }' "$PAF" > "$LINK"

    echo "  ${LA}_vs_${LB}.link: $(wc -l < "$LINK") links"
    echo "LinkFileRef${A}VsRef${B}=${LINK}" >> "$CONF_FILE"
done

# Genome display settings
for ((i=0; i<${#GENOME_ORDER[@]}; i++)); do
    N=$((i+1))
    LABEL="${GENOME_ORDER[$i]}"
    cat >> "$CONF_FILE" << GCONF
SetParaFor = Genome${N}
ChrNameShow=0
GenomeName=${LABEL}
GenomeNameColor=black
ChrWidth=15
ChrSpacing=5
GCONF
done

# Link display
for ((i=0; i<${#GENOME_ORDER[@]}-1; i++)); do
    N=$((i+1))
    echo "SetParaFor = Link${N}" >> "$CONF_FILE"
    echo "fill-opacity=0.5"      >> "$CONF_FILE"
done

echo ""
echo "  Config file: ${CONF_FILE}"

# Step 5: Run NGenomeSyn
echo ""
echo "[$(date)] PART 2 / Step 5: Running NGenomeSyn..."

if [[ ! -x "$NGENOMESYN" ]]; then
    echo "[ERROR] NGenomeSyn not found or not executable: $NGENOMESYN" >&2
    echo "        This is installed by 00_setup_environments.sh - run that first." >&2
    exit 1
fi

SVG_OUT="${SYNTENY_OUT_DIR}/plots/ccap_three_genome_synteny"

"${NGENOMESYN}" \
    -InConf "${CONF_FILE}" \
    -OutPut "${SVG_OUT}" \
    2>&1 | tee "${SYNTENY_OUT_DIR}/plots/ngenomesyn.log"

# Step 6: Post-process SVG - Okabe-Ito ribbon colours, marker overlay
if [[ -f "${SVG_OUT}.svg" ]]; then
    echo "[OK] SVG generated"

    python3 -u << PYEOF
import re
import os
import glob
import sys
import traceback

# Print tracebacks to both output streams
def _excepthook(exc_type, exc_value, exc_tb):
    traceback.print_exception(exc_type, exc_value, exc_tb, file=sys.stdout)
    sys.stdout.flush()
    traceback.print_exception(exc_type, exc_value, exc_tb, file=sys.stderr)
sys.excepthook = _excepthook

svg_in  = "${SVG_OUT}.svg"
svg     = open(svg_in).read()

MARKER_OUT_DIR = "${MARKER_OUT_DIR}"
MAPPING_DIR = f"{MARKER_OUT_DIR}/mapping"
MIN_MAPQ    = 20

# Chromosome and colour of each marker; provisional (Tier B) ticks are dashed
MARKER_META = {
    # Tier A - direct accession
    "CtxA2": {"chr": "Chr1_X", "colour": "#56B4E9", "provisional": False},
    "CtxC1": {"chr": "Chr1_X", "colour": "#56B4E9", "provisional": False},
    "CtxC2_CtxD": {"chr": "Chr1_X", "colour": "#56B4E9", "provisional": False},
    "ctxA_orig": {"chr": "Chr1_X", "colour": "#56B4E9", "provisional": False},
    "ctxC_orig": {"chr": "Chr1_X", "colour": "#56B4E9", "provisional": False},
    "Ccs36": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "MoY": {"chr": "ChrY", "colour": "#E69F00", "provisional": False},
    "Cctra2": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "Ccace2": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "S15": {"chr": "Chr6", "colour": "#D55E00", "provisional": False},
    "S16": {"chr": "Chr6", "colour": "#D55E00", "provisional": False},
    "S18": {"chr": "Chr6", "colour": "#D55E00", "provisional": False},
    "S19": {"chr": "Chr6", "colour": "#D55E00", "provisional": False},
    # Tier A-coord - GeneID + pre-resolved coordinate
    "tsl_LysRS": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "wp": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "white": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "Pgd": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "Zw": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "Sxl": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "Ccdor": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "Cctra": {"chr": "Chr6", "colour": "#D55E00", "provisional": False},
    "Ccdsx": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "nanos": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "vasa": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "zpg": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "Ccper": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "Ccace2_coord": {"chr": "unconfirmed", "colour": "#999999", "provisional": False},
    "peroxiredoxin1": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "slipper": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101458763": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101458006": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101461787": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101455536": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101463496": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101450909": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101457538": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "tsl_cand_LOC101451089": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "pis": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "wds": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "sbr": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "LOC101455833": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "RHG_cluster": {"chr": "Chr6", "colour": "#D55E00", "provisional": False},
    "Hsp70": {"chr": "Chr3", "colour": "#CC79A7", "provisional": False},
    "Sod2": {"chr": "Chr4", "colour": "#009E73", "provisional": False},
    "rb": {"chr": "Chr5", "colour": "#0072B2", "provisional": False},
    "Sod1": {"chr": "Chr6", "colour": "#D55E00", "provisional": False},
    # Tier B - PROVISIONAL, unverified accession
    "PROVISIONAL_Ache": {"chr": "Chr2", "colour": "#F0E442", "provisional": True},
    "PROVISIONAL_beta_tub": {"chr": "Chr2", "colour": "#F0E442", "provisional": True},
    "PROVISIONAL_dp_dark_pupae": {"chr": "Chr3", "colour": "#CC79A7", "provisional": True},
    "PROVISIONAL_d4": {"chr": "Chr3", "colour": "#CC79A7", "provisional": True},
    "PROVISIONAL_P3": {"chr": "Chr3", "colour": "#CC79A7", "provisional": True},
    "PROVISIONAL_R1": {"chr": "Chr3", "colour": "#CC79A7", "provisional": True},
    "PROVISIONAL_R4": {"chr": "Chr3", "colour": "#CC79A7", "provisional": True},
    "PROVISIONAL_DHR3": {"chr": "Chr4", "colour": "#009E73", "provisional": True},
    "PROVISIONAL_EcR": {"chr": "Chr4", "colour": "#009E73", "provisional": True},
    "PROVISIONAL_P2": {"chr": "Chr4", "colour": "#009E73", "provisional": True},
    "PROVISIONAL_R3": {"chr": "Chr4", "colour": "#009E73", "provisional": True},
    "PROVISIONAL_e2": {"chr": "Chr4", "colour": "#009E73", "provisional": True},
    "PROVISIONAL_we": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_or_gene": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_ye": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_Ccs38": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_Vg1": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_Vg2": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_CcPS2a": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_dl": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_e1": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_Ccshi": {"chr": "Chr5", "colour": "#0072B2", "provisional": True},
    "PROVISIONAL_st": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_prm": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_Hsp83": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_Hsp23": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_Hsp26": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_Hsp27": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_C1": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_C4": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_Paramyosin": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_S1": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_d3": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_ds2": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_R2": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_ds1": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_d2": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_P1": {"chr": "Chr6", "colour": "#D55E00", "provisional": True},
    "PROVISIONAL_CcGm2": {"chr": "ChrY", "colour": "#E69F00", "provisional": True},
}

# Y-candidate markers found in sequences/, drawn in black
Y_CANDIDATE_GENES = []
for _fa in sorted(glob.glob(f"{MARKER_OUT_DIR}/sequences/y_candidate_*.fasta")):
    _gene = os.path.splitext(os.path.basename(_fa))[0]
    MARKER_META[_gene] = {"chr": "ChrY_candidate", "colour": "#000000", "provisional": False}
    Y_CANDIDATE_GENES.append(_gene)
print(f"[INFO] Tier Y-candidate markers discovered: {Y_CANDIDATE_GENES}")

# Tier A / Tier A-coord only -- excludes Tier B and the Y-candidate genes.
CONFIDENT_GENES = {gene for gene, meta in MARKER_META.items()
                    if not meta["provisional"] and meta["chr"] != "ChrY_candidate"}

GENOME_ORDER = ["Ccap_2.1", "EGII_3.2.1", "Deschepper_2024"]
MAPPING_FILES = {
    "Ccap_2.1":        f"{MAPPING_DIR}/markers_vs_Ccap2.1.tsv",
    "EGII_3.2.1":      f"{MAPPING_DIR}/markers_vs_EGII_3.2.1.tsv",
    "Deschepper_2024": f"{MAPPING_DIR}/markers_vs_Deschepper.tsv",
}
# Filtered .fai files, matching the drawn genome bars
FAI_FILES = {
    "Ccap_2.1":        "${SYNTENY_OUT_DIR}/filtered/Ccap_2.1.fa.fai",
    "EGII_3.2.1":      "${SYNTENY_OUT_DIR}/filtered/EGII_3.2.1.fa.fai",
    "Deschepper_2024": "${SYNTENY_OUT_DIR}/filtered/Deschepper_2024.fa.fai",
}

# Scaffold offsets from FAI
def load_offsets(fai_path):
    """Cumulative x offset of each scaffold, in .fai order."""
    offsets, cumulative = {}, 0
    try:
        with open(fai_path) as f:
            for line in f:
                p = line.strip().split('\t')
                name, length = p[0], int(p[1])
                offsets[name] = cumulative
                cumulative += length
    except FileNotFoundError:
        pass
    return offsets, cumulative

genome_offsets, genome_totals = {}, {}
for g in GENOME_ORDER:
    offs, total = load_offsets(FAI_FILES[g])
    genome_offsets[g] = offs
    genome_totals[g]  = total

# One tick per gene per genome, at the highest-mapq hit: flagged below
# LOW_MAPQ_THRESHOLD and dropped below DROP_MAPQ_THRESHOLD
LOW_MAPQ_THRESHOLD = 20
DROP_MAPQ_THRESHOLD = 5

def load_all_hits(path):
    """Best (highest-mapq) hit per gene, without hits below DROP_MAPQ_THRESHOLD."""
    best = {}
    dropped = []
    try:
        with open(path) as f:
            for line in f:
                p = line.strip().split('\t')
                if len(p) < 5: continue
                gene, scaf, start, end, mapq = p[0], p[1], int(p[2]), int(p[3]), int(p[4])
                if gene not in MARKER_META: continue
                if mapq < 1: continue   # exclude mapq=0 (unmapped/random)
                mid = (start + end) // 2
                if gene not in best or mapq > best[gene]['mapq']:
                    best[gene] = {'gene': gene, 'scaffold': scaf,
                                  'midpoint': mid, 'mapq': mapq}
    except FileNotFoundError:
        pass
    for gene, hit in list(best.items()):
        if hit['mapq'] < DROP_MAPQ_THRESHOLD:
            dropped.append((gene, hit['scaffold'], hit['mapq']))
            del best[gene]
    if dropped:
        print(f"  [INFO] {path}: dropped (best available mapq < {DROP_MAPQ_THRESHOLD}, "
              f"not just flagged low-confidence): {dropped}")
    return {gene: [hit] for gene, hit in best.items()}

genome_hits = {g: load_all_hits(MAPPING_FILES[g]) for g in GENOME_ORDER}

for g in GENOME_ORDER:
    print(f"\n=== {g} ===")
    hits = genome_hits.get(g, {})
    offsets = genome_offsets[g]
    total = genome_totals[g]
    for gene, hit_list in sorted(hits.items()):
        for hit in hit_list:
            scaf_off = offsets.get(hit['scaffold'])
            if scaf_off is None:
                print(f"  {gene}: scaffold {hit['scaffold']} NOT IN FAI")
            else:
                abs_pos = scaf_off + hit['midpoint']
                frac = abs_pos / total
                print(f"  {gene}: scaffold={hit['scaffold'][:30]} mid={hit['midpoint']:,} frac={frac:.4f} mapq={hit['mapq']}")

# Tier B genes with no mapped sequence are placed on their cited arm, on the
# Deschepper row only, the one assembly with chromosome-scale scaffolds
BAND_ARM = {
    "Ache": None, "beta_tub": None,
    "dp_dark_pupae": "R", "d4": "L", "P3": "L", "R1": "L", "R4": "L",
    "DHR3": "L", "EcR": "R", "P2": "L", "R3": "L", "e2": "R",
    "we": None, "or_gene": None, "ye": None,
    "Ccs38": "L", "Vg1": "L", "Vg2": "L", "CcPS2a": "L", "dl": "L", "e1": "L", "Ccshi": None,
    "st": "L", "prm": None, "Hsp83": "R", "Hsp23": "L", "Hsp26": "L", "Hsp27": "L",
    "C1": "L", "C4": "L", "Paramyosin": "L", "S1": "L", "d3": "L", "ds2": "L", "R2": "L",
    "ds1": "R", "d2": "R", "P1": "R", "CcGm2": None,
}

DESC_Y_SCAFFOLD = "ScaffoldCc_5__1_contigs__length_63380341"
DESC_X_SCAFFOLD = "ScaffoldCc_2__1_contigs__length_122778147"

def classify_deschepper_scaffold(scaffold):
    """Chromosome label of a Deschepper scaffold; Cc_7 is unlabelled."""
    if scaffold == DESC_Y_SCAFFOLD: return "ChrY"
    if scaffold == DESC_X_SCAFFOLD: return "Chr1_X"
    if scaffold.startswith("ScaffoldCc_1_"): return "Chr3"
    if scaffold.startswith("ScaffoldCc_3_"): return "Chr6"
    if scaffold.startswith("ScaffoldCc_4_"): return "Chr5"
    if scaffold.startswith("ScaffoldCc_6_"): return "Chr4"
    return None

desc_chrom_scaffolds = {}
for scaf, off in genome_offsets.get("Deschepper_2024", {}).items():
    chrom = classify_deschepper_scaffold(scaf)
    if chrom is not None:
        desc_chrom_scaffolds.setdefault(chrom, []).append((scaf, off))

band_only_hits = {"Deschepper_2024": {}}
desc_hits = genome_hits.get("Deschepper_2024", {})
desc_offsets = genome_offsets.get("Deschepper_2024", {})
desc_fai_lengths = {}
try:
    with open(FAI_FILES["Deschepper_2024"]) as f:
        for line in f:
            p = line.strip().split('\t')
            desc_fai_lengths[p[0]] = int(p[1])
except FileNotFoundError:
    pass

# Genes sharing an arm are spread so each is visible
band_only_candidates = []   # (gene, scaf, length, arm)
for gene, meta in MARKER_META.items():
    if not meta.get("provisional", False): continue
    if gene in desc_hits: continue   # already sequence-mapped -- keep that, don't override
    bare = gene.replace("PROVISIONAL_", "")
    if bare not in BAND_ARM: continue
    scaffolds = desc_chrom_scaffolds.get(meta["chr"])
    if not scaffolds: continue
    scaf, off = scaffolds[0]   # unique for every chromosome that has any Tier B gene (see caveat above)
    length = desc_fai_lengths.get(scaf)
    if not length: continue
    band_only_candidates.append((gene, scaf, length, BAND_ARM[bare]))

from collections import defaultdict
by_arm_group = defaultdict(list)
for gene, scaf, length, arm in band_only_candidates:
    by_arm_group[(scaf, arm)].append((gene, length))

for (scaf, arm), members in by_arm_group.items():
    members.sort()
    arm_base = 0.08 if arm == "L" else 0.58 if arm == "R" else 0.35
    arm_span = 0.34 if arm in ("L", "R") else 0.30
    n = len(members)
    for i, (gene, length) in enumerate(members):
        spread = (i / (n - 1)) if n > 1 else 0.5
        local_mid = length * (arm_base + spread * arm_span)
        band_only_hits["Deschepper_2024"][gene] = [{
            'gene': gene, 'scaffold': scaf, 'midpoint': int(local_mid), 'mapq': None,
        }]

print(f"\n[INFO] Band-only genes placed on Deschepper_2024 (no sequence, positioned by cited arm): "
      f"{sorted(band_only_hits['Deschepper_2024'])}")


# Parse SVG for genome row y-positions
text_labels = re.findall(r'<text[^>]*\by="([0-9.]+)"[^>]*>([^<]+)</text>', svg)
label_y = {label.strip(): float(y) for y, label in text_labels}
print("SVG genome labels found:", list(label_y.keys()))

# Find x-extent of each row from path coordinates
coords = [(float(m.group(1)), float(m.group(2)))
          for m in re.finditer(r'[ML]\s*([\d.]+)\s+([\d.]+)', svg)]

row_extents = {}
for g in GENOME_ORDER:
    svglbl = g
    if svglbl not in label_y:
        for lbl in label_y:
            if g.replace('_','').lower() in lbl.replace('_','').lower():
                svglbl = lbl; break
    if svglbl not in label_y:
        print(f"  [SKIP] {g} label not found in SVG"); continue
    row_y = label_y[svglbl]
    nearby = [x for x, y in coords if abs(y - row_y) <= 100]
    if nearby:
        row_extents[g] = (row_y, min(nearby), max(nearby))
        print(f"  {g}: y={row_y:.0f} x=[{min(nearby):.0f},{max(nearby):.0f}]")

# Each ribbon takes a pale shade of the chromosome colour of its most reliable end
# (Deschepper, then EGII-3.2.1, then Ccap_2.1); unlabelled ribbons are grey
SCAFFOLD_CHROM = {}   # (genome, scaffold) -> (chrom, colour_hex)
try:
    with open("${CHROM_LOOKUP}") as f:
        next(f)
        for line in f:
            genome, scaf, chrom, colour = line.rstrip("\n").split("\t")
            SCAFFOLD_CHROM[(genome, scaf)] = (chrom, colour)
except FileNotFoundError:
    pass
print(f"[INFO] Loaded {len(SCAFFOLD_CHROM)} scaffold->chromosome assignments for ribbon colouring")

REF_PRIORITY = {"Deschepper_2024": 0, "EGII_3.2.1": 1, "Ccap_2.1": 2}
NEUTRAL_FILL, NEUTRAL_STROKE = (200, 200, 200), (140, 140, 140)

def lighten_hex(hex_colour, factor=0.72):
    h = hex_colour.lstrip("#")
    r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    return (int(r + (255 - r) * factor), int(g + (255 - g) * factor), int(b + (255 - b) * factor))

def hex_to_rgb(hex_colour):
    h = hex_colour.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)

def row_to_genome(y):
    """Genome row nearest to y, within 20 px."""
    best_g, best_d = None, 1e9
    for g in GENOME_ORDER:
        if g not in row_extents:
            continue
        d = abs(y - row_extents[g][0])
        if d < best_d:
            best_g, best_d = g, d
    return best_g if best_d <= 20 else None

def offset_to_scaffold(genome, abs_pos):
    offs = genome_offsets.get(genome, {})
    best, best_off = None, -1
    for scaf, off in offs.items():
        if off <= abs_pos and off > best_off:
            best, best_off = scaf, off
    return best

def ribbon_style(match):
    d_attr = match.group(1)
    coords = [(float(x), float(y)) for x, y in re.findall(r'([\d.]+)\s+([\d.]+)', d_attr)]
    by_genome = {}
    for x, y in coords:
        g = row_to_genome(y)
        if g:
            by_genome.setdefault(g, []).append(x)
    if len(by_genome) != 2:
        return match.group(0)   # can't identify both rows this ribbon connects -- leave as-is

    ref_genome = min(by_genome, key=lambda g: REF_PRIORITY.get(g, 9))
    x_mid = sum(by_genome[ref_genome]) / len(by_genome[ref_genome])
    row_y, x_min, x_max = row_extents[ref_genome]
    total = genome_totals.get(ref_genome, 0)
    entry = None
    if total > 0 and x_max > x_min:
        frac = (x_mid - x_min) / (x_max - x_min)
        scaf = offset_to_scaffold(ref_genome, frac * total)
        if scaf:
            entry = SCAFFOLD_CHROM.get((ref_genome, scaf))

    if entry is None:
        fr, fg, fb = NEUTRAL_FILL
        sr, sg, sb = NEUTRAL_STROKE
    else:
        _, colour_hex = entry
        fr, fg, fb = lighten_hex(colour_hex)
        sr, sg, sb = lighten_hex(colour_hex, factor=0.25)  # stroke stays more saturated than fill, for definition

    new_style = (f'fill: rgb({fr},{fg},{fb}); fill-opacity: 0.4; '
                 f'stroke: rgb({sr},{sg},{sb}); stroke-opacity: 0.6; stroke-width: 1')
    return f'<path d="{d_attr}" style="{new_style}" />'

svg_ribbons = re.sub(r'<path d="([^"]+)" style="[^"]*"\s*/>', ribbon_style, svg)

# Main figure: the most robust markers per chromosome. Supplementary figure: every
# Tier A and A-coord marker. Chr2 has no marker.
MAIN_GENES = [
    "CtxA2", "ctxA_orig",      # Chr1 (X)
    "Hsp70",                   # Chr3 (only one with real evidence)
    "Sod2",                    # Chr4 (only one with real evidence)
    "Zw", "Pgd",                # Chr5
    "Cctra", "S18",             # Chr6
    "MoY",                      # Chr Y
]

# Tick/label sizing and stacking constants - used by both variants below.
TICK_H     = 22
TICK_W     = 2.5
FONT_SZ    = 8
PAD        = 3
LEVEL_GAP  = FONT_SZ + PAD * 2 + 3   # vertical space added per stacked level
MAX_LEVEL  = 5                        # cap runaway stacking in dense clusters

CHR_DISPLAY = {
    # "Proto" prefix: assignments rest on marker/synteny evidence, not an
    # independent genetic map or karyotype.
    "Chr1_X": "Proto Chr 1 (X)", "Chr2": "Proto Chr 2", "Chr3": "Proto Chr 3",
    "Chr4": "Proto Chr 4", "Chr5": "Proto Chr 5", "Chr6": "Proto Chr 6",
    "ChrY": "Proto Chr Y", "unconfirmed": None,
    "ChrY_candidate": "Chr Y candidate (this project's own integration pipeline, not literature)",
}
CHR_ORDER = ["Chr1_X", "Chr2", "Chr3", "Chr4", "Chr5", "Chr6", "ChrY", "ChrY_candidate"]

def build_marker_svg(svg_base, gene_filter, out_path, title_suffix=""):
    """Write svg_base with marker ticks and a legend; gene_filter=None draws every tick."""
    svg_v = svg_base

    # Build marker tick SVG elements
    # Labels are stacked so that neighbours do not overlap
    ticks_svg = '\n\t<!-- Chromosome marker ticks -->\n'
    used_chroms, used_confidence = set(), set()
    for g in GENOME_ORDER:
        if g not in row_extents: continue
        row_y, x_min, x_max = row_extents[g]
        x_span  = x_max - x_min
        total   = genome_totals.get(g, 0)
        if total == 0 or x_span == 0: continue
        offsets = genome_offsets[g]
        hits    = dict(genome_hits.get(g, {}))
        hits.update(band_only_hits.get(g, {}))   # band-only ticks only ever populated for Deschepper_2024
        if gene_filter is not None:
            hits = {gene: v for gene, v in hits.items() if gene in gene_filter}

        row_ticks = []
        for gene, hit_list in hits.items():
            colour      = MARKER_META[gene]['colour']
            provisional = MARKER_META[gene].get('provisional', False)
            band_only   = gene in band_only_hits.get(g, {})
            hit = hit_list[0]
            # band-only ticks have no real mapq (mapq is None -- see
            # band_only_hits construction); only sequence-mapped ticks can
            # be low-confidence in the mapq sense.
            low_mapq = (not band_only) and hit.get('mapq') is not None and hit['mapq'] < LOW_MAPQ_THRESHOLD
            suffix      = '*' if band_only else ('~' if low_mapq else ('?' if provisional else ''))
            label_text  = gene.replace('PROVISIONAL_', '') + suffix
            scaf_off = offsets.get(hit['scaffold'])
            if scaf_off is None: continue
            abs_pos = scaf_off + hit['midpoint']
            frac    = abs_pos / total
            svg_x   = x_min + frac * x_span
            lbl_w   = len(label_text) * FONT_SZ * 0.6 + PAD * 2
            row_ticks.append({'gene': gene, 'svg_x': svg_x, 'colour': colour,
                               'provisional': provisional, 'band_only': band_only,
                               'low_mapq': low_mapq,
                               'label_text': label_text, 'lbl_w': lbl_w})
            used_chroms.add(MARKER_META[gene]['chr'])
            used_confidence.add('band_only' if band_only else
                                 ('low_mapq' if low_mapq else
                                  ('provisional' if provisional else 'confirmed')))

        row_ticks.sort(key=lambda t: t['svg_x'])
        level_last_right = []
        for t in row_ticks:
            left = t['svg_x'] - t['lbl_w'] / 2
            lvl = 0
            while lvl < len(level_last_right) and left < level_last_right[lvl] + 4:
                lvl += 1
            lvl = min(lvl, MAX_LEVEL)
            if lvl == len(level_last_right):
                level_last_right.append(t['svg_x'] + t['lbl_w'] / 2)
            else:
                level_last_right[lvl] = t['svg_x'] + t['lbl_w'] / 2
            t['level'] = lvl

        ticks_svg += f'\t<!-- {g} markers -->\n'
        for t in row_ticks:
            svg_x, colour       = t['svg_x'], t['colour']
            provisional, level  = t['provisional'], t['level']
            band_only           = t['band_only']
            low_mapq            = t['low_mapq']
            label_text, lbl_w   = t['label_text'], t['lbl_w']
            # Line style: solid confirmed, long dash low mapq, dashed Tier B, dotted band-only
            if band_only:
                dash_attr = ' stroke-dasharray="1,2"'
            elif low_mapq:
                dash_attr = ' stroke-dasharray="6,2"'
            elif provisional:
                dash_attr = ' stroke-dasharray="3,2"'
            else:
                dash_attr = ''

            y_bottom = row_y + TICK_H // 2
            y_top    = (row_y - TICK_H // 2) - level * LEVEL_GAP

            ticks_svg += (
                f'\t<line x1="{svg_x:.1f}" y1="{y_top:.1f}" '
                f'x2="{svg_x:.1f}" y2="{y_bottom:.1f}" '
                f'stroke="{colour}" stroke-width="{TICK_W}" stroke-opacity="0.95"{dash_attr}/>\n')

            lbl_h = FONT_SZ + PAD * 2
            lbl_x = svg_x - lbl_w / 2
            lbl_y = y_top - lbl_h - 2
            ticks_svg += (
                f'\t<rect x="{lbl_x:.1f}" y="{lbl_y:.1f}" '
                f'width="{lbl_w:.1f}" height="{lbl_h:.1f}" '
                f'fill="white" fill-opacity="0.85" rx="2" '
                f'stroke="{colour}" stroke-width="0.5"{dash_attr}/>\n')
            ticks_svg += (
                f'\t<text x="{svg_x:.1f}" y="{lbl_y + FONT_SZ:.1f}" '
                f'font-family="Arial" font-size="{FONT_SZ}" '
                f'fill="black" font-weight="bold" font-style="{"italic" if (provisional or band_only or low_mapq) else "normal"}" '
                f'text-anchor="middle">{label_text}</text>\n')

    # Legend, scoped to what this variant actually shows
    # The legend lists only the chromosomes and line styles drawn
    legend_items = []
    for chrom in CHR_ORDER:
        if chrom in used_chroms:
            legend_items.append((MARKER_META_CHR_COLOUR[chrom], "solid", CHR_DISPLAY[chrom]))
    if "unconfirmed" in used_chroms:
        legend_items.append(("#999999", "solid", "Chromosome not stated in source (unconfirmed)"))
    if "low_mapq" in used_confidence:
        legend_items.append(("#333333", "longdash", f"Confidence: long-dash (~) = mapped, but best available mapping quality < {LOW_MAPQ_THRESHOLD} -- position unreliable (genes below mapq {DROP_MAPQ_THRESHOLD} are dropped from this genome entirely, not shown at all)"))
    if "provisional" in used_confidence:
        legend_items.append(("#333333", "dashed", "Confidence: dashed = Tier B, sequence found but unverified (see tier_b_provisional_fetches.log)"))
    if "band_only" in used_confidence:
        legend_items.append(("#333333", "dotted", "Confidence: dotted (*) = band-only, no sequence -- positioned by cited arm only, Deschepper_2024 row only"))

    LEGEND_ITEM_H = 26
    legend_box_height = len(legend_items) * LEGEND_ITEM_H + 40
    legend_padding = legend_box_height + 30

    # Room above the first row for stacked labels
    TOP_PADDING = int(MAX_LEVEL * LEVEL_GAP) + 30

    m = re.search(r'<svg height="(\d+)" width="(\d+)"', svg_v)
    if m:
        orig_h, orig_w = int(m.group(1)), int(m.group(2))
        new_h = 900 + legend_padding + TOP_PADDING
        new_w = int(orig_w * 900 / orig_h)
        svg_v = svg_v.replace(
            f'<svg height="{orig_h}" width="{orig_w}"',
            f'<svg height="{new_h}" width="{new_w}" '
            f'viewBox="0 -{TOP_PADDING} {orig_w} {orig_h + legend_padding + TOP_PADDING}"', 1)
    else:
        orig_w, orig_h = 1200, 900

    lx = 50
    ly = orig_h + 40
    legend = '\n\t<!-- Legend -->\n'
    legend += (f'\t<rect x="{lx-10}" y="{ly-28}" width="620" height="{legend_box_height}" '
               f'fill="white" stroke="#CCCCCC" stroke-width="1" rx="4"/>\n')
    legend += (f'\t<text x="{lx}" y="{ly-10}" font-family="Arial" font-size="12" '
               f'font-weight="bold" fill="black">Legend{title_suffix}</text>\n')
    LEGEND_DASH = {"dashed": ' stroke-dasharray="3,2"', "dotted": ' stroke-dasharray="1,2"',
                   "longdash": ' stroke-dasharray="6,2"'}
    for j,(col,style,lbl) in enumerate(legend_items):
        y = ly + 8 + j*LEGEND_ITEM_H
        dash = LEGEND_DASH.get(style, '')
        legend += f'\t<rect x="{lx}" y="{y}" width="16" height="12" fill="{col}" stroke="#888" stroke-width="0.5"{dash}/>\n'
        legend += f'\t<text x="{lx+24}" y="{y+10}" font-family="Arial" font-size="10" fill="black">{lbl}</text>\n'

    svg_v = svg_v.replace('</svg>', ticks_svg + legend + '</svg>', 1)
    open(out_path, 'w').write(svg_v)
    print(f"[OK] {out_path} ({len(used_chroms)} chromosomes, confidence styles: {sorted(used_confidence)})")

MARKER_META_CHR_COLOUR = {
    "Chr1_X": "#56B4E9", "Chr2": "#F0E442", "Chr3": "#CC79A7",
    "Chr4": "#009E73", "Chr5": "#0072B2", "Chr6": "#D55E00", "ChrY": "#E69F00",
    "ChrY_candidate": "#000000",
}

build_marker_svg(svg_ribbons, MAIN_GENES, "${SVG_OUT}_main_final.svg",
                  " (main — most robust identifier(s) per chromosome)")
build_marker_svg(svg_ribbons, CONFIDENT_GENES, "${SVG_OUT}_supplementary_final.svg")
if Y_CANDIDATE_GENES:
    build_marker_svg(svg_ribbons, Y_CANDIDATE_GENES, "${SVG_OUT}_tier1_candidates_final.svg",
                      " Tier 1 Y-candidates")
else:
    print("[INFO] No Tier Y-candidate markers staged this run -- skipping "
          "_tier1_candidates_final.svg (see PART 1 / Step 1f warnings above)")
PYEOF

    # Neutral, hypothesis and rallis variants, then A4-width layouts of the main and
    # Y-candidate figures
    VARIANT_SCRIPTS="${SLURM_SUBMIT_DIR:-$PWD}/02_scripts"
    if [[ -f "${VARIANT_SCRIPTS}/10_synteny_variants.py" ]]; then
        for fig in main supplementary tier1_candidates; do
            FINAL_SVG="${SVG_OUT}_${fig}_final.svg"
            [[ -s "$FINAL_SVG" ]] || continue
            # The Y-candidate figure is self-explanatory without a legend.
            LEGEND_FLAG=""; [[ "$fig" == "tier1_candidates" ]] && LEGEND_FLAG="--no-legend"
            python3 "${VARIANT_SCRIPTS}/10_synteny_variants.py" "$FINAL_SVG" "${SVG_OUT}_${fig}" $LEGEND_FLAG
            [[ "$fig" == "supplementary" ]] && continue
            for variant in neutral hypothesis rallis; do
                python3 "${VARIANT_SCRIPTS}/09_synteny_figure_layout.py" \
                    "${SVG_OUT}_${fig}_${variant}_final.svg" "${SVG_OUT}_${fig}_${variant}_a4.svg" \
                    --png "${SVG_OUT}_${fig}_${variant}_a4.png" --pdf "${SVG_OUT}_${fig}_${variant}_a4.pdf" $LEGEND_FLAG
            done
        done
    else
        echo "[WARNING] ${VARIANT_SCRIPTS}/10_synteny_variants.py not found -- skipping figure variants (submit from the 03_tephritid_synteny folder)"
    fi

else
    echo "[WARNING] No SVG produced - check ${SYNTENY_OUT_DIR}/plots/ngenomesyn.log"
fi

echo ""
echo "[$(date)] PART 2 DONE"
echo ""
echo "Key outputs:"
echo "  Known Y mapping:  ${SYNTENY_OUT_DIR}/known_y_mapping/"
echo "  NGenomeSyn input: ${SYNTENY_OUT_DIR}/ngenomesyn/"
echo "  Chromosome lookup: ${SYNTENY_OUT_DIR}/scaffold_chromosome_lookup.tsv"
echo "  Main SVG:              ${SYNTENY_OUT_DIR}/plots/ccap_three_genome_synteny_main_final.svg"
echo "  Supplementary SVG:     ${SYNTENY_OUT_DIR}/plots/ccap_three_genome_synteny_supplementary_final.svg (Tier A / Tier A-COORD markers only)"
echo "  Tier 1 candidates SVG: ${SYNTENY_OUT_DIR}/plots/ccap_three_genome_synteny_tier1_candidates_final.svg"
echo "  Figure variants:       ${SYNTENY_OUT_DIR}/plots/ccap_three_genome_synteny_<main|supplementary|tier1_candidates>_<neutral|hypothesis|rallis>_final.svg (and _a4.svg, _a4.png and _a4.pdf for main and tier1_candidates)"

echo ""
echo "[$(date)] PIPELINE COMPLETE (PART 1 + PART 2)"
