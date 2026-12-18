#!/bin/bash
#SBATCH --job-name=ragtag_pseudochromosomes
#SBATCH --partition=compute
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/ragtag_pipeline_%j.out
#SBATCH --error=logs/ragtag_pipeline_%j.err
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END

# RagTag scaffolding of C. capitata EGII-3.2.1 against chromosome-level tephritid
# genomes, then grouping of the scaffolds that the references place together.
# Writes the step scripts to RagTag/scripts and runs them in order.
# Submit from the RagTag project directory, which must contain logs/.


# 0. Project structure

# Project directory, exported for the generated scripts
export PROJECT_ROOT="/path/to/your/project"

mkdir -p $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/{scripts,logs,target_genome,ragtag_runs,final_results,references_chromosome_level}

# 1. Create conda environment

module load python/anaconda/2023.07/3.11.4
module load mamba

source activate ragtag_env

which ragtag.py
which minimap2
which samtools
which datasets
which wget
which seqkit

ragtag.py --version
minimap2 --version
samtools --version
datasets --version
seqkit version


# 2. Place target genome

# full target genome 

cp $PROJECT_ROOT/Genomes/Long_Read/long_read_egii321/GCA_905071925.1_genomic.fna.gz $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long.fa.gz
# Remove very small scaffolds (<10 kb)
seqkit seq -m 10000 \
$PROJECT_ROOT/Genomes/Long_Read/long_read_egii321/GCA_905071925.1_genomic.fna.gz \
> $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long_min10kb.fa

# Uncompress original target genome
gunzip -f $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long.fa.gz

# Index FASTA
samtools faidx $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long.fa
samtools faidx $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long_min10kb.fa

ls -lh $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long_min10kb.fa


# 3. Download chromosome-scale reference assemblies

cat > $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/01_references_download.sh <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

# Downloads tephritid reference genomes for RagTag pseudochromosome scaffolding.
# Includes all available Y chromosome assemblies to enable pseudo-Y construction.

OUTDIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/references_chromosome_level"
mkdir -p "${OUTDIR}"
cd "${OUTDIR}"

module load python/anaconda/2023.07/3.11.4 || true
source activate ragtag_env || true

# Deschepper et al. 2024 - Hi-C scaffolded tephritid genomes (Zenodo)
# Ceratitis capitata, Ceratitis quilicii, Zeugodacus cucurbitae
echo "Downloading Deschepper 2024 assemblies..."
mkdir -p Deschepper_2024
cd Deschepper_2024

for FILE in \
    Ccapitata_DDBJ_100Ngaps.fa \
    Ccapitata_DDBJ_100Ngaps.gff \
    Cquilicii_DDBJ_100Ngaps.fa \
    Cquilicii_DDBJ_100Ngaps.gff \
    Zcucurbitae_DDBJ_100Ngaps.fa \
    Zcucurbitae_DDBJ_100Ngaps.gff; do
    [[ -f "$FILE" ]] && echo "  Exists: $FILE" || \
        wget -c "https://zenodo.org/records/13928607/files/${FILE}"
done

cd "${OUTDIR}"

# B. dorsalis chromosome-level assembly GCF_023373825.1 (autosomes and X)
echo "Downloading B. dorsalis GCF_023373825.1..."
mkdir -p B_dorsalis_GCF_023373825.1
cd B_dorsalis_GCF_023373825.1

if [[ ! -f "B_dorsalis_GCF_023373825.1.zip" ]]; then
    datasets download genome accession GCF_023373825.1 \
        --include genome,gff3,seq-report \
        --filename B_dorsalis_GCF_023373825.1.zip
    unzip -o B_dorsalis_GCF_023373825.1.zip
else
    echo "  Already exists"
fi

cd "${OUTDIR}"

# B. oleae chromosome-level assembly GCF_042242935.1 (X and Y)
echo "Downloading B. oleae GCF_042242935.1 (X + Y)..."
mkdir -p B_oleae_GCF_042242935.1
cd B_oleae_GCF_042242935.1

if [[ ! -f "B_oleae_GCF_042242935.1.zip" ]]; then
    datasets download genome accession GCF_042242935.1 \
        --include genome,gff3,seq-report \
        --filename B_oleae_GCF_042242935.1.zip
    unzip -o B_oleae_GCF_042242935.1.zip
else
    echo "  Already exists"
fi

cd "${OUTDIR}"

# B. dorsalis telomere-to-telomere assembly (X and Y), located by NCBI search
echo "Downloading B. dorsalis T2T 2025 (X + Y)..."
mkdir -p B_dorsalis_T2T_2025
cd B_dorsalis_T2T_2025

# Attempt to find the accession via NCBI E-utils
ACCESSION=$(curl -s \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=assembly&term=Bactrocera+dorsalis+T2T+2025&retmode=json" \
    | python3 -c \
    "import sys,json; d=json.load(sys.stdin); print(d.get('esearchresult',{}).get('idlist',[''])[0])" \
    2>/dev/null || echo "")

if [[ -n "$ACCESSION" ]]; then
    echo "  Found accession: $ACCESSION"
    datasets download genome accession "$ACCESSION" \
        --include genome,gff3,seq-report \
        --filename B_dorsalis_T2T_2025.zip
    unzip -o B_dorsalis_T2T_2025.zip
else
    echo "  WARNING: Could not auto-find T2T accession"
    echo "  Check https://www.ncbi.nlm.nih.gov/datasets/genome/?taxon=79154"
    echo "  Then rerun: datasets download genome accession <ACCESSION> \\"
    echo "    --include genome,gff3,seq-report --filename B_dorsalis_T2T_2025.zip"
fi

cd "${OUTDIR}"

# Confirm Y chromosome presence in newly downloaded assemblies
echo ""
echo "Checking chromosome content of new assemblies..."

for DIR in B_oleae_GCF_042242935.1 B_dorsalis_T2T_2025; do
    JSONL=$(find "${OUTDIR}/${DIR}" -name "sequence_report.jsonl" 2>/dev/null | head -1)
    [[ -z "$JSONL" ]] && continue
    echo ""
    echo "--- ${DIR} ---"
    python3 << PYEOF
import json
with open("${JSONL}") as f:
    for line in f:
        r = json.loads(line)
        print("  {acc}  chr={name}  seq={seq}  len={length:,}".format(
            acc    = r.get('refseqAccession', r.get('genbankAccession','?')),
            name   = r.get('chromosomeName','?'),
            seq    = r.get('sequenceName','?'),
            length = r.get('length', 0)
        ))
PYEOF
done

# Index all assemblies and print summary statistics
echo ""
echo "Indexing assemblies..."

find "${OUTDIR}" -type f \( -name "*.fa" -o -name "*.fna" \) \
    ! -name "*_from_genomic*" \
| while read -r fa; do
    echo ""
    echo "--- ${fa} ---"
    samtools faidx "${fa}" 2>/dev/null || { echo "  faidx failed"; continue; }
    TOTAL=$(awk '{s+=$2} END{print s}' "${fa}.fai")
    NSEQ=$(wc -l < "${fa}.fai")
    echo "  ${TOTAL} bp across ${NSEQ} sequences"
    echo "  Top sequences:"
    sort -k2,2nr "${fa}.fai" | head -10 | \
        awk '{printf "    %-40s %d bp\n", $1, $2}'
done

echo ""
echo "Done."
EOF

chmod +x $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/01_references_download.sh

bash $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/01_references_download.sh

# 4. Test RagTag with C. capitata reference
cat > $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/02.1_ragtag_test.sh <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

module load python/anaconda/2023.07/3.11.4
source activate ragtag_env

WORKDIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/test_run"

mkdir -p "${WORKDIR}"
cd "${WORKDIR}"

REF="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/references_chromosome_level/Deschepper_2024/Ccapitata_DDBJ_100Ngaps.fa"
QUERY="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long_min10kb.fa"

echo "Checking files:"
ls -lh "${REF}"
ls -lh "${QUERY}"

ragtag.py scaffold \
    -t 8 \
    -u \
    -o ragtag_test \
    "${REF}" \
    "${QUERY}"

samtools faidx ragtag_test/ragtag.scaffold.fasta

echo "Top scaffolded sequences:"
sort -k2,2nr ragtag_test/ragtag.scaffold.fasta.fai | head -20

echo "RagTag stats:"
cat ragtag_test/ragtag.scaffold.stats
EOF
chmod +x $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/02.1_ragtag_test.sh

bash $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/02.1_ragtag_test.sh

# 5. Run RagTag against all references for both target genomes
cat > $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/02_Run_RagTag_all_species.sh <<'EOF'
#!/usr/bin/env bash
#SBATCH --job-name=ragtag_tephritids
#SBATCH --partition=hmem
#SBATCH --qos=hmem
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=7-00:00:00
#SBATCH --output=logs/ragtag_%x_%j.out
#SBATCH --error=logs/ragtag_%x_%j.err
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END

# Scaffolds the EGII-3.2.1 assembly against each reference with RagTag

set -euo pipefail
trap 'echo "ERROR at line $LINENO: $BASH_COMMAND"' ERR

module load python/anaconda/2023.07/3.11.4
source activate ragtag_env

PROJECT_DIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag"
REF_DIR="${PROJECT_DIR}/references_chromosome_level"
RUN_DIR="${PROJECT_DIR}/ragtag_runs"
LOG_DIR="${PROJECT_DIR}/logs"

mkdir -p "${RUN_DIR}" "${LOG_DIR}"

which ragtag.py
which minimap2
which samtools

# Target genomes
declare -A TARGETS
TARGETS["all_scaffolds"]="${PROJECT_DIR}/target_genome/medfly_long.fa"
TARGETS["over10kb"]="${PROJECT_DIR}/target_genome/medfly_long_min10kb.fa"

# Reference genomes
# Existing references (no Y chromosome assembled)
declare -A REFS
REFS["C_capitata"]="${REF_DIR}/Deschepper_2024/Ccapitata_DDBJ_100Ngaps.fa"
REFS["C_quilicii"]="${REF_DIR}/Deschepper_2024/Cquilicii_DDBJ_100Ngaps.fa"
REFS["Z_cucurbitae"]="${REF_DIR}/Deschepper_2024/Zcucurbitae_DDBJ_100Ngaps.fa"
REFS["B_dorsalis"]="${REF_DIR}/B_dorsalis_GCF_023373825.1/ncbi_dataset/data/GCF_023373825.1/GCF_023373825.1_ASM2337382v1_genomic.fna"

# References with an assembled Y
REFS["B_oleae_Y"]="${REF_DIR}/B_oleae_GCF_042242935.1/ncbi_dataset/data/GCF_042242935.1/GCF_042242935.1_idBacOlea1_genomic.fna"

# Download this FASTA manually if it is absent
REFS["B_dorsalis_T2T"]="${REF_DIR}/B_dorsalis_T2T_2025/B_dorsalis_T2T_GWHFHGK00000000.fasta"

# RagTag function
run_ragtag () {
    local TARGET_NAME="$1"
    local REF_NAME="$2"

    local TARGET_FASTA="${TARGETS[$TARGET_NAME]}"
    local REF_FASTA="${REFS[$REF_NAME]}"
    local OUTDIR="${RUN_DIR}/${TARGET_NAME}/${REF_NAME}"

    # Skip if reference file not found
    if [[ ! -f "$REF_FASTA" ]]; then
        echo "WARNING: Reference not found for ${REF_NAME}: ${REF_FASTA}"
        echo "         Skipping - update accession path and rerun"
        return 0
    fi

    # Skip if already completed successfully
    if [[ -f "${OUTDIR}/ragtag.scaffold.fasta" ]]; then
        echo "SKIP: ${TARGET_NAME}/${REF_NAME} already completed"
        return 0
    fi

    echo "============================================================"
    echo "Target:    ${TARGET_NAME}"
    echo "Reference: ${REF_NAME}"
    echo "Output:    ${OUTDIR}"
    echo "============================================================"

    rm -rf "${OUTDIR}"
    mkdir -p "${OUTDIR}"

    ragtag.py scaffold \
        -t "${SLURM_CPUS_PER_TASK}" \
        -u \
        -o "${OUTDIR}" \
        "${REF_FASTA}" \
        "${TARGET_FASTA}"

    samtools faidx "${OUTDIR}/ragtag.scaffold.fasta"

    echo "Top scaffolded sequences:"
    sort -k2,2nr "${OUTDIR}/ragtag.scaffold.fasta.fai" | head -10

    echo "RagTag stats:"
    cat "${OUTDIR}/ragtag.scaffold.stats"
}

# Run all combinations
for TARGET_NAME in all_scaffolds over10kb; do
    for REF_NAME in C_capitata C_quilicii Z_cucurbitae B_dorsalis B_oleae_Y B_dorsalis_T2T; do
        run_ragtag "${TARGET_NAME}" "${REF_NAME}"
    done
done

echo "All RagTag runs completed."
EOF
chmod +x $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/02_Run_RagTag_all_species.sh

# Run inline: step 6 needs these runs to have finished
(cd "$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag" && \
 bash scripts/02_Run_RagTag_all_species.sh)

# 6. Merge RagTag AGP outputs into assignment tables for both target sets

cat > $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/03_make_final_ragtag_assignment_table.sh <<'EOF'
#!/usr/bin/env bash
set -euo pipefail

module load python/anaconda/2023.07/3.11.4
source activate ragtag_env

python <<'PY'
import os
import pandas as pd

project_dir = os.path.join(os.environ["PROJECT_ROOT"], "projects/01_pseudo_chromosomes/RagTag")
run_dir = os.path.join(project_dir, "ragtag_runs")
final_dir = os.path.join(project_dir, "final_results")

targets = ["all_scaffolds", "over10kb"]
refs = ["C_capitata", "C_quilicii", "Z_cucurbitae", "B_dorsalis"]

for target_name in targets:

    target_final_dir = os.path.join(final_dir, target_name)
    os.makedirs(target_final_dir, exist_ok=True)

    tables = []

    for ref_name in refs:

        agp_path = os.path.join(
            run_dir,
            target_name,
            ref_name,
            "ragtag.scaffold.agp"
        )

        if not os.path.exists(agp_path):
            print(f"WARNING: missing AGP for {target_name} / {ref_name}: {agp_path}")
            continue

        records = []

        with open(agp_path) as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue

                fields = line.rstrip("\n").split("\t")

                if len(fields) < 9:
                    fields = line.rstrip("\n").split()

                if len(fields) < 9:
                    continue

                if fields[4] != "W":
                    continue

                pseudochr = fields[0]
                target_scaffold = fields[5]
                target_start = int(fields[6])
                target_end = int(fields[7])
                orientation = fields[8]
                size = target_end - target_start + 1

                records.append({
                    "target_scaffold": target_scaffold,
                    f"{ref_name}_pseudochromosome": pseudochr,
                    f"{ref_name}_orientation": orientation,
                    f"{ref_name}_aligned_bp": size,
                })

        df = pd.DataFrame(records)

        if df.empty:
            print(f"WARNING: no placed scaffolds found for {target_name} / {ref_name}")
            continue

        df = (
            df.sort_values(
                ["target_scaffold", f"{ref_name}_aligned_bp"],
                ascending=[True, False]
            )
            .drop_duplicates("target_scaffold", keep="first")
        )

        tables.append(df)

    if not tables:
        print(f"WARNING: no AGP tables found for {target_name}")
        continue

    merged = tables[0]

    for df in tables[1:]:
        merged = merged.merge(df, on="target_scaffold", how="outer")

    merged = merged.sort_values("target_scaffold")

    out_path = os.path.join(
        target_final_dir,
        "target_scaffold_pseudochromosome_assignments.tsv"
    )

    merged.to_csv(out_path, sep="\t", index=False)

    summary_rows = []

    for ref_name in refs:
        col = f"{ref_name}_pseudochromosome"

        if col not in merged.columns:
            continue

        summary = (
            merged
            .dropna(subset=[col])
            .groupby(col)
            .size()
            .reset_index(name="n_target_scaffolds")
            .rename(columns={col: "pseudochromosome"})
        )

        summary.insert(0, "reference", ref_name)
        summary_rows.append(summary)

    if summary_rows:
        summary_df = pd.concat(summary_rows, ignore_index=True)
        summary_path = os.path.join(
            target_final_dir,
            "pseudochromosome_assignment_summary.tsv"
        )
        summary_df.to_csv(summary_path, sep="\t", index=False)

    print(f"Written: {out_path}")
PY

ls -lh $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/final_results/*/
EOF

chmod +x $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/03_make_final_ragtag_assignment_table.sh

bash $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/03_make_final_ragtag_assignment_table.sh

# 7. Co-occurrence analysis across references for both target sets

cat > $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/04_results_patterns.py <<'EOF'
#!/usr/bin/env python3

import os
from itertools import combinations

import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

project_dir = os.path.join(os.environ["PROJECT_ROOT"], "projects/01_pseudo_chromosomes/RagTag")
final_dir = os.path.join(project_dir, "final_results")

targets = ["all_scaffolds", "over10kb"]

for target_name in targets:

    table = os.path.join(
        final_dir,
        target_name,
        "target_scaffold_pseudochromosome_assignments.tsv"
    )

    outdir = os.path.join(
        final_dir,
        target_name,
        "cooccurrence_patterns"
    )

    os.makedirs(outdir, exist_ok=True)

    if not os.path.exists(table):
        print(f"WARNING: missing table for {target_name}: {table}")
        continue

    df = pd.read_csv(table, sep="\t")

    pseudo_cols = [c for c in df.columns if c.endswith("_pseudochromosome")]

    if len(pseudo_cols) == 0:
        print(f"WARNING: no pseudochromosome columns found for {target_name}")
        continue

    for c in pseudo_cols:
        df[c] = df[c].astype(str).str.replace("_RagTag", "", regex=False)
        df.loc[df[c].isin(["nan", "NA", "None", ""]), c] = np.nan

    scaffolds = df["target_scaffold"].tolist()

    co = pd.DataFrame(
        0,
        index=scaffolds,
        columns=scaffolds,
        dtype=int
    )

    for col in pseudo_cols:

        tmp = df[["target_scaffold", col]].dropna()

        for pseudochr, group in tmp.groupby(col):

            members = group["target_scaffold"].tolist()

            for a, b in combinations(members, 2):
                co.loc[a, b] += 1
                co.loc[b, a] += 1

            for m in members:
                co.loc[m, m] += 1

    co.to_csv(
        os.path.join(outdir, "scaffold_cooccurrence_matrix.tsv"),
        sep="\t"
    )

    pairs = []

    for i in range(len(scaffolds)):
        for j in range(i + 1, len(scaffolds)):
            s1 = scaffolds[i]
            s2 = scaffolds[j]
            score = co.loc[s1, s2]
            pairs.append([s1, s2, score])

    pairs = pd.DataFrame(
        pairs,
        columns=["scaffold1", "scaffold2", "shared_references"]
    )

    pairs = pairs.sort_values("shared_references", ascending=False)

    pairs.to_csv(
        os.path.join(outdir, "strongest_scaffold_pairs.tsv"),
        sep="\t",
        index=False
    )

    support_rows = []

    for s in co.index:

        other_scores = co.loc[s].drop(labels=s)

        support_rows.append({
            "target_scaffold": s,
            "n_references_placed": co.loc[s, s],
            "max_cooccurrence_with_other_scaffold": other_scores.max() if len(other_scores) > 0 else 0,
            "mean_cooccurrence_with_other_scaffolds": other_scores.mean() if len(other_scores) > 0 else 0
        })

    support_summary = pd.DataFrame(support_rows)

    support_summary = support_summary.sort_values(
        ["max_cooccurrence_with_other_scaffold", "n_references_placed"],
        ascending=False
    )

    support_summary.to_csv(
        os.path.join(outdir, "scaffold_cooccurrence_support_summary.tsv"),
        sep="\t",
        index=False
    )

    okabe_ito_gradient = [
        "#FFFFFF",
        "#56B4E9",
        "#009E73",
        "#0072B2",
        "#D55E00",
        "#CC79A7"
    ]

    cmap = sns.color_palette(okabe_ito_gradient, as_cmap=True)

    g = sns.clustermap(
        co,
        cmap=cmap,
        figsize=(16, 16),
        xticklabels=False,
        yticklabels=False,
        linewidths=0,
        cbar_kws={
            "label": "Number of references placing scaffold pair together"
        }
    )

    g.fig.suptitle(
        f"{target_name}: target scaffold co-assignment across RagTag references",
        y=1.02
    )

    plt.savefig(
        os.path.join(outdir, "scaffold_cooccurrence_heatmap_okabe_ito.png"),
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print(f"Done: {target_name}")
    print(f"Output folder: {outdir}")
    print(f"References used: {', '.join(pseudo_cols)}")
    print(f"Number of target scaffolds: {len(scaffolds)}")
EOF

chmod +x $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/04_results_patterns.py

module load python/anaconda/2023.07/3.11.4
source activate ragtag_env

python $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/04_results_patterns.py

# 8. Infer pseudochromosome bins from repeated co-occurrence for both target sets

cat > $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/05_make_inferred_pseudochromosome_table.py <<'EOF'
#!/usr/bin/env python3
# Groups scaffolds that at least `threshold` references place on the same
# pseudochromosome (connected components of the co-occurrence graph).

import os
import pandas as pd
import networkx as nx

project_dir = os.path.join(os.environ["PROJECT_ROOT"], "projects/01_pseudo_chromosomes/RagTag")
final_dir   = os.path.join(project_dir, "final_results")

targets = ["all_scaffolds", "over10kb"]

# Minimum number of references that place two scaffolds together
threshold = 3

for target_name in targets:

    outdir     = os.path.join(final_dir, target_name, "cooccurrence_patterns")
    pairs_file = os.path.join(outdir, "strongest_scaffold_pairs.tsv")
    out_file   = os.path.join(outdir, "target_scaffold_inferred_pseudochromosomes.tsv")

    if not os.path.exists(pairs_file):
        print(f"WARNING: missing pairs file for {target_name}: {pairs_file}")
        continue

    pairs = pd.read_csv(pairs_file, sep="\t")

    # Also load the full assignment table to identify Y-assigned scaffolds
    assignment_table = os.path.join(
        final_dir, target_name,
        "target_scaffold_pseudochromosome_assignments.tsv"
    )
    full_df = pd.read_csv(assignment_table, sep="\t") if os.path.exists(assignment_table) else None

    # Build co-occurrence graph
    G = nx.Graph()

    for _, row in pairs.iterrows():
        if row["shared_references"] >= threshold:
            G.add_edge(row["scaffold1"], row["scaffold2"])

    # Assign pseudochromosomes via connected components
    rows = []

    for i, component in enumerate(nx.connected_components(G), start=1):
        pseudochr = f"pseudochr_{i}"
        for scaffold in sorted(component):
            rows.append({
                "target_scaffold":          scaffold,
                "inferred_pseudochromosome": pseudochr
            })

    assignments = pd.DataFrame(rows)

    if assignments.empty:
        print(f"WARNING: no inferred pseudochromosome groups for {target_name}")
        continue

    # Flag scaffolds that a reference with an assembled Y places on its Y
    if full_df is not None:
        y_cols = [c for c in full_df.columns if c.endswith("_pseudochromosome")
                  and any(sp in c for sp in ["B_oleae_Y", "B_dorsalis_T2T"])]

        if y_cols:
            y_scaffolds = set()
            for col in y_cols:
                y_hits = full_df[
                    full_df[col].astype(str).str.contains(
                        "Y|Chr7|chrY|ChrY", case=False, na=False
                    )
                ]["target_scaffold"].tolist()
                y_scaffolds.update(y_hits)

            assignments["assigned_to_Y_by_new_ref"] = \
                assignments["target_scaffold"].isin(y_scaffolds)

            n_y = assignments["assigned_to_Y_by_new_ref"].sum()
            if n_y > 0:
                print(f"  {n_y} scaffolds assigned to Y pseudochromosome "
                      f"by B. oleae or B. dorsalis T2T")
        else:
            assignments["assigned_to_Y_by_new_ref"] = False
    else:
        assignments["assigned_to_Y_by_new_ref"] = False

    assignments = assignments.sort_values(
        ["inferred_pseudochromosome", "target_scaffold"]
    )

    assignments.to_csv(out_file, sep="\t", index=False)

    n_groups    = assignments["inferred_pseudochromosome"].nunique()
    n_assigned  = len(assignments)
    n_y_flagged = assignments["assigned_to_Y_by_new_ref"].sum()

    print(f"\n--- {target_name} ---")
    print(f"  Threshold:            >= {threshold} references")
    print(f"  Pseudochromosomes:    {n_groups}")
    print(f"  Scaffolds assigned:   {n_assigned}")
    print(f"  Y-flagged scaffolds:  {n_y_flagged}")
    print(f"  Written: {out_file}")
EOF

chmod +x $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/05_make_inferred_pseudochromosome_table.py

python $PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/scripts/05_make_inferred_pseudochromosome_table.py

# 9. Inspect final outputs

for TARGET_SET in all_scaffolds over10kb; do

    FINAL="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/final_results/${TARGET_SET}"
    CO="${FINAL}/cooccurrence_patterns"

    echo "============================================================"
    echo "${TARGET_SET}"
    echo "============================================================"

    echo "Merged RagTag assignment table:"
    column -t -s $'\t' "${FINAL}/target_scaffold_pseudochromosome_assignments.tsv" | head -30

    echo "Strongest scaffold pairs:"
    column -t -s $'\t' "${CO}/strongest_scaffold_pairs.tsv" | head -30

    echo "Inferred pseudochromosome bins:"
    column -t -s $'\t' "${CO}/target_scaffold_inferred_pseudochromosomes.tsv" | head -50

    echo "Final output files:"
    find "${FINAL}" -type f | sort

done
 
