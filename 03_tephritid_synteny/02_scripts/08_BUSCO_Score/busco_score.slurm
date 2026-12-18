#!/bin/bash
#SBATCH --job-name=08_busco_score
#SBATCH --output=logs/slurm/08/busco_score_%j.out
#SBATCH --error=logs/slurm/08/busco_score_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute

# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# busco_score.slurm
#
# Runs BUSCO (genome mode, diptera_odb10) on all three C. capitata assemblies
# used throughout 03_tephritid_synteny, as a general completeness/quality
# check independent of the chromosome-identity work elsewhere in this
# pipeline. Writes one BUSCO run per genome, then a combined summary table
# and bar plot of C/S/D/F/M percentages.

module load mamba
module load python/anaconda/2023.07/3.11.4
module load R
ENV_PREFIX="/path/to/your/envs/busco_env"
source activate "$ENV_PREFIX"
set -euo pipefail

# Put the env's python and tools first on PATH, ahead of any module's.
export PATH="${ENV_PREFIX}/bin:${PATH}"
unset PYTHONPATH PYTHONHOME

if ! python -c "import busco" 2>/dev/null; then
    echo "[ERROR] 'import busco' fails under $(command -v python)." >&2
    echo "        Recreate busco_env with 00_setup_environments.sh." >&2
    exit 1
fi

GENOME_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes"
export OUT_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny/busco"
DOWNLOAD_DIR="${OUT_DIR}/busco_downloads"
THREADS="${SLURM_CPUS_PER_TASK}"
LINEAGE="diptera_odb10"

mkdir -p "$OUT_DIR" "$DOWNLOAD_DIR"

CCAP21="${GENOME_DIR}/Ccapitata_GCF_000347755.3_Ccap2.1/ncbi_dataset/data/GCF_000347755.3/GCF_000347755.3_Ccap_2.1_genomic.fna"
EGII="${GENOME_DIR}/Ccapitata_GCA_905071925.1_EGII3.2.1/ncbi_dataset/data/GCA_905071925.1/GCA_905071925.1_EGII-3.2.1_genomic.fna"
DESC="${GENOME_DIR}/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa"

for f in "$CCAP21" "$EGII" "$DESC"; do
    if [[ ! -s "$f" ]]; then
        echo "[ERROR] Genome not found or empty: $f" >&2
        echo "        Run 01_download_tephritid_genomes.sh first." >&2
        exit 1
    fi
done

declare -A GENOMES=(
    ["Ccap_2.1"]="$CCAP21"
    ["EGII_3.2.1"]="$EGII"
    ["Deschepper_2024"]="$DESC"
)

# Step 1: BUSCO per genome
for label in "${!GENOMES[@]}"; do
    FA="${GENOMES[$label]}"
    SUMMARY="${OUT_DIR}/${label}/short_summary.specific.${LINEAGE}.${label}.json"

    if [[ -s "$SUMMARY" ]]; then
        echo "[OK] ${label}: BUSCO already run, skipping"
        continue
    fi

    echo "[$(date)] Running BUSCO on ${label}..."
    busco -i "$FA" -o "$label" --out_path "$OUT_DIR" \
        -l "$LINEAGE" --download_path "$DOWNLOAD_DIR" \
        -m genome -c "$THREADS" -f
done

# Step 2: combined summary table
echo ""
echo "[$(date)] Building combined summary table..."

python3 << PYEOF
import csv
import re

out_dir = "${OUT_DIR}"
lineage = "${LINEAGE}"
labels = ["Ccap_2.1", "EGII_3.2.1", "Deschepper_2024"]

# One-line result in each short_summary, e.g. C:99.4%[S:75.3%,D:24.1%],F:0.2%,M:0.4%,n:3285
result_line = re.compile(r"C:[\d.]+%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)")

rows = []
for label in labels:
    path = f"{out_dir}/{label}/short_summary.specific.{lineage}.{label}.txt"
    with open(path) as f:
        m = result_line.search(f.read())
    if m is None:
        raise SystemExit(f"[ERROR] No BUSCO result line found in {path}")
    s, d, fr, mi, n = m.groups()
    rows.append({
        "genome": label,
        "complete_single_pct": float(s),
        "complete_duplicated_pct": float(d),
        "fragmented_pct": float(fr),
        "missing_pct": float(mi),
        "n_total": int(n),
    })

with open(f"{out_dir}/busco_summary.tsv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

print(f"[OK] {out_dir}/busco_summary.tsv written")
for r in rows:
    print(f"  {r['genome']}: S={r['complete_single_pct']}% D={r['complete_duplicated_pct']}% "
          f"F={r['fragmented_pct']}% M={r['missing_pct']}% (n={r['n_total']})")
PYEOF

# Step 3: bar plot
echo ""
echo "[$(date)] Plotting..."

Rscript - << 'REOF'
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
})

OUT_DIR <- Sys.getenv("OUT_DIR")
summary_tbl <- read_tsv(file.path(OUT_DIR, "busco_summary.tsv"), show_col_types=FALSE)

OI <- c(single="#0072B2", duplicated="#56B4E9", fragmented="#E69F00", missing="#D55E00")

plot_df <- summary_tbl %>%
  rename(single=complete_single_pct, duplicated=complete_duplicated_pct,
         fragmented=fragmented_pct, missing=missing_pct) %>%
  pivot_longer(c(single, duplicated, fragmented, missing), names_to="category", values_to="pct") %>%
  mutate(category = factor(category, levels=c("missing", "fragmented", "duplicated", "single")))

p <- ggplot(plot_df, aes(x=genome, y=pct, fill=category)) +
  geom_col(width=0.6) +
  coord_flip() +
  scale_fill_manual(values=OI, name="BUSCO category",
                     breaks=c("single", "duplicated", "fragmented", "missing"),
                     labels=c("Complete, single-copy", "Complete, duplicated", "Fragmented", "Missing")) +
  labs(title="BUSCO completeness (diptera_odb10)", x=NULL, y="% of BUSCO groups") +
  theme_classic(base_size=13) +
  theme(axis.title=element_text(face="bold"), plot.title=element_text(face="bold", size=15))

ggsave(file.path(OUT_DIR, "busco_summary.pdf"), p, width=8, height=4)
ggsave(file.path(OUT_DIR, "busco_summary.png"), p, width=8, height=4, dpi=200)
cat("[OK] Plot saved:", file.path(OUT_DIR, "busco_summary.png"), "\n")
REOF

echo ""
echo "[$(date)] DONE"
echo "Outputs: ${OUT_DIR}/busco_summary.tsv, busco_summary.png/pdf, and per-genome BUSCO runs"
