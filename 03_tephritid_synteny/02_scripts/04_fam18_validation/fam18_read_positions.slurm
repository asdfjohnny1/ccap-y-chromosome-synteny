#!/bin/bash
#SBATCH --job-name=04_fam18_readpos
#SBATCH --output=logs/slurm/04/fam18_readpos_%j.out
#SBATCH --error=logs/slurm/04/fam18_readpos_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# fam18_read_positions.slurm
# Positions of FAM18 male and female reads on each EGII-3.2.1 scaffold, as violin
# plots, and a male:female read ratio per scaffold.


module load mamba
module load python/anaconda/2023.07/3.11.4
module load samtools
module load R gcc
source activate /path/to/your/envs/y_chromosome_env
set -euo pipefail

BAM_DIR="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/results/fam18_validation/bam"
EGII_FA="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Ccapitata_GCA_905071925.1_EGII3.2.1/ncbi_dataset/data/GCA_905071925.1/GCA_905071925.1_EGII-3.2.1_genomic.fna"
OUT_DIR="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/results/fam18_validation/read_positions"
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "$OUT_DIR"

FEMALE_BAM="${BAM_DIR}/SRR6781173.bam"
MALE_BAM="${BAM_DIR}/SRR6781174.bam"

for bam in "$FEMALE_BAM" "$MALE_BAM"; do
    if [[ ! -s "$bam" ]]; then
        echo "[ERROR] BAM not found or empty: $bam" >&2
        echo "        This is produced by FAM18_tier1_candidate_validation.slurm - run that first." >&2
        exit 1
    fi
done

# Only show scaffolds >= 50kb (removes tiny contigs)
MIN_SCAFFOLD=50000

# Maximum reads to sample per scaffold per sex (for speed)
# Set to 0 for all reads
MAX_READS=5000

# Seeded reservoir sample of MAX_READS lines
sample_reads() {
    awk -v n="$MAX_READS" 'BEGIN{srand(42)}
        NR<=n {r[NR]=$0; next}
        {j=int(rand()*NR)+1; if (j<=n) r[j]=$0}
        END{m=(NR<n?NR:n); for (i=1;i<=m;i++) print r[i]}'
}

# Step 1: Extract read positions per scaffold
#         Output: scaffold, position, sex
echo "[$(date)] Step 1: Extracting read positions..."

POS_FILE="${OUT_DIR}/read_positions.tsv.gz"

if [[ -s "$POS_FILE" ]]; then
    echo "  [SKIP] read_positions.tsv.gz already exists"
else
    # Get scaffold list from FAI
    [[ ! -f "${EGII_FA}.fai" ]] && samtools faidx "$EGII_FA"

    # Filter to CAJHJT scaffolds >= MIN_SCAFFOLD
    SCAFFOLDS=$(awk -v min="$MIN_SCAFFOLD" \
        '$1 ~ /^CAJHJT/ && $2 >= min {print $1}' \
        "${EGII_FA}.fai")

    N_SCAFFOLDS=$(echo "$SCAFFOLDS" | wc -l)
    echo "  CAJHJT scaffolds >= ${MIN_SCAFFOLD}bp: ${N_SCAFFOLDS}"

    {
        echo -e "scaffold\tposition\tsex"

        for SCAFFOLD in $SCAFFOLDS; do
            echo "  Processing ${SCAFFOLD}..."

            # Female reads
            if [[ $MAX_READS -gt 0 ]]; then
                samtools view -F 4 -q 20 "$FEMALE_BAM" "$SCAFFOLD" \
                    | sample_reads \
                    | awk -v s="$SCAFFOLD" -v sex="Female" \
                        'BEGIN{OFS="\t"} {print s, $4, sex}'
            else
                samtools view -F 4 -q 20 "$FEMALE_BAM" "$SCAFFOLD" \
                    | awk -v s="$SCAFFOLD" -v sex="Female" \
                        'BEGIN{OFS="\t"} {print s, $4, sex}'
            fi

            # Male reads
            if [[ $MAX_READS -gt 0 ]]; then
                samtools view -F 4 -q 20 "$MALE_BAM" "$SCAFFOLD" \
                    | sample_reads \
                    | awk -v s="$SCAFFOLD" -v sex="Male" \
                        'BEGIN{OFS="\t"} {print s, $4, sex}'
            else
                samtools view -F 4 -q 20 "$MALE_BAM" "$SCAFFOLD" \
                    | awk -v s="$SCAFFOLD" -v sex="Male" \
                        'BEGIN{OFS="\t"} {print s, $4, sex}'
            fi
        done
    } | gzip > "$POS_FILE"

    echo "[OK] Read positions saved: $(zcat $POS_FILE | wc -l) lines"
fi

# Step 2: R - violin plots
echo ""
echo "[$(date)] Step 2: R violin plots..."

Rscript - << 'REOF'
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(stringr); library(patchwork)
})

OUT_DIR  <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/02_y_chromosome_pipeline/results/fam18_validation/read_positions")
EGII_FAI <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/03_tephritid_synteny/genomes/Ccapitata_GCA_905071925.1_EGII3.2.1/ncbi_dataset/data/GCA_905071925.1/GCA_905071925.1_EGII-3.2.1_genomic.fna.fai")

OI_MALE   <- "#0072B2"
OI_FEMALE <- "#E69F00"
Y_SCAF    <- "CAJHJT010000009.1"   # B. dorsalis T2T Y-syntenic

# Load scaffold lengths
fai <- read_tsv(EGII_FAI,
                col_names=c("scaffold","length","offset","bases","bytes"),
                show_col_types=FALSE) %>%
  select(scaffold, length) %>%
  filter(grepl("^CAJHJT", scaffold), length >= 50000) %>%
  arrange(desc(length)) %>%
  mutate(scaffold_order=row_number(),
         length_mb=length/1e6)

cat("[INFO] Scaffolds:", nrow(fai), "\n")


# Load read positions
pos <- read_tsv(gzfile(file.path(OUT_DIR,"read_positions.tsv.gz")),
                show_col_types=FALSE) %>%
  left_join(fai %>% select(scaffold, length, scaffold_order, length_mb),
            by="scaffold") %>%
  filter(!is.na(length)) %>%
  mutate(
    # Normalise position to 0-1 fraction of scaffold length
    pos_frac = position / length,
    sex      = factor(sex, levels=c("Female","Male"))
  )

cat("[INFO] Total reads loaded:", nrow(pos), "\n")
cat("[INFO] Per scaffold summary:\n")
pos %>%
  group_by(scaffold, sex) %>%
  summarise(n=n(), .groups="drop") %>%
  pivot_wider(names_from=sex, values_from=n, values_fill=0) %>%
  left_join(fai %>% select(scaffold, length_mb), by="scaffold") %>%
  mutate(female_pct = Female/(Female+Male)*100) %>%
  arrange(female_pct) %>%
  head(20) %>%
  print()

# Count reads per scaffold per sex (for ordering)
read_counts <- pos %>%
  group_by(scaffold, sex) %>%
  summarise(n_reads=n(), .groups="drop") %>%
  pivot_wider(names_from=sex, values_from=n_reads, values_fill=0L) %>%
  mutate(
    total       = Female + Male,
    female_frac = Female / (total + 1),
    mf_ratio    = (Male + 1) / (Female + 1),
    log2_mf     = log2(mf_ratio)
  ) %>%
  left_join(fai %>% select(scaffold, length, length_mb, scaffold_order),
            by="scaffold")

# Plot 1: Violin plot - normalised position per scaffold
# Order by M:F ratio (most male-enriched first)
scaffold_order_mf <- read_counts %>%
  arrange(desc(log2_mf)) %>%
  pull(scaffold)

pos_ordered <- pos %>%
  mutate(scaffold=factor(scaffold, levels=scaffold_order_mf))

# Split into pages of 20 scaffolds each for readability
scaffolds_per_page <- 20
n_pages <- ceiling(length(scaffold_order_mf) / scaffolds_per_page)

cat("[INFO] Generating", n_pages, "pages of violin plots\n")

for (page in seq_len(n_pages)) {
  page_scaffolds <- scaffold_order_mf[
    ((page-1)*scaffolds_per_page+1):min(page*scaffolds_per_page,
                                        length(scaffold_order_mf))]
  page_scaffolds <- page_scaffolds[!is.na(page_scaffolds)]
  
  page_data <- pos_ordered %>%
    filter(scaffold %in% page_scaffolds) %>%
    mutate(scaffold=factor(scaffold, levels=page_scaffolds))
  
  page_counts <- read_counts %>%
    filter(scaffold %in% page_scaffolds) %>%
    mutate(scaffold=factor(scaffold, levels=page_scaffolds))
  
  p <- ggplot(page_data,
              aes(x=sex, y=pos_frac, fill=sex)) +
    geom_violin(scale="width", trim=TRUE, alpha=0.7, linewidth=0.3) +
    geom_boxplot(width=0.1, outlier.shape=NA, alpha=0.9,
                 fill="white", linewidth=0.4) +
    # Annotate M:F ratio
    geom_text(data=page_counts,
              aes(x=1.5, y=1.08,
                  label=sprintf("M:F=%.2f", mf_ratio),
                  color=if_else(log2_mf > 0.5, "#D55E00", "grey40")),
              size=2.5, fontface="bold", inherit.aes=FALSE) +
    # Highlight Y candidate
    {if (Y_SCAF %in% page_scaffolds)
      geom_rect(data=data.frame(scaffold=factor(Y_SCAF, levels=page_scaffolds)),
                aes(xmin=-Inf, xmax=Inf, ymin=-Inf, ymax=Inf),
                fill="#E69F00", alpha=0.08, inherit.aes=FALSE)} +
    scale_fill_manual(values=c(Female=OI_FEMALE, Male=OI_MALE), guide="none") +
    scale_color_identity() +
    scale_y_continuous(labels=scales::percent, limits=c(0,1.15)) +
    facet_wrap(~ scaffold, ncol=5, scales="fixed") +
    labs(
      title=paste0("FAM18 WGS read position distributions - EGII-3.2.1 scaffolds",
                   " (page ", page, " of ", n_pages, ")"),
      subtitle=paste0("Ordered by M:F read ratio (most male-enriched first) | ",
                      "Y-candidate CAJHJT010000009.1 highlighted in orange\n",
                      "Female (orange) | Male (blue) | M:F ratio labelled"),
      x=NULL, y="Normalised position along scaffold (0=start, 1=end)"
    ) +
    theme_bw(base_size=10) +
    theme(
      plot.title       = element_text(face="bold", size=11),
      plot.subtitle    = element_text(size=8, color="grey40"),
      strip.text       = element_text(size=6.5, face="bold"),
      strip.background = element_rect(fill="grey95"),
      axis.text.x      = element_text(size=8),
      axis.text.y      = element_text(size=7),
      panel.grid.minor = element_blank()
    )
  
  ggsave(file.path(OUT_DIR, sprintf("fam18_read_positions_page%02d.pdf", page)),
         p, width=16, height=12, limitsize=FALSE)
  ggsave(file.path(OUT_DIR, sprintf("fam18_read_positions_page%02d.png", page)),
         p, width=16, height=12, dpi=150, limitsize=FALSE)
  cat(sprintf("  [OK] Page %d/%d saved\n", page, n_pages))
}

# Plot 2: Summary - M:F ratio bar chart per scaffold

# Top 6 scaffolds by length = main chromosomal scaffolds
main_scaffolds <- fai %>% slice_max(length, n=6) %>% pull(scaffold)

p_summary <- read_counts %>%
  mutate(
    scaffold_short = str_replace(scaffold, "CAJHJT0100000", ""),
    scaffold_short = factor(scaffold_short,
                            levels=str_replace(scaffold_order_mf,
                                               "CAJHJT0100000", "")),
    is_main        = scaffold %in% main_scaffolds,
    bar_fill       = case_when(
      log2_mf >  0.3 ~ "Male-enriched",
      log2_mf < -0.3 ~ "Female-enriched",
      TRUE            ~ "Equal"
    ),
    bar_fill = factor(bar_fill, levels=c("Male-enriched","Equal","Female-enriched"))
  ) %>%
  ggplot(aes(x=scaffold_short, y=log2_mf, fill=bar_fill)) +
  # Shade background for main scaffolds
  geom_rect(
    data=. %>% filter(is_main) %>% select(scaffold_short) %>% distinct(),
    aes(xmin=as.numeric(scaffold_short)-0.5,
        xmax=as.numeric(scaffold_short)+0.5,
        ymin=-Inf, ymax=Inf),
    fill="grey90", inherit.aes=FALSE) +
  geom_col(width=0.7) +
  geom_hline(yintercept=0,  color="#888888", linewidth=0.4) +
  geom_hline(yintercept=1,  color="#0072B2", linewidth=0.7, linetype="dashed") +
  geom_hline(yintercept=-1, color="#E69F00", linewidth=0.7, linetype="dashed") +
  annotate("label", x=Inf, y=1.05, label="2x male", hjust=1,
           size=3, color="#0072B2", fontface="bold",
           fill="white", label.size=0.3) +
  annotate("label", x=Inf, y=-1.05, label="2x female", hjust=1,
           size=3, color="#E69F00", fontface="bold",
           fill="white", label.size=0.3) +
  scale_fill_manual(
    values=c("Male-enriched"="#0072B2",
             "Equal"="#CCCCCC",
             "Female-enriched"="#E69F00"),
    name="Read enrichment") +
  labs(title="FAM18 WGS male:female read ratio per CAJHJT scaffold",
       x="CAJHJT scaffold", y="log2(M:F read ratio)") +
  theme_bw(base_size=11) +
  theme(axis.text.x=element_text(angle=90, hjust=1, size=6),
        plot.title=element_text(face="bold"),
        legend.position="top",
        panel.grid.minor=element_blank())

ggsave(file.path(OUT_DIR, "fam18_mf_ratio_all_scaffolds.pdf"),
       p_summary, width=10, height=6, limitsize=FALSE)
ggsave(file.path(OUT_DIR, "fam18_mf_ratio_all_scaffolds.png"),
       p_summary, width=10, height=6, dpi=150, limitsize=FALSE)
cat("[OK] Summary M:F ratio bar chart saved\n")


REOF

echo ""
echo "[$(date)] DONE"
echo "Outputs in: ${OUT_DIR}/"
echo "  read_positions.tsv.gz              - raw read positions"
echo "  fam18_read_positions_page*.pdf/png - violin plots per scaffold"
echo "  fam18_mf_ratio_all_scaffolds.pdf   - M:F ratio summary bar"
