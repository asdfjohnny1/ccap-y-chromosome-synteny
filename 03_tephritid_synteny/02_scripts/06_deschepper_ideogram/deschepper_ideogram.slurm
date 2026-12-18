#!/bin/bash
#SBATCH --job-name=06_deschepper_ideogram
#SBATCH --output=logs/slurm/06/deschepper_ideogram_%j.out
#SBATCH --error=logs/slurm/06/deschepper_ideogram_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# deschepper_ideogram.slurm
# Maps known Y sequences and strict candidates to Deschepper 2024 and draws an
# ideogram. Cc_2 is labelled Proto Chr 1 (X) from ceratotoxins and Cc_5 Y from
# synteny to the EGII-3.2.1 MoY scaffold; Cc_1, 6, 4 and 3 are Proto Chr 3 to 6.


module load mamba
module load python/anaconda/2023.07/3.11.4
module load R
module load gcc
source activate /path/to/your/envs/tephritid_synteny_env
set -euo pipefail

PROJ_DIR="$PROJECT_ROOT/projects/02_y_chromosome_pipeline"
RES_DIR="${PROJ_DIR}/05_integration/results"
OUT_DIR="${PROJECT_ROOT}/projects/03_tephritid_synteny/02_scripts/06_deschepper_ideogram/deschepper_mapping"
THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "${OUT_DIR}" "${PROJ_DIR}/../logs/slurm"

DESCHEPPER_FA="$PROJECT_ROOT/projects/03_tephritid_synteny/genomes/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa"
KNOWN_Y_FA="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/results/tier1_candidate_speudochromosome/known_Y_sequences.fasta"
TIER1_FA="${RES_DIR}/ccap_mapping/all_m123_transcripts.fasta"
LOCI="${RES_DIR}/genomic_loci_support.tsv"
KNOWN_Y_EGII="$PROJECT_ROOT/projects/02_y_chromosome_pipeline/results/tier1_candidate_speudochromosome/knownY_vs_medfly.tsv"

for f in "$DESCHEPPER_FA" "$KNOWN_Y_FA" "$KNOWN_Y_EGII" "$TIER1_FA" "$LOCI"; do
    if [[ ! -s "$f" ]]; then
        echo "[ERROR] Required input not found or empty: $f" >&2
        exit 1
    fi
done

# Step 1: Map known Y sequences to Deschepper
echo "[$(date)] Step 1: Mapping known Y sequences to Deschepper..."

KNOWN_Y_HITS="${OUT_DIR}/known_y_vs_deschepper.tsv"

if [[ -f "$KNOWN_Y_HITS" && -s "$KNOWN_Y_HITS" ]]; then
    echo "  [SKIP] Already exists: $(wc -l < $KNOWN_Y_HITS) hits"
else
    [[ ! -f "${DESCHEPPER_FA}.fai" ]] && samtools faidx "$DESCHEPPER_FA"

    minimap2 -a -x splice -t "$THREADS" \
        "$DESCHEPPER_FA" "$KNOWN_Y_FA" \
        2>"${OUT_DIR}/known_y_minimap2.log" \
    | samtools view -F 4 \
    | awk 'BEGIN{OFS="\t"} {print $1,$3,$4,$4+length($10),$5}' \
    > "$KNOWN_Y_HITS"

    echo "  Hits: $(wc -l < $KNOWN_Y_HITS)"
    echo "  Scaffolds hit:"
    awk '{print "    "$2}' "$KNOWN_Y_HITS" | sort -u
fi

# Step 2: Map Tier 1 candidates to Deschepper
echo ""
echo "[$(date)] Step 2: Mapping Tier 1 candidates to Deschepper..."

TIER1_HITS="${OUT_DIR}/tier1_vs_deschepper.tsv"

if [[ -f "$TIER1_HITS" && -s "$TIER1_HITS" ]]; then
    echo "  [SKIP] Already exists: $(wc -l < $TIER1_HITS) hits"
else
    minimap2 -a -x splice -t "$THREADS" \
        "$DESCHEPPER_FA" "$TIER1_FA" \
        2>"${OUT_DIR}/tier1_minimap2.log" \
    | samtools view -F 4 \
    | awk 'BEGIN{OFS="\t"} {print $1,$3,$4,$4+length($10),$5}' \
    > "$TIER1_HITS"

    echo "  Hits: $(wc -l < $TIER1_HITS)"
fi

# Step 3: R ideogram
echo ""
echo "[$(date)] Step 3: R ideogram..."

Rscript - << 'REOF'
#!/usr/bin/env Rscript
# Deschepper 2024 ideogram: scaffold bars with candidate and known-Y ticks

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(stringr)
})

RES_DIR <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/02_y_chromosome_pipeline/05_integration/results")
OUT_DIR <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/03_tephritid_synteny/02_scripts/06_deschepper_ideogram/deschepper_mapping")

DESC_FAI <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/03_tephritid_synteny/genomes/Ccapitata_Deschepper2024/Ccapitata_DDBJ_100Ngaps.fa.fai")

Y_SCAFFOLD <- "ScaffoldCc_5__1_contigs__length_63380341"
X_SCAFFOLD <- "ScaffoldCc_2__1_contigs__length_122778147"

OI_features <- c(
  `Tier1*` = "#D55E00",
  Tier1    = "#E69F00",
  Tier2    = "#0072B2",
  Tier3    = "#009E73",
  MoY      = "#56B4E9",
  Y_repeat = "#CC79A7"
)

shared_theme <- theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold", size=12),
        panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank())

# 1. Deschepper scaffold lengths (bars)
fai <- read_tsv(DESC_FAI,
                col_names=c("scaffold","length","offset","bases","bytes"),
                show_col_types=FALSE) %>%
  select(scaffold, length) %>%
  mutate(
    chr_label = case_when(
      scaffold == X_SCAFFOLD                    ~ "Proto Chr 1 (X)",
      grepl("^ScaffoldCc_1_", scaffold)         ~ "Proto Chr 3",
      grepl("^ScaffoldCc_6_", scaffold)         ~ "Proto Chr 4",
      grepl("^ScaffoldCc_4_", scaffold)         ~ "Proto Chr 5",
      grepl("^ScaffoldCc_3_", scaffold)         ~ "Proto Chr 6",
      scaffold == Y_SCAFFOLD                    ~ "Proto Chr Y",
      TRUE                                      ~ NA_character_
    ),
    chrom_order = match(chr_label, c("Proto Chr 1 (X)", paste("Proto Chr", 3:6), "Proto Chr Y"))
  ) %>%
  filter(!is.na(chr_label))

chrom_bars <- fai %>%
  group_by(chr_label, chrom_order) %>%
  summarise(total_length=sum(length), .groups="drop") %>%
  arrange(chrom_order)

# 2. Tiered shortlist
# Strict tiers from genomic_loci_support.tsv
shortlist <- read_tsv(file.path(RES_DIR, "genomic_loci_support.tsv"),
                      show_col_types=FALSE) %>%
  filter(tier_strict %in% c("Tier1_strict","Tier2_strict","Tier3_strict")) %>%
  mutate(
    tier = dplyr::recode(tier_strict, Tier1_strict="Tier1", Tier2_strict="Tier2",
                  Tier3_strict="Tier3"),
    tier = if_else(
      tier=="Tier1" & replace_na(has_m4_strict_coord, FALSE), "Tier1*", tier),
    transcript_id = strsplit(paste(m1_strict_transcripts, m2_strict_transcripts,
                                    m3_strict_transcripts, sep=";"), ";")) %>%
  unnest(transcript_id) %>%
  filter(transcript_id != "") %>%
  distinct(transcript_id, .keep_all=TRUE) %>%
  select(transcript_id, tier)

# 3. Load Deschepper mapping files (ticks in Deschepper coordinates)
known_y <- read_tsv(file.path(OUT_DIR, "known_y_vs_deschepper.tsv"),
                    col_names=c("feature","scaffold","start","end","mapq"),
                    show_col_types=FALSE) %>%
  filter(mapq >= 1) %>%
  mutate(midpoint=(start+end)/2,
         seq_type=if_else(grepl("MoY",feature),"MoY","Y_repeat")) %>%
  left_join(fai %>% select(scaffold, chr_label, chrom_order),
            by="scaffold") %>%
  filter(!is.na(chr_label)) %>%
  group_by(feature, chr_label, chrom_order, seq_type) %>%
  summarise(midpoint=mean(midpoint), .groups="drop")

# Extract gene ID from Trinity transcript ID
# TRINITY_DN1534_c1_g1_i1 -> TRINITY_DN1534_c1_g1

tier1 <- read_tsv(file.path(OUT_DIR, "tier1_vs_deschepper.tsv"),
                  col_names=c("feature","scaffold","start","end","mapq"),
                  show_col_types=FALSE) %>%
  filter(mapq >= 20) %>%
  mutate(midpoint=(start+end)/2) %>%
  left_join(shortlist, by=c("feature"="transcript_id")) %>%
  filter(!is.na(tier)) %>%
  left_join(fai %>% select(scaffold, chr_label, chrom_order),
            by="scaffold") %>%
  filter(!is.na(chr_label)) %>%
  mutate(gene_id = str_replace(feature, "_i\\d+$", "")) %>%
  mutate(tier = factor(tier, levels=c("Tier1*","Tier1","Tier2","Tier3"))) %>%
  group_by(gene_id, chr_label, chrom_order) %>%
  slice_min(tier, n=1, with_ties=FALSE) %>%   # keep highest tier (Tier1* < Tier1 < Tier2 < Tier3)
  summarise(midpoint=mean(midpoint), tier=first(tier), .groups="drop") %>%
  mutate(tier=as.character(tier))

cat("[INFO] Tier gene ticks:", nrow(tier1), "\n")
cat("[INFO] (vs transcripts before collapsing)\n")
if (nrow(tier1) > 0) {
  cat("[INFO] Tier candidates by chromosome:\n")
  print(tier1 %>% count(chr_label, tier))
}

# 4. Plot
chr_colours <- c(
  setNames(rep("#AAAAAA", 5), c("Proto Chr 1 (X)", paste("Proto Chr", 3:6))),
  "Proto Chr Y" = "#E69F00"
)

p <- ggplot() +
  geom_rect(data=chrom_bars,
            aes(xmin=0, xmax=total_length/1e6,
                ymin=chrom_order-0.4, ymax=chrom_order+0.4,
                fill=chr_label),
            color="grey30", linewidth=0.4) +
  scale_fill_manual(values=chr_colours, guide="none") +
  {if (nrow(known_y) > 0)
    geom_segment(data=known_y,
                 aes(x=midpoint/1e6, xend=midpoint/1e6,
                     y=chrom_order-0.4, yend=chrom_order+0.4,
                     color=seq_type),
                 linewidth=2, alpha=0.95)} +
  {if (nrow(tier1) > 0)
    geom_segment(data=tier1,
                 aes(x=midpoint/1e6, xend=midpoint/1e6,
                     y=chrom_order-0.4, yend=chrom_order+0.4,
                     color=tier),
                 linewidth=1.2, alpha=0.85)} +
  scale_color_manual(values=OI_features,
                     breaks=c("Tier1*","Tier1","Tier2","Tier3","MoY","Y_repeat"),
                     name="Feature") +
  scale_y_continuous(breaks=chrom_bars$chrom_order,
                     labels=chrom_bars$chr_label,
                     expand=expansion(add=0.6)) +
  labs(title="C. capitata Deschepper 2024 ",
       x="Position (Mb)", y=NULL) +
  shared_theme +
  theme(axis.text.y=element_text(size=11, face="bold"),
        legend.position="right")

ggsave(file.path(OUT_DIR, "deschepper_ideogram_panelA.pdf"),
       p, width=14, height=7)
ggsave(file.path(OUT_DIR, "deschepper_ideogram_panelA.png"),
       p, width=14, height=7, dpi=180)

cat("\n[OK] Saved to", OUT_DIR, "\n")
p <- ggplot() +
  geom_rect(data=chrom_bars,
            aes(xmin=0, xmax=total_length/1e6,
                ymin=chrom_order-0.4, ymax=chrom_order+0.4,
                fill=chr_label),
            color="grey30", linewidth=0.4) +
  scale_fill_manual(values=chr_colours, guide="none") +
  {if (nrow(known_y) > 0)
    geom_segment(data=known_y,
                 aes(x=midpoint/1e6, xend=midpoint/1e6,
                     y=chrom_order-0.4, yend=chrom_order+0.4,
                     color=seq_type),
                 linewidth=2, alpha=0.95)} +
  {if (nrow(tier1) > 0)
    geom_segment(data=tier1 %>% filter(tier !="Tier3"),
                 aes(x=midpoint/1e6, xend=midpoint/1e6,
                     y=chrom_order-0.4, yend=chrom_order+0.4,
                     color=tier),
                 linewidth=1.2, alpha=0.85)} +
  scale_color_manual(values=OI_features,
                     breaks=c("Tier1*","Tier1","Tier2","Tier3","MoY","Y_repeat"),
                     name="Feature") +
  scale_y_continuous(breaks=chrom_bars$chrom_order,
                     labels=chrom_bars$chr_label,
                     expand=expansion(add=0.6)) +
  labs(title="C. capitata Deschepper 2024 ",
       x="Position (Mb)", y=NULL) +
  shared_theme +
  theme(axis.text.y=element_text(size=11, face="bold"),
        legend.position="right")

ggsave(file.path(OUT_DIR, "deschepper_ideogram_panelA_notier3.pdf"),
       p, width=14, height=7)
ggsave(file.path(OUT_DIR, "deschepper_ideogram_panelA_notier3.png"),
       p, width=14, height=7, dpi=180)


# Best known-Y hits in each assembly
# Load both mapping files
known_y_egii <- read_table(
  file.path(Sys.getenv("PROJECT_ROOT"), "projects/02_y_chromosome_pipeline/results/tier1_candidate_speudochromosome/knownY_vs_medfly.tsv"),
  col_names=c("feature","scaffold","start","end","mapq"),
  show_col_types=FALSE)

known_y_desc <- read_tsv(
  file.path(OUT_DIR, "known_y_vs_deschepper.tsv"),
  col_names=c("feature","scaffold","start","end","mapq"),
  show_col_types=FALSE)

# EGII-3.2.1: which scaffolds
cat("=== EGII-3.2.1 ===\n")
known_y_egii %>%
  group_by(feature) %>%
  slice_max(mapq, n=1, with_ties=FALSE) %>%
  count(feature, scaffold, mapq) %>%
  print()

# Deschepper: which scaffolds
cat("\n=== Deschepper ===\n")
known_y_desc %>%
  group_by(feature) %>%
  slice_max(mapq, n=1, with_ties=FALSE) %>%
  mutate(chr = case_when(
    grepl("ScaffoldCc_5", scaffold) ~ "Proto Chr Y (ScaffoldCc_5)",
    grepl("ScaffoldCc_2", scaffold) ~ "Proto Chr 1 (X) (ScaffoldCc_2)",
    TRUE                            ~ scaffold
  )) %>%
  count(feature, chr, mapq) %>%
  print()

REOF

echo ""
echo "[$(date)] DONE"
echo "Outputs: ${OUT_DIR}/"
