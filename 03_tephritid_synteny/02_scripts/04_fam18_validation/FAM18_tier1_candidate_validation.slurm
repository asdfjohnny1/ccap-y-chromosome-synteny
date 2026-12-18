#!/bin/bash
#SBATCH --job-name=04_fam18_coverage
#SBATCH --output=logs/slurm/04/fam18_coverage_%j.out
#SBATCH --error=logs/slurm/04/fam18_coverage_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --partition=compute


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# FAM18_tier1_candidate_validation.slurm
# Whole-genome coverage per EGII-3.2.1 scaffold in the FAM18 genetic sexing strain
# (Saccone et al. 2019, PRJNA435549), which carries a large Y long-arm deletion.
# Female SRR6781173, male SRR6781174.


source "$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/master_config.sh"
module load mamba
module load python/anaconda/2023.07/3.11.4
module load bwa/0.7.19
source activate ${ENV}
set -euo pipefail

WORK_DIR="$PROJECT_ROOT/projects/02_y_chromosome_pipeline"
PROJ_DIR="${WORK_DIR}"
RAGTAG_DIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag"
OUT_DIR="${WORK_DIR}/results/fam18_validation"
mkdir -p "${OUT_DIR}/fastq" "${OUT_DIR}/bam" "${OUT_DIR}/coverage"

MEDFLY_FA="${RAGTAG_DIR}/target_genome/medfly_long.fa"
THREADS="${SLURM_CPUS_PER_TASK}"

# Known Y-candidate scaffolds from this study
Y_SCAFFOLD="CAJHJT010000009.1"          # placed on B. dorsalis T2T Y, conf 1.0
TIER1_SHORTLIST="${PROJ_DIR}/05_integration/results/tiered_shortlist.tsv"
PSEUDO_TABLE="${RAGTAG_DIR}/final_results/all_scaffolds/cooccurrence_patterns/target_scaffold_inferred_pseudochromosomes.tsv"
SCAFFOLD_CLASS="${WORK_DIR}/results/tier1_candidate_speudochromosome/scaffold_classification_all_species.tsv"
GENOMIC_LOCI_SUPPORT="${PROJ_DIR}/05_integration/results/genomic_loci_support.tsv"

# The R step at the end of this script reads all of these -- checked here,
# before hours of download/alignment/coverage work, rather than after.
for f in "$MEDFLY_FA" "$PSEUDO_TABLE" "$SCAFFOLD_CLASS" "$GENOMIC_LOCI_SUPPORT"; do
    if [[ ! -s "$f" ]]; then
        echo "[ERROR] Required input not found or empty: $f" >&2
        exit 1
    fi
done

# SRA accessions
FEMALE_SRR="SRR6781173"
MALE_SRR="SRR6781174"

# Step 1: Index reference if needed
echo "[$(date)] Step 1: Indexing EGII-3.2.1..."

if [[ ! -f "${MEDFLY_FA}.bwt" ]]; then
    bwa index "$MEDFLY_FA"
    echo "[OK] BWA index built"
else
    echo "[OK] BWA index exists"
fi

if [[ ! -f "${MEDFLY_FA}.fai" ]]; then
    samtools faidx "$MEDFLY_FA"
fi

# Step 2: Download FAM18 reads
echo ""
echo "[$(date)] Step 2: Downloading FAM18 WGS reads..."

for SRR in "$FEMALE_SRR" "$MALE_SRR"; do
    if [[ ! -s "${OUT_DIR}/fastq/${SRR}_1.fastq.gz" ]]; then
        echo "  Downloading $SRR..."
        fasterq-dump "$SRR" \
            --outdir "${OUT_DIR}/fastq" \
            --threads "$THREADS" \
            --split-files \
            --skip-technical \
            2>&1 | tail -3
        # Compress to save space
        gzip "${OUT_DIR}/fastq/${SRR}_1.fastq"
        gzip "${OUT_DIR}/fastq/${SRR}_2.fastq"
        echo "  [OK] $SRR downloaded"
    else
        echo "  [OK] $SRR already exists"
    fi
done

# Step 3: Align to EGII-3.2.1
echo ""
echo "[$(date)] Step 3: Aligning to EGII-3.2.1..."

for SRR in "$FEMALE_SRR" "$MALE_SRR"; do
    BAM="${OUT_DIR}/bam/${SRR}.bam"

    if [[ ! -s "$BAM" ]]; then
        echo "  Aligning $SRR..."
        bwa mem \
            -t "$THREADS" \
            -R "@RG\tID:${SRR}\tSM:${SRR}\tPL:ILLUMINA" \
            "$MEDFLY_FA" \
            "${OUT_DIR}/fastq/${SRR}_1.fastq.gz" \
            "${OUT_DIR}/fastq/${SRR}_2.fastq.gz" \
            2>"${OUT_DIR}/bam/${SRR}_bwa.log" \
        | samtools sort -@ 4 -o "$BAM"
        samtools index "$BAM"

        samtools flagstat "$BAM" > "${OUT_DIR}/bam/${SRR}_flagstat.txt"
        echo "  [OK] $SRR aligned"
        grep "mapped" "${OUT_DIR}/bam/${SRR}_flagstat.txt" | head -2 || true
    else
        echo "  [OK] $SRR BAM exists"
    fi
done

# Step 4: Per-scaffold coverage with mosdepth
echo ""
echo "[$(date)] Step 4: Computing per-scaffold coverage..."

for SRR in "$FEMALE_SRR" "$MALE_SRR"; do
    COV_PREFIX="${OUT_DIR}/coverage/${SRR}"

    if [[ ! -s "${COV_PREFIX}.mosdepth.summary.txt" ]]; then
        echo "  Coverage for $SRR..."
        mosdepth \
            --threads "$THREADS" \
            --fast-mode \
            "$COV_PREFIX" \
            "${OUT_DIR}/bam/${SRR}.bam"
        echo "  [OK] $SRR coverage done"
    else
        echo "  [OK] $SRR coverage exists"
    fi
done

# Step 5: R analysis and plots
echo ""
echo "[$(date)] Step 5: R analysis..."

Rscript - << 'REOF'
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(stringr); library(patchwork); library(ggrepel)
})
set.seed(1)

WORK_DIR   <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/02_y_chromosome_pipeline")
PROJ_DIR   <- WORK_DIR
OUT_DIR    <- file.path(WORK_DIR, "results/fam18_validation")
RAGTAG_DIR <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/01_pseudo_chromosomes/RagTag")
RES_DIR    <- file.path(PROJ_DIR, "05_integration/results")

FEMALE_SRR <- "SRR6781173"
MALE_SRR   <- "SRR6781174"
Y_SCAFFOLD <- "CAJHJT010000009.1"

OI <- c(
  "Autosomal"       = "#AAAAAA",
  "Unplaced"        = "#E69F00",
  "Y-candidate"     = "#D55E00",
  "Tier1_M1M2"      = "#0072B2",
  "Tier1_M1M3"      = "#009E73"
)
OI_MALE   <- "#0072B2"   # blue
OI_FEMALE <- "#E69F00"   # orange  
OI_Y      <- "#D55E00"   # vermillion
shared_theme <- theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold", size=12),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

# Load coverage
load_coverage <- function(srr) {
  path <- file.path(OUT_DIR, "coverage", paste0(srr, ".mosdepth.summary.txt"))
  read_tsv(path, show_col_types=FALSE) %>%
    filter(!grepl("^total", chrom)) %>%
    select(scaffold=chrom, mean_coverage=mean) %>%
    mutate(srr=srr)
}

female_cov <- load_coverage(FEMALE_SRR)
male_cov   <- load_coverage(MALE_SRR)

cat("[INFO] Female scaffolds with coverage:", nrow(female_cov), "\n")
cat("[INFO] Male scaffolds with coverage:", nrow(male_cov), "\n")

# M:F coverage ratio, each sex normalised by its genome-wide median
cov <- male_cov %>%
  rename(male_cov=mean_coverage) %>% select(-srr) %>%
  left_join(
    female_cov %>% rename(female_cov=mean_coverage) %>% select(-srr),
    by="scaffold"
  ) %>%
  filter(grepl("^CAJHJT", scaffold))

# Normalise by genome-wide median to account for depth differences
# and flag repeat-inflated scaffolds (>5x median - likely repeat-rich)
male_median   <- median(cov$male_cov,   na.rm=TRUE)
female_median <- median(cov$female_cov, na.rm=TRUE)

cat("[INFO] Genome-wide median coverage - male:", round(male_median,1),
    "  female:", round(female_median,1), "\n")

cov <- cov %>%
  mutate(
    male_cov_norm   = male_cov   / male_median,
    female_cov_norm = female_cov / female_median,
    high_coverage   = male_cov > 5 * male_median |
      female_cov > 5 * female_median,
    mf_ratio = male_cov_norm / (female_cov_norm + 0.01),
    log2_mf  = log2(male_cov_norm + 0.01) - log2(female_cov_norm + 0.01)
  )

cat("[INFO] CAJHJT scaffolds with M:F coverage:", nrow(cov), "\n")
cat("[INFO] High-coverage (repeat-inflated) scaffolds excluded from plots:",
    sum(cov$high_coverage, na.rm=TRUE), "\n")

cat("[INFO] CAJHJT scaffolds with M:F coverage:", nrow(cov), "\n")

# Load scaffold classifications
# Consensus assignment
consensus <- read_tsv(
  file.path(RAGTAG_DIR,
            "final_results/all_scaffolds/cooccurrence_patterns/target_scaffold_inferred_pseudochromosomes.tsv"),
  show_col_types=FALSE) %>%
  rename(scaffold=target_scaffold)

# Scaffold classification (unplaced count)
scaffold_class <- read_tsv(
  file.path(WORK_DIR,
            "results/tier1_candidate_speudochromosome/scaffold_classification_all_species.tsv"),
  show_col_types=FALSE
) %>%
  rename(
    scaffold = CAJHJT_scaffold,
    n_unplaced = n_species_unplaced
  )

# Strict Tier 1 (M1, M2 and M3) transcripts
shortlist <- read_tsv(file.path(RES_DIR, "genomic_loci_support.tsv"),
                      show_col_types=FALSE) %>%
  filter(tier_strict == "Tier1_strict") %>%
  mutate(
    methods_label = paste0(
      if_else(has_m1_strict,"M1",""), if_else(has_m2_strict,"M2",""),
      if_else(has_m3_strict,"M3",""), if_else(has_m4_strict_coord,"+M4","")),
    transcript_id = strsplit(paste(m1_strict_transcripts, m2_strict_transcripts,
                                    m3_strict_transcripts, sep=";"), ";")) %>%
  unnest(transcript_id) %>%
  filter(transcript_id != "") %>%
  distinct(transcript_id, .keep_all=TRUE) %>%
  select(transcript_id, methods_label)

# FAI for scaffold lengths
fai <- read_tsv(
  file.path(RAGTAG_DIR, "target_genome/medfly_long.fa.fai"),
  col_names=c("scaffold","length","offset","bases","bytes"),
  show_col_types=FALSE) %>%
  select(scaffold, length)

# Known Y sequences - which scaffolds do MoY and Y repeats map to?
known_y_path <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/02_y_chromosome_pipeline/results/tier1_candidate_speudochromosome/knownY_vs_medfly.tsv")

if (file.exists(known_y_path) && file.size(known_y_path) > 0) {
  known_y_hits <- read_table(known_y_path,
    col_names=c("feature","scaffold","start","end","mapq"),
    show_col_types=FALSE) %>%
    filter(mapq >= 1) %>%
    mutate(seq_type=if_else(grepl("MoY",feature),"MoY","Y_repeat")) %>%
    group_by(scaffold) %>%
    summarise(
      has_MoY     = any(seq_type=="MoY"),
      has_Y_repeat = any(seq_type=="Y_repeat"),
      known_y_features = paste(unique(feature), collapse=";"),
      .groups="drop"
    ) %>%
    mutate(has_known_y = TRUE)
  cat("[INFO] Scaffolds with known Y sequence hits:", nrow(known_y_hits), "\n")
} else {
  known_y_hits <- tibble(scaffold=character(), has_known_y=logical(),
                          has_MoY=logical(), has_Y_repeat=logical(),
                          known_y_features=character())
  cat("[INFO] knownY_vs_medfly.tsv not found - known Y highlighting skipped\n")
}


cov <- cov %>%
  left_join(known_y_hits, by="scaffold") %>%
  mutate(
    has_known_y  = replace_na(has_known_y, FALSE),
    has_MoY      = replace_na(has_MoY, FALSE),
    has_Y_repeat = replace_na(has_Y_repeat, FALSE)
  ) %>%
  left_join(consensus, by="scaffold") %>%
  left_join(scaffold_class, by="scaffold") %>%
  left_join(fai, by="scaffold") %>%
  mutate(
    scaffold_type = case_when(
      scaffold == Y_SCAFFOLD                      ~ "Y-candidate",
      !is.na(inferred_pseudochromosome)           ~ "Autosomal",
      replace_na(n_unplaced, 0) >= 4              ~ "Unplaced (strong Y evidence)",
      replace_na(n_unplaced, 0) >= 2              ~ "Unplaced (moderate evidence)",
      TRUE                                        ~ "Unplaced (weak evidence)"
    )
  )

cat("\n--- Coverage summary by scaffold type (normalised) ---\n")
cov %>%
  filter(!high_coverage) %>%
  group_by(scaffold_type) %>%
  summarise(n=n(),
            mean_male_norm   = round(mean(male_cov_norm,  na.rm=TRUE),3),
            mean_female_norm = round(mean(female_cov_norm,na.rm=TRUE),3),
            median_mf        = round(median(mf_ratio,     na.rm=TRUE),3),
            .groups="drop") %>%
  print()

cat("\n--- Y-candidate scaffold (CAJHJT010000009.1) ---\n")
cov %>% filter(scaffold == Y_SCAFFOLD) %>%
  select(scaffold, male_cov, female_cov, male_cov_norm,
         female_cov_norm, mf_ratio, log2_mf, high_coverage) %>%
  print()

cat("\n--- Unplaced in all references (excluding high-coverage) ---\n")
cov %>%
  filter(grepl("^Unplaced in all", scaffold_evidence), !high_coverage) %>%
  select(scaffold, male_cov_norm, female_cov_norm, mf_ratio, n_unplaced) %>%
  arrange(desc(mf_ratio)) %>%
  print(n=20)

# Save full table
write_tsv(cov, file.path(OUT_DIR, "scaffold_coverage_annotated.tsv"))

# Plot 1: per-scaffold coverage, male vs female bars, ordered by M:F ratio.
unplaced_cov <- cov %>%
  filter(scaffold_type != "Autosomal") %>%
  arrange(desc(log2_mf)) %>%
  mutate(scaffold=factor(scaffold, levels=scaffold))

plot1_data <- unplaced_cov %>%
  select(scaffold, scaffold_type, male_cov, female_cov, log2_mf) %>%
  pivot_longer(c(male_cov, female_cov),
               names_to="sex", values_to="coverage") %>%
  mutate(sex=if_else(sex=="male_cov","Male","Female"),
         sex=factor(sex, levels=c("Male","Female")))
y_data <- plot1_data %>%
  filter(scaffold == Y_SCAFFOLD)

p1 <- ggplot(plot1_data,
             aes(x=scaffold, y=coverage, fill=sex)) +
  geom_col(position="dodge", width=0.7) +
  
  geom_col(
    data = y_data,
    aes(x=scaffold, y=coverage, fill=sex),
    position="dodge",
    width=0.7,
    colour=OI_Y,
    linewidth=1.2,
    show.legend = F
  ) +
  
  geom_label(
    data = y_data %>%
      group_by(scaffold) %>%
      summarise(y=max(coverage), .groups="drop"),
    aes(x=scaffold, y=y*1.15, label="Y-linked"),
    colour=OI_Y,
    fill="white",
    fontface="bold",
    size=3,
    label.size=0.2,
    inherit.aes=FALSE
  )+
  
  scale_fill_manual(values=c(Male=OI_MALE, Female=OI_FEMALE),
                    name="Sample") +
  labs(title="FAM18 WGS coverage per unplaced CAJHJT scaffold",
       x=NULL,
       y="Mean coverage (x)") +
  shared_theme+ theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1,
      vjust = 1
    )
  )

ggsave(file.path(OUT_DIR,"fam18_all_scaffold_coverage_bar.pdf"),
       p1, width=18, height=6, limitsize=FALSE)
ggsave(file.path(OUT_DIR,"fam18_all_scaffold_coverage_bar.png"),
       p1, width=18, height=6, dpi=180, limitsize=FALSE)

#  Plot 2: Per-scaffold bar chart - male and female side by side


unplaced_bars <- cov %>%
  filter(scaffold_type != "Autosomal", !high_coverage) %>%
  arrange(desc(log2_mf)) %>%
  mutate(scaffold=factor(scaffold, levels=scaffold))

bar_data <- unplaced_bars %>%
  select(scaffold, scaffold_type, male_cov_norm, female_cov_norm) %>%
  pivot_longer(c(male_cov_norm, female_cov_norm),
               names_to="sex", values_to="coverage_norm") %>%
  mutate(sex=if_else(sex=="male_cov_norm","Male","Female"),
         sex=factor(sex, levels=c("Male","Female")))

p_bar <- ggplot(bar_data, aes(x=scaffold, y=coverage_norm, fill=sex)) +
  geom_col(position="dodge", width=0.7) +
  geom_hline(yintercept=1, color="#888888", linewidth=0.4, linetype="dashed") +
  {y_pos <- bar_data %>% filter(scaffold==Y_SCAFFOLD) %>% pull(coverage_norm) %>% max(na.rm=TRUE)
  if (Y_SCAFFOLD %in% levels(bar_data$scaffold))
    annotate("text", x=which(levels(bar_data$scaffold)==Y_SCAFFOLD),
             y=y_pos*1.15, label="Y-linked", color=OI_Y,
             size=3, fontface="bold")
  else NULL} +
  scale_fill_manual(values=c(Male=OI_MALE, Female=OI_FEMALE), name="Sample") +
  labs(title="FAM18 WGS coverage per unplaced CAJHJT scaffold (normalised)",
       subtitle="Ordered by M:F ratio  |  Dashed = genome-wide median  |  Repeat-inflated excluded",
       x=NULL, y="Normalised mean coverage") +
  shared_theme +
  theme(
    axis.text.x = element_text(
      angle = 30,
      hjust = 1,
      vjust = 1
    )
  )
ggsave(file.path(OUT_DIR,"fam18_normalised_scaffold_coverage_bar.pdf"), p_bar, width=14, height=6, limitsize=FALSE)
ggsave(file.path(OUT_DIR,"fam18_normalised_scaffold_coverage_bar.png"), p_bar, width=14, height=6, dpi=180, limitsize=FALSE)


# Plot 3: one bar per Tier 1 transcript, male vs female, ordered by M:F ratio.
coords <- read_tsv(
  file.path(RES_DIR, "ccap_mapping", "mapping_coordinates.tsv"),
  show_col_types=FALSE) %>%
  filter(mapq >= 20) %>%
  group_by(transcript_id) %>%
  slice_max(mapq, n=1, with_ties=FALSE) %>%
  ungroup() %>%
  select(transcript_id, scaffold=ccap_chr)

tier1_scaffolds <- shortlist %>%  left_join(coords, by="transcript_id") %>%  filter(!is.na(scaffold)) %>%  left_join(cov %>% select(scaffold, male_cov, female_cov,                           mf_ratio, log2_mf, scaffold_type),            by="scaffold") %>%  filter(!is.na(male_cov)) 

tier1_scaffolds <- tier1_scaffolds %>%
  left_join(cov %>% select(scaffold, male_cov_norm, female_cov_norm,
                           high_coverage),
            by="scaffold")

p3_data <- tier1_scaffolds %>%
  filter(!is.na(male_cov_norm), !high_coverage) %>%
  mutate(label=str_replace(transcript_id,"TRINITY_","") %>%
           str_trunc(30,"center")) %>%
  arrange(desc(log2_mf)) %>%
  mutate(label=factor(label, levels=unique(label))) %>%
  select(label, scaffold, male_cov_norm, female_cov_norm,
         log2_mf, methods_label) %>%
  pivot_longer(c(male_cov_norm, female_cov_norm),
               names_to="sex", values_to="coverage_norm") %>%
  mutate(sex=if_else(sex=="male_cov_norm","Male","Female"),
         sex=factor(sex, levels=c("Male","Female")))


p3_wide <- p3_data %>%
  select(label, sex, coverage_norm) %>%
  pivot_wider(
    names_from = sex,
    values_from = coverage_norm
  )


p3 <- ggplot(p3_wide) +
  geom_segment(
    aes(x = Female,
        xend = Male,
        y = label,
        yend = label),
    colour = "grey70",
    linewidth = 0.7
  ) +
  geom_point(
    aes(x = Male, y = label, colour = "Male"),
    size = 3
  ) +
  geom_point(
    aes(x = Female, y = label, colour = "Female"),
    size = 3
  ) +
  geom_vline(
    xintercept = 1,
    colour = "#888888",
    linetype = "dashed"
  ) +
  scale_colour_manual(
    values = c(
      Male = OI_MALE,
      Female = OI_FEMALE
    ),
    name = "Sample"
  ) +
  labs(
    title="FAM18 WGS coverage for Tier 1 Y-candidate transcripts",
    x="Normalised coverage (x)",
    y=NULL
  ) +
  shared_theme
ggsave(file.path(OUT_DIR,"fam18_tier1_coverage_bar.pdf"),
       p3, width=12, height=15, limitsize=FALSE)
ggsave(file.path(OUT_DIR,"fam18_tier1_coverage_bar.png"),
       p3, width=12, height=15, dpi=180, limitsize=FALSE)


################## P3 grouped

# Classify each candidate into one of four coverage patterns
p3.1_wide <- p3_wide %>%
  mutate(
    pattern = case_when(
      Male < 1 & Female < 1                                              ~ "Below median (both sexes)",
      Male >= 1 & Female >= 1 & Male > Female & (Male-Female) > 0.005   ~ "Above median: male > female",
      Male >= 1 & Female >= 1 & Female > Male & (Female-Male) > 0.005   ~ "Above median: female > male",
      Male >= 1 & Female >= 1                                            ~ "Above median: male ~ female"
    ),
    pattern = factor(pattern, levels=c(
      "Below median (both sexes)",
      "Above median: male ~ female",
      "Above median: female > male",
      "Above median: male > female"
    ))
  )

print(table(p3.1_wide$pattern))

# Rejoin to long format for plotting
p3_long_annotated <- p3.1_wide %>%
  pivot_longer(c(Male, Female),
               names_to="sex", values_to="coverage_norm") %>%
  mutate(sex=factor(sex, levels=c("Male","Female")))

make_pattern_plot <- function(patterns, data_long, data_wide) {
  dl <- data_long %>% filter(pattern %in% patterns)
  dw <- data_wide %>% filter(pattern %in% patterns)

  # Placeholder panel when no candidate has either pattern
  if (nrow(dl) == 0) {
    return(
      ggplot() +
        annotate("text", x=0.5, y=0.5,
                 label=paste0("No candidates in:\n", paste(patterns, collapse=" / ")),
                 size=4, colour="grey50") +
        theme_void()
    )
  }

  ggplot(dl) +
    geom_segment(data=dw,
                 aes(x=Female, xend=Male, y=label, yend=label),
                 colour="grey70", linewidth=0.5) +
    geom_point(aes(x=coverage_norm, y=label, colour=sex), size=2) +
    geom_vline(xintercept=1, colour="#888888", linetype="dashed") +
    scale_colour_manual(values=c(Male=OI_MALE, Female=OI_FEMALE), name="Sample") +
    facet_wrap(~ pattern, scales="free_y", ncol=2) +
    labs(x="Normalised coverage (x)", y=NULL) +
    shared_theme +
    theme(axis.text.y=element_text(size=6, family="mono"),
          strip.text=element_text(face="bold", size=10))
}

p_top <- make_pattern_plot(
  c("Below median (both sexes)", "Above median: male ~ female"),
  p3_long_annotated, p3.1_wide)

p_bottom <- make_pattern_plot(
  c("Above median: female > male", "Above median: male > female"),
  p3_long_annotated, p3.1_wide)

p_combined <- (p_top / p_bottom) +
  plot_layout(heights=c(1, 5),
              axes = "collect",
              guides = "collect") +
  plot_annotation(
    title="FAM18 WGS coverage for Tier 1 candidates - by coverage pattern") &
  theme(legend.position = "bottom")

ggsave(file.path(OUT_DIR,"fam18_tier1_coverage_patterns.pdf"),
       p_combined, width=16, height=27, limitsize=FALSE)
ggsave(file.path(OUT_DIR,"fam18_tier1_coverage_patterns.png"),
       p_combined, width=16, height=27, dpi=150, limitsize=FALSE)

#  Plot 3: Male vs female scatter - individual scaffold labels
#    Unplaced scaffolds labelled individually
p3 <- ggplot() +
  geom_point(data=cov %>% filter(scaffold_type=="Autosomal"),
             aes(x=log2(female_cov+0.01), y=log2(male_cov+0.01)),
             color="#CCCCCC", size=0.4, alpha=0.4) +
  geom_point(data=cov %>% filter(scaffold_type!="Autosomal",
                                 scaffold!=Y_SCAFFOLD, !has_known_y),
             aes(x=log2(female_cov+0.01), y=log2(male_cov+0.01),
                 color=scaffold_type),
             size=2, alpha=0.9) +
  geom_point(data=cov %>% filter(scaffold==Y_SCAFFOLD),
             aes(x=log2(female_cov+0.01), y=log2(male_cov+0.01)),
             color=OI_Y, size=5, shape=18) +
  # Known Y sequences (MoY + Y repeats) highlighted
  {if (any(cov$has_Y_repeat, na.rm=TRUE))
    geom_point(data=cov %>% filter(has_Y_repeat, scaffold!=Y_SCAFFOLD),
               aes(x=log2(female_cov+0.01), y=log2(male_cov+0.01)),
               color="#CC79A7", size=4, shape=17)} +
  {if (any(cov$has_MoY, na.rm=TRUE))
    geom_point(data=cov %>% filter(has_MoY, scaffold!=Y_SCAFFOLD),
               aes(x=log2(female_cov+0.01), y=log2(male_cov+0.01)),
               color="#56B4E9", size=4, shape=17)} +
  geom_label_repel(
    data=cov %>% filter(scaffold_type!="Autosomal" | has_known_y),
    aes(x=log2(female_cov+0.01), y=log2(male_cov+0.01),
        label=if_else(has_MoY, paste0(scaffold,"\n[MoY]"),
               if_else(has_Y_repeat, paste0(scaffold,"\n[Y_repeat]"), scaffold))),
    size=2.2, fill=alpha("white",0.8), max.overlaps=30,
    segment.color="#888888", segment.size=0.3) +
  geom_abline(intercept=0, slope=1, color="#AAAAAA", linewidth=0.4) +
  geom_abline(intercept=1, slope=1, color=OI_Y,
              linewidth=0.6, linetype="dashed") +
  scale_color_manual(
    values=c("Unplaced (strong Y evidence)"="#E69F00",
             "Unplaced (moderate evidence)"="#F0E442",
             "Unplaced (weak evidence)"="#DDDDDD"),
    name="Scaffold class") +
  annotate("point", x=-Inf, y=-Inf, shape=17, color="#56B4E9", size=3) +
  annotate("point", x=-Inf, y=-Inf, shape=17, color="#CC79A7", size=3) +
  labs(title="FAM18 male vs female WGS coverage - unplaced scaffolds labelled",
       subtitle="Dashed = 2x male enrichment  |  diamond = Y-candidate  |  blue triangle = MoY  |  pink triangle = Y repeats",
       x="log2(female coverage)", y="log2(male coverage)") +
  shared_theme + theme(axis.text.x=element_text(angle=0))
ggsave(file.path(OUT_DIR,"fam18_coverage_scatter.pdf"),
       p3, width=10, height=8)
ggsave(file.path(OUT_DIR,"fam18_coverage_scatter.png"),
       p3, width=10, height=8, dpi=180)

#  Plot 4: M:F ratio per scaffold class - boxplot with individual points
type_order <- c("Autosomal",
                "Unplaced (weak evidence)",
                "Unplaced (moderate evidence)",
                "Unplaced (strong Y evidence)",
                "Y-candidate")
okabe_ito <- c(
  "#E69F00",
  "#56B4E9",
  "#009E73",
  "#F0E442",
  "#0072B2",
  "#D55E00",
  "#CC79A7",
  "#000000"
)

p4 <- cov %>%
  mutate(scaffold_type=factor(scaffold_type, levels=type_order)) %>%
  ggplot(aes(x=scaffold_type, y=log2_mf, colour=scaffold_type)) +
  
  # mean point
  stat_summary(
    fun=mean,
    geom="point",
    size=3,
    colour="black"
  ) +
  
  # error bars (± SD)
  stat_summary(
    fun.data=mean_sdl,
    fun.args=list(mult=1),
    geom="errorbar",
    width=0.2,
    linewidth=0.8
  ) +
  
  geom_hline(yintercept=0, color="#888888", linewidth=0.4) +
  geom_hline(yintercept=1, color=OI_Y, linewidth=0.7, linetype="dashed") +

  # Highlight scaffolds with Y repeat sequences
  {if (any(cov$has_Y_repeat, na.rm=TRUE))
    geom_point(data=cov %>%
                 mutate(scaffold_type=factor(scaffold_type, levels=type_order)) %>%
                 filter(has_Y_repeat),
               aes(x=scaffold_type, y=log2_mf),
               color="#CC79A7", size=4, shape=17)} +
  # Highlight scaffolds with MoY
  {if (any(cov$has_MoY, na.rm=TRUE))
    geom_point(data=cov %>%
                 mutate(scaffold_type=factor(scaffold_type, levels=type_order)) %>%
                 filter(has_MoY),
               aes(x=scaffold_type, y=log2_mf),
               color="#56B4E9", size=4, shape=17)} +

  geom_label_repel(
    data=cov %>% filter(scaffold==Y_SCAFFOLD | has_known_y) %>%
      mutate(scaffold_type=factor(scaffold_type, levels=type_order)),
    aes(x=scaffold_type, y=log2_mf,
        label=if_else(has_MoY, paste0(scaffold,"\n[MoY]"),
               if_else(has_Y_repeat, paste0(scaffold,"\n[Y_repeat]"),
                       scaffold))),
    size=2.8,
    color=OI_Y,
    fontface="bold",
    fill=alpha("white",0.85),
    nudge_x=0.6
  ) +
  
  scale_colour_manual(
    values=okabe_ito
  ) +
  guides(colour="none")+
  
  labs(
    title="Male:female coverage ratio by scaffold class (FAM18 strain)",
    subtitle="Dashed = 2x male enrichment expected for Y-linked sequence",
    x=NULL,
    y="log2(male/female coverage)"
  ) +
  
  theme_bw(base_size=12) +
  theme(
    plot.title=element_text(face="bold",size=12),
    panel.grid.minor=element_blank(),
    axis.text.x=element_text(angle=30,hjust=1,size=10)
  )
p4
ggsave(file.path(OUT_DIR,"fam18_mf_ratio_boxplot.pdf"), p4, width=9, height=6)
ggsave(file.path(OUT_DIR,"fam18_mf_ratio_boxplot.png"), p4, width=9, height=6, dpi=180)

cat("\n[OK] All plots saved to:", OUT_DIR, "\n")
cat("  fam18_all_scaffold_coverage_bar.pdf/png - per scaffold male/female bars\n")
cat("  fam18_tier1_coverage_bar.pdf/png     - Tier1 candidate scaffolds\n")
cat("  fam18_coverage_scatter.pdf/png       - scatter with individual labels\n")
cat("  fam18_mf_ratio_boxplot.pdf/png       - M:F ratio by scaffold class\n")
cat("\n[INFO] Plots saved to:", OUT_DIR, "\n")

cat("\n===========================================\n")
cat(" DONE: FAM18 coverage validation\n")
cat(" Key outputs:\n")
cat("   scaffold_coverage_annotated.tsv\n")
cat("   fam18_coverage_scatter.pdf/png\n")
cat("   fam18_all_scaffold_coverage_bar.pdf/png\n")
cat("   fam18_mf_ratio_boxplot.pdf/png\n")
cat("===========================================\n")


REOF

echo "[$(date)] DONE"
