#!/usr/bin/env Rscript
# 23_snp_sexlink_analysis.R
# Method 2: sex linkage per transcript from three SNP signals, without a pedigree.
#   FST             top --fst_percentile % of male vs female FST
#   heterozygosity  males heterozygous, females not (X/Y gametolog or duplication)
#   hemizygosity    genotyped in males with no female calls (Y-specific sequence)
# m2_score: 3 for hemizygosity, or FST and heterozygosity together; 1 for one of
# FST or heterozygosity; 0 otherwise.
# Inputs and outputs are set by the command-line options below.

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

option_list <- list(
  make_option("--fst_file",       type="character", help="VCFtools FST output (.weir.fst)"),
  make_option("--het_male",       type="character", help="VCFtools HWE output for males (.hwe)"),
  make_option("--het_female",     type="character", help="VCFtools HWE output for females (.hwe)"),
  make_option("--geno_table",     type="character", help="GATK VariantsToTable output"),
  make_option("--meta",           type="character", help="Sample sheet TSV"),
  make_option("--outdir",         type="character", default="20_method2_snp"),
  make_option("--candidates_dir", type="character", default="05_candidates"),
  make_option("--fst_percentile", type="double",    default=5.0,
              help="Top X%% FST SNPs to flag [default 5]"),
  make_option("--min_het_male",   type="double",    default=0.6,
              help="Min male het rate to flag site [default 0.6]"),
  make_option("--max_het_female", type="double",    default=0.2,
              help="Max female het rate to flag site [default 0.2]"),
  make_option("--min_called_male",type="integer",   default=3L,
              help="Min males with a called genotype for a hemizygous-presence site [default 3]"),
  make_option("--min_snps",       type="integer",   default=2L,
              help="Min flagged SNPs needed to score a transcript [default 2]")
)

opt <- parse_args(OptionParser(option_list=option_list))
set.seed(1)
dir.create(opt$outdir,         showWarnings=FALSE, recursive=TRUE)
dir.create(opt$candidates_dir, showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "plots"), showWarnings=FALSE)

cat("===========================================\n")
cat(" Approach 2: SNP-based sex-linkage analysis\n")
cat(" (FST + heterozygosity + hemizygous presence; no pedigree needed)\n")
cat("===========================================\n")

# Load FST results
cat("[INFO] Loading FST file:", opt$fst_file, "\n")
fst <- read_tsv(opt$fst_file, show_col_types=FALSE,
                col_names=c("transcript_id", "pos", "fst"), skip=1) %>%
  filter(!is.na(fst), fst != "nan", is.finite(fst)) %>%
  mutate(fst = as.numeric(fst),
         # FST can be slightly negative due to sampling; clamp to 0
         fst = pmax(fst, 0))

cat("[INFO]", nrow(fst), "SNPs with valid FST values\n")
cat("[INFO] FST range:", round(min(fst$fst), 3), "to", round(max(fst$fst), 3), "\n")

# Flag top FST_PERCENTILE% SNPs as sex-differentiated
fst_threshold <- quantile(fst$fst, 1 - opt$fst_percentile / 100, na.rm=TRUE)
cat("[INFO] FST threshold (top", opt$fst_percentile, "%):", round(fst_threshold, 4), "\n")

fst <- fst %>%
  mutate(high_fst = fst >= fst_threshold)

# Load heterozygosity / genotype-presence results
parse_hwe <- function(path, sex_label) {
  # VCFtools --hardy output:
  # CHR POS OBS(HOM1/HET/HOM2) E(HOM1/HET/HOM2) ChiSq P_HWE P_HET_DEFICIT P_HET_EXCESS
  if (!file.exists(path)) {
    cat("WARNING:", path, "not found - het/presence scan will be skipped\n")
    return(NULL)
  }
  raw <- read_tsv(path, show_col_types=FALSE)

  # Normalise column names
  colnames(raw) <- tolower(gsub("[()/ ]", "_", colnames(raw)))

  # Parse observed counts from OBS column (format: HOM1/HET/HOM2)
  obs_col <- grep("obs", colnames(raw), value=TRUE)[1]
  if (!is.na(obs_col)) {
    raw <- raw %>%
      separate(all_of(obs_col), into=c("obs_hom1","obs_het","obs_hom2"),
               sep="/", convert=TRUE, fill="right")
  }

  # transcript_id is in CHR column (= transcript name from our assembly)
  chr_col <- grep("^chr|^chrom", colnames(raw), value=TRUE)[1]
  pos_col <- grep("^pos", colnames(raw), value=TRUE)[1]

  raw %>%
    rename(transcript_id = all_of(chr_col),
           pos           = all_of(pos_col)) %>%
    mutate(
      # Sites with no called genotype have an undefined heterozygosity rate
      n_called   = coalesce(obs_hom1, 0L) + coalesce(obs_het, 0L) + coalesce(obs_hom2, 0L),
      het_rate   = ifelse(n_called > 0, coalesce(obs_het, 0L) / n_called, NA_real_),
      sex        = sex_label
    ) %>%
    select(transcript_id, pos, obs_het, n_called, het_rate, sex)
}

cat("[INFO] Loading heterozygosity/presence files...\n")
het_m <- parse_hwe(opt$het_male,   "M")
het_f <- parse_hwe(opt$het_female, "F")

het_combined <- NULL
if (!is.null(het_m) && !is.null(het_f)) {
  het_combined <- bind_rows(het_m, het_f) %>%
    pivot_wider(names_from=sex,
                values_from=c(obs_het, n_called, het_rate),
                names_sep="_") %>%
    rename(het_rate_male   = het_rate_M,
           het_rate_female = het_rate_F,
           n_called_male   = n_called_M,
           n_called_female = n_called_F) %>%
    mutate(
      n_called_male   = coalesce(n_called_male,   0L),
      n_called_female = coalesce(n_called_female, 0L),
      # Duplication signal: genotyped in both sexes, heterozygous mainly in males
      male_biased_het = !is.na(het_rate_male)   &
                        !is.na(het_rate_female)  &
                        het_rate_male   >= opt$min_het_male &
                        het_rate_female <= opt$max_het_female,
      het_diff = coalesce(het_rate_male, 0) - coalesce(het_rate_female, 0),
      # Presence signal: genotyped in males only
      male_only_hemizygous = n_called_male   >= opt$min_called_male &
                             n_called_female == 0
    )
  cat("[INFO]", nrow(het_combined), "SNPs with het/presence data\n")
  cat("[INFO] Male-biased het (duplication) sites:  ",
      sum(het_combined$male_biased_het,       na.rm=TRUE), "\n")
  cat("[INFO] Male-only hemizygous (absence) sites: ",
      sum(het_combined$male_only_hemizygous,  na.rm=TRUE), "\n")
} else {
  cat("WARNING: Could not load both het files - skipping Options B and C\n")
}

# Full join keeps male-only sites, which have no FST value
if (!is.null(het_combined)) {
  snp_data <- full_join(
    fst %>% select(transcript_id, pos, fst, high_fst),
    het_combined %>% select(transcript_id, pos, het_rate_male, het_rate_female,
                            male_biased_het, het_diff, n_called_male,
                            n_called_female, male_only_hemizygous),
    by=c("transcript_id","pos")
  )
} else {
  snp_data <- fst %>%
    mutate(het_rate_male=NA_real_, het_rate_female=NA_real_,
           male_biased_het=FALSE, het_diff=NA_real_,
           n_called_male=NA_integer_, n_called_female=NA_integer_,
           male_only_hemizygous=FALSE)
}

# Summarise per transcript
cat("[INFO] Summarising per transcript...\n")

max_or_na <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm=TRUE)
mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else round(mean(x, na.rm=TRUE), 4)

transcript_scores <- snp_data %>%
  group_by(transcript_id) %>%
  summarise(
    n_snps_total            = n(),
    n_high_fst_snps         = sum(high_fst,             na.rm=TRUE),
    n_male_biased_het       = sum(male_biased_het,       na.rm=TRUE),
    n_male_only_hemizygous  = sum(male_only_hemizygous,  na.rm=TRUE),
    mean_fst                = mean_or_na(fst),
    max_fst                 = max_or_na(fst),
    mean_het_male           = mean_or_na(het_rate_male),
    mean_het_female         = mean_or_na(het_rate_female),
    mean_het_diff           = mean_or_na(het_diff),
    .groups = "drop"
  ) %>%
  mutate(
    # Evidence flags
    has_fst_signal        = n_high_fst_snps        >= opt$min_snps,
    has_het_signal        = n_male_biased_het       >= opt$min_snps,
    has_hemizygous_signal = n_male_only_hemizygous  >= opt$min_snps,
    concordant             = has_fst_signal & has_het_signal,

    # Scoring: 0-3 to match other methods
    m2_score = case_when(
      has_hemizygous_signal                ~ 3L,
      concordant                           ~ 3L,
      has_fst_signal | has_het_signal      ~ 1L,
      TRUE                                 ~ 0L
    ),

    # Presence and duplication signals are separate classes
    sex_link_class = case_when(
      has_hemizygous_signal & concordant   ~ "hemizygous_and_concordant",
      has_hemizygous_signal                ~ "male_only_hemizygous",
      concordant                           ~ "concordant_FST_and_het",
      has_fst_signal & !has_het_signal     ~ "high_FST_only",
      !has_fst_signal & has_het_signal     ~ "male_biased_het_only",
      TRUE                                 ~ "autosomal"
    ),

    # Strict flag used at integration: hemizygous, or concordant FST and heterozygosity
    m2_strict = sex_link_class %in% c("male_only_hemizygous",
                                      "hemizygous_and_concordant",
                                      "concordant_FST_and_het")
  ) %>%
  arrange(desc(m2_score), desc(mean_fst))

cat("\n--- Sex-linkage class summary ---\n")
print(table(transcript_scores$sex_link_class))
cat("\nm2_score distribution:\n")
print(table(transcript_scores$m2_score))

# Write outputs
out_all  <- file.path(opt$outdir, "method2_snp_all_transcripts.tsv")
out_cand <- file.path(opt$candidates_dir, "method2_candidates.tsv")

write_tsv(transcript_scores, out_all)

cat("\n[OK] All transcripts:", out_all, "\n")

candidates <- transcript_scores %>%
  filter(m2_score > 0) %>%
  select(transcript_id, sex_link_class, m2_score,
         n_snps_total, n_high_fst_snps, n_male_biased_het,
         n_male_only_hemizygous,
         mean_fst, max_fst, mean_het_male, mean_het_female,
         mean_het_diff, concordant, everything())

write_tsv(candidates, out_cand)
cat("[OK] Candidates:", out_cand, "(", nrow(candidates), ")\n")

# Also write the per-SNP data for inspection
write_tsv(snp_data, file.path(opt$outdir, "per_snp_data.tsv"))
cat("[OK] Per-SNP data:", file.path(opt$outdir, "per_snp_data.tsv"), "\n")

# Also write out fst and het/presence tables
write_tsv(fst, file.path(opt$outdir, "fst_data.tsv"))
write_tsv(het_combined, file.path(opt$outdir, "het_combined_data.tsv"))

# Plots
cat("\n[INFO] Generating plots...\n")

class_colours <- c(
  "hemizygous_and_concordant" = "#000000",
  "male_only_hemizygous"      = "#E69F00",
  "concordant_FST_and_het"    = "#D55E00",
  "high_FST_only"             = "#0072B2",
  "male_biased_het_only"      = "#CC79A7",
  "autosomal"                 = "#c7c7c7"
)
plot_theme <- theme_classic(base_size = 12) +
  theme(
    axis.title       = element_text(size = 11, face = "bold"),
    axis.text        = element_text(size = 10),
    strip.text       = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 10),
    strip.background = element_rect(fill = "grey95"),
    plot.title       = element_text(size = 12, face = "bold"),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.4),
    panel.grid.minor.y = element_line(colour = "grey92", linewidth = 0.2)
  )


# 1. FST distribution coloured by sex-link class
p1 <- fst %>%
  left_join(transcript_scores %>% select(transcript_id, sex_link_class),
            by="transcript_id") %>%
  replace_na(list(sex_link_class="autosomal")) %>%
  ggplot(aes(fst, colour = sex_link_class)) +
  stat_ecdf(linewidth = 1)+
  geom_vline(xintercept=fst_threshold, linetype="dashed", color="#A6761D") +
  annotate("text", x=fst_threshold+0.02, y=Inf, vjust=2,
           label=paste0("top ", opt$fst_percentile, "%"), color="#A6761D", size=3) +
  scale_colour_manual(values=class_colours) +
  labs(title="Per-SNP FST distribution (AB males vs AB females)",
       subtitle=" A: Sex-differentiated allele frequencies",
       x="Weir & Cockerham FST", y="Cumulative fraction of SNPs", colour="Class") +
  plot_theme

ggsave(file.path(opt$outdir, "plots", "fst_distribution.pdf"), p1, width=9, height=5)
ggsave(file.path(opt$outdir, "plots", "fst_distribution.png"), p1, width=9, height=5, dpi=150)

# 2. Manhattan-style FST plot along transcripts (top 200 transcripts by mean FST)
top_txs <- transcript_scores %>%
  filter(n_snps_total >= 2) %>%
  top_n(200, mean_fst) %>%
  pull(transcript_id)

if (length(top_txs) > 0) {
  fst_top <- snp_data %>%
    filter(transcript_id %in% top_txs) %>%
    left_join(transcript_scores %>% select(transcript_id, sex_link_class),
              by="transcript_id")

  p2 <- ggplot(fst_top, aes(x=reorder(transcript_id, -fst, FUN=max),
                              y=fst, color=sex_link_class)) +
    geom_jitter(width=0.3, alpha=0.5, size=2) +
    geom_hline(yintercept=fst_threshold, linetype="dashed", color="#A6761D") +
    scale_color_manual(values=class_colours) +
    labs(title="FST per SNP - top 200 transcripts by mean FST",
         x="Transcript (ordered by max FST)", y="FST", color="Class") +
    plot_theme+
    theme(axis.text.x=element_blank(), axis.ticks.x=element_blank())

  ggsave(file.path(opt$outdir, "plots", "fst_top_transcripts.pdf"), p2, width=12, height=5)
  ggsave(file.path(opt$outdir, "plots", "fst_top_transcripts.png"), p2, width=12, height=5, dpi=150)
}

# Male vs female heterozygosity; male-only sites have no female rate
if (!is.null(het_combined)) {
  p3 <- het_combined %>%
    left_join(transcript_scores %>% select(transcript_id, sex_link_class),
              by="transcript_id") %>%
    replace_na(list(sex_link_class="autosomal")) %>%
    filter(!is.na(het_rate_male), !is.na(het_rate_female)) %>%
    ggplot(aes(x=het_rate_female, y=het_rate_male, color=sex_link_class)) +
    geom_jitter(alpha=0.4, size=2) +
    geom_abline(intercept=0, slope=1, linetype="dashed", color="grey50") +
    geom_hline(yintercept=opt$min_het_male,   linetype="dotted", color="#A6761D",    linewidth=0.7) +
    geom_vline(xintercept=opt$max_het_female, linetype="dotted", color="#56B4E9",   linewidth=0.7) +
    annotate("rect",
             xmin=-Inf, xmax=opt$max_het_female,
             ymin=opt$min_het_male, ymax=Inf,
             fill="#A6761D", alpha=0.05) +
    annotate("text", x=opt$max_het_female/2, y=0.95,
             label="male het\nfemale hom\n(duplication zone)",
             color="#A6761D", size=3, hjust=0.5) +
    scale_color_manual(values=class_colours) +
    labs(title="Per-site heterozygosity: males vs females",
         subtitle="B: Male-biased heterozygosity (duplication/gametolog signal). Hemizygous male-only sites are not shown here - see the concordance plot.",
         x="Female heterozygosity rate", y="Male heterozygosity rate",
         color="Class") +
    plot_theme

  ggsave(file.path(opt$outdir, "plots", "het_scatter.pdf"), p3, width=9, height=6)
  ggsave(file.path(opt$outdir, "plots", "het_scatter.png"), p3, width=9, height=6, dpi=150)
}

# FST vs heterozygosity signal per transcript, sized by male-only sites
p4 <- transcript_scores %>%
  filter(n_snps_total >= 2) %>%
  ggplot(aes(x=n_high_fst_snps, y=n_male_biased_het, color=sex_link_class,
             size=n_male_only_hemizygous)) +
  geom_jitter(alpha=0.6, width=0.2, height=0.2) +
  geom_vline(xintercept=opt$min_snps - 0.5, linetype="dashed", color="#E69F00") +
  geom_hline(yintercept=opt$min_snps - 0.5, linetype="dashed", color="#56B4E9") +
  scale_color_manual(values=class_colours) +
  scale_size_continuous(range=c(0.5, 4)) +
  labs(title="Concordance: FST signal vs heterozygosity signal per transcript",
       subtitle="Top-right quadrant = both signals present. Point size = hemizygous male-only presence sites.",
       x=paste0("N high-FST SNPs (top ", opt$fst_percentile, "%)"),
       y="N male-biased het SNPs",
       color="Class", size="N hemizygous\npresence SNPs") +
  plot_theme

ggsave(file.path(opt$outdir, "plots", "concordance_plot.pdf"), p4, width=9, height=6)
ggsave(file.path(opt$outdir, "plots", "concordance_plot.png"), p4, width=9, height=6, dpi=150)

cat("\n===========================================\n")
cat(" DONE: Approach 2 SNP-based analysis complete\n")
cat("\n Key outputs:\n")
cat("  ", out_all,  "\n")
cat("  ", out_cand, "\n")
cat("  Per-SNP data:", file.path(opt$outdir, "per_snp_data.tsv"), "\n")
cat("  Plots in:", file.path(opt$outdir, "plots"), "\n")
cat("\n Scoring:\n")
cat("  m2_score = 3: hemizygous male-only presence, or concordant FST + het\n")
cat("  m2_score = 1: single signal only (FST or het, not concordant)\n")
cat("  m2_score = 0: autosomal\n")
cat("===========================================\n")
