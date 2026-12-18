#!/usr/bin/env Rscript
# 31_expression_candidates.R
# Method 3: male-only and male-biased transcripts from Salmon TPM. Abdomen (AB)
# males are compared with AB, old-oocyte (OO) and young-oocyte (YO) females;
# accessory gland (AG) and testis (TE) expression sets the tier.
#   TierA  male-only, or at least 2-fold male-biased and absent from AB females;
#          expressed in AG or TE
#   TierB  as TierA, without AG or TE expression
#   TierC  other AB male-biased transcripts
#   TierD  AG or TE expression only
# Inputs and outputs are set by the command-line options below.

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(tximport)
})

option_list <- list(
  make_option("--quant_dir",       type="character", help="Directory with per-sample Salmon quant/ folders"),
  make_option("--meta",            type="character", help="Sample sheet TSV"),
  make_option("--outdir",          type="character", default="30_method3_expression"),
  make_option("--candidates_dir",  type="character", default="05_candidates"),
  make_option("--min_male_tpm",    type="double", default=5.0,
              help="Min mean male AB TPM to consider [default 5.0]"),
  make_option("--max_female_tpm",  type="double", default=1.0,
              help="Max female TPM across ALL female samples for male-only call [default 1.0]"),
  make_option("--log2fc",          type="double", default=1.0,
              help="log2FC (AB male / AB female) threshold [default 1.0]")
)

opt <- parse_args(OptionParser(option_list=option_list))
dir.create(opt$outdir,         showWarnings=FALSE, recursive=TRUE)
dir.create(opt$candidates_dir, showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "plots"), showWarnings=FALSE)

PSEUDO <- 0.01

cat("===========================================\n")
cat(" Approach 3: Tissue-aware expression analysis\n")
cat("===========================================\n")

# Load sample metadata
meta <- read_tsv(opt$meta, show_col_types=FALSE)

# Normalise tissue_code column name - accept 'tissue_code' or 'tissue'
if (!"tissue_code" %in% colnames(meta) && "tissue" %in% colnames(meta)) {
  # Try to infer tissue code from tissue name
  meta <- meta %>%
    mutate(tissue_code = case_when(
      grepl("abdomen",         tissue, ignore.case=TRUE) ~ "AB",
      grepl("accessory",       tissue, ignore.case=TRUE) ~ "AG",
      grepl("test",            tissue, ignore.case=TRUE) ~ "TE",
      grepl("old_oocyte|OO",   tissue, ignore.case=TRUE) ~ "OO",
      grepl("young_oocyte|YO", tissue, ignore.case=TRUE) ~ "YO",
      grepl("egg|EG",          tissue, ignore.case=TRUE) ~ "EG",
      TRUE ~ tissue
    ))
}

cat("\n[INFO] Sample breakdown by tissue and sex:\n")
print(meta %>% count(tissue_code, sex) %>% arrange(tissue_code, sex))

# Define sample groups
# AB males vs females: core comparison
ab_male   <- meta$sample_id[meta$tissue_code == "AB" & meta$sex == "M"]
ab_female <- meta$sample_id[meta$tissue_code == "AB" & meta$sex == "F"]

# All female samples across all tissues (conservative background for male-only flag)
all_female <- meta$sample_id[meta$sex == "F"]

# Male-specific tissues: for validation tier (AG and TE)
ag_male   <- meta$sample_id[meta$tissue_code == "AG" & meta$sex == "M"]
te_male   <- meta$sample_id[meta$tissue_code == "TE" & meta$sex == "M"]

cat("\n[INFO] Sample groups:\n")
cat("  AB males:     ", paste(ab_male,   collapse=", "), "\n")
cat("  AB females:   ", paste(ab_female, collapse=", "), "\n")
cat("  All females:  ", paste(all_female, collapse=", "), "\n")
cat("  AG males:     ", paste(ag_male,   collapse=", "), "\n")
cat("  TE males:     ", paste(te_male,   collapse=", "), "\n")

if (length(ab_male) == 0)   stop("No AB male samples found - check tissue_code column in sample sheet")
if (length(ab_female) == 0) stop("No AB female samples found - check tissue_code column in sample sheet")

# Load Salmon quant files
# Load ALL samples so we can do tissue-specific comparisons
all_samples <- meta$sample_id
quant_files <- file.path(opt$quant_dir, all_samples, "quant.sf")
names(quant_files) <- all_samples

missing <- quant_files[!file.exists(quant_files)]
if (length(missing) > 0) {
  cat("\nWARNING: Missing quant files for:", paste(names(missing), collapse=", "), "\n")
  quant_files <- quant_files[file.exists(quant_files)]
  meta        <- meta %>% filter(sample_id %in% names(quant_files))
  # Re-derive sample groups after dropping missing
  ab_male   <- intersect(ab_male,   names(quant_files))
  ab_female <- intersect(ab_female, names(quant_files))
  all_female<- intersect(all_female,names(quant_files))
  ag_male   <- intersect(ag_male,   names(quant_files))
  te_male   <- intersect(te_male,   names(quant_files))
}

cat("\n[INFO] Loading", length(quant_files), "quant.sf files...\n")
txi <- tximport(quant_files, type="salmon", txOut=TRUE, dropInfReps=TRUE)
tpm <- txi$abundance   # rows=transcripts, cols=samples
cat("[INFO] TPM matrix:", nrow(tpm), "transcripts x", ncol(tpm), "samples\n")

# Helper: safe rowMeans on subset of columns
row_means <- function(mat, cols) {
  cols <- intersect(cols, colnames(mat))
  if (length(cols) == 0) return(rep(NA_real_, nrow(mat)))
  rowMeans(mat[, cols, drop=FALSE])
}
row_nonzero <- function(mat, cols) {
  cols <- intersect(cols, colnames(mat))
  if (length(cols) == 0) return(rep(0L, nrow(mat)))
  rowSums(mat[, cols, drop=FALSE] > 0)
}
row_max <- function(mat, cols) {
  cols <- intersect(cols, colnames(mat))
  if (length(cols) == 0) return(rep(NA_real_, nrow(mat)))
  apply(mat[, cols, drop=FALSE], 1, max)
}

# Compute per-group means
mean_ab_male    <- row_means(tpm, ab_male)
mean_ab_female  <- row_means(tpm, ab_female)
mean_all_female <- row_means(tpm, all_female)
mean_ag_male    <- row_means(tpm, ag_male)
mean_te_male    <- row_means(tpm, te_male)

# Max TPM across any female sample (conservative: if ANY female has expression, flag it)
max_any_female  <- row_max(tpm, all_female)

# Replicate counts
ab_male_nonzero    <- row_nonzero(tpm, ab_male)
ab_female_nonzero  <- row_nonzero(tpm, ab_female)
all_female_nonzero <- row_nonzero(tpm, all_female)
ag_male_nonzero    <- row_nonzero(tpm, ag_male)
te_male_nonzero    <- row_nonzero(tpm, te_male)

# log2FC: AB male vs AB female
log2fc_ab <- log2(mean_ab_male + PSEUDO) - log2(mean_ab_female + PSEUDO)

# Build results table
results <- tibble(
  transcript_id        = rownames(tpm),
  mean_ab_male_tpm     = round(mean_ab_male,    4),
  mean_ab_female_tpm   = round(mean_ab_female,  4),
  mean_all_female_tpm  = round(mean_all_female, 4),
  max_any_female_tpm   = round(max_any_female,  4),
  mean_ag_male_tpm     = round(mean_ag_male,    4),
  mean_te_male_tpm     = round(mean_te_male,    4),
  log2fc_ab_mf         = round(log2fc_ab,       4),
  ab_male_nonzero_reps    = ab_male_nonzero,
  ab_female_nonzero_reps  = ab_female_nonzero,
  all_female_nonzero_reps = all_female_nonzero,
  ag_male_nonzero_reps    = ag_male_nonzero,
  te_male_nonzero_reps    = te_male_nonzero
)

# Add per-sample TPM columns
for (s in c(ab_male, ab_female, ag_male, te_male)) {
  if (s %in% colnames(tpm))
    results[[paste0("tpm_", s)]] <- round(tpm[, s], 4)
}

# Replicated: expressed in all, or all but one, AB male replicates
min_ab_reps <- max(1L, length(ab_male) - 1L)

results <- results %>%
  mutate(
    # Core flags
    replicated_ab_male = ab_male_nonzero_reps >= min_ab_reps,

    absent_all_females = max_any_female_tpm < opt$max_female_tpm &
                         all_female_nonzero_reps == 0,

    absent_ab_females  = mean_ab_female_tpm < opt$max_female_tpm &
                         ab_female_nonzero_reps == 0,

    male_only_flag     = absent_all_females &
                         mean_ab_male_tpm >= opt$min_male_tpm &
                         replicated_ab_male,

    male_biased_flag   = log2fc_ab_mf >= opt$log2fc &
                         mean_ab_male_tpm >= opt$min_male_tpm &
                         replicated_ab_male,

    strong_male_bias   = log2fc_ab_mf >= log2(2) &
                         mean_ab_male_tpm >= opt$min_male_tpm &
                         replicated_ab_male,

    # AG/TE validation signal
    expressed_ag       = !is.na(mean_ag_male_tpm) & mean_ag_male_tpm >= opt$min_male_tpm,
    expressed_te       = !is.na(mean_te_male_tpm) & mean_te_male_tpm >= opt$min_male_tpm,
    expressed_ag_or_te = expressed_ag | expressed_te,


    tissue_tier = case_when(
      male_only_flag & expressed_ag_or_te   ~ "TierA_somatic_and_gonad",
      male_only_flag & !expressed_ag_or_te  ~ "TierB_somatic_only",
      strong_male_bias & absent_ab_females &
        expressed_ag_or_te                  ~ "TierA_somatic_and_gonad",
      strong_male_bias & absent_ab_females  ~ "TierB_somatic_only",
      male_biased_flag & absent_ab_females  ~ "TierC_biased_no_female_leakage",
      male_biased_flag                      ~ "TierC_biased_with_female_leakage",
      !male_biased_flag & expressed_ag_or_te &
        mean_ab_male_tpm < opt$min_male_tpm ~ "TierD_gonad_only_confound",
      TRUE                                  ~ "not_candidate"
    ),

    # Score for integration (0-2 scale)
    m3_score = case_when(
      tissue_tier == "TierA_somatic_and_gonad"        ~ 2,
      tissue_tier == "TierB_somatic_only"             ~ 2,
      tissue_tier == "TierC_biased_no_female_leakage" ~ 1,
      tissue_tier == "TierC_biased_with_female_leakage"~ 1,
      TRUE                                             ~ 0
    ),

    # Strict flag used at integration: TierA and TierB
    m3_strict = tissue_tier %in% c("TierA_somatic_and_gonad", "TierB_somatic_only")
  ) %>%
  arrange(desc(m3_score), tissue_tier, desc(mean_ab_male_tpm))

# Write outputs
out_all  <- file.path(opt$outdir, "method3_all_transcripts.tsv")
out_cand <- file.path(opt$candidates_dir, "method3_candidates.tsv")

write_tsv(results, out_all)
cat("\n[OK] Full results:", out_all, "\n")

candidates <- results %>%
  filter(tissue_tier != "not_candidate" & tissue_tier != "TierD_gonad_only_confound") %>%
  select(transcript_id, tissue_tier, m3_score,
         mean_ab_male_tpm, mean_ab_female_tpm, mean_all_female_tpm,
         max_any_female_tpm, mean_ag_male_tpm, mean_te_male_tpm,
         log2fc_ab_mf, male_only_flag, absent_all_females,
         replicated_ab_male, expressed_ag_or_te, everything())

write_tsv(candidates, out_cand)
cat("[OK] Candidates:", out_cand, "(", nrow(candidates), ")\n")

# Print tier breakdown
cat("\n--- Tissue tier summary ---\n")
print(table(results$tissue_tier))
cat("\n--- Candidate tier breakdown (excluding TierD confounds) ---\n")
print(table(candidates$tissue_tier))

# Plots
cat("\n[INFO] Generating plots...\n")

tier_colours <- c(
  "TierA_somatic_and_gonad"          = "#d62728",
  "TierB_somatic_only"               = "#ff7f0e",
  "TierC_biased_no_female_leakage"   = "#bcbd22",
  "TierC_biased_with_female_leakage" = "#17becf",
  "TierD_gonad_only_confound"        = "#9467bd",
  "not_candidate"                    = "#c7c7c7"
)

# 1. AB male vs AB female scatter (core comparison)
p1 <- results %>%
  filter(mean_ab_male_tpm > 0 | mean_ab_female_tpm > 0) %>%
  ggplot(aes(x = log10(mean_ab_female_tpm + PSEUDO),
             y = log10(mean_ab_male_tpm   + PSEUDO),
             color = tissue_tier)) +
  geom_point(alpha=0.35, size=0.7) +
  geom_abline(intercept=0, slope=1, linetype="dashed", color="grey50") +
  geom_hline(yintercept=log10(opt$min_male_tpm), linetype="dotted", color="orange", linewidth=0.7) +
  geom_vline(xintercept=log10(opt$max_female_tpm + PSEUDO), linetype="dotted", color="blue", linewidth=0.7) +
  scale_color_manual(values=tier_colours) +
  labs(
    title    = "AB male vs AB female expression (core comparison)",
    subtitle = "Approach 3 - Abdomen somatic tissue",
    x = "log10(mean AB female TPM + 0.01)",
    y = "log10(mean AB male TPM + 0.01)",
    color = "Tissue tier"
  ) +
  theme_bw(base_size=12) +
  guides(color=guide_legend(override.aes=list(size=3, alpha=1)))

ggsave(file.path(opt$outdir, "plots", "AB_scatter.pdf"), p1, width=9, height=6)
ggsave(file.path(opt$outdir, "plots", "AB_scatter.png"), p1, width=9, height=6, dpi=150)

# 2. Multi-tissue scatter: AB male vs max-any-female (most conservative)
p2 <- results %>%
  filter(mean_ab_male_tpm > 0 | max_any_female_tpm > 0) %>%
  ggplot(aes(x = log10(max_any_female_tpm + PSEUDO),
             y = log10(mean_ab_male_tpm   + PSEUDO),
             color = tissue_tier)) +
  geom_point(alpha=0.35, size=0.7) +
  geom_abline(intercept=0, slope=1, linetype="dashed", color="grey50") +
  scale_color_manual(values=tier_colours) +
  labs(
    title    = "AB male vs max-any-female TPM (conservative)",
    subtitle = "Female axis = highest TPM across AB, OO, YO females",
    x = "log10(max female TPM across all tissues + 0.01)",
    y = "log10(mean AB male TPM + 0.01)",
    color = "Tissue tier"
  ) +
  theme_bw(base_size=12) +
  guides(color=guide_legend(override.aes=list(size=3, alpha=1)))

ggsave(file.path(opt$outdir, "plots", "conservative_scatter.pdf"), p2, width=9, height=6)
ggsave(file.path(opt$outdir, "plots", "conservative_scatter.png"), p2, width=9, height=6, dpi=150)

# 3. Faceted scatter: AB, AG, TE male expression vs all-female mean
#    Shows which candidates have broad male expression vs gonad-only
if (length(ag_male) > 0 || length(te_male) > 0) {
  tpm_long_male <- candidates %>%
    head(50) %>%
    select(transcript_id, tissue_tier,
           AB = mean_ab_male_tpm,
           AG = mean_ag_male_tpm,
           TE = mean_te_male_tpm,
           Female_all = mean_all_female_tpm) %>%
    pivot_longer(c(AB, AG, TE), names_to="male_tissue", values_to="male_tpm") %>%
    filter(!is.na(male_tpm))

  p3 <- ggplot(tpm_long_male,
               aes(x = log10(Female_all + PSEUDO),
                   y = log10(male_tpm   + PSEUDO),
                   color = tissue_tier)) +
    geom_point(alpha=0.6, size=1.5) +
    geom_abline(intercept=0, slope=1, linetype="dashed", color="grey60") +
    scale_color_manual(values=tier_colours) +
    facet_wrap(~male_tissue, ncol=3) +
    labs(
      title    = "Top 50 candidates: male expression by tissue vs all-female mean",
      subtitle = "Broad male expression (AB + AG/TE) = stronger Y evidence",
      x = "log10(mean all-female TPM + 0.01)",
      y = "log10(male TPM + 0.01)",
      color = "Tier"
    ) +
    theme_bw(base_size=11) +
    guides(color=guide_legend(override.aes=list(size=3, alpha=1)))

  ggsave(file.path(opt$outdir, "plots", "multitissue_scatter.pdf"), p3, width=12, height=5)
  ggsave(file.path(opt$outdir, "plots", "multitissue_scatter.png"), p3, width=12, height=5, dpi=150)
}

# 4. log2FC distribution coloured by tier
p4 <- results %>%
  filter(tissue_tier != "not_candidate") %>%
  ggplot(aes(x=log2fc_ab_mf, fill=tissue_tier)) +
  geom_histogram(bins=50, alpha=0.85) +
  geom_vline(xintercept=c(opt$log2fc, log2(2)), linetype="dashed",
             color=c("orange","red")) +
  scale_fill_manual(values=tier_colours) +
  coord_cartesian(xlim=c(-5, 20)) +
  labs(title="log2FC (AB male / AB female) - candidate distribution",
       x="log2FC", y="Count", fill="Tier") +
  theme_bw(base_size=12)

ggsave(file.path(opt$outdir, "plots", "log2fc_by_tier.pdf"), p4, width=9, height=5)
ggsave(file.path(opt$outdir, "plots", "log2fc_by_tier.png"), p4, width=9, height=5, dpi=150)

# 5. Heatmap of top 40 Tier A/B candidates across ALL samples
top_ab <- candidates %>%
  filter(tissue_tier %in% c("TierA_somatic_and_gonad", "TierB_somatic_only")) %>%
  head(40)

if (nrow(top_ab) > 0) {
  show_samples <- intersect(c(ab_male, ag_male, te_male, ab_female,
                               meta$sample_id[meta$tissue_code %in% c("OO","YO")]),
                             colnames(tpm))
  tpm_heat <- log10(tpm[top_ab$transcript_id, show_samples, drop=FALSE] + PSEUDO)

  sample_annot <- meta %>%
    filter(sample_id %in% show_samples) %>%
    mutate(label = paste0(sample_id, "\n(", tissue_code, ")")) %>%
    select(sample_id, label, tissue_code, sex)

  tpm_long_heat <- as.data.frame(tpm_heat) %>%
    mutate(transcript_id = rownames(.)) %>%
    pivot_longer(-transcript_id, names_to="sample_id", values_to="log10tpm") %>%
    left_join(sample_annot, by="sample_id") %>%
    mutate(transcript_short = substr(transcript_id, 1, 35))

  p5 <- ggplot(tpm_long_heat,
               aes(x=reorder(label, as.integer(factor(tissue_code))),
                   y=transcript_short,
                   fill=log10tpm)) +
    geom_tile(color="white", linewidth=0.2) +
    scale_fill_gradient2(low="#f7fbff", mid="#6baed6", high="#08306b",
                         midpoint=1, name="log10(TPM)") +
    labs(title="Top Tier A/B candidates across all tissues",
         x="Sample (tissue)", y="Transcript") +
    theme_bw(base_size=8) +
    theme(axis.text.x=element_text(angle=45, hjust=1, size=7))

  ggsave(file.path(opt$outdir, "plots", "top_candidates_heatmap.pdf"), p5,
         width=14, height=10)
  ggsave(file.path(opt$outdir, "plots", "top_candidates_heatmap.png"), p5,
         width=14, height=10, dpi=150)
}

cat("\n===========================================\n")
cat(" DONE: Approach 3 tissue-aware analysis complete\n")
cat("\n Key outputs:\n")
cat("  ", out_all,  "\n")
cat("  ", out_cand, "\n")
cat("  Plots in:", file.path(opt$outdir, "plots"), "\n")
cat("\n Tissue tier guide:\n")
cat("  TierA = AB male + AG/TE + absent all females  --> HIGHEST priority\n")
cat("  TierB = AB male only   + absent all females   --> HIGH priority\n")
cat("  TierC = AB male-biased (some female leakage)  --> MODERATE\n")
cat("  TierD = TE/AG only, no AB signal              --> DEPRIORITISE (autosomal confound)\n")
cat("===========================================\n")
