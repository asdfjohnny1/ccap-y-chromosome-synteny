#!/usr/bin/env Rscript
# 05_mf_ratio_analysis.R
# Method 1: male:female expression ratio per transcript from Salmon output.
# Writes all transcripts, candidates, a tiered shortlist and four plots.
suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(tximport)
  library(DESeq2)
  library(ggrepel)
})

option_list <- list(
  make_option("--salmon_dir",    type="character", help="Dir containing per-sample Salmon output folders"),
  make_option("--meta",          type="character", help="Sample metadata CSV (id, sex columns used; others ignored)"),
  make_option("--outdir",        type="character", default="05_candidates"),
  make_option("--candidates_dir",type="character", default="05_candidates"),
  make_option("--mf_low",        type="double",    default=1.5),
  make_option("--mf_high",       type="double",    default=1.8),
  make_option("--min_male_count",type="double",    default=10),
  make_option("--log2fc",        type="double",    default=1.0),
  make_option("--n_labels",      type="integer",   default=20L,
              help="Number of top candidates to label on scatter/MA plots [default 20]")
)

opt <- parse_args(OptionParser(option_list=option_list))
dir.create(opt$outdir,         showWarnings=FALSE, recursive=TRUE)
dir.create(opt$candidates_dir, showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "plots"), showWarnings=FALSE)

# Okabe-Ito palette
OI <- list(
  male_only          = "#E69F00",  # orange     - male-only (strongest signal)
  near_dup           = "#D55E00",  # vermillion - ~1.5x duplication
  male_enriched      = "#0072B2",  # blue       - male-enriched
  high_male_enriched = "#CC79A7",  # pink       - high enriched (check repeats)
  autosomal_baseline = "#009E73",  # green      - autosomal baseline
  not_enriched       = "grey74"   # light grey - background noise
)

class_colours <- unlist(OI)
# Legend labels follow the --mf_low and --mf_high thresholds
class_labels  <- c(
  male_only          = "Male-only (female ~0)",
  near_dup           = "Near 1.5x duplication signal",
  male_enriched      = sprintf("Male-enriched (%.1f-%.1fx)", opt$mf_low, opt$mf_high),
  high_male_enriched = sprintf("High enrichment (>%.1fx, check repeats)", opt$mf_high),
  autosomal_baseline = "Autosomal baseline",
  not_enriched       = "Not enriched"
)

cat("===========================================\n")
cat(" Approach 1: M:F ratio analysis (Salmon)\n")
cat("===========================================\n")

# Load metadata
# Select id and sex before na.omit(); other metadata columns are mostly NA
meta <- read_csv(opt$meta, show_col_types=FALSE) %>%
  rename(sample_id = id) %>%
  select(sample_id, sex) %>%
  na.omit()
cat("[INFO] Samples loaded:", nrow(meta), "\n")

# Locate quant.sf files
quant_files <- file.path(opt$salmon_dir, meta$sample_id, "quant.sf")
names(quant_files) <- meta$sample_id
missing <- quant_files[!file.exists(quant_files)]
if (length(missing) > 0) {
  cat("WARNING: Missing quant.sf files:\n")
  cat(paste(" ", missing, collapse="\n"), "\n")
  quant_files <- quant_files[file.exists(quant_files)]
  meta <- meta %>% filter(sample_id %in% names(quant_files))
}
cat("[INFO] Using", length(quant_files), "quant.sf files\n")

# tximport
cat("[INFO] Loading Salmon output with tximport...\n")
txi <- tximport(quant_files, type="salmon", txOut=TRUE, dropInfReps=TRUE)
counts_matrix <- round(txi$counts)
tpm_matrix    <- txi$abundance
cat("[INFO] Matrix:", nrow(counts_matrix), "transcripts x", ncol(counts_matrix), "samples\n")

# DESeq2 normalisation
cat("[INFO] Normalising with DESeq2 size factors...\n")
coldata <- data.frame(
  row.names = meta$sample_id,
  sex = factor(meta$sex, levels=c("F","M"))
)
coldata <- coldata[colnames(counts_matrix), , drop=FALSE]
dds  <- DESeqDataSetFromMatrix(countData=counts_matrix, colData=coldata, design=~sex)
keep <- rowSums(counts(dds)) >= 10
dds  <- dds[keep, ]
cat("[INFO]", sum(keep), "transcripts after low-count filter\n")
dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized=TRUE)
cat("[INFO] Size factors:\n"); print(sizeFactors(dds))

# Per-sex means
male_samples   <- intersect(meta$sample_id[meta$sex=="M"], colnames(norm_counts))
female_samples <- intersect(meta$sample_id[meta$sex=="F"], colnames(norm_counts))
cat("[INFO] Male samples:  ", paste(male_samples,   collapse=", "), "\n")
cat("[INFO] Female samples:", paste(female_samples, collapse=", "), "\n")

mean_male       <- rowMeans(norm_counts[, male_samples,   drop=FALSE])
mean_female     <- rowMeans(norm_counts[, female_samples, drop=FALSE])
mean_tpm_male   <- rowMeans(tpm_matrix[rownames(norm_counts), male_samples,   drop=FALSE])
mean_tpm_female <- rowMeans(tpm_matrix[rownames(norm_counts), female_samples, drop=FALSE])

PSEUDO   <- 1
mf_ratio <- (mean_male + PSEUDO) / (mean_female + PSEUDO)
log2fc   <- log2(mean_male + PSEUDO) - log2(mean_female + PSEUDO)

# Build results table
results <- data.frame(
  transcript_id         = rownames(norm_counts),
  mean_male_normcount   = round(mean_male,        3),
  mean_female_normcount = round(mean_female,      3),
  mean_male_tpm         = round(mean_tpm_male,    3),
  mean_female_tpm       = round(mean_tpm_female,  3),
  mf_ratio              = round(mf_ratio,         4),
  log2fc_mf             = round(log2fc,           4),
  stringsAsFactors      = FALSE
)
for (s in c(male_samples, female_samples))
  results[[paste0("norm_", s)]] <- round(norm_counts[, s], 3)

results$male_nonzero_reps   <- rowSums(norm_counts[, male_samples,   drop=FALSE] > 0)
results$female_nonzero_reps <- rowSums(norm_counts[, female_samples, drop=FALSE] > 0)

# Classify ---------------------------------------------------------------
results <- results %>%
  mutate(
    candidate_class = case_when(
      mean_female_normcount < 1 &
        mean_male_normcount >= opt$min_male_count       ~ "male_only",
      mf_ratio >= opt$mf_high &
        mean_male_normcount >= opt$min_male_count       ~ "high_male_enriched",
      mf_ratio >= opt$mf_low &
        mf_ratio <  opt$mf_high &
        mean_male_normcount >= opt$min_male_count       ~ "male_enriched",
      mf_ratio < opt$mf_low &
        mf_ratio > (1/opt$mf_low)                      ~ "autosomal_baseline",
      TRUE                                              ~ "not_enriched"
    ),
    near_duplication_ratio = abs(mf_ratio - 1.5) < 0.2,
    replicated     = male_nonzero_reps >= max(1, length(male_samples) - 1),
    male_only_flag = mean_female_normcount < 1 & female_nonzero_reps == 0,

    # plot_class separates near-dup from plain male_enriched for colour
    plot_class = case_when(
      male_only_flag                          ~ "male_only",
      near_duplication_ratio & replicated     ~ "near_dup",
      candidate_class == "male_enriched"      ~ "male_enriched",
      candidate_class == "high_male_enriched" ~ "high_male_enriched",
      candidate_class == "autosomal_baseline" ~ "autosomal_baseline",
      TRUE                                    ~ "not_enriched"
    ),
    plot_class = factor(plot_class, levels=names(OI))
  ) %>%
  mutate(
    coverage_score = case_when(
      candidate_class == "male_only"          ~ 3,
      near_duplication_ratio                  ~ 3,
      candidate_class == "male_enriched"      ~ 2,
      candidate_class == "high_male_enriched" ~ 1,
      TRUE                                    ~ 0
    ),
    replication_bonus       = as.integer(replicated),
    consensus_score_method1 = pmin(coverage_score + replication_bonus, 4),

    # Strict flag used at integration: the male_only class
    # (female mean normalised count below 1)
    m1_strict = candidate_class == "male_only"
  ) %>%
  arrange(desc(consensus_score_method1), desc(mf_ratio))

# Write outputs
out_all  <- file.path(opt$outdir, "method1_all_transcripts.tsv")
out_cand <- file.path(opt$candidates_dir, "method1_candidates.tsv")
out_tier <- file.path(opt$outdir, "method1_tiered_shortlist.tsv")

write_tsv(results, out_all);  cat("[OK] Full results:", out_all, "\n")

candidates <- results %>%
  filter(candidate_class %in% c("male_only","male_enriched","high_male_enriched"))
write_tsv(candidates, out_cand)
cat("[OK] Candidates:", out_cand, "(", nrow(candidates), ")\n")

tier_list <- candidates %>%
  mutate(tier_method1 = case_when(
    male_only_flag & replicated         ~ "Tier1_candidate",
    near_duplication_ratio & replicated ~ "Tier1_candidate",
    candidate_class == "male_enriched"  ~ "Tier2_candidate",
    TRUE                                ~ "Tier3_exploratory"
  )) %>%
  arrange(tier_method1, desc(mf_ratio))
write_tsv(tier_list, out_tier)

cat("\n--- Candidate class summary ---\n"); print(table(results$candidate_class))
cat("\n--- Tier summary ---\n");            print(table(tier_list$tier_method1))

# Plots
cat("[INFO] Generating plots...\n")

# Install ggrepel if missing
if (!requireNamespace("ggrepel", quietly=TRUE))
  install.packages("ggrepel", repos="https://cloud.r-project.org")

# Shorten Trinity IDs for labels (keep last meaningful component)
shorten_id <- function(x) sub("TRINITY_", "", x)

results$mean_expr <- log2(rowMeans(norm_counts)+1)


# Top N candidates to label
top_label <- results %>%
  filter(plot_class == "male_only" & replicated) %>%
  slice_head(n=opt$n_labels) %>%
  mutate(label=shorten_id(transcript_id))

# Shared theme
theme_y  <- theme_classic(base_size = 12) +
  theme(
    axis.title       = element_text(size = 11, face = "bold"),
    axis.text        = element_text(size = 10),
    strip.text       = element_text(size = 10, face = "bold"),
    legend.text      = element_text(size = 10),
    strip.background = element_rect(fill = "grey95"),
    panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.4),
    panel.grid.minor.y = element_line(colour = "grey92", linewidth = 0.2),
    legend.position  = "bottom",
  )


# Threshold lines other than the 1.5x duplication ratio
other_thresholds <- setdiff(c(opt$mf_low, opt$mf_high), 1.5)

# Plot 1: M:F TPM scatter
p1 <- ggplot() +
  geom_point(data=results %>% filter(plot_class=="not_enriched"),
             aes(x=log10(mean_female_tpm+0.1), y=log10(mean_male_tpm+0.1)),
             color=OI$not_enriched, size=0.35, alpha=0.6) +
  geom_point(data=results %>% filter(plot_class!="not_enriched"),
             aes(x=log10(mean_female_tpm+0.1), y=log10(mean_male_tpm+0.1),
                 color=plot_class),
             size=1.4, alpha=0.7) +
  geom_abline(intercept=0,           slope=1, color="#AAAAAA",    linewidth=0.4) +
  geom_abline(intercept=log10(1.5),  slope=1, color=OI$near_dup,  linewidth=0.7,
              linetype="dashed") +
  geom_abline(intercept=log10(other_thresholds), slope=1, color=OI$high_male_enriched,
              linewidth=0.4, linetype="dotted") +
  ggrepel::geom_label_repel(
    data=top_label %>%
      mutate(x=log10(mean_female_tpm+0.1), y=log10(mean_male_tpm+0.1)),
    aes(x=x, y=y, label=label),
    size=2.4, color="black", fill=alpha("white",0.85),
    box.padding=0.4, point.padding=0.3, max.overlaps=30,
    segment.color="#888888", segment.size=0.3, min.segment.length=0.2, seed=1
  ) +
  scale_color_manual(values=class_colours, labels=class_labels, name=NULL, drop=FALSE) +
  guides(color=guide_legend(override.aes=list(size=3, alpha=1), nrow=2)) +
  labs(
    x = "log10(mean female TPM + 0.1)",
    y = "log10(mean male TPM + 0.1)"
  ) +
  theme_y

ggsave(file.path(opt$outdir,"plots","mf_scatter.pdf"), p1, width=9, height=8)
ggsave(file.path(opt$outdir,"plots","mf_scatter.png"), p1, width=9, height=8, dpi=180)
cat("[OK] Plot 1: mf_scatter saved\n")

# Plot 2: MA plot


p2 <- ggplot() +
  geom_point(data=results %>% filter(plot_class=="not_enriched"),
             aes(x=mean_expr, y=log2fc_mf),
             color=OI$not_enriched, size=0.35, alpha=0.6) +
  geom_point(data=results %>% filter(plot_class!="not_enriched"),
             aes(x=mean_expr, y=log2fc_mf, color=plot_class),
             size=1.4, alpha=0.9) +
  geom_hline(yintercept=0,         color="#AAAAAA",       linewidth=0.5) +
  geom_hline(yintercept=log2(1.5), color=OI$near_dup,     linewidth=0.7, linetype="dashed") +
  geom_hline(yintercept=log2(other_thresholds), color=OI$high_male_enriched,
             linewidth=0.4, linetype="dotted") +
  ggrepel::geom_label_repel(
    data=top_label,
    aes(x=mean_expr, y=log2fc_mf, label=label),
    size=2.4, color="black", fill=alpha("white",0.85),
    box.padding=0.4, point.padding=0.3, max.overlaps=30,
    segment.color="#888888", segment.size=0.3, min.segment.length=0.2, seed=1
  ) +
  scale_color_manual(values=class_colours, labels=class_labels, name=NULL, drop=FALSE) +
  guides(color=guide_legend(override.aes=list(size=3, alpha=1), nrow=2)) +
  labs(
    x = "log2(mean normalised expression + 1)",
    y = "log2(Male / Female)"
  ) +
  theme_y

ggsave(file.path(opt$outdir,"plots","ma_plot.pdf"), p2, width=9, height=7)
ggsave(file.path(opt$outdir,"plots","ma_plot.png"), p2, width=9, height=7, dpi=180)
cat("[OK] Plot 2: ma_plot saved\n")

# Plot 3: Candidate count bar chart
p3 <- results %>%
  filter(candidate_class != "not_enriched") %>%
  dplyr::count(candidate_class, replicated) %>%
  mutate(
    candidate_class = factor(candidate_class,
      levels=c("male_only","male_enriched","high_male_enriched","autosomal_baseline")),
    Replicated = ifelse(replicated, "Replicated", "Single rep")
  ) %>%
  ggplot(aes(x=candidate_class, y=n, fill=Replicated)) +
  geom_col(position="stack", width=0.55) +
  geom_text(aes(label=n), position=position_stack(vjust=0.5),
            color="white", size=3.5, fontface="bold") +
  scale_fill_manual(values=c("Replicated"=OI$male_enriched, "Single rep"="#AAAAAA"),
                    name=NULL) +
  scale_x_discrete(labels=c(
    male_only          = "Male-only\n(female ~0)",
    male_enriched      = sprintf("Male-enriched\n(%.1f-%.1fx)", opt$mf_low, opt$mf_high),
    high_male_enriched = sprintf("High enriched\n(>%.1fx)", opt$mf_high),
    autosomal_baseline = "Autosomal\nbaseline"
  )) +
  labs(x=NULL, y="Number of transcripts") +
  theme_bw(base_size=12) +
  theme(panel.grid.major.x=element_blank(),
        panel.grid.minor=element_blank(),
        legend.position="top")

ggsave(file.path(opt$outdir,"plots","candidate_counts.pdf"), p3, width=6, height=5)
ggsave(file.path(opt$outdir,"plots","candidate_counts.png"), p3, width=6, height=5, dpi=180)
cat("[OK] Plot 3: candidate_counts saved\n")

# Plot 4: Top 30 dot plot
top30 <- tier_list %>%
  head(30) %>%
  mutate(
    label        = shorten_id(transcript_id),
    tier_method1 = factor(tier_method1,
      levels=c("Tier1_candidate","Tier2_candidate","Tier3_exploratory"))
  )

tier_colours <- c(
  Tier1_candidate   = OI$male_only,
  Tier2_candidate   = OI$male_enriched,
  Tier3_exploratory = OI$high_male_enriched
)
tier_labels  <- c(
  Tier1_candidate   = "Tier 1: male-only / ~1.5x signal",
  Tier2_candidate   = "Tier 2: male-enriched",
  Tier3_exploratory = "Tier 3: exploratory"
)

p4 <- ggplot(top30,
             aes(x=mf_ratio,
                 y=reorder(label, mf_ratio),
                 color=tier_method1)) +
  geom_segment(aes(x=1, xend=mf_ratio,
                   yend=reorder(label, mf_ratio)),
               color="#DDDDDD", linewidth=0.7) +
  geom_point(size=4, alpha=0.95) +
  geom_vline(xintercept=1.5, linetype="dashed",
             color=OI$near_dup, linewidth=0.6) +
  geom_vline(xintercept=other_thresholds, linetype="dotted",
             color="#AAAAAA", linewidth=0.4) +
  scale_color_manual(values=tier_colours, labels=tier_labels, name=NULL) +
  guides(color=guide_legend(override.aes=list(size=3), nrow=3)) +
  labs(
    x = "Male : Female normalised count ratio",
    y = NULL
  ) +
  theme_bw(base_size=11) +
  theme(
    legend.position    = "bottom",
    axis.text.y        = element_text(size=8, family="mono"),
    panel.grid.major.y = element_line(color="#F0F0F0"),
    panel.grid.minor   = element_blank()
  )

ggsave(file.path(opt$outdir,"plots","top30_dotplot.pdf"), p4, width=9, height=10)
ggsave(file.path(opt$outdir,"plots","top30_dotplot.png"), p4, width=9, height=10, dpi=180)
cat("[OK] Plot 4: top30_dotplot saved\n")

cat("\n===========================================\n")
cat(" DONE: Approach 1 M:F analysis complete\n")
cat("  ", out_all,  "\n")
cat("  ", out_cand, "\n")
cat("  ", out_tier, "\n")
cat("\n  Plots:\n")
cat("   mf_scatter.png       - M:F TPM scatter with top candidate labels\n")
cat("   ma_plot.png          - MA plot with top candidate labels\n")
cat("   candidate_counts.png - bar chart of candidate class counts\n")
cat("   top30_dotplot.png    - ranked dot plot of top 30 candidates\n")
cat("===========================================\n")
