# 03_x_autosome_ratio_and_sex_bias.R
#
# Two tests on EGII-3.2.1: (1) X-linked vs pooled autosomal expression by sex and
# tissue group, (2) proportion of sex-biased genes per chromosome.
# Run script 01 first. Run from the repository root.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(tibble)
  library(stringr)
  library(ggplot2)
  library(ggdist)
  library(matrixStats)
})

# Okabe-Ito colourblind-safe palette
OI <- c(
  male      = "#0072B2",
  female    = "#D55E00",
  autosome  = "#009E73",
  Y         = "#E69F00",
  X         = "#CC79A7",
  ambiguous = "#999999"
)


# Paths, relative to the repository root
CHR_CALLS_PATH     <- "04_dosage_compensation/data/egii_scaffold_chromosome_calls.tsv"
GENE_SCAFFOLD_PATH <- "04_dosage_compensation/data/egii_gene_scaffold.tsv"
EXPR_PATH          <- "04_dosage_compensation/data/long_read_genome_EGII_3.2.1/salmon.merged.gene_counts_length_scaled.tsv"

METADATA_PATH <- file.path("04_dosage_compensation/data/metadata.csv")

if (!file.exists(GENE_SCAFFOLD_PATH)) {
  stop("data/egii_gene_scaffold.tsv not found -- run scripts/01_dosage_compensation_explore.R first to build it.")
}

gene_scaffold <- read_tsv(GENE_SCAFFOLD_PATH, col_names = c("gene_id", "egii_scaffold"),
                           show_col_types = FALSE)
chr_calls <- read_tsv(CHR_CALLS_PATH, show_col_types = FALSE)
expr      <- read_tsv(EXPR_PATH, show_col_types = FALSE)
metadata  <- read_csv(METADATA_PATH, show_col_types = FALSE)

gene_chr <- gene_scaffold %>%
  left_join(chr_calls, by = "egii_scaffold") %>%
  select(gene_id, egii_scaffold, chr_label, confidence)

CONFIRMED_CHR <- c("Chr1_X", "Chr3", "Chr4", "Chr5", "Chr6", "ChrY")
AUTOSOMES     <- c("Chr3", "Chr4", "Chr5", "Chr6")

sample_groups <- metadata %>%
  select(id, sex, tissue) %>%
  mutate(tissue_group = case_when(
    tissue == "AB"                 ~ "soma",
    tissue %in% c("TE", "OO", "YO") ~ "germline",
    TRUE                            ~ NA_character_
  )) %>%
  filter(!is.na(tissue_group), sex %in% c("M", "F"))

expr_long <- expr %>%
  select(-gene_name) %>%
  pivot_longer(-gene_id, names_to = "id", values_to = "expr") %>%
  inner_join(sample_groups, by = "id") %>%
  inner_join(gene_chr, by = "gene_id") %>%
  mutate(chr_group = if_else(chr_label %in% CONFIRMED_CHR, chr_label, "other"))

# Part 1: X-linked vs. pooled-autosomal expression, per sex and tissue group.
# A compensated X sits close to the autosome baseline in both sexes; tested
# with a Wilcoxon rank-sum test per group. Y is console-only (males only --
# no female-Y baseline to plot against).

gene_means <- expr_long %>%
  filter(chr_group %in% CONFIRMED_CHR) %>%
  group_by(gene_id, chr_group, tissue_group, sex) %>%
  summarise(mean_expr = mean(expr), .groups = "drop") %>%
  # Detected genes only: exact zeros would otherwise dominate the comparison
  filter(mean_expr >= 1) %>%
  mutate(log2_expr = log2(mean_expr + 1))

xa_test <- function(target_chr, group_tissue, group_sex) {
  target <- gene_means %>%
    filter(chr_group == target_chr, tissue_group == group_tissue, sex == group_sex) %>%
    pull(log2_expr)
  auto <- gene_means %>%
    filter(chr_group %in% AUTOSOMES, tissue_group == group_tissue, sex == group_sex) %>%
    pull(log2_expr)
  wt <- suppressWarnings(wilcox.test(target, auto))
  tibble(
    chr_group = target_chr, tissue_group = group_tissue, sex = group_sex,
    n_target = length(target), n_autosome = length(auto),
    median_target = median(target), median_autosome = median(auto),
    log2_ratio_vs_A = median(target) - median(auto),
    wilcox_p = wt$p.value
  )
}

xa_results <- bind_rows(
  xa_test("Chr1_X", "soma",     "M"),
  xa_test("Chr1_X", "soma",     "F"),
  xa_test("Chr1_X", "germline", "M"),
  xa_test("Chr1_X", "germline", "F"),
  xa_test("ChrY",   "soma",     "M"),
  xa_test("ChrY",   "germline", "M")
)

cat("\n=== Part 1: log2(X:A) / log2(Y:A) by sex and tissue group ===\n")
cat("(log2_ratio_vs_A near 0 = compensated to autosome baseline;\n",
    " negative = under-expressed relative to autosomes)\n\n", sep = "")
print(xa_results, n = Inf)

xa_plot_data <- gene_means %>%
  filter(chr_group == "Chr1_X" | chr_group %in% AUTOSOMES) %>%
  mutate(
    group        = if_else(chr_group == "Chr1_X", "X", "Autosomes"),
    group        = factor(group, levels = c("Autosomes", "X")),
    tissue_group = factor(tissue_group, levels = c("soma", "germline"))
  )

facet_max <- xa_plot_data %>%
  group_by(tissue_group, sex) %>%
  summarise(y_max = max(log2_expr), .groups = "drop")

xa_pvals <- xa_results %>%
  filter(chr_group == "Chr1_X") %>%
  select(tissue_group, sex, wilcox_p, n_target, n_autosome) %>%
  left_join(facet_max, by = c("tissue_group", "sex")) %>%
  mutate(label = paste0("p = ", signif(wilcox_p, 2),
                         "\nn(X)=", n_target, ", n(A)=", n_autosome))

p1 <- ggplot(xa_plot_data, aes(x = group, y = log2_expr, colour = group, fill = group)) +
  ggdist::stat_halfeye(
    adjust = 0.5, width = 0.6, .width = c(0.5, 0.95),
    justification = -0.15, point_colour = "black", alpha = 0.6
  ) +
  geom_text(
    data = xa_pvals, aes(x = 1.5, y = y_max * 1.08, label = label),
    inherit.aes = FALSE, size = 3, lineheight = 0.9
  ) +
  facet_grid(sex ~ tissue_group, labeller = labeller(sex = c(M = "Male", F = "Female"))) +
  scale_colour_manual(values = c(Autosomes = OI[["autosome"]], X = OI[["X"]]), guide = "none") +
  scale_fill_manual(values = c(Autosomes = OI[["autosome"]], X = OI[["X"]]), guide = "none") +
  labs(
    title = "X-linked vs. autosomal expression, by sex and tissue (EGII-3.2.1)",
    x = NULL, y = "log2(mean expr + 1)"
  ) +
  theme_bw(base_size = 12)

print(p1)
dir.create("04_dosage_compensation/results", showWarnings = FALSE)
ggsave("04_dosage_compensation/results/x_to_autosome_ratio.png", p1, width = 7.5, height = 6, dpi = 150)

# Part 2: proportion of individually sex-biased genes per chromosome (Welch
# t-test, log2(expr+1), BH-adjusted, per tissue group) -- tests whether the
# X is depleted/enriched for sex-biased genes relative to autosomes. Soma is
# 3M/9F and germline is 3M/12F replicates, thin on the male side, so treat
# significance calls as exploratory.

welch_sex_test <- function(group_tissue) {
  samples <- sample_groups %>% filter(tissue_group == group_tissue)

  mat <- expr %>%
    select(-gene_name) %>%
    column_to_rownames("gene_id") %>%
    as.matrix()
  mat <- log2(mat[, samples$id, drop = FALSE] + 1)

  m_idx <- samples$sex == "M"
  f_idx <- samples$sex == "F"

  mean_m <- rowMeans2(mat[, m_idx, drop = FALSE]); var_m <- rowVars(mat[, m_idx, drop = FALSE]); n_m <- sum(m_idx)
  mean_f <- rowMeans2(mat[, f_idx, drop = FALSE]); var_f <- rowVars(mat[, f_idx, drop = FALSE]); n_f <- sum(f_idx)

  se2 <- var_m / n_m + var_f / n_f
  keep <- se2 > 0 & is.finite(se2)

  t_stat <- (mean_m - mean_f) / sqrt(se2)
  df <- se2^2 / ((var_m / n_m)^2 / (n_m - 1) + (var_f / n_f)^2 / (n_f - 1))
  p_val <- rep(NA_real_, nrow(mat))
  p_val[keep] <- 2 * pt(-abs(t_stat[keep]), df[keep])

  tibble(
    gene_id = rownames(mat), tissue_group = group_tissue,
    log2_mf = mean_m - mean_f, p_value = p_val
  ) %>%
    mutate(padj = p.adjust(p_value, method = "BH"))
}

sex_bias <- bind_rows(
  welch_sex_test("soma"),
  welch_sex_test("germline")
) %>%
  inner_join(gene_chr, by = "gene_id") %>%
  mutate(chr_group = if_else(chr_label %in% CONFIRMED_CHR, chr_label, "other")) %>%
  filter(!is.na(padj))

bias_summary <- sex_bias %>%
  mutate(direction = case_when(
    padj < 0.05 & log2_mf > 0 ~ "M-biased",
    padj < 0.05 & log2_mf < 0 ~ "F-biased",
    TRUE                      ~ "not sig."
  )) %>%
  dplyr::count(chr_group, tissue_group, direction) %>%
  group_by(chr_group, tissue_group) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

cat("\n=== Part 2: % significantly sex-biased genes (BH padj < 0.05), by chromosome and tissue ===\n")
cat("(n_tested = genes with non-zero variance in both sexes -- low n means the\n",
    " % figures below are noisy; Chr5's scaffold has only 95 annotated genes\n",
    " total and 87 of those are zero-expression in every one of the 58 samples,\n",
    " so its n_tested is a handful of genes, not a real chromosome-scale sample)\n\n", sep = "")
bias_summary %>%
  group_by(chr_group, tissue_group) %>%
  mutate(n_tested = sum(n)) %>%
  ungroup() %>%
  filter(direction != "not sig.") %>%
  arrange(tissue_group, chr_group, direction) %>%
  select(chr_group, tissue_group, direction, n, pct, n_tested) %>%
  print(n = Inf)

plot_colours_dir <- c(`M-biased` = OI[["male"]], `F-biased` = OI[["female"]], `not sig.` = "grey80")
chr_order <- c("Chr1_X", "Chr3", "Chr4", "Chr5", "Chr6", "ChrY", "other")
CHR_DISPLAY <- c(
  Chr1_X = "Proto Chr 1 (X)", Chr3 = "Proto Chr 3", Chr4 = "Proto Chr 4",
  Chr5 = "Proto Chr 5", Chr6 = "Proto Chr 6", ChrY = "Proto Chr Y", other = "other"
)

p2 <- ggplot(
  bias_summary %>% mutate(chr_group = factor(chr_group, levels = chr_order)),
  aes(x = chr_group, y = pct, fill = direction)
) +
  geom_col(position = "stack") +
  facet_wrap(~ tissue_group) +
  scale_fill_manual(values = plot_colours_dir) +
  scale_x_discrete(labels = CHR_DISPLAY) +
  labs(
    title = "Each chromosome's genes split by significant sex bias (EGII-3.2.1)",
    x = "Chromosome call", y = "% of genes on that chromosome",
    fill = "Sex bias (BH padj < 0.05)"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p2)
ggsave("04_dosage_compensation/results/pct_sex_biased_genes_by_chromosome.png", p2, width = 9, height = 5, dpi = 150)
