# 04_chromosome_rotation_control.R
#
# Negative control for the X vs autosome test: each marker-supported chromosome,
# and the pooled other scaffolds, is compared in turn with the rest of the genome.
# Run script 01 first. Run from the repository root.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(ggdist)
})

# Okabe-Ito colourblind-safe palette
OI <- c(
  male      = "#0072B2",
  female    = "#D55E00",
  autosome  = "#009E73",
  Y         = "#E69F00",
  X         = "#CC79A7",
  candidate = "#56B4E9",
  ambiguous = "#999999"
)

# Paths, relative to the repository root
CHR_CALLS_PATH     <- "04_dosage_compensation/data/egii_scaffold_chromosome_calls.tsv"
GENE_SCAFFOLD_PATH <- "04_dosage_compensation/data/egii_gene_scaffold.tsv"
EXPR_PATH          <- "04_dosage_compensation/data/long_read_genome_EGII_3.2.1/salmon.merged.gene_counts_length_scaled.tsv"
METADATA_PATH      <- "04_dosage_compensation/data/metadata.csv"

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
ALL_GROUPS    <- c(CONFIRMED_CHR, "other")
CHR_DISPLAY <- c(
  Chr1_X = "Proto Chr 1 (X)", Chr3 = "Proto Chr 3", Chr4 = "Proto Chr 4",
  Chr5 = "Proto Chr 5", Chr6 = "Proto Chr 6", ChrY = "Proto Chr Y", other = "other"
)

sample_groups <- metadata %>%
  select(id, sex, tissue) %>%
  mutate(tissue_group = case_when(
    tissue == "AB"                  ~ "soma",
    tissue %in% c("TE", "OO", "YO") ~ "germline",
    TRUE                             ~ NA_character_
  )) %>%
  filter(!is.na(tissue_group), sex %in% c("M", "F"))

expr_long <- expr %>%
  select(-gene_name) %>%
  pivot_longer(-gene_id, names_to = "id", values_to = "expr") %>%
  inner_join(sample_groups, by = "id") %>%
  inner_join(gene_chr, by = "gene_id") %>%
  mutate(chr_group = if_else(chr_label %in% CONFIRMED_CHR, chr_label, "other"))

# Detected genes only
gene_means <- expr_long %>%
  group_by(gene_id, chr_group, tissue_group, sex) %>%
  summarise(mean_expr = mean(expr), .groups = "drop") %>%
  filter(mean_expr >= 1) %>%
  mutate(log2_expr = log2(mean_expr + 1))

# Rotation test: each candidate vs. the pooled other five, per sex/tissue

rest_pool <- function(cand) setdiff(ALL_GROUPS, cand)

rotation_test <- function(cand, group_tissue, group_sex) {
  target <- gene_means %>%
    filter(chr_group == cand, tissue_group == group_tissue, sex == group_sex) %>%
    pull(log2_expr)
  rest <- gene_means %>%
    filter(chr_group %in% rest_pool(cand), tissue_group == group_tissue, sex == group_sex) %>%
    pull(log2_expr)
  if (length(target) < 3 || length(rest) < 3) return(NULL)
  wt <- suppressWarnings(wilcox.test(target, rest))
  tibble(
    candidate = cand, tissue_group = group_tissue, sex = group_sex,
    n_candidate = length(target), n_rest = length(rest),
    median_candidate = median(target), median_rest = median(rest),
    log2_ratio = median(target) - median(rest),
    wilcox_p = wt$p.value
  )
}

combos <- expand.grid(candidate = ALL_GROUPS, tissue_group = c("soma", "germline"),
                       sex = c("M", "F"), stringsAsFactors = FALSE)

rotation_results <- bind_rows(Map(rotation_test, combos$candidate, combos$tissue_group, combos$sex)) %>%
  mutate(padj = p.adjust(wilcox_p, method = "BH"))

cat("\n=== Chromosome rotation control: each candidate vs. the pooled rest, per sex/tissue ===\n")
print(rotation_results, n = Inf)

# One halfeye plot per candidate, same style as script 03's X-vs-autosome plot

dir.create("04_dosage_compensation/results", showWarnings = FALSE)

plot_rotation <- function(cand) {
  plot_data <- gene_means %>%
    filter(chr_group == cand | chr_group %in% rest_pool(cand)) %>%
    mutate(
      group        = if_else(chr_group == cand, "Candidate", "Rest of genome"),
      group        = factor(group, levels = c("Rest of genome", "Candidate")),
      tissue_group = factor(tissue_group, levels = c("soma", "germline"))
    )

  facet_max <- plot_data %>% group_by(tissue_group, sex) %>% summarise(y_max = max(log2_expr), .groups = "drop")

  pvals <- rotation_results %>%
    filter(candidate == cand) %>%
    select(tissue_group, sex, wilcox_p, padj, n_candidate, n_rest) %>%
    left_join(facet_max, by = c("tissue_group", "sex")) %>%
    mutate(label = paste0("p=", signif(wilcox_p, 2), ", padj=", signif(padj, 2),
                           "\nn=", n_candidate, " vs ", n_rest))

  p <- ggplot(plot_data, aes(x = group, y = log2_expr, colour = group, fill = group)) +
    ggdist::stat_halfeye(
      adjust = 0.5, width = 0.6, .width = c(0.5, 0.95),
      justification = -0.15, point_colour = "black", alpha = 0.6
    ) +
    geom_text(
      data = pvals, aes(x = 1.5, y = y_max * 1.1, label = label),
      inherit.aes = FALSE, size = 3, lineheight = 0.9
    ) +
    facet_grid(sex ~ tissue_group, labeller = labeller(sex = c(M = "Male", F = "Female"))) +
    scale_colour_manual(values = c(`Rest of genome` = OI[["autosome"]], Candidate = OI[["candidate"]]), guide = "none") +
    scale_fill_manual(values = c(`Rest of genome` = OI[["autosome"]], Candidate = OI[["candidate"]]), guide = "none") +
    labs(
      title = paste0(CHR_DISPLAY[[cand]], " vs. rest of genome (EGII-3.2.1)"),
      x = NULL, y = "log2(mean expr + 1)"
    ) +
    theme_bw(base_size = 12)

  ggsave(paste0("04_dosage_compensation/results/rotation_", cand, "_vs_rest.png"), p,
         width = 7.5, height = 6, dpi = 150)
  p
}

for (cand in ALL_GROUPS) {
  print(plot_rotation(cand))
}

# Summary plot: every candidate's shift vs. the rest, side by side

summary_data <- rotation_results %>%
  mutate(
    candidate    = factor(candidate, levels = ALL_GROUPS),
    tissue_group = factor(tissue_group, levels = c("soma", "germline")),
    significant  = padj < 0.05
  )

p_summary <- ggplot(summary_data, aes(x = candidate, y = log2_ratio, colour = sex, group = sex)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(position = position_dodge(width = 0.3)) +
  geom_point(aes(shape = significant), size = 3, position = position_dodge(width = 0.3)) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                      labels = c(`TRUE` = "padj < 0.05", `FALSE` = "not sig."), name = "Wilcoxon") +
  scale_colour_manual(values = c(M = OI[["male"]], F = OI[["female"]]), name = "Sex") +
  scale_x_discrete(labels = CHR_DISPLAY) +
  facet_wrap(~ tissue_group) +
  labs(
    title = "Each chromosome vs. rest of genome, by sex and tissue (EGII-3.2.1)",
    x = "Candidate chromosome", y = "log2(median candidate / median rest-of-genome)"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

print(p_summary)
ggsave("04_dosage_compensation/results/rotation_summary_across_chromosomes.png", p_summary,
       width = 8, height = 5, dpi = 150)
