# 02_soma_vs_germline_dosage.R
#
# Script 01's M:F ratio by chromosome, split into soma (abdomen, both sexes) and
# germline (testis vs old and young oocyte), with Cctra and Cctra2 marked.
# Run script 01 first. Run from the repository root.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(ggdist)
  library(ggrepel)
  library(ggh4x)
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

# gene_scaffold is built by 01_dosage_compensation_explore.R on first run --
# run that script at least once before this one.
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

# Assign soma/germline, drop tissues without both sexes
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
  inner_join(gene_chr, by = "gene_id")

# Male:female ratio per gene, per tissue group
CONFIRMED_CHR <- c("Chr1_X", "Chr3", "Chr4", "Chr5", "Chr6", "ChrY")

mf_ratio <- expr_long %>%
  mutate(chr_group = if_else(chr_label %in% CONFIRMED_CHR, chr_label, "other")) %>%
  group_by(gene_id, chr_group, tissue_group, sex) %>%
  summarise(mean_expr = mean(expr), .groups = "drop") %>%
  pivot_wider(names_from = sex, values_from = mean_expr) %>%
  filter(M > 0 | F > 0) %>%
  mutate(log2_mf = log2((M + 1) / (F + 1)))

# Pull out Cctra / Cctra2 specifically, for overlay
# Both mapq-60 marker matches: Cctra's marker spans this gene almost exactly
# (the adjacent CCAP1982_LOCUS13226 only clips the marker's last ~40bp and
# is a different gene).
SWITCH_GENES <- c(Cctra = "CCAP1982_LOCUS13225", Cctra2 = "CCAP1982_LOCUS19978")

switch_points <- mf_ratio %>%
  filter(gene_id %in% SWITCH_GENES) %>%
  mutate(gene_label = names(SWITCH_GENES)[match(gene_id, SWITCH_GENES)])

# Plot: log2(M:F) by chromosome call, faceted soma vs germline
plot_colours <- c(
  ChrY   = OI[["Y"]],
  Chr1_X = OI[["X"]],
  Chr3   = OI[["autosome"]],
  Chr4   = OI[["autosome"]],
  Chr5   = OI[["autosome"]],
  Chr6   = OI[["autosome"]],
  other  = "grey70"
)
CHR_DISPLAY <- c(
  Chr1_X = "Proto Chr 1 (X)", Chr3 = "Proto Chr 3", Chr4 = "Proto Chr 4",
  Chr5 = "Proto Chr 5", Chr6 = "Proto Chr 6", ChrY = "Proto Chr Y", other = "other"
)

mf_ratio <- mf_ratio %>%
  mutate(tissue_group = factor(tissue_group, levels = c("soma", "germline")))
switch_points <- switch_points %>%
  mutate(tissue_group = factor(tissue_group, levels = c("soma", "germline")))

p <- ggplot(mf_ratio, aes(x = chr_group, y = log2_mf, colour = chr_group, fill = chr_group)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  ggdist::stat_halfeye(
    adjust = 0.5, width = 0.6, .width = c(0.5, 0.95),
    justification = -0.15, point_colour = "black", alpha = 0.6
  ) +
  geom_point(
    data = switch_points, aes(x = chr_group, y = log2_mf),
    colour = "black", fill = "yellow", shape = 23, size = 3, stroke = 0.8,
    inherit.aes = FALSE
  ) +
  ggrepel::geom_text_repel(
    data = switch_points, aes(x = chr_group, y = log2_mf, label = gene_label),
    inherit.aes = FALSE, size = 3, fontface = "italic", seed = 1
  ) +
  facet_nested(~ tissue_group) +
  scale_colour_manual(values = plot_colours, guide = "none") +
  scale_fill_manual(values = plot_colours, guide = "none") +
  scale_x_discrete(labels = CHR_DISPLAY) +
  labs(
    title = "Male:female expression ratio by chromosome call, soma vs germline (EGII-3.2.1)",
    x = "Chromosome call", y = "log2(M:F) expr. ratio (+M-biased / -F-biased)"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

print(p)
dir.create("04_dosage_compensation/results", showWarnings = FALSE)
ggsave("04_dosage_compensation/results/mf_ratio_soma_vs_germline.png", p, width = 11, height = 5.5, dpi = 150)

# Console summary
cat("\n--- Cctra / Cctra2 log2(M:F) by tissue group ---\n")
switch_points %>%
  select(gene_label, chr_group, tissue_group, M, F, log2_mf) %>%
  arrange(gene_label, tissue_group) %>%
  print(n = Inf)

cat("\n--- ChrY / Chr1_X median log2(M:F), soma vs germline ---\n")
mf_ratio %>%
  filter(chr_group %in% c("ChrY", "Chr1_X")) %>%
  group_by(chr_group, tissue_group) %>%
  summarise(n_genes = n(), median_log2_mf = median(log2_mf), .groups = "drop") %>%
  print(n = Inf)

cat("\nNote: MoY (CAJHJT010000023.1:14,105,517-14,117,937) has no gene feature in\n",
    "the GFF at this position -- absent from the count matrix, not plotted.\n", sep = "")
