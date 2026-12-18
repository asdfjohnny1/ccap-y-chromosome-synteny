# 01_dosage_compensation_explore.R
#
# Male:female expression ratio per gene by chromosome call (EGII-3.2.1).
# Chromosome calls rest on marker genes mapped at mapq 60 (X ceratotoxins,
# Y MoY, Chr4 Sod2). Builds data/egii_gene_scaffold.tsv on first run.
# Run from the repository root.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(stringr)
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
  ambiguous = "#999999"
)

# Paths
# Paths, relative to the repository root
CHR_CALLS_PATH     <- "04_dosage_compensation/data/egii_scaffold_chromosome_calls.tsv"
GFF_PATH            <- "04_dosage_compensation/data/GCA_905071925.1_EGII-3.2.1_genomic.gff.gz"
GENE_SCAFFOLD_PATH  <- "04_dosage_compensation/data/egii_gene_scaffold.tsv"

EXPR_PATH <- "04_dosage_compensation/data/long_read_genome_EGII_3.2.1/salmon.merged.gene_counts_length_scaled.tsv"

METADATA_PATH <- file.path("04_dosage_compensation/data/metadata.csv")

# Step 0: build gene_id -> egii_scaffold from the GFF3, if not already
# cached. locus_tag matches the count matrix's gene_id namespace directly
# (e.g. CCAP1982_LOCUS1), so no extra ID mapping is needed.
if (!file.exists(GENE_SCAFFOLD_PATH)) {
  gff_genes <- read_tsv(
    GFF_PATH, comment = "#", col_names = FALSE, show_col_types = FALSE,
    col_types = cols(.default = "c")
  ) %>%
    filter(X3 == "gene") %>%
    mutate(gene_id = str_match(X9, "locus_tag=([^;]+)")[, 2]) %>%
    filter(!is.na(gene_id)) %>%
    transmute(gene_id, egii_scaffold = X1)

  write_tsv(gff_genes, GENE_SCAFFOLD_PATH, col_names = FALSE)
}

gene_scaffold <- read_tsv(GENE_SCAFFOLD_PATH, col_names = c("gene_id", "egii_scaffold"),
                           show_col_types = FALSE)

# Load remaining inputs
chr_calls <- read_tsv(CHR_CALLS_PATH, show_col_types = FALSE)
expr      <- read_tsv(EXPR_PATH, show_col_types = FALSE)
metadata  <- read_csv(METADATA_PATH, show_col_types = FALSE)

# Join gene -> scaffold -> chromosome call
gene_chr <- gene_scaffold %>%
  left_join(chr_calls, by = "egii_scaffold") %>%
  select(gene_id, egii_scaffold, chr_label, confidence)

# Reshape expression to long format, attach sex from metadata
sample_sex <- metadata %>% select(id, sex, tissue)

expr_long <- expr %>%
  select(-gene_name) %>%
  pivot_longer(-gene_id, names_to = "id", values_to = "expr") %>%
  inner_join(sample_sex, by = "id") %>%
  filter(sex %in% c("M", "F")) %>%
  inner_join(gene_chr, by = "gene_id")

# Male:female ratio per gene, averaged within each sex first
# Chromosomes with marker evidence keep their label; other scaffolds are pooled
CONFIRMED_CHR <- c("Chr1_X", "Chr3", "Chr4", "Chr5", "Chr6", "ChrY")

mf_ratio <- expr_long %>%
  mutate(chr_group = if_else(chr_label %in% CONFIRMED_CHR, chr_label, "other")) %>%
  group_by(gene_id, chr_group, sex) %>%
  summarise(mean_expr = mean(expr), .groups = "drop") %>%
  pivot_wider(names_from = sex, values_from = mean_expr) %>%
  filter(M > 0 | F > 0) %>%
  mutate(
    log2_mf = log2((M + 1) / (F + 1))
  )

# Plot: log2(M:F) distribution by chromosome call
plot_colours <- c(
  ChrY   = OI[["Y"]],
  Chr1_X = OI[["X"]],
  Chr3   = OI[["autosome"]],
  Chr4   = OI[["autosome"]],
  Chr5   = OI[["autosome"]],
  Chr6   = OI[["autosome"]],
  other  = "grey70"
)
# Proto: calls rest on markers and synteny, not a genetic map or karyotype
CHR_DISPLAY <- c(
  Chr1_X = "Proto Chr 1 (X)", Chr3 = "Proto Chr 3", Chr4 = "Proto Chr 4",
  Chr5 = "Proto Chr 5", Chr6 = "Proto Chr 6", ChrY = "Proto Chr Y", other = "other"
)

p <- ggplot(mf_ratio, aes(x = chr_group, y = log2_mf, colour = chr_group, fill = chr_group)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  ggdist::stat_halfeye(
    adjust = 0.5, width = 0.6, .width = c(0.5, 0.95),
    justification = -0.15, point_colour = "black", alpha = 0.6
  ) +
  scale_colour_manual(values = plot_colours, guide = "none") +
  scale_fill_manual(values = plot_colours, guide = "none") +
  scale_x_discrete(labels = CHR_DISPLAY) +
  labs(
    title = "Male:female expression ratio by chromosome call (EGII-3.2.1)",
    x = "Chromosome call", y = "log2(M:F) expr. ratio (+M-biased / -F-biased)"
  ) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

print(p)
dir.create("04_dosage_compensation/results", showWarnings = FALSE)
ggsave("04_dosage_compensation/results/mf_ratio_by_chromosome.png", p, width = 8, height = 5, dpi = 150)
