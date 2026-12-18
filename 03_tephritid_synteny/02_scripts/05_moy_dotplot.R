#!/usr/bin/env Rscript
# MoY alignment dot plot: MoY query position against every genomic region MoY
# aligns to, EGII-3.2.1 on top and Deschepper 2024 below. Row labels give the
# scaffold, region midpoint and mapping quality of each hit region; line width
# is the alignment length and colour its identity.
# Usage: Rscript 05_moy_dotplot.R <dir with moy_vs_egii.paf and moy_vs_deschepper.paf>
# Output: moy_alignment_dotplot.pdf and .png in that directory.
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2)
})

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "05_moy_alignment_data.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1) stop("Usage: Rscript 05_moy_dotplot.R <alignment directory>", call. = FALSE)
out_dir <- args[1]

paf <- load_moy_alignments(out_dir)
row_labels <- setNames(paf$row_label, as.character(paf$tname))

cat("MoY alignments to hit regions:\n")
print(paf %>% arrange(genome, desc(identity)) %>%
        select(genome, row_label, identity, alen), n = Inf)

p <- ggplot(paf, aes(x = qstart, xend = qend, y = tname, yend = tname,
                     colour = identity, linewidth = alen)) +
  geom_segment(alpha = 0.9) +
  geom_point(aes(x = qstart), size = 1.8, alpha = 0.7) +
  geom_point(aes(x = qend),   size = 1.8, alpha = 0.7) +
  scale_colour_gradient(low = "#DDDDDD", high = "#D55E00", name = "Identity (%)") +
  scale_linewidth_continuous(range = c(1, 4), guide = "none") +
  scale_x_continuous(limits = c(0, max(paf$qlen)), breaks = seq(0, 12000, 4000),
                     labels = function(x) x / 1000) +
  scale_y_discrete(labels = row_labels) +
  facet_wrap(~ genome, ncol = 1, scales = "free_y") +
  labs(x = "MoY query position (kb)", y = NULL) +
  theme_bw(base_size = 9) +
  theme(axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 9),
        strip.text = element_text(size = 9, face = "bold"),
        legend.text = element_text(size = 8), legend.title = element_text(size = 8),
        legend.position = "bottom",
        panel.grid.minor = element_blank())

ggsave(file.path(out_dir, "moy_alignment_dotplot.pdf"), p, width = 7.2, height = 4.0)
ggsave(file.path(out_dir, "moy_alignment_dotplot.png"), p, width = 7.2, height = 4.0, dpi = 300)
cat("[OK] Dot plot saved to", out_dir, "\n")
