#!/usr/bin/env Rscript
# combine_muller_paint_plots.R
#
# Combines muller_paint_plot.R's per-genome painting plots into one grid:
# chromosome as rows, genome as columns. Each genome column keeps its own
# x-axis scale.
#
# Flags: --positions, --lengths (comma-separated
# muller_element_painting_{positions,chrom_lengths}_<genome>.tsv, same
# order), --labels (genome label per file, same order), --outdir.

suppressPackageStartupMessages({
  library(optparse); library(dplyr); library(readr)
  library(ggplot2); library(scales)
})

option_list <- list(
  make_option("--positions", type="character"),
  make_option("--lengths",   type="character"),
  make_option("--labels",    type="character"),
  make_option("--outdir",    type="character", default="results")
)
opt <- parse_args(OptionParser(option_list=option_list))
dir.create(file.path(opt$outdir, "plots"), showWarnings=FALSE, recursive=TRUE)

OI <- c(A="#0072B2", B="#E69F00", C="#009E73",
        D="#D55E00", E="#CC79A7", F="#F0E442")
element_levels <- c("A","B","C","D","E","F")
chrom_order <- c(Chr1_X=1, Chr3=2, Chr4=3, Chr5=4, Chr6=5, ChrY=6, "Unassigned (Chr2?)"=7)
CHR_DISPLAY <- c(Chr1_X="Proto Chr 1 (X)", Chr3="Proto Chr 3", Chr4="Proto Chr 4",
                 Chr5="Proto Chr 5", Chr6="Proto Chr 6", ChrY="Proto Chr Y",
                 "Unassigned (Chr2?)"="Unassigned (Proto Chr 2?)")

position_files <- strsplit(opt$positions, ",")[[1]]
length_files   <- strsplit(opt$lengths, ",")[[1]]
labels         <- strsplit(opt$labels, ",")[[1]]
if (length(position_files) != length(labels) || length(length_files) != length(labels)) {
  stop("--positions, --lengths and --labels must list the same number of entries, in the same order")
}

positions <- bind_rows(Map(function(f, lbl) read_tsv(f, show_col_types=FALSE) %>% mutate(genome_label = lbl),
                            position_files, labels))
chrom_lengths <- bind_rows(Map(function(f, lbl) read_tsv(f, show_col_types=FALSE) %>% mutate(genome_label = lbl),
                                length_files, labels))

chrom_lengths <- chrom_lengths %>%
  mutate(chrom_order_i = chrom_order[chr_label]) %>%
  filter(!is.na(chrom_order_i))
row_levels <- chrom_lengths %>% distinct(chr_label, chrom_order_i) %>% arrange(chrom_order_i) %>% pull(chr_label)

positions <- positions %>%
  filter(chr_label %in% row_levels) %>%
  mutate(chr_label = factor(chr_label, levels=row_levels),
         genome_label = factor(genome_label, levels=labels),
         muller_element = factor(muller_element, levels=element_levels))
chrom_lengths <- chrom_lengths %>%
  mutate(chr_label = factor(chr_label, levels=row_levels),
         genome_label = factor(genome_label, levels=labels))

shared_theme <- theme_classic(base_size=13) +
  theme(axis.title=element_text(face="bold"),
        plot.title=element_text(face="bold", size=15),
        legend.position="right",
        strip.text.y.left=element_text(angle=0, face="bold", hjust=1),
        strip.text.x=element_text(face="bold", size=12),
        strip.background=element_blank(),
        panel.grid.major.y=element_blank(),
        panel.grid.major.x=element_line(colour="grey92", linewidth=0.3),
        panel.spacing=unit(0.4, "lines"))

p <- ggplot() +
  geom_segment(data=chrom_lengths,
               aes(x=0, xend=total_length / 1e6, y=0, yend=0),
               colour="grey85", linewidth=5, lineend="round") +
  geom_segment(data=positions,
               aes(x=abs_pos / 1e6, xend=abs_pos / 1e6, y=-0.4, yend=0.4, colour=muller_element),
               linewidth=1, alpha=0.85) +
  scale_colour_manual(values=OI, name="Muller\nelement", breaks=element_levels, drop=FALSE) +
  scale_x_continuous(labels=comma, expand=expansion(mult=c(0.01, 0.03))) +
  scale_y_continuous(breaks=NULL, limits=c(-0.6, 0.6)) +
  facet_grid(chr_label ~ genome_label, switch="y", scales="free_x",
             labeller=labeller(chr_label=CHR_DISPLAY)) +
  labs(title="Muller-element physical distribution, by chromosome and genome assembly",
       x="Position (Mb)", y=NULL) +
  shared_theme

n_chr <- length(row_levels)
n_genomes <- length(labels)
ggsave(file.path(opt$outdir, "plots", "muller_element_painting_combined.pdf"), p,
       width=6 * n_genomes, height=0.85 * n_chr + 1.3)
ggsave(file.path(opt$outdir, "plots", "muller_element_painting_combined.png"), p,
       width=6 * n_genomes, height=0.85 * n_chr + 1.3, dpi=200)
cat("[OK] Combined painting plot saved:",
    file.path(opt$outdir, "plots", "muller_element_painting_combined.png"), "\n")
