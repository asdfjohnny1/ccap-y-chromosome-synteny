#!/usr/bin/env Rscript
# combine_muller_plots.R
#
# Combines muller_element_analysis.R's per-genome histograms into one
# patchwork figure, stacked vertically with one shared legend.
#
# Flags: --hits (comma-separated muller_element_hits_by_chromosome_<genome>.tsv
# files), --labels (genome label per file, same order), --outdir.

suppressPackageStartupMessages({
  library(optparse); library(dplyr); library(readr)
  library(ggplot2); library(scales); library(patchwork)
})

option_list <- list(
  make_option("--hits",   type="character"),
  make_option("--labels", type="character"),
  make_option("--outdir", type="character", default="results")
)
opt <- parse_args(OptionParser(option_list=option_list))
dir.create(file.path(opt$outdir, "plots"), showWarnings=FALSE, recursive=TRUE)

hit_files <- strsplit(opt$hits, ",")[[1]]
labels    <- strsplit(opt$labels, ",")[[1]]
if (length(hit_files) != length(labels)) {
  stop("--hits and --labels must list the same number of entries, in the same order")
}

OI <- c(A="#0072B2", B="#E69F00", C="#009E73",
        D="#D55E00", E="#CC79A7", F="#F0E442")
element_levels <- c("A","B","C","D","E","F")
chrom_order <- c(Chr1_X=1, Chr3=2, Chr4=3, Chr5=4, Chr6=5, ChrY=6, "Unassigned (Chr2?)"=7)
CHR_DISPLAY <- c(Chr1_X="Proto Chr 1 (X)", Chr3="Proto Chr 3", Chr4="Proto Chr 4",
                 Chr5="Proto Chr 5", Chr6="Proto Chr 6", ChrY="Proto Chr Y",
                 "Unassigned (Chr2?)"="Unassigned (Proto Chr 2?)")

shared_theme <- theme_classic(base_size=13) +
  theme(axis.title=element_text(face="bold"),
        plot.title=element_text(face="bold", size=13),
        panel.grid.major.x=element_line(colour="grey88", linewidth=0.4))

make_panel <- function(hits_path, genome_label, show_legend) {
  plot_df <- read_tsv(hits_path, show_col_types=FALSE) %>%
    mutate(chr_label=factor(chr_label, levels=names(chrom_order)[order(chrom_order)]),
           muller_element=factor(muller_element, levels=rev(element_levels)))

  ggplot(plot_df, aes(x=chr_label, y=n_genes, fill=muller_element)) +
    geom_col(width=0.65) +
    coord_flip() +
    scale_fill_manual(values=OI, name="Muller\nelement",
                       breaks=element_levels, drop=FALSE) +
    scale_x_discrete(labels=CHR_DISPLAY) +
    scale_y_continuous(labels=comma, expand=expansion(mult=c(0, 0.06))) +
    labs(title=genome_label, x=NULL, y="D. melanogaster genes (best tblastn hit)") +
    shared_theme +
    theme(legend.position=if (show_legend) "right" else "none")
}

panels <- Map(make_panel, hit_files, labels,
              show_legend=c(rep(FALSE, length(hit_files) - 1), TRUE))

combined <- wrap_plots(panels, ncol=1) +
  plot_annotation(title="D. melanogaster Muller-element composition, by C. capitata genome assembly")

n_panels <- length(panels)
ggsave(file.path(opt$outdir, "plots", "muller_element_histogram_combined.pdf"),
       combined, width=9, height=4.5 * n_panels)
ggsave(file.path(opt$outdir, "plots", "muller_element_histogram_combined.png"),
       combined, width=9, height=4.5 * n_panels, dpi=200)
cat("[OK] Combined plot saved:",
    file.path(opt$outdir, "plots", "muller_element_histogram_combined.png"), "\n")
