#!/usr/bin/env Rscript
# muller_paint_plot.R
#
# Physical-position "chromosome painting" plot: each chromosome drawn as a
# track scaled to its real length, with a coloured tick at every D.
# melanogaster gene's best-hit position -- shows whether a chromosome is one
# solid block of a single Muller element or a mix of several. Complements
# muller_element_analysis.R's percentage-composition view; same CLI flags
# (--dmel_table, --blast, --fai, --chrom_lookup, --genome_label, --outdir).

suppressPackageStartupMessages({
  library(optparse); library(dplyr); library(readr); library(tidyr)
  library(ggplot2); library(scales)
})

option_list <- list(
  make_option("--dmel_table",   type="character"),
  make_option("--blast",        type="character"),
  make_option("--fai",          type="character"),
  make_option("--chrom_lookup", type="character"),
  make_option("--genome_label", type="character"),
  make_option("--outdir",       type="character", default="results"),
  make_option("--min_unassigned_length", type="integer", default=1000000)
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

shared_theme <- theme_classic(base_size=13) +
  theme(axis.title=element_text(face="bold"),
        plot.title=element_text(face="bold", size=15),
        legend.position="right",
        strip.text.y.left=element_text(angle=0, face="bold", hjust=1),
        strip.background=element_blank(),
        panel.grid.major.y=element_blank(),
        panel.grid.major.x=element_line(colour="grey92", linewidth=0.3),
        panel.spacing.y=unit(0.4, "lines"))

chrom_lookup <- read_tsv(opt$chrom_lookup, show_col_types=FALSE) %>%
  filter(genome == opt$genome_label) %>%
  select(scaffold, chr_label = chrom)

# Within-chromosome cumulative offset, for the uncommon case a chromosome
# spans more than one scaffold (ordered longest-first, a stable layout
# choice, not a biological one). Scaffolds absent from chrom_lookup are kept
# when large enough to plausibly be a real arm, labelled "Unassigned (Chr2?)".
fai <- read_tsv(opt$fai, col_names=c("scaffold","length","offset","bases","bytes"),
                show_col_types=FALSE) %>%
  select(scaffold, length) %>%
  left_join(chrom_lookup, by="scaffold") %>%
  mutate(chr_label = case_when(
    !is.na(chr_label)                          ~ chr_label,
    length >= opt$min_unassigned_length         ~ "Unassigned (Chr2?)",
    TRUE                                        ~ NA_character_
  )) %>%
  filter(!is.na(chr_label)) %>%
  arrange(chr_label, desc(length)) %>%
  group_by(chr_label) %>%
  mutate(scaf_offset = lag(cumsum(length), default=0)) %>%
  ungroup()

chrom_lengths <- fai %>%
  group_by(chr_label) %>%
  summarise(total_length = sum(length), .groups="drop") %>%
  mutate(chrom_order = chrom_order[chr_label]) %>%
  filter(!is.na(chrom_order)) %>%
  arrange(chrom_order)

dmel <- read_tsv(opt$dmel_table, show_col_types=FALSE)

blast_cols <- c("qseqid","sseqid","pident","length","mismatch","gapopen",
                 "qstart","qend","sstart","send","evalue","bitscore")
hits <- read_tsv(opt$blast, col_names=blast_cols, show_col_types=FALSE)

# Best hit per query protein: with_ties=TRUE on the first slice keeps every
# e-value tie, so the bitscore tiebreak has more than one row to choose from.
best_hits <- hits %>%
  group_by(qseqid) %>%
  slice_min(evalue, n=1, with_ties=TRUE) %>%
  slice_max(bitscore, n=1, with_ties=FALSE) %>%
  ungroup() %>%
  inner_join(dmel, by=c("qseqid"="protein_id")) %>%
  inner_join(fai, by=c("sseqid"="scaffold")) %>%
  mutate(midpoint = (sstart + send) / 2,
         abs_pos  = scaf_offset + midpoint)

plot_df <- best_hits %>%
  filter(chr_label %in% chrom_lengths$chr_label) %>%
  mutate(chr_label = factor(chr_label, levels=chrom_lengths$chr_label),
         muller_element = factor(muller_element, levels=element_levels))

cat("[INFO]", nrow(plot_df), "gene positions plotted across", nrow(chrom_lengths), "chromosomes\n")

# Saved alongside the plot so combine_muller_paint_plots.R can rebuild a
# multi-genome comparison from real per-gene positions rather than
# re-running BLAST or re-reading the raw hit tables.
write_tsv(plot_df %>% select(chr_label, muller_element, abs_pos) %>% mutate(genome_label = opt$genome_label),
          file.path(opt$outdir, paste0("muller_element_painting_positions_", opt$genome_label, ".tsv")))
write_tsv(chrom_lengths %>% select(chr_label, total_length) %>% mutate(genome_label = opt$genome_label),
          file.path(opt$outdir, paste0("muller_element_painting_chrom_lengths_", opt$genome_label, ".tsv")))

p <- ggplot() +
  geom_segment(data=chrom_lengths,
               aes(x=0, xend=total_length / 1e6, y=0, yend=0),
               colour="grey85", linewidth=5, lineend="round") +
  geom_segment(data=plot_df,
               aes(x=abs_pos / 1e6, xend=abs_pos / 1e6, y=-0.4, yend=0.4, colour=muller_element),
               linewidth=1, alpha=0.85) +
  scale_colour_manual(values=OI, name="Muller\nelement", breaks=element_levels, drop=FALSE) +
  scale_x_continuous(labels=comma, expand=expansion(mult=c(0.01, 0.03))) +
  scale_y_continuous(breaks=NULL, limits=c(-0.6, 0.6)) +
  facet_grid(chr_label ~ ., switch="y", labeller=labeller(chr_label=CHR_DISPLAY)) +
  labs(title=paste0("Muller-element physical distribution along each chromosome (", opt$genome_label, ")"),
       x="Position (Mb)", y=NULL) +
  shared_theme

plot_base <- paste0("muller_element_painting_", opt$genome_label)
n_chr <- nrow(chrom_lengths)
ggsave(file.path(opt$outdir, "plots", paste0(plot_base, ".pdf")), p, width=11, height=0.85 * n_chr + 1.3)
ggsave(file.path(opt$outdir, "plots", paste0(plot_base, ".png")), p, width=11, height=0.85 * n_chr + 1.3, dpi=200)
cat("[OK] Painting plot saved:", file.path(opt$outdir, "plots", paste0(plot_base, ".png")), "\n")
