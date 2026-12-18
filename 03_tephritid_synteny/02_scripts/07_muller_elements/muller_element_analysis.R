#!/usr/bin/env Rscript
# muller_element_analysis.R
#
# Assigns each scaffold of one C. capitata genome a Muller element (A-F) by
# tallying which element the D. melanogaster proteins that BLAST onto it
# belong to, then plots a stacked-bar histogram: chromosome x Muller-element
# gene count. Method follows Hemmer & Blackmon (2024, Evolution Letters):
# an element is called when observed count exceeds expected by >=1.5x with a
# significant Fisher's exact test. Run once per genome (combine_muller_plots.R
# combines both into one figure); Ccap_2.1 is skipped, not chromosome-scale.
#
# Flags: --dmel_table (protein->Muller element), --blast (tblastn outfmt 6),
# --fai, --chrom_lookup (scaffold_chromosome_lookup.tsv), --genome_label
# (which genome column value to use), --outdir.

suppressPackageStartupMessages({
  library(optparse); library(dplyr); library(readr); library(tidyr)
  library(stringr); library(ggplot2); library(scales); library(forcats)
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
dir.create(opt$outdir, showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "plots"), showWarnings=FALSE)

OI <- c(A="#0072B2", B="#E69F00", C="#009E73",
        D="#D55E00", E="#CC79A7", F="#F0E442")
element_levels <- c("A","B","C","D","E","F")

shared_theme <- theme_classic(base_size=13) +
  theme(axis.title=element_text(face="bold"),
        plot.title=element_text(face="bold", size=15),
        legend.position="right",
        panel.grid.major.x=element_line(colour="grey88", linewidth=0.4))

# Chr2 has no confidently-assigned scaffold, so its scaffold is tallied under
# "Unassigned (Chr2?)" rather than dropped.
chrom_order <- c(Chr1_X=1, Chr3=2, Chr4=3, Chr5=4, Chr6=5, ChrY=6, "Unassigned (Chr2?)"=7)
CHR_DISPLAY <- c(Chr1_X="Proto Chr 1 (X)", Chr3="Proto Chr 3", Chr4="Proto Chr 4",
                 Chr5="Proto Chr 5", Chr6="Proto Chr 6", ChrY="Proto Chr Y",
                 "Unassigned (Chr2?)"="Unassigned (Proto Chr 2?)")

chrom_lookup <- read_tsv(opt$chrom_lookup, show_col_types=FALSE) %>%
  filter(genome == opt$genome_label) %>%
  select(scaffold, chr_label = chrom)
if (nrow(chrom_lookup) == 0) {
  stop("No rows for genome_label='", opt$genome_label, "' in ", opt$chrom_lookup,
       " -- check the value matches that file's own genome column exactly.")
}

# Load inputs
cat("[INFO] Loading D. melanogaster Muller-element table...\n")
dmel <- read_tsv(opt$dmel_table, show_col_types=FALSE)
cat("[INFO]", nrow(dmel), "D. melanogaster proteins with a known Muller element\n")

cat("[INFO] Loading tblastn hits...\n")
blast_cols <- c("qseqid","sseqid","pident","length","mismatch","gapopen",
                 "qstart","qend","sstart","send","evalue","bitscore")
hits <- read_tsv(opt$blast, col_names=blast_cols, show_col_types=FALSE)
cat("[INFO]", nrow(hits), "raw tblastn hit rows\n")

# Best hit per query protein: lowest e-value, ties broken by highest
# bitscore. with_ties=TRUE on the first slice is required -- FALSE would
# collapse to one arbitrary row before the bitscore tiebreak ever ran.
best_hits <- hits %>%
  group_by(qseqid) %>%
  slice_min(evalue, n=1, with_ties=TRUE) %>%
  slice_max(bitscore, n=1, with_ties=FALSE) %>%
  ungroup() %>%
  inner_join(dmel, by=c("qseqid"="protein_id"))
cat("[INFO]", nrow(best_hits), "D. melanogaster proteins with a best hit and a known Muller element\n")

# Scaffolds absent from chrom_lookup are kept (not dropped) when large enough
# to plausibly be a real chromosome arm, pooled under "Unassigned (Chr2?)".
fai <- read_tsv(opt$fai, col_names=c("scaffold","length","offset","bases","bytes"),
                show_col_types=FALSE) %>%
  select(scaffold, length) %>%
  left_join(chrom_lookup, by="scaffold") %>%
  mutate(chr_label = case_when(
    !is.na(chr_label)                          ~ chr_label,
    length >= opt$min_unassigned_length         ~ "Unassigned (Chr2?)",
    TRUE                                        ~ NA_character_
  )) %>%
  filter(!is.na(chr_label))

# Tally per scaffold, then aggregate to the classified chromosome
# complete() adds an explicit n_genes=0 row per chromosome x element, so a
# chromosome with genuinely zero hits shows as an empty bar, not a missing one.
per_scaffold <- best_hits %>%
  inner_join(fai, by=c("sseqid"="scaffold")) %>%
  count(chr_label, muller_element, name="n_genes") %>%
  complete(chr_label = unique(fai$chr_label), muller_element = element_levels,
           fill = list(n_genes = 0))

genome_wide_fraction <- best_hits %>%
  count(muller_element, name="n") %>%
  mutate(fraction=n/sum(n)) %>%
  select(muller_element, fraction)

# Call the dominant element per chromosome
# Same test as the source paper: observed >= 1.5x expected (chromosome's
# total hit count x element's genome-wide fraction), Fisher's exact p<0.05
# on the 2x2 table. Highest-ratio passing element is the call; none passing
# leaves the chromosome unclassified.
chr_totals <- per_scaffold %>% group_by(chr_label) %>% summarise(chr_total=sum(n_genes), .groups="drop")
elem_totals <- per_scaffold %>% group_by(muller_element) %>% summarise(elem_total=sum(n_genes), .groups="drop")
grand_total <- sum(per_scaffold$n_genes)

calls <- per_scaffold %>%
  left_join(chr_totals, by="chr_label") %>%
  left_join(elem_totals, by="muller_element") %>%
  left_join(genome_wide_fraction, by="muller_element") %>%
  mutate(expected = chr_total * fraction,
         obs_exp_ratio = n_genes / expected)

# A negative cell gives NA
fisher_p <- numeric(nrow(calls))
for (i in seq_len(nrow(calls))) {
  a <- calls$n_genes[i]
  b <- calls$chr_total[i] - a
  c <- calls$elem_total[i] - a
  d <- grand_total - calls$chr_total[i] - calls$elem_total[i] + a
  fisher_p[i] <- if (any(c(a, b, c, d) < 0)) {
    NA_real_
  } else {
    fisher.test(matrix(c(a, b, c, d), nrow=2))$p.value
  }
}
calls <- calls %>%
  mutate(fisher_p = fisher_p,
         passes = obs_exp_ratio >= 1.5 & fisher_p < 0.05)

element_calls <- calls %>%
  filter(passes) %>%
  group_by(chr_label) %>%
  slice_max(obs_exp_ratio, n=1, with_ties=FALSE) %>%
  ungroup() %>%
  transmute(chr_label, called_element=muller_element,
            obs_exp_ratio=round(obs_exp_ratio, 2), fisher_p=signif(fisher_p, 3))

write_tsv(calls, file.path(opt$outdir, paste0("muller_element_hits_by_chromosome_", opt$genome_label, ".tsv")))
write_tsv(element_calls, file.path(opt$outdir, paste0("muller_element_calls_", opt$genome_label, ".tsv")))
cat("\n--- Muller element calls (", opt$genome_label, ") ---\n", sep="")
print(as.data.frame(element_calls))

# Per-gene hit-quality diagnostic
# Records each gene's best and second-best hit side by side, so a gene whose
# Best and second-best hit per gene, ranked before the scaffold labels are joined
ranked_hits <- hits %>%
  inner_join(dmel, by=c("qseqid"="protein_id")) %>%
  group_by(qseqid) %>%
  arrange(evalue, desc(bitscore), .by_group=TRUE) %>%
  mutate(hit_rank = row_number()) %>%
  ungroup() %>%
  filter(hit_rank <= 2) %>%
  left_join(fai, by=c("sseqid"="scaffold"))

gene_hit_diagnostic <- ranked_hits %>%
  select(qseqid, muller_element, hit_rank, chr_label, sseqid, pident, bitscore, evalue) %>%
  pivot_wider(id_cols=c(qseqid, muller_element), names_from=hit_rank,
              values_from=c(chr_label, sseqid, pident, bitscore, evalue),
              names_glue="{.value}_hit{hit_rank}") %>%
  mutate(bitscore_margin = bitscore_hit1 - bitscore_hit2,
         second_hit_different_chr = !is.na(chr_label_hit2) & chr_label_hit2 != chr_label_hit1) %>%
  arrange(bitscore_margin)

write_tsv(gene_hit_diagnostic, file.path(opt$outdir, paste0("muller_element_gene_hit_diagnostic_", opt$genome_label, ".tsv")))
cat("[INFO]", sum(gene_hit_diagnostic$second_hit_different_chr, na.rm=TRUE),
    "genes have a second-best hit on a different chromosome than their best hit\n")

# Plot: stacked-bar histogram, one bar per chromosome
plot_df <- per_scaffold %>%
  mutate(chr_label=factor(chr_label, levels=names(chrom_order)[order(chrom_order)]),
         muller_element=factor(muller_element, levels=rev(element_levels)))

p <- ggplot(plot_df, aes(x=chr_label, y=n_genes, fill=muller_element)) +
  geom_col(width=0.65) +
  coord_flip() +
  scale_fill_manual(values=OI, name="Muller\nelement",
                     breaks=element_levels) +
  scale_x_discrete(labels=CHR_DISPLAY) +
  scale_y_continuous(labels=comma, expand=expansion(mult=c(0, 0.06))) +
  labs(title=paste0("D. melanogaster Muller-element composition of each C. capitata chromosome (", opt$genome_label, ")"),
       x=NULL, y="D. melanogaster genes (best tblastn hit)") +
  shared_theme

plot_base <- paste0("muller_element_histogram_", opt$genome_label)
ggsave(file.path(opt$outdir, "plots", paste0(plot_base, ".pdf")), p, width=9, height=5)
ggsave(file.path(opt$outdir, "plots", paste0(plot_base, ".png")), p, width=9, height=5, dpi=200)
cat("\n[OK] Plot saved:", file.path(opt$outdir, "plots", paste0(plot_base, ".png")), "\n")
