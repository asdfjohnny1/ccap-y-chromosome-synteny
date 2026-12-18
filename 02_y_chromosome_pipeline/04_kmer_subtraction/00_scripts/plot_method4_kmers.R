#!/usr/bin/env Rscript
# plot_method4_kmers.R
# Summary figure for Method 4: k-mer counts, contig lengths and ABySS statistics.
# Inputs: method4_candidates.tsv, fpr_estimate.txt, ymer_contigs-3.fa,
# ymer_contigs-stats.csv

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(stringr); library(patchwork); library(scales)
})

# WORK_DIR is the pipeline folder; edit the fallback for a standalone run
PROJ_DIR     <- Sys.getenv("WORK_DIR", "/path/to/your/project/projects/02_y_chromosome_pipeline")
ASSEMBLY_DIR <- file.path(PROJ_DIR, "04_kmer_subtraction/40_method4_kmers/assembly")
M4_DIR       <- file.path(PROJ_DIR, "05_integration/final_candidates")
OUT_DIR      <- file.path(PROJ_DIR, "04_kmer_subtraction/40_method4_kmers/pub_plots")
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)

fpr <- read.delim(file.path(PROJ_DIR, "04_kmer_subtraction/40_method4_kmers/ymers/fpr_estimate.txt"),
                  header=FALSE, col.names=c("key", "value"))
fpr_value <- function(key) fpr$value[fpr$key == key]
TOTAL_YMERS <- fpr_value("total_ymers")
FPR_PERCENT <- fpr_value("fpr_percent")
KMER_SIZE   <- fpr_value("k_size")

OI <- c(male="#0072B2", ymers="#D55E00", fp="#AAAAAA", contigs="#009E73")

shared_theme <- theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold", size=12),
        panel.grid.minor=element_blank(),
        legend.position="bottom")

# 1. Load M4 candidate table
m4 <- read_tsv(file.path(M4_DIR,"method4_candidates.tsv"),
               show_col_types=FALSE) %>%
  filter(grepl("^Ycontig_", transcript_id))
cat("[INFO] M4 Ycontigs in candidate table:", nrow(m4), "\n")

# 2. Parse contig lengths from FASTA
fasta_path <- file.path(ASSEMBLY_DIR, "ymer_contigs-3.fa")
contig_lengths <- local({
  lines      <- readLines(fasta_path)
  header_idx <- which(startsWith(lines, ">"))
  seq_ends   <- c(header_idx[-1] - 1L, length(lines))
  tibble(
    contig = sub("^>([^ ]+).*", "\\1", lines[header_idx]),
    length = vapply(seq_along(header_idx), function(i)
      sum(nchar(lines[(header_idx[i]+1L):seq_ends[i]])), integer(1))
  )
})

n50 <- local({
  sl <- sort(contig_lengths$length, decreasing=TRUE)
  sl[which(cumsum(sl) >= sum(sl)/2)[1]]
})

cat("[INFO] Ycontigs:", nrow(contig_lengths), "\n")
cat("[INFO] Total assembled bp:", format(sum(contig_lengths$length), big.mark=","), "\n")
cat("[INFO] N50:", n50, "bp\n")
cat("[INFO] Min:", min(contig_lengths$length), "bp\n")
cat("[INFO] Max:", max(contig_lengths$length), "bp\n")

# 3. Load ABySS stats
abyss_stats <- read_csv(
  file.path(ASSEMBLY_DIR, "ymer_contigs-stats.csv"),
  show_col_types=FALSE) %>%
  mutate(name=basename(name))

# PLOT 1: K-mer subtraction summary
p1 <- tibble(
  label = factor(
    c(paste0("Y-mers\n(k=",KMER_SIZE,")"),
      paste0("Est. false positives\n(FPR=",FPR_PERCENT,"%)"),
      "Assembled\nYcontigs"),
    levels=c(paste0("Y-mers\n(k=",KMER_SIZE,")"),
             paste0("Est. false positives\n(FPR=",FPR_PERCENT,"%)"),
             "Assembled\nYcontigs")),
  value=c(TOTAL_YMERS,
          round(TOTAL_YMERS * FPR_PERCENT / 100),
          nrow(contig_lengths)),
  fill=c("ymers","fp","contigs")
) %>%
  ggplot(aes(x=label, y=value, fill=fill)) +
  geom_col(width=0.6) +
  geom_text(aes(label=comma(value)), vjust=-0.4, size=4, fontface="bold") +
  scale_fill_manual(values=OI, guide="none") +
  scale_y_log10(labels=comma, expand=expansion(mult=c(0,0.25))) +
  labs(title=paste0("A  k-mer subtraction (k=",KMER_SIZE,")"),
       x=NULL, y="Count (log scale)") +
  shared_theme

# PLOT 2: Contig length distribution
p2 <- ggplot(contig_lengths, aes(x=length)) +
  geom_histogram(bins=60, fill=OI["male"], color="white", linewidth=0.2) +
  geom_vline(xintercept=n50, color=OI["ymers"],
             linewidth=0.9, linetype="dashed") +
  annotate("text", x=n50*1.05, y=Inf, vjust=1.5, hjust=0,
           label=paste0("N50 = ",comma(n50)," bp"),
           color=OI["ymers"], size=3.5, fontface="bold") +
  scale_x_log10(labels=comma) +
  scale_y_continuous(labels=comma, expand=expansion(mult=c(0,0.1))) +
  labs(title=paste0("B  Ycontig length distribution (n=",
                    comma(nrow(contig_lengths)),")"),
       x="Contig length (bp, log scale)", y="Count") +
  shared_theme

# PLOT 3: Cumulative assembly length (Nx plot)
nx_data <- local({
  sl  <- sort(contig_lengths$length, decreasing=TRUE)
  tot <- sum(sl)
  tibble(
    rank       = seq_along(sl),
    length     = sl,
    cumulative = cumsum(sl),
    nx_pct     = cumulative / tot * 100
  )
})

p3 <- ggplot(nx_data, aes(x=nx_pct, y=length)) +
  geom_line(color=OI["male"], linewidth=0.8) +
  geom_vline(xintercept=50, color=OI["ymers"],
             linewidth=0.7, linetype="dashed") +
  annotate("text", x=52, y=max(nx_data$length)*0.95,
           label=paste0("N50 = ",comma(n50)," bp"),
           color=OI["ymers"], size=3.5, fontface="bold", hjust=0) +
  scale_y_continuous(labels=comma) +
  scale_x_continuous(breaks=seq(0,100,10)) +
  labs(title="C  Nx plot - cumulative assembly length",
       x="Cumulative fraction of assembly (%)", y="Contig length (bp)") +
  shared_theme

# PLOT 4: Assembly statistics table as a plot
stats_df <- tibble(
  Statistic = c("Total contigs","Contigs >=500 bp","L50",
                "N75 (bp)","N50 (bp)","N25 (bp)",
                "Max length (bp)","Total assembly (bp)"),
  Value = c(
    comma(abyss_stats$n),
    comma(abyss_stats$`n:500`),
    comma(abyss_stats$L50),
    comma(abyss_stats$N75),
    comma(abyss_stats$N50),
    comma(abyss_stats$N25),
    comma(abyss_stats$max),
    comma(abyss_stats$sum)
  )
)

p4 <- ggplot(stats_df, aes(x=1, y=rev(seq_len(nrow(stats_df))))) +
  geom_text(aes(label=Statistic), hjust=1, x=0.95, size=4) +
  geom_text(aes(label=Value),     hjust=0, x=1.05, size=4, fontface="bold",
            color=OI["male"]) +
  scale_x_continuous(limits=c(0.5,1.5)) +
  scale_y_continuous(limits=c(0.5, nrow(stats_df)+0.5)) +
  labs(title="D  ABySS assembly statistics") +
  theme_void() +
  theme(plot.title=element_text(face="bold", size=12, hjust=0.5))

# Combine and save
p_combined <- (p1 | p2) / (p3 | p4) +
  plot_annotation(
    title="Approach 4: Jellyfish k-mer subtraction and ABySS de novo assembly",
    theme=theme(plot.title=element_text(face="bold", size=14)))

ggsave(file.path(OUT_DIR,"method4_summary.pdf"),
       p_combined, width=14, height=10)
ggsave(file.path(OUT_DIR,"method4_summary.png"),
       p_combined, width=14, height=10, dpi=180)

cat("\n[OK] Saved to:", OUT_DIR, "\n")
