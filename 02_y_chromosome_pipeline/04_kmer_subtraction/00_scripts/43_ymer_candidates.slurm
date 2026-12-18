#!/bin/bash
#SBATCH --job-name=04_ymer_candidates
#SBATCH --output=logs/slurm/43/ymer_candidates_%j.out
#SBATCH --error=logs/slurm/43/ymer_candidates_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute

# Scores each Y-mer contig and writes method4_candidates.tsv.


source "$SLURM_SUBMIT_DIR/00_metadata/approach4_config.sh"
module load mamba 
module load python/anaconda/2023.07/3.11.4
module load R gcc
source activate ${ENV}

set -euo pipefail


Rscript - << REOF
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr)
})

kmer_dir     <- "${KMER_DIR}"
outdir       <- "${KMER_DIR}"
cand_dir     <- "${CANDIDATES_DIR}"
dir.create(cand_dir, showWarnings=FALSE, recursive=TRUE)

cat("===========================================\n")
cat(" Approach 4: Parsing Y-mer candidates\n")
cat("===========================================\n")

# Load Y-mer table
ymer_table_path <- file.path(kmer_dir, "ymers", "ymer_table.tsv")
fpr_path        <- file.path(kmer_dir, "ymers", "fpr_estimate.txt")
blast_path      <- file.path(kmer_dir, "annotation", "blast_results.tsv")

if (!file.exists(ymer_table_path)) {
  cat("ERROR: ymer_table.tsv not found at", ymer_table_path, "\n")
  quit(status=1)
}

ymers <- read_tsv(ymer_table_path, show_col_types=FALSE)
cat("[INFO] Y-mer table loaded:", nrow(ymers), "k-mers\n")

# Load FPR
if (file.exists(fpr_path)) {
  fpr_data <- read_tsv(fpr_path, col_names=c("key","value"), show_col_types=FALSE)
  fpr <- as.numeric(fpr_data\$value[fpr_data\$key == "fpr_percent"])
  total_ymers <- as.integer(fpr_data\$value[fpr_data\$key == "total_ymers"])
  cat("[INFO] FPR estimate:", round(fpr, 3), "%\n")
  cat("[INFO] Total Y-mers:", total_ymers, "\n")
} else {
  fpr <- NA; total_ymers <- nrow(ymers)
}

# Whole-project k-mer summary
# Counts across all Y-mers
ymer_summary <- ymers %>%
  summarise(
    total_ymers        = n(),
    mean_males_present = mean(n_ab_males_present, na.rm=TRUE),
    min_males_present  = min(n_ab_males_present,  na.rm=TRUE),
    all_absent_females = all(absent_all_females == "TRUE" | absent_all_females == TRUE)
  ) %>%
  mutate(fpr_percent = fpr)

cat("\n--- Y-mer summary ---\n")
print(ymer_summary)

# Load BLAST results if available
if (file.exists(blast_path) && file.size(blast_path) > 0) {
  blast <- read_tsv(blast_path,
    col_names = c("contig_id","subject","pident","length","mismatch",
                  "gapopen","qstart","qend","sstart","send","evalue","bitscore","stitle"),
    show_col_types=FALSE)
  cat("[INFO] BLAST results loaded:", nrow(blast), "hits\n")
  blast_top <- blast %>%
    group_by(contig_id) %>%
    slice_min(evalue, n=1, with_ties=FALSE) %>%
    ungroup() %>%
    rename(
      blast_subject = subject,
      blast_pident  = pident,
      blast_evalue  = evalue,
      blast_stitle  = stitle
    ) %>%
    select(contig_id, blast_subject, blast_pident, blast_evalue, blast_stitle)
} else {
  cat("INFO: No BLAST results found - annotation column will be NA\n")
  blast_top <- tibble(contig_id=character())
}

# Jellyfish -C stores canonical k-mers, so contig k-mers are canonicalised too
revcomp <- function(seq) {
  comp <- chartr("ACGTacgt", "TGCAtgca", seq)
  paste(rev(strsplit(comp, "")[[1]]), collapse = "")
}

canonical_kmers <- function(seq, k) {
  seq <- toupper(seq)
  n <- nchar(seq)
  if (n < k) return(character(0))
  starts <- seq_len(n - k + 1)
  raw <- substring(seq, starts, starts + k - 1)
  raw <- raw[!grepl("[^ACGT]", raw)]
  if (length(raw) == 0) return(character(0))
  rc <- vapply(raw, revcomp, character(1), USE.NAMES = FALSE)
  ifelse(raw < rc, raw, rc)
}

K <- ${KMER_K}
MIN_FRAC_ABSENT_FEMALES <- 0.9

# Each contig is scored on its own k-mers found in ymer_table.tsv

contigs_fa <- file.path(kmer_dir, "assembly", "ymer_contigs-unitigs.fa")
contig_ids  <- character(0)
contig_seqs <- character(0)
contig_raw_ids <- character(0)

if (file.exists(contigs_fa)) {
  contig_lines <- readLines(contigs_fa)
  header_idx   <- which(startsWith(contig_lines, ">"))
  contig_raw_ids <- sapply(strsplit(sub("^>", "", contig_lines[header_idx]), " "),
                            function(x) x[1])
  contig_ids <- paste0("Ycontig_", contig_raw_ids)

  seq_start <- header_idx + 1
  seq_end   <- c(header_idx[-1] - 1, length(contig_lines))
  contig_seqs <- mapply(function(s, e) paste(contig_lines[s:e], collapse = ""),
                        seq_start, seq_end)
  cat("[INFO]", length(contig_ids), "assembled contigs found\n")
}

if (length(contig_ids) > 0) {
  kmer_index <- ymers %>% select(kmer, n_ab_males_present, absent_all_females)

  per_contig <- lapply(seq_along(contig_ids), function(i) {
    kmers_i <- canonical_kmers(contig_seqs[i], K)
    hit <- kmer_index[match(kmers_i, kmer_index\$kmer), ]
    hit <- hit[!is.na(hit\$kmer), ]
    tibble(
      contig_id               = contig_ids[i],
      raw_contig_id            = contig_raw_ids[i],
      contig_length             = nchar(contig_seqs[i]),
      m4_ymer_count             = nrow(hit),
      m4_present_n_males        = if (nrow(hit) > 0) round(mean(hit\$n_ab_males_present)) else 0L,
      m4_frac_absent_females    = if (nrow(hit) > 0) mean(hit\$absent_all_females) else NA_real_,
      m4_absent_females         = if (nrow(hit) > 0)
                                     mean(hit\$absent_all_females) >= MIN_FRAC_ABSENT_FEMALES
                                   else FALSE
    )
  }) %>% bind_rows()

  candidates <- per_contig %>%
    left_join(blast_top, by = c("raw_contig_id" = "contig_id")) %>%
    select(-raw_contig_id) %>%
    mutate(
      m4_fpr_percent = fpr,
      m4_score = case_when(
        m4_ymer_count > 50 & m4_absent_females ~ 2,
        m4_ymer_count > 10 & m4_absent_females ~ 1,
        TRUE ~ 0
      ),
      candidate_class = case_when(
        m4_score == 2 ~ "high_ymer_support",
        m4_score == 1 ~ "moderate_ymer_support",
        TRUE          ~ "low_support"
      ),
      # Strict flag used at integration: high_ymer_support only
      m4_strict = m4_score == 2
    ) %>%
    arrange(desc(m4_score), desc(m4_ymer_count))
} else {
  # No assembled contigs - create summary entry for the k-mer set
  candidates <- tibble(
    contig_id          = "ymer_set_unassembled",
    m4_ymer_count      = total_ymers,
    m4_present_n_males = round(ymer_summary\$mean_males_present),
    m4_absent_females  = ymer_summary\$all_absent_females,
    m4_fpr_percent     = fpr,
    m4_score           = if (total_ymers > 50) 2 else 1,
    candidate_class    = "unassembled_ymer_set",
    m4_strict          = FALSE  # unassembled fallback: no per-contig evidence to trust as strict
  )
}

# Rename contig id to transcript id for integration with the other methods
candidates <- candidates %>%
  rename(transcript_id = contig_id)
# Write outputs
out_all  <- file.path(outdir,   "method4_all_contigs.tsv")
out_cand <- file.path(cand_dir, "method4_candidates.tsv")

write_tsv(candidates, out_all)
write_tsv(candidates %>% filter(m4_score > 0), out_cand)

cat("\n[OK] All contigs: ", out_all,  "\n")
cat("[OK] Candidates:  ", out_cand, "(", nrow(candidates %>% filter(m4_score>0)), ")\n")
cat("\n--- Candidate class summary ---\n")
print(table(candidates\$candidate_class))

cat("\n===========================================\n")
cat(" DONE: Approach 4 candidate parsing complete\n")
cat("===========================================\n")
REOF

echo "[$(date)] DONE"
echo ""
echo "NEXT: sbatch Final_y_integrate_and_annotate.slurm (05_integration)"
