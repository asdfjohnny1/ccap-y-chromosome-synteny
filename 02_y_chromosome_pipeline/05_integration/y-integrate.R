# y-integrate.R
# Combines the four methods by transcript ID and EGII-3.2.1 coordinates, tiers and
# annotates the candidates, and draws the strict-overlap figure.
# Inputs: 05_integration/final_candidates/ and results/ccap_mapping/.
# Output: 05_integration/results/
suppressPackageStartupMessages({
  library(optparse); library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(stringr); library(patchwork)
  library(ggupset); library(ggrepel); library(scales); library(forcats)
})

# Paths
# WORK_DIR is set by the job script; edit the fallback for a standalone run
WORK_DIR       <- Sys.getenv("WORK_DIR", "/path/to/your/project/projects/02_y_chromosome_pipeline")
PROJ_DIR       <- WORK_DIR
CANDIDATES_DIR <- file.path(PROJ_DIR, "05_integration/final_candidates")
RESULTS_DIR    <- file.path(PROJ_DIR, "05_integration/results")
MAP_DIR        <- file.path(RESULTS_DIR, "ccap_mapping")
PUB_DIR        <- file.path(RESULTS_DIR, "pub_plots")
dir.create(RESULTS_DIR, showWarnings=FALSE, recursive=TRUE)
dir.create(PUB_DIR,     showWarnings=FALSE, recursive=TRUE)

# Locus window (bp)
OVERLAP_WINDOW <- as.integer(Sys.getenv("OVERLAP_WINDOW", "10000"))

# Colours (Okabe-Ito)
OI <- c(Tier1="#E69F00", Tier2="#0072B2", Tier3="#009E73",
        Background="#CCCCCC", M4_only="#CC79A7")
okabe_ito <-c(
 "#E69F00", 
 "#D55E00", 
 "#0072B2", 
"#CC79A7",  
"#009E73",  
 "grey74"   
)
shared_theme <- theme_classic(base_size=12) +
  theme(axis.title=element_text(size=11, face="bold"),
        axis.text=element_text(size=10),
        strip.text=element_text(size=10, face="bold"),
        strip.background=element_rect(fill="grey95"),
        legend.text=element_text(size=10), legend.position="bottom",
        plot.title=element_text(size=12, face="bold"),
        panel.grid.major.y=element_line(colour="grey85", linewidth=0.4))

cat("\n===========================================\n")
cat(" Y-chromosome candidate integration\n")
cat("===========================================\n\n")

# 1. Load method candidate tables
load_m1 <- function(path) {
  read_tsv(path, show_col_types=FALSE) %>%
    select(any_of(c("transcript_id","mean_male_tpm","mean_female_tpm",
                    "mf_ratio","log2fc_mf","candidate_class","male_only_flag",
                    "replicated","near_duplication_ratio",
                    "consensus_score_method1","m1_strict"))) %>%
    rename_with(~ case_when(
      . == "mean_male_tpm"           ~ "m1_mean_male",
      . == "mean_female_tpm"         ~ "m1_mean_female",
      . == "mf_ratio"                ~ "m1_mf_ratio",
      . == "log2fc_mf"               ~ "m1_log2fc",
      . == "candidate_class"         ~ "m1_class",
      . == "male_only_flag"          ~ "m1_male_only",
      . == "replicated"              ~ "m1_replicated",
      . == "near_duplication_ratio"  ~ "m1_near_dup_ratio",
      . == "consensus_score_method1" ~ "m1_score",
      TRUE ~ .))
}

load_m2 <- function(path) {
  read_tsv(path, show_col_types=FALSE) %>%
    select(any_of(c("transcript_id","sex_link_class","m2_score",
                    "n_high_fst_snps","n_male_biased_het",
                    "n_male_only_hemizygous","mean_fst","concordant",
                    "m2_strict")))
}

load_m3 <- function(path) {
  read_tsv(path, show_col_types=FALSE) %>%
    select(any_of(c("transcript_id","tissue_tier","m3_score",
                    "mean_ab_male_tpm","mean_ab_female_tpm","log2fc_ab_mf",
                    "male_only_flag","absent_all_females","expressed_ag_or_te",
                    "m3_strict"))) %>%
    rename_with(~ case_when(
      . == "mean_ab_male_tpm"   ~ "m3_male_tpm",
      . == "mean_ab_female_tpm" ~ "m3_female_tpm",
      . == "log2fc_ab_mf"       ~ "m3_log2fc",
      . == "male_only_flag"     ~ "m3_male_only",
      . == "tissue_tier"        ~ "m3_tier",
      TRUE ~ .))
}

load_m4 <- function(path) {
  read_tsv(path, show_col_types=FALSE) %>%
    select(any_of(c("transcript_id","m4_ymer_count","m4_present_n_males",
                    "m4_absent_females","m4_fpr_percent","m4_score",
                    "candidate_class","m4_strict"))) %>%
    rename_with(~ if_else(. == "candidate_class", "m4_class", .))
}

safe_load <- function(path, loader, name) {
  if (file.exists(path) && file.size(path) > 0) {
    x <- loader(path)
    cat(sprintf("[INFO] %-4s: %d candidates\n", name, nrow(x)))
    x
  } else {
    cat(sprintf("[INFO] %-4s: not found\n", name))
    tibble(transcript_id=character())
  }
}

m1 <- safe_load(file.path(CANDIDATES_DIR,"method1_candidates.tsv"), load_m1, "M1")
m2 <- safe_load(file.path(CANDIDATES_DIR,"method2_candidates.tsv"), load_m2, "M2")
m3 <- safe_load(file.path(CANDIDATES_DIR,"method3_candidates.tsv"), load_m3, "M3")
m4 <- safe_load(file.path(CANDIDATES_DIR,"method4_candidates.tsv"), load_m4, "M4")

# 2. Transcript ID overlap report
cat("\n--- Transcript ID overlaps (M1/M2/M3) ---\n")
cat("M1 & M2:      ", length(intersect(m1$transcript_id, m2$transcript_id)), "\n")
cat("M1 & M3:      ", length(intersect(m1$transcript_id, m3$transcript_id)), "\n")
cat("M2 & M3:      ", length(intersect(m2$transcript_id, m3$transcript_id)), "\n")
cat("M1 & M2 & M3: ",
    length(Reduce(intersect, list(m1$transcript_id,
                                  m2$transcript_id,
                                  m3$transcript_id))), "\n")

# 3. Load genomic coordinates (EGII-3.2.1 CAJHJT)
coords_m123_path <- file.path(MAP_DIR, "mapping_coordinates.tsv")
coords_m4_path   <- file.path(MAP_DIR, "m4_contig_coordinates.tsv")

coords_m123 <- read_tsv(coords_m123_path, show_col_types=FALSE) %>%
  filter(!is.na(ccap_chr), ccap_chr != "*", mapq >= 20) %>%
  group_by(transcript_id) %>%
  slice_max(mapq, n=1, with_ties=FALSE) %>%
  ungroup()
cat("\n[INFO] M1/M2/M3 coordinates:", nrow(coords_m123), "mapped transcripts\n")

has_m4_coords <- file.exists(coords_m4_path) && file.size(coords_m4_path) > 0
if (has_m4_coords) {
  coords_m4 <- read_tsv(coords_m4_path,
                        col_names=c("ycontig_id","ccap_chr","ccap_start",
                                    "ccap_end","mapq"),
                        col_types=cols(ycontig_id=col_character(), .default=col_guess()),
                        show_col_types=FALSE) %>%
    # Contig IDs take the Ycontig_ prefix used in method4_candidates.tsv
    mutate(ycontig_id = if_else(grepl("^Ycontig_", ycontig_id),
                                ycontig_id, paste0("Ycontig_", ycontig_id))) %>%
    filter(!is.na(ccap_chr), ccap_chr != "*", mapq >= 20) %>%
    group_by(ycontig_id) %>%
    slice_max(mapq, n=1, with_ties=FALSE) %>%
    ungroup()
  cat("[INFO] M4 coordinates:", nrow(coords_m4), "Ycontigs mapped\n")
} else {
  coords_m4 <- tibble()
  cat("[INFO] M4 coordinates not available\n")
}

# 4. Genomic locus clustering for M1/M2/M3
#    Transcripts within OVERLAP_WINDOW bp on same chromosome = same locus
cat("\n--- Genomic locus clustering (window:", OVERLAP_WINDOW, "bp) ---\n")

m1_ids <- m1$transcript_id
m2_ids <- m2$transcript_id
m3_ids <- m3$transcript_id

# Transcripts passing each method's strict flag
m1_strict_ids <- if ("m1_strict" %in% names(m1)) m1$transcript_id[m1$m1_strict %in% TRUE] else character(0)
m2_strict_ids <- if ("m2_strict" %in% names(m2)) m2$transcript_id[m2$m2_strict %in% TRUE] else character(0)
m3_strict_ids <- if ("m3_strict" %in% names(m3)) m3$transcript_id[m3$m3_strict %in% TRUE] else character(0)
cat("[INFO] Strict candidates -- M1:", length(m1_strict_ids),
    " M2:", length(m2_strict_ids), " M3:", length(m3_strict_ids), "\n")

coords_tagged <- coords_m123 %>%
  filter(transcript_id %in% c(m1_ids, m2_ids, m3_ids)) %>%
  mutate(in_m1 = transcript_id %in% m1_ids,
         in_m2 = transcript_id %in% m2_ids,
         in_m3 = transcript_id %in% m3_ids,
         in_m1_strict = transcript_id %in% m1_strict_ids,
         in_m2_strict = transcript_id %in% m2_strict_ids,
         in_m3_strict = transcript_id %in% m3_strict_ids) %>%
  arrange(ccap_chr, ccap_start)

# Clustering is anchored on each locus's first transcript, so a locus spans at
# most OVERLAP_WINDOW bp
if (nrow(coords_tagged) > 0) {
  locus_id <- integer(nrow(coords_tagged))
  locus_id[1] <- 1L
  cur <- 1L
  anchor_chr   <- coords_tagged$ccap_chr[1]
  anchor_start <- coords_tagged$ccap_start[1]
  for (i in seq(2, nrow(coords_tagged))) {
    same_chr <- coords_tagged$ccap_chr[i] == anchor_chr
    close    <- same_chr &&
                  abs(coords_tagged$ccap_start[i] - anchor_start) <= OVERLAP_WINDOW
    if (close) {
      locus_id[i] <- cur
    } else {
      cur <- cur + 1L
      locus_id[i] <- cur
      anchor_chr   <- coords_tagged$ccap_chr[i]
      anchor_start <- coords_tagged$ccap_start[i]
    }
  }
  coords_tagged <- coords_tagged %>%
    mutate(locus_id = paste0(ccap_chr, ":", locus_id))
  
  cat("[INFO] Transcripts in loci:", nrow(coords_tagged), "\n")
  cat("[INFO] Unique loci:         ", n_distinct(coords_tagged$locus_id), "\n")
  
  # Per-locus method support
  locus_support <- coords_tagged %>%
    group_by(locus_id, ccap_chr) %>%
    summarise(
      locus_start    = min(ccap_start),
      locus_end      = max(ccap_start),
      has_m1_coord   = any(in_m1),
      has_m2_coord   = any(in_m2),
      has_m3_coord   = any(in_m3),
      has_m1_strict  = any(in_m1_strict),
      has_m2_strict  = any(in_m2_strict),
      has_m3_strict  = any(in_m3_strict),
      n_transcripts  = n_distinct(transcript_id),
      m1_transcripts = paste(unique(transcript_id[in_m1]), collapse=";"),
      m2_transcripts = paste(unique(transcript_id[in_m2]), collapse=";"),
      m3_transcripts = paste(unique(transcript_id[in_m3]), collapse=";"),
      m1_strict_transcripts = paste(unique(transcript_id[in_m1_strict]), collapse=";"),
      m2_strict_transcripts = paste(unique(transcript_id[in_m2_strict]), collapse=";"),
      m3_strict_transcripts = paste(unique(transcript_id[in_m3_strict]), collapse=";"),
      .groups="drop"
    ) %>%
    mutate(
      n_methods_coord = has_m1_coord + has_m2_coord + has_m3_coord,
      tier_coord = case_when(
        n_methods_coord == 3 ~ "Tier1",
        n_methods_coord == 2 ~ "Tier2",
        n_methods_coord == 1 ~ "Tier3",
        TRUE                 ~ "Background"
      ),
      # Strict tiers count only transcripts passing each method's strict flag
      n_methods_strict = has_m1_strict + has_m2_strict + has_m3_strict,
      tier_strict = case_when(
        n_methods_strict == 3 ~ "Tier1_strict",
        n_methods_strict == 2 ~ "Tier2_strict",
        n_methods_strict == 1 ~ "Tier3_strict",
        TRUE                  ~ "Background"
      )
    )

  cat("\n--- Locus tier summary (coordinate overlap, all candidates) ---\n")
  print(table(locus_support$tier_coord))
  cat("\n--- Locus tier summary (coordinate overlap, STRICT candidates only) ---\n")
  print(table(locus_support$tier_strict))

  # Add M4 coordinate support to loci (both loose and strict)
  if (nrow(coords_m4) > 0) {
    m4_strict_ids <- if ("m4_strict" %in% names(m4)) m4$transcript_id[m4$m4_strict %in% TRUE] else character(0)
    cat("[INFO] Strict candidates -- M4:", length(m4_strict_ids), "\n")

    m4_per_locus <- locus_support %>%
      select(locus_id, ccap_chr, locus_start, locus_end) %>%
      left_join(coords_m4 %>% rename(ccap_chr=ccap_chr), by="ccap_chr") %>%
      filter(ccap_start >= locus_start - OVERLAP_WINDOW,
             ccap_start <= locus_end   + OVERLAP_WINDOW) %>%
      mutate(ycontig_strict = ycontig_id %in% m4_strict_ids) %>%
      group_by(locus_id) %>%
      summarise(has_m4_coord   = TRUE,
                m4_ycontigs    = paste(unique(ycontig_id), collapse=";"),
                n_m4_ycontigs  = n_distinct(ycontig_id),
                has_m4_strict_coord = any(ycontig_strict),
                m4_strict_ycontigs  = paste(unique(ycontig_id[ycontig_strict]), collapse=";"),
                .groups="drop")

    locus_support <- locus_support %>%
      left_join(m4_per_locus, by="locus_id") %>%
      mutate(has_m4_coord  = replace_na(has_m4_coord, FALSE),
             n_m4_ycontigs = replace_na(n_m4_ycontigs, 0L),
             has_m4_strict_coord = replace_na(has_m4_strict_coord, FALSE))
  } else {
    locus_support <- locus_support %>%
      mutate(has_m4_coord=FALSE, m4_ycontigs=NA_character_, n_m4_ycontigs=0L,
             has_m4_strict_coord=FALSE, m4_strict_ycontigs=NA_character_)
  }

  write_tsv(locus_support, file.path(RESULTS_DIR,"genomic_loci_support.tsv"))

  # Strict candidates: loci with strict M1, M2 and M3 support. M4 is reported but
  # not required, because few loci have a mapped M4 contig.
  final_strict_loci <- locus_support %>%
    filter(n_methods_strict == 3)

  cat("\n--- Final strict candidates: loci with strict M1+M2+M3 support ---\n")
  cat("[INFO] Strict loci (M1+M2+M3, all strict):", nrow(final_strict_loci), "\n")
  cat("[INFO] ...of those, also M4-coordinate-supported (any):",
      sum(final_strict_loci$has_m4_coord), "\n")
  cat("[INFO] ...of those, also M4-strict-supported:",
      sum(final_strict_loci$has_m4_strict_coord), "\n")


} else {
  locus_support     <- tibble()
  coords_tagged     <- tibble()
  final_strict_loci <- tibble()
}

# 5. Build master transcript table
#    Support = transcript ID match OR coordinate locus overlap (union)
cat("\n--- Building master table ---\n")

all_txids <- bind_rows(
  m1 %>% select(transcript_id),
  m2 %>% select(transcript_id),
  m3 %>% select(transcript_id)
) %>% distinct()

master <- all_txids %>%
  left_join(m1, by="transcript_id") %>%
  left_join(m2, by="transcript_id") %>%
  left_join(m3, by="transcript_id") %>%
  mutate(
    has_m1_id = transcript_id %in% m1_ids,
    has_m2_id = transcript_id %in% m2_ids,
    has_m3_id = transcript_id %in% m3_ids
  )

# Add locus-level support
if (nrow(locus_support) > 0) {
  tx_to_locus <- coords_tagged %>%
    select(transcript_id, locus_id) %>%
    distinct()
  
  master <- master %>%
    left_join(tx_to_locus, by="transcript_id") %>%
    left_join(
      locus_support %>%
        select(locus_id, ccap_chr, locus_start, locus_end,
               has_m1_coord, has_m2_coord, has_m3_coord,
               has_m4_coord, m4_ycontigs, n_m4_ycontigs, tier_coord),
      by="locus_id") %>%
    mutate(across(c(has_m1_coord,has_m2_coord,has_m3_coord,has_m4_coord),
                  ~ replace_na(., FALSE)),
           n_m4_ycontigs = replace_na(n_m4_ycontigs, 0L))
} else {
  master <- master %>%
    mutate(locus_id=NA_character_, ccap_chr=NA_character_,
           locus_start=NA_integer_, locus_end=NA_integer_,
           has_m1_coord=FALSE, has_m2_coord=FALSE,
           has_m3_coord=FALSE, has_m4_coord=FALSE,
           m4_ycontigs=NA_character_, n_m4_ycontigs=0L,
           tier_coord=NA_character_)
}

# Union of ID and coordinate evidence
master <- master %>%
  mutate(
    has_m1 = has_m1_id | has_m1_coord,
    has_m2 = has_m2_id | has_m2_coord,
    has_m3 = has_m3_id | has_m3_coord,
    has_m4 = has_m4_coord,
    n_m123 = has_m1 + has_m2 + has_m3,
    
    tier = case_when(
      n_m123 == 3 ~ "Tier1",
      n_m123 == 2 ~ "Tier2",
      n_m123 == 1 ~ "Tier3",
      TRUE        ~ "Background"
    ),
    
    m1_evidence = case_when(
      has_m1_id & has_m1_coord ~ "ID+coord",
      has_m1_id                ~ "ID only",
      has_m1_coord             ~ "coord only",
      TRUE                     ~ "none"),
    m2_evidence = case_when(
      has_m2_id & has_m2_coord ~ "ID+coord",
      has_m2_id                ~ "ID only",
      has_m2_coord             ~ "coord only",
      TRUE                     ~ "none"),
    m3_evidence = case_when(
      has_m3_id & has_m3_coord ~ "ID+coord",
      has_m3_id                ~ "ID only",
      has_m3_coord             ~ "coord only",
      TRUE                     ~ "none"),
    
    methods_label = paste0(
      if_else(has_m1,"M1",""), if_else(has_m2,"M2",""),
      if_else(has_m3,"M3",""), if_else(has_m4,"+M4","")),
    
    # Each method contributes up to its maximum score (M1 4, M2 3, M3 2); M4 adds 2
    s1 = pmin(replace_na(as.numeric(m1_score), 0), 4),
    s2 = pmin(replace_na(as.numeric(m2_score), 0), 3),
    s3 = pmin(replace_na(as.numeric(m3_score), 0), 2),
    s4 = if_else(has_m4_coord, 2, 0),
    consensus_score = pmin(s1 + s2 + s3 + s4, 10)
  ) %>%
  select(-s1,-s2,-s3) %>%
  arrange(tier, desc(consensus_score), desc(coalesce(m1_mf_ratio,0)))

cat("\n--- Tier summary (ID + coordinate union) ---\n")
print(table(master$tier))

n_id_tier1 <- sum(master$has_m1_id & master$has_m2_id & master$has_m3_id)
n_all_tier1 <- sum(master$tier=="Tier1")
cat("\nTier1 by transcript ID only:    ", n_id_tier1, "\n")
cat("Tier1 by ID + coordinate union: ", n_all_tier1, "\n")
cat("Additional from coord overlap:  ", n_all_tier1 - n_id_tier1, "\n")
cat("Tier1 by ID + coordinate union + M4:  ", sum(master$methods_label == "M1M2M3+M4"), "\n")
# 6. BLAST annotation
cat("\n--- Adding BLAST annotation ---\n")

blast_path <- file.path(MAP_DIR, "blast_vs_ccap.tsv")
gene_lookup_path <- file.path(MAP_DIR, "protein_to_gene.tsv")

if (file.exists(blast_path) && file.size(blast_path) > 0) {
  blast <- read_tsv(blast_path,
                    col_names=c("transcript_id","protein_id","pident","length",
                                "qcovs","evalue","bitscore","blast_description"),
                    show_col_types=FALSE) %>%
    group_by(transcript_id) %>%
    slice_min(evalue, n=1, with_ties=FALSE) %>%
    ungroup()
  
  if (file.exists(gene_lookup_path) && file.size(gene_lookup_path) > 0) {
    gene_lookup <- read_tsv(gene_lookup_path,
                            col_names=c("protein_id","gene_symbol","gene_product"),
                            show_col_types=FALSE)
    blast <- blast %>% left_join(gene_lookup, by="protein_id")
  } else {
    blast <- blast %>%
      mutate(gene_symbol=NA_character_, gene_product=NA_character_)
  }
  
  master <- master %>%
    left_join(blast, by="transcript_id") %>%
    mutate(
      has_blast_hit  = !is.na(protein_id),
      maps_to_genome = !is.na(ccap_chr),
      gene_annotation = coalesce(gene_symbol, blast_description, "unknown"),
      # Whole-word matches in the gene symbol, product and BLAST description
      sex_det_flag = grepl(
        "\\b(doublesex(?!- and mab)|transformer|sex[- ]lethal|fruitless|intersex|male[- ]specific[- ]lethal|msl-?[1-3]|sxl|dsx|tra-?2?|fru)\\b",
        paste(gene_symbol, gene_product, blast_description),
        ignore.case=TRUE, perl=TRUE),
      # Homology to a named D. melanogaster Y gene. Fly Y chromosomes share little
      # gene content (Mahajan & Bachtrog 2017), so this is not used as a filter.
      y_gene_homology_hit = grepl(
        "\\b(kl-[235]|ORY|PPr-Y|CCY|PRY|FDY|CG41561)\\b",
        paste(gene_symbol, gene_product, blast_description),
        ignore.case=TRUE, perl=TRUE)
    )
  cat("[INFO] BLAST hits:", sum(master$has_blast_hit, na.rm=TRUE),
      "/", nrow(master), "\n")
} else {
  master <- master %>%
    mutate(has_blast_hit=FALSE, maps_to_genome=!is.na(ccap_chr),
           gene_annotation="unknown", blast_description=NA_character_,
           gene_symbol=NA_character_, gene_product=NA_character_,
           pident=NA_real_, qcovs=NA_real_, evalue=NA_real_,
           sex_det_flag=FALSE, y_gene_homology_hit=FALSE)
  cat("[INFO] No BLAST results found\n")
}

# 7. Write outputs
out_master <- file.path(RESULTS_DIR, "master_candidate_table.tsv")
write_tsv(master, out_master)
cat("\n[OK] Master table:", nrow(master), "rows ->", out_master, "\n")

master %>%
  filter(tier %in% c("Tier1","Tier2","Tier3")) %>%
  write_tsv(file.path(RESULTS_DIR,"tiered_shortlist.tsv"))

master %>%
  filter(tier=="Tier1") %>%
  select(transcript_id, tier, consensus_score, methods_label,
         m1_evidence, m2_evidence, m3_evidence,
         ccap_chr, locus_start, locus_end,
         m1_mf_ratio, m1_log2fc, m1_class,
         any_of(c("m2_score","sex_link_class","n_male_only_hemizygous","mean_fst")),
         m3_score, any_of(c("m3_tier","m3_male_tpm","m3_female_tpm")),
         has_m4, m4_ycontigs, n_m4_ycontigs,
         gene_symbol, gene_product, blast_description,
         pident, qcovs, evalue,
         sex_det_flag, y_gene_homology_hit) %>%
  arrange(desc(consensus_score)) %>%
  write_tsv(file.path(RESULTS_DIR,"tier1_final.tsv"))
cat("[OK] Tier1:", sum(master$tier=="Tier1"), "candidates\n")

master %>%
  filter(has_m4) %>%
  select(transcript_id, tier, consensus_score, methods_label,
         ccap_chr, locus_start, locus_end,
         m4_ycontigs, n_m4_ycontigs) %>%
  write_tsv(file.path(RESULTS_DIR,"m4_coordinate_overlap.tsv"))
cat("[OK] M4 overlap:", sum(master$has_m4, na.rm=TRUE), "transcripts\n")


master %>%
  filter(tier=="Tier1" & methods_label == "M1M2M3+M4") %>%
  select(transcript_id, tier, consensus_score, methods_label,
         m1_evidence, m2_evidence, m3_evidence,
         ccap_chr, locus_start, locus_end,
         m1_mf_ratio, m1_log2fc, m1_class,
         any_of(c("m2_score","sex_link_class","n_male_only_hemizygous","mean_fst")),
         m3_score, any_of(c("m3_tier","m3_male_tpm","m3_female_tpm")),
         has_m4, m4_ycontigs, n_m4_ycontigs,
         gene_symbol, gene_product, blast_description,
         pident, qcovs, evalue,
         sex_det_flag, y_gene_homology_hit) %>%
  arrange(desc(consensus_score)) %>%
  write_tsv(file.path(RESULTS_DIR,"tier1_final_with_m4_overlap.tsv"))
cat("[OK] Tier1:", sum(master$tier=="Tier1"& master$methods_label == "M1M2M3+M4"), "candidates\n")

# Strict candidates, one row per locus, annotated from its highest-scoring
# strict transcript
if (nrow(final_strict_loci) > 0) {
  strict_transcript_ids <- final_strict_loci %>%
    transmute(locus_id,
              tx = str_split(paste(m1_strict_transcripts, m2_strict_transcripts,
                                   m3_strict_transcripts, sep=";"), ";")) %>%
    tidyr::unnest(tx) %>%
    filter(tx != "") %>%
    distinct()

  representative_tx <- strict_transcript_ids %>%
    left_join(master %>% select(transcript_id, consensus_score),
              by=c("tx"="transcript_id")) %>%
    group_by(locus_id) %>%
    slice_max(coalesce(consensus_score, 0), n=1, with_ties=FALSE) %>%
    ungroup() %>%
    select(locus_id, representative_transcript_id = tx)

  final_candidates_strict <- final_strict_loci %>%
    left_join(representative_tx, by="locus_id") %>%
    left_join(
      master %>%
        select(transcript_id, consensus_score, methods_label,
               m1_mf_ratio, m1_log2fc, m1_class,
               any_of(c("m2_score","sex_link_class","n_male_only_hemizygous","mean_fst")),
               m3_score, any_of(c("m3_tier","m3_male_tpm","m3_female_tpm")),
               gene_symbol, gene_product, blast_description,
               pident, qcovs, evalue,
               sex_det_flag, y_gene_homology_hit),
      by=c("representative_transcript_id"="transcript_id")
    ) %>%
    select(locus_id, ccap_chr, locus_start, locus_end, n_transcripts,
           representative_transcript_id, consensus_score, methods_label,
           m1_strict_transcripts, m2_strict_transcripts, m3_strict_transcripts,
           has_m4_coord, m4_ycontigs, has_m4_strict_coord, m4_strict_ycontigs,
           m1_mf_ratio, m1_log2fc, m1_class,
           any_of(c("m2_score","sex_link_class","n_male_only_hemizygous","mean_fst")),
           m3_score, any_of(c("m3_tier","m3_male_tpm","m3_female_tpm")),
           gene_symbol, gene_product, blast_description,
           pident, qcovs, evalue,
           sex_det_flag, y_gene_homology_hit) %>%
    arrange(desc(consensus_score))
} else {
  final_candidates_strict <- tibble()
}
write_tsv(final_candidates_strict, file.path(RESULTS_DIR,"final_candidates_strict.tsv"))
cat("\n[OK] FINAL STRICT CANDIDATES (M1+M2+M3 strict; M4 reported, not required):",
    nrow(final_candidates_strict), "loci ->",
    file.path(RESULTS_DIR,"final_candidates_strict.tsv"), "\n")

# Novel Ycontigs with no M1/M2/M3 locus overlap
if (nrow(m4) > 0 && nrow(locus_support) > 0) {
  overlapping <- locus_support %>%
    filter(has_m4_coord) %>% pull(m4_ycontigs) %>%
    str_split(";") %>% unlist() %>% unique()
  m4_novel <- m4 %>%
    filter(grepl("^Ycontig_", transcript_id)) %>%
    mutate(overlaps_m123 = transcript_id %in% overlapping)
} else {
  m4_novel <- m4 %>%
    filter(grepl("^Ycontig_", transcript_id)) %>%
    mutate(overlaps_m123=FALSE)
}
write_tsv(m4_novel %>% filter(!overlaps_m123),
          file.path(RESULTS_DIR,"novel_ycontigs_m4only.tsv"))
cat("[OK] Novel M4 Ycontigs:", sum(!m4_novel$overlaps_m123), "\n")

# Annotation summary
cat("\n--- Annotation summary ---\n")
cat("Has BLAST hit:         ", sum(master$has_blast_hit,  na.rm=TRUE), "\n")
cat("Maps to EGII-3.2.1:    ", sum(master$maps_to_genome, na.rm=TRUE), "\n")
cat("Sex-determination gene:", sum(master$sex_det_flag,   na.rm=TRUE), "\n")
cat("Y-biology gene:        ", sum(master$y_gene_homology_hit, na.rm=TRUE), "\n")

# Overlap between the strict candidates of each method, and its figure.
# local() keeps this section's theme and helpers separate.
cat("\n[INFO] Final overlap analysis (strict-only)...\n")
local({
  shared_theme <- theme_bw(base_size=12) +
    theme(plot.title=element_text(face="bold", size=12),
          panel.grid.minor=element_blank())

  fmt <- function(x, digits=2) {
    if (length(x) == 0 || is.na(x)) return("NA")
    formatC(as.numeric(x), digits=digits, format="f")
  }

  # STEP 1: each method's own most robust candidates only
  cat("=== STEP 1: strict-only candidates per method ===\n")

  m1_strict <- read_tsv(file.path(CANDIDATES_DIR, "method1_candidates.tsv"), show_col_types=FALSE) %>%
    filter(m1_strict %in% TRUE) %>%
    transmute(id=transcript_id, m1_mf_ratio=mf_ratio, m1_class=candidate_class,
              m1_male_tpm=mean_male_tpm, m1_female_tpm=mean_female_tpm)
  cat("M1 (coverage) strict candidates:  ", nrow(m1_strict), "\n")

  m2_strict <- read_tsv(file.path(CANDIDATES_DIR, "method2_candidates.tsv"), show_col_types=FALSE) %>%
    filter(m2_strict %in% TRUE) %>%
    transmute(id=transcript_id, sex_link_class, mean_fst, n_high_fst_snps, n_snps_total)
  cat("M2 (SNP) strict candidates:       ", nrow(m2_strict), "\n")

  m3_strict <- read_tsv(file.path(CANDIDATES_DIR, "method3_candidates.tsv"), show_col_types=FALSE) %>%
    filter(m3_strict %in% TRUE) %>%
    transmute(id=transcript_id, m3_tier=tissue_tier,
              m3_male_tpm=mean_ab_male_tpm, m3_female_tpm=mean_ab_female_tpm)
  cat("M3 (expression) strict candidates:", nrow(m3_strict), "\n")

  m4_strict <- read_tsv(file.path(CANDIDATES_DIR, "method4_candidates.tsv"), show_col_types=FALSE) %>%
    filter(m4_strict %in% TRUE) %>%
    transmute(id=transcript_id, m4_ymer_count)
  cat("M4 (k-mer) strict candidates:     ", nrow(m4_strict), "\n")

  # STEP 2: overlap -- ID where the assembly is shared, coordinate
  #      where it isn't
  cat("\n=== STEP 2: overlap across strict sets ===\n")

  m1m2_by_id <- intersect(m1_strict$id, m2_strict$id)
  cat("M1 strict n M2 strict, same transcript ID (direct match):", length(m1m2_by_id), "\n")

  coords_txn <- read_tsv(file.path(MAP_DIR, "mapping_coordinates.tsv"), show_col_types=FALSE) %>%
    filter(!is.na(ccap_chr), ccap_chr != "*", mapq >= 20) %>%
    group_by(transcript_id) %>% slice_max(mapq, n=1, with_ties=FALSE) %>% ungroup()

  m4_coords_path <- file.path(MAP_DIR, "m4_contig_coordinates.tsv")
  coords_m4_step8 <- if (file.exists(m4_coords_path) && file.size(m4_coords_path) > 0) {
    read_tsv(m4_coords_path,
             col_names=c("ycontig_id","ccap_chr","ccap_start","ccap_end","mapq"),
             col_types=cols(ycontig_id=col_character(), .default=col_guess()),
             show_col_types=FALSE) %>%
      mutate(ycontig_id = if_else(grepl("^Ycontig_", ycontig_id), ycontig_id,
                                  paste0("Ycontig_", ycontig_id))) %>%
      filter(!is.na(ccap_chr), ccap_chr != "*", mapq >= 20) %>%
      group_by(ycontig_id) %>% slice_max(mapq, n=1, with_ties=FALSE) %>% ungroup()
  } else {
    tibble(ycontig_id=character(), ccap_chr=character(), ccap_start=numeric(), mapq=numeric())
  }

  strict_positions <- bind_rows(
    m1_strict %>% inner_join(coords_txn, by=c("id"="transcript_id")) %>%
      transmute(id, ccap_chr, ccap_start, ccap_end, method="M1"),
    m2_strict %>% inner_join(coords_txn, by=c("id"="transcript_id")) %>%
      transmute(id, ccap_chr, ccap_start, ccap_end, method="M2"),
    m3_strict %>% inner_join(coords_txn, by=c("id"="transcript_id")) %>%
      transmute(id, ccap_chr, ccap_start, ccap_end, method="M3"),
    m4_strict %>% inner_join(coords_m4_step8, by=c("id"="ycontig_id")) %>%
      transmute(id, ccap_chr, ccap_start, ccap_end, method="M4")
  ) %>% arrange(ccap_chr, ccap_start)

  cat("Strict transcripts/contigs with a genome position (all 4 methods):", nrow(strict_positions), "\n")

  # 1D interval clustering, anchored to the first position in each cluster
  # (not chained neighbour-to-neighbour), so a cluster can never grow past
  # OVERLAP_WINDOW bp from where it started.
  cluster_num <- integer(nrow(strict_positions))
  if (nrow(strict_positions) > 0) {
    cluster_num[1] <- 1L
    cur <- 1L
    anchor_chr <- strict_positions$ccap_chr[1]
    anchor_pos <- strict_positions$ccap_start[1]
    if (nrow(strict_positions) > 1) {
      for (i in seq(2, nrow(strict_positions))) {
        same_chr <- strict_positions$ccap_chr[i] == anchor_chr
        close <- same_chr && abs(strict_positions$ccap_start[i] - anchor_pos) <= OVERLAP_WINDOW
        if (close) {
          cluster_num[i] <- cur
        } else {
          cur <- cur + 1L
          cluster_num[i] <- cur
          anchor_chr <- strict_positions$ccap_chr[i]
          anchor_pos <- strict_positions$ccap_start[i]
        }
      }
    }
  }
  strict_positions <- strict_positions %>% mutate(cluster_id=paste0(ccap_chr, "_", cluster_num))

  clusters <- strict_positions %>%
    group_by(cluster_id, ccap_chr) %>%
    summarise(
      pos_start = min(ccap_start), pos_end = max(ccap_start),
      has_m1 = any(method=="M1"), has_m2 = any(method=="M2"),
      has_m3 = any(method=="M3"), has_m4 = any(method=="M4"),
      n_methods = has_m1 + has_m2 + has_m3 + has_m4,
      m1_ids = paste(unique(id[method=="M1"]), collapse=";"),
      m2_ids = paste(unique(id[method=="M2"]), collapse=";"),
      m3_ids = paste(unique(id[method=="M3"]), collapse=";"),
      m4_ids = paste(unique(id[method=="M4"]), collapse=";"),
      .groups="drop"
    )

  cat("Clusters with all of M1+M2+M3 (required minimum):",
      sum(clusters$has_m1 & clusters$has_m2 & clusters$has_m3), "\n")
  cat("...of those, also M4 (all 4 methods):",
      sum(clusters$has_m1 & clusters$has_m2 & clusters$has_m3 & clusters$has_m4), "\n")

  final_candidates <- clusters %>% filter(has_m1, has_m2, has_m3)

  # Annotation: best available BLAST hit for any M1/M2/M3 transcript involved
  # (M4's Ycontigs were never BLASTed -- they're k-mer assemblies, not
  # necessarily coding sequence).
  blast_step8 <- read_tsv(file.path(MAP_DIR, "blast_vs_ccap.tsv"),
                     col_names=c("transcript_id","protein_id","pident","length",
                                 "qcovs","evalue","bitscore","stitle"),
                     show_col_types=FALSE)

  annotate_row <- function(m1_ids, m2_ids, m3_ids) {
    ids <- c(str_split(m1_ids, ";")[[1]], str_split(m2_ids, ";")[[1]],
             str_split(m3_ids, ";")[[1]])
    ids <- ids[ids != "" & !is.na(ids)]
    hit <- blast_step8 %>% filter(transcript_id %in% ids) %>% slice_min(evalue, n=1, with_ties=FALSE)
    if (nrow(hit) == 0) {
      return(tibble(annotation="no BLAST annotation", blast_pident=NA_real_, blast_evalue=NA_real_))
    }
    tibble(annotation = str_remove(hit$stitle[1], "\\s*\\[.*") %>% str_trunc(42, "right"),
           blast_pident = hit$pident[1], blast_evalue = hit$evalue[1])
  }
  ann_step8 <- bind_rows(Map(annotate_row, final_candidates$m1_ids,
                              final_candidates$m2_ids, final_candidates$m3_ids))
  final_candidates <- bind_cols(final_candidates, ann_step8)

  write_tsv(final_candidates, file.path(RESULTS_DIR, "final_overlap_candidates.tsv"))
  n_final <- nrow(final_candidates)
  cat("\n[OK] Written:", file.path(RESULTS_DIR, "final_overlap_candidates.tsv"),
      "--", n_final, "candidate(s)\n")

  # STEP 3: plots
  cat("\n=== STEP 3: plots ===\n")

  # A: strict transcripts by the evidence level of their cluster
  category_levels <- c("1 method", "any 2 methods", "M1+M2+M3 (final candidate)")
  cluster_category <- clusters %>%
    transmute(cluster_id, category = case_when(
      has_m1 & has_m2 & has_m3 ~ "M1+M2+M3 (final candidate)",
      n_methods == 2           ~ "any 2 methods",
      n_methods == 1           ~ "1 method",
      TRUE                     ~ NA_character_
    ))

  funnel_df <- strict_positions %>%
    left_join(cluster_category, by="cluster_id") %>%
    filter(!is.na(category)) %>%
    count(category) %>%
    complete(category = category_levels, fill=list(n=0)) %>%
    mutate(category=factor(category, levels=category_levels))

  pA <- ggplot(funnel_df, aes(x=category, y=n, fill=category)) +
    geom_col(width=0.65) +
    geom_text(aes(label=comma(n)), hjust=-0.2, size=3.5) +
    coord_flip(clip="off") +
    scale_fill_manual(values=c("1 method"="#DDDDDD","any 2 methods"="#009E73",
                               "M1+M2+M3 (final candidate)"="#E69F00"), guide="none") +
    scale_y_log10(labels=comma, expand=expansion(mult=c(0, 0.3))) +
    labs(title="A  Strict transcripts by evidence level -- the final bar is the same transcripts shown in D",
         x=NULL, y="Strict transcripts/contigs (log scale)") +
    shared_theme + theme(legend.position="none")

  # B: evidence per candidate, one line per strict transcript
  ids_of <- function(x) {
    ids <- str_split(x, ";")[[1]]
    ids[ids != "" & !is.na(ids)]
  }

  method_lines <- function(ids_str, label, strict_df, fmt_fn, other_ids, other_labels) {
    ids <- ids_of(ids_str)
    if (length(ids) == 0) return(character(0))
    vapply(ids, function(tid) {
      r <- strict_df %>% filter(id==tid) %>% slice(1)
      line <- if (nrow(r) > 0) fmt_fn(tid, r) else sprintf("%s:  %s", label, tid)
      shared_in <- other_labels[mapply(function(s) tid %in% ids_of(s), other_ids)]
      if (length(shared_in) > 0) {
        line <- paste0(line, sprintf("  [also strict: %s]", paste(shared_in, collapse=", ")))
      }
      line
    }, character(1), USE.NAMES=FALSE)
  }

  build_lines <- function(row) {
    position <- sprintf("%s:%s-%s", row$ccap_chr, comma(row$pos_start), comma(row$pos_end))
    blast_stats <- if (!is.na(row$blast_pident)) {
      sprintf("  (%.0f%% identity, e=%.0e)", row$blast_pident, row$blast_evalue)
    } else ""
    header <- paste0(position, "  -  ", row$annotation, blast_stats)

    all_ids <- list(row$m1_ids, row$m2_ids, row$m3_ids, row$m4_ids)
    all_labels <- c("M1","M2","M3","M4")

    m1_lines <- method_lines(row$m1_ids, "M1 (coverage)", m1_strict,
      function(tid, r) sprintf("M1 (coverage):  %s,  M:F ratio = %s (male TPM = %s, female TPM = %s),  class = %s",
                                tid, fmt(r$m1_mf_ratio), fmt(r$m1_male_tpm), fmt(r$m1_female_tpm),
                                coalesce(r$m1_class, "NA")),
      all_ids[2:4], all_labels[2:4])

    m2_lines <- method_lines(row$m2_ids, "M2 (SNP)", m2_strict,
      function(tid, r) sprintf("M2 (SNP):  %s,  %s,  mean FST = %s (%s/%s high-FST SNPs)",
                                tid, coalesce(r$sex_link_class, "NA"), fmt(r$mean_fst),
                                r$n_high_fst_snps, r$n_snps_total),
      all_ids[c(1,3,4)], all_labels[c(1,3,4)])

    m3_lines <- method_lines(row$m3_ids, "M3 (expression)", m3_strict,
      function(tid, r) sprintf("M3 (expression):  %s,  tier = %s,  male TPM = %s,  female TPM = %s",
                                tid, coalesce(r$m3_tier, "NA"), fmt(r$m3_male_tpm), fmt(r$m3_female_tpm)),
      all_ids[c(1,2,4)], all_labels[c(1,2,4)])

    m4_lines <- method_lines(row$m4_ids, "M4 (k-mer)", m4_strict,
      function(tid, r) sprintf("M4 (k-mer):  %s,  ymer count = %s", tid, r$m4_ymer_count),
      all_ids[1:3], all_labels[1:3])

    lines <- c(m1_lines, m2_lines, m3_lines, m4_lines)
    tibble(text=c(header, lines), is_header=c(TRUE, rep(FALSE, length(lines))))
  }

  card_lines <- final_candidates %>%
    mutate(row_num=row_number()) %>%
    split(seq_len(nrow(.))) %>%
    lapply(function(d) build_lines(d) %>% mutate(row_num=d$row_num)) %>%
    bind_rows() %>%
    group_by(row_num) %>%
    mutate(line_in_row=row_number(), n_lines=n()) %>%
    ungroup()

  # Stack candidates by their line counts
  block_starts <- card_lines %>%
    distinct(row_num, n_lines) %>%
    arrange(row_num) %>%
    mutate(block_start = lag(cumsum(n_lines + 1), default=0))

  card_lines <- card_lines %>%
    left_join(block_starts %>% select(row_num, block_start), by="row_num") %>%
    mutate(y = -(block_start + line_in_row))

  n_lines_total <- nrow(card_lines)

  pB <- ggplot(card_lines, aes(x=0, y=y)) +
    geom_text(aes(label=text, fontface=if_else(is_header, "bold", "plain")),
              hjust=0, size=2.7, lineheight=1.2) +
    scale_x_continuous(limits=c(0, 1)) +
    scale_y_continuous(limits=c(min(card_lines$y) - 1, 0)) +
    labs(title=sprintf("B  Per-method evidence (%d candidate, strict M1+M2+M3)", n_final),
         x=NULL, y=NULL) +
    theme_void(base_size=12) +
    theme(plot.title=element_text(face="bold", size=12))

  # C: candidate position on its EGII-3.2.1 scaffold
  fai_path <- file.path(Sys.getenv("PROJECT_ROOT"),
                         "projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long.fa.fai")
  scaffold_lengths <- if (file.exists(fai_path)) {
    read_tsv(fai_path, col_names=c("ccap_chr","length","offset","linebases","linewidth"),
             show_col_types=FALSE) %>%
      select(ccap_chr, length)
  } else {
    cat("[WARNING] Scaffold length index not found at", fai_path, "\n")
    cat("          (Panel C will show a placeholder instead of the ideogram.)\n")
    tibble(ccap_chr=character(), length=numeric())
  }

  scaffold_context <- final_candidates %>%
    left_join(scaffold_lengths, by="ccap_chr") %>%
    mutate(mid=(pos_start + pos_end) / 2,
           scaffold_label=str_trunc(ccap_chr, 20, "right"))

  pC <- if (nrow(scaffold_lengths) > 0 && all(!is.na(scaffold_context$length))) {
    ggplot(scaffold_context) +
      geom_segment(aes(x=0, xend=length, y=scaffold_label, yend=scaffold_label),
                   linewidth=7, colour="grey85", lineend="round") +
      geom_point(aes(x=mid, y=scaffold_label), colour="#D55E00", size=4) +
      scale_x_continuous(labels=comma) +
      labs(title="C  Where this candidate sits on its scaffold",
           x="Position on scaffold (bp)", y=NULL) +
      shared_theme + theme(axis.text.y=element_text(face="bold"))
  } else {
    # Placeholder panel when the .fai is absent
    ggplot() +
      annotate("text", x=0, y=0, hjust=0.5, size=3.5, colour="grey40",
               label=paste0("C  Where this candidate sits on its scaffold\n\n",
                             "skipped: scaffold length index not found at\n", fai_path)) +
      theme_void()
  }

  # D: genomic span of each strict transcript; row height carries no meaning
  matrix_data <- strict_positions %>%
    semi_join(final_candidates, by="cluster_id") %>%
    left_join(final_candidates %>%
                transmute(cluster_id, pos_label=sprintf("%s:%s-%s", ccap_chr,
                                                          comma(pos_start), comma(pos_end))),
              by="cluster_id") %>%
    group_by(cluster_id) %>%
    arrange(ccap_start) %>%
    mutate(row=row_number()) %>%
    ungroup()

  pD <- ggplot(matrix_data, aes(x=ccap_start, xend=ccap_end, y=row, yend=row)) +
    geom_segment(linewidth=6, colour="#D55E00", lineend="round") +
    scale_x_continuous(labels=comma) +
    scale_y_continuous(breaks=NULL, expand=expansion(mult=0.3)) +
    facet_wrap(~pos_label, scales="free_x", ncol=1) +
    labs(title="D  The transcripts at this position, zoomed in -- overlapping spans",
         x="Genomic position (bp)", y=NULL) +
    shared_theme + theme(axis.text.y=element_blank(), axis.ticks.y=element_blank())

  # Panels A and B on the left, C and D on the right
  left_col  <- pA / pB + plot_layout(heights=c(1, 0.5 + 0.2*n_lines_total))
  right_col <- pC / pD + plot_layout(heights=c(0.6*n_final, 1 + 0.3*n_final))
  p_final <- (left_col | right_col) + plot_layout(widths=c(1.5, 1))

  fig_height <- 8 + 0.35*n_lines_total
  ggsave(file.path(PUB_DIR, "final_overlap_analysis.pdf"), p_final,
         width=17, height=fig_height)
  ggsave(file.path(PUB_DIR, "final_overlap_analysis.png"), p_final,
         width=17, height=fig_height, dpi=200)

  cat("[OK] Plot saved:", file.path(PUB_DIR, "final_overlap_analysis.png"), "\n")
})

cat("\n===========================================\n")
cat(" DONE\n")
cat("  Master table:            ", out_master, "\n")
cat("  Tier 1 final:            ",
    file.path(RESULTS_DIR,"tier1_final.tsv"), "\n")
cat("  Locus support:           ",
    file.path(RESULTS_DIR,"genomic_loci_support.tsv"), "\n")
cat("  M4 coord overlap:        ",
    file.path(RESULTS_DIR,"m4_coordinate_overlap.tsv"), "\n")
cat("  Novel M4 Ycontigs:       ",
    file.path(RESULTS_DIR,"novel_ycontigs_m4only.tsv"), "\n")
cat("  Final overlap candidates:",
    file.path(RESULTS_DIR,"final_overlap_candidates.tsv"), "\n")
cat("  Final overlap figure:    ",
    file.path(PUB_DIR,"final_overlap_analysis.png"), "\n")
cat("  (this is the authoritative answer to \"which candidates overlap all\n")
cat("  methods' own strict evidence\" -- everything else above is the broader,\n")
cat("  looser tiering that other pipeline stages consume)\n")
cat("===========================================\n")
