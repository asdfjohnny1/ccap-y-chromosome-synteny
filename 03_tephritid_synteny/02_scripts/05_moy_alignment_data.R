# MoY alignment table shared by the MoY dot plot and the synteny + MoY patchwork.
# load_moy_alignments(dir) reads moy_vs_egii.paf and moy_vs_deschepper.paf from
# dir and returns one row per alignment with genome, identity and a row label.
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr)
})

moy_genome_levels <- c("EGII-3.2.1", "Deschepper 2024")

# EGII scaffold CAJHJT010000023.1 carries the fused X/Y sequence and is shown
# as Cc_3 to match the Deschepper scaffold numbering.
egii_scaffold_labels <- c("CAJHJT010000023.1" = "Cc_3")

short_scaffold <- function(x) {
  ifelse(x %in% names(egii_scaffold_labels), egii_scaffold_labels[x],
         ifelse(str_detect(x, "^ScaffoldCc_"),
                paste0("Cc_", str_match(x, "^ScaffoldCc_(\\d+)")[, 2]),
                paste0("Scaffold ", as.integer(str_match(x, "^CAJHJT01(\\d+)\\.")[, 2]))))
}

read_paf <- function(path, genome_label) {
  if (!file.exists(path) || file.size(path) == 0) return(tibble())
  read_tsv(path,
           col_names = c("qname","qlen","qstart","qend","strand",
                         "tname","tlen","tstart","tend","nmatch","alen","mapq"),
           col_types = cols(.default = "c")) %>%
    mutate(across(c(qlen, qstart, qend, tlen, tstart, tend, nmatch, alen, mapq), as.integer),
           genome = genome_label)
}

load_moy_alignments <- function(dir) {
  paf <- bind_rows(
    read_paf(file.path(dir, "moy_vs_egii.paf"),       moy_genome_levels[1]),
    read_paf(file.path(dir, "moy_vs_deschepper.paf"), moy_genome_levels[2])
  )
  if (nrow(paf) == 0) stop("No MoY alignments found in ", dir, call. = FALSE)

  # Region names look like <genome>_<scaffold>:<start>-<end>_mapq<N>.
  region <- str_match(paf$tname, "^(?:Deschepper|EGII)_(.+):(\\d+)-(\\d+)_mapq(\\d+)$")
  paf <- paf %>%
    mutate(scaffold = region[, 2],
           mid_mb   = (as.numeric(region[, 3]) + as.numeric(region[, 4])) / 2e6,
           hit_mapq = as.integer(region[, 5]),
           identity = nmatch / alen * 100,
           genome   = factor(genome, levels = moy_genome_levels),
           row_label = sprintf("%s, %.1f Mb, MAPQ %d",
                               short_scaffold(scaffold), mid_mb, hit_mapq))

  row_order <- paf %>% distinct(genome, tname, row_label, scaffold, mid_mb) %>%
    arrange(genome, scaffold, mid_mb)
  paf %>% mutate(tname = factor(tname, levels = rev(row_order$tname)))
}
