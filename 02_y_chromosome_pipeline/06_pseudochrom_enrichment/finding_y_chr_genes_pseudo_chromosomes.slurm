#!/bin/bash
#SBATCH --job-name=map_ragtag
#SBATCH --output=logs/slurm/06/map_ragtag_%j.out
#SBATCH --error=logs/slurm/06/map_ragtag_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=06:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk  # set your email here
#SBATCH --partition=compute


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# Maps known C. capitata Y-linked sequences and the strict candidates to the RagTag
# scaffolds and EGII-3.2.1, classifies the scaffolds and draws a two-panel
# ideogram. Writes known_Y_sequences.fasta.

source "$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/master_config.sh"
module load mamba
module load python/anaconda/2023.07/3.11.4
module load minimap2/2.29
source activate ${ENV}
set -euo pipefail

WORK_DIR="$PROJECT_ROOT/projects/02_y_chromosome_pipeline"
PROJ_DIR="${WORK_DIR}"
RAGTAG_DIR="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag"
OUT_DIR="${WORK_DIR}/results/tier1_candidate_speudochromosome"
mkdir -p "$OUT_DIR"

SHORTLIST="${PROJ_DIR}/05_integration/results/tiered_shortlist.tsv"
STRICT_TSV="${PROJ_DIR}/05_integration/results/final_candidates_strict.tsv"
FEMALE_TXOME="${PROJ_DIR}/01_coverage_enrichment/02_reference/female_transcriptome.fasta"
TIER1_FA="${OUT_DIR}/tier1_candidates.fasta"
KNOWN_Y_FA="${OUT_DIR}/known_Y_sequences.fasta"
PSEUDO_TABLE="${RAGTAG_DIR}/final_results/all_scaffolds/target_scaffold_pseudochromosome_assignments.tsv"

# RagTag references; B_oleae_Y and B_dorsalis_T2T carry an assembled Y
SPECIES=(B_dorsalis C_capitata C_quilicii Z_cucurbitae B_oleae_Y B_dorsalis_T2T)

# Step 1: Download known Y sequences
echo "[$(date)] Step 1: Known Y sequences..."

if [[ ! -f "$KNOWN_Y_FA" || $(grep -c "^>" "$KNOWN_Y_FA" 2>/dev/null || echo 0) -eq 0 ]]; then
    curl "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=MK330842,AF071418,AF154063,AF115330,AF116531&rettype=fasta&retmode=text" \
        > "$KNOWN_Y_FA"
    echo "[OK] Downloaded $(grep -c '^>' $KNOWN_Y_FA) known Y sequences"
else
    echo "[OK] Known Y sequences already exist"
fi

python3 - << 'PYEOF'
import os
import re
known_y_names = {
    "MK330842": "MoY_maleness_on_Y",
    "AF071418": "Y_repeat_AF071418",
    "AF154063": "Y_repeat_AF154063",
    "AF115330": "Y_repeat_AF115330",
    "AF116531": "Y_repeat_AF116531"
}
fa = os.path.join(os.environ["PROJECT_ROOT"], "projects/02_y_chromosome_pipeline/results/tier1_candidate_speudochromosome/known_Y_sequences.fasta")
out = []
with open(fa) as f:
    for line in f:
        if line.startswith(">"):
            acc = re.search(r'>(\S+)', line).group(1).split('.')[0]
            out.append(f">{known_y_names.get(acc, acc)}\n")
        else:
            out.append(line)
with open(fa, "w") as f:
    f.writelines(out)
print("Renamed known Y sequences")
PYEOF

# Step 2: Build Tier 1 FASTA
# One representative transcript per strict candidate locus
echo ""
echo "[$(date)] Step 2: Tier 1 (strict) candidate FASTA..."

if [[ ! -f "$TIER1_FA" || $(grep -c "^>" "$TIER1_FA" 2>/dev/null || echo 0) -eq 0 ]]; then
    samtools faidx "$FEMALE_TXOME"

    REP_COL=$(head -1 "$STRICT_TSV" | tr '\t' '\n' | grep -n "^representative_transcript_id$" | cut -d: -f1)
    if [[ -z "$REP_COL" ]]; then
        echo "ERROR: representative_transcript_id column not found in ${STRICT_TSV}"
        exit 1
    fi
    tail -n +2 "$STRICT_TSV" | cut -f"$REP_COL" | sort -u > "${OUT_DIR}/tier1_ids.txt"
    N=$(wc -l < "${OUT_DIR}/tier1_ids.txt")
    echo "[INFO] Strict candidate IDs: $N"
    while read -r id; do
        samtools faidx "$FEMALE_TXOME" "$id" 2>/dev/null || true
    done < "${OUT_DIR}/tier1_ids.txt" > "$TIER1_FA"
    echo "[OK] Tier 1 FASTA: $(grep -c '^>' $TIER1_FA) sequences"
else
    echo "[OK] Tier 1 FASTA already exists"
fi

# Step 3: Map to all six RagTag FASTAs
echo ""
echo "[$(date)] Step 3: Mapping to the RagTag references..."

for SP in "${SPECIES[@]}"; do
    FASTA="${RAGTAG_DIR}/ragtag_runs/all_scaffolds/${SP}/ragtag.scaffold.fasta"
    SP_OUT="${OUT_DIR}/${SP}"
    mkdir -p "$SP_OUT"

    echo ""
    echo "  --- $SP ---"

    if [[ ! -f "$FASTA" ]]; then
        echo "  WARNING: FASTA not found for $SP - skipping"
        continue
    fi

    # Known Y sequences - asm5 allows up to 5% divergence
    echo "  Mapping known Y sequences..."
    minimap2 -a -x asm5 -t 8 --secondary=no "$FASTA" "$KNOWN_Y_FA" \
        2>"${SP_OUT}/knownY_minimap2.log" \
        > "${SP_OUT}/knownY_vs_${SP}.sam" || true

    if [[ -s "${SP_OUT}/knownY_vs_${SP}.sam" ]]; then
        samtools sort -@ 4 -o "${SP_OUT}/knownY_vs_${SP}.bam" \
            "${SP_OUT}/knownY_vs_${SP}.sam"
        samtools index "${SP_OUT}/knownY_vs_${SP}.bam"
        rm -f "${SP_OUT}/knownY_vs_${SP}.sam"
        samtools view -F 4 "${SP_OUT}/knownY_vs_${SP}.bam" \
            | awk -v sp="$SP" \
              'BEGIN{OFS="\t"}
               {strand=and($2,16)?"-":"+";
                print $1,$3,$4,$4+length($10),$5,strand,sp}' \
            > "${SP_OUT}/knownY_coords.tsv"
        echo "  Known Y hits: $(wc -l < ${SP_OUT}/knownY_coords.tsv)"
    else
        echo "  WARNING: no output for known Y vs $SP - check ${SP_OUT}/knownY_minimap2.log"
        touch "${SP_OUT}/knownY_coords.tsv"
    fi

    # Tier 1 candidates - splice mode for transcript-to-genome mapping
    echo "  Mapping Tier 1 candidates..."
    minimap2 -a -x splice -t 8 "$FASTA" "$TIER1_FA" \
        2>"${SP_OUT}/tier1_minimap2.log" \
        > "${SP_OUT}/tier1_vs_${SP}.sam" || true

    if [[ -s "${SP_OUT}/tier1_vs_${SP}.sam" ]]; then
        samtools sort -@ 4 -o "${SP_OUT}/tier1_vs_${SP}.bam" \
            "${SP_OUT}/tier1_vs_${SP}.sam"
        samtools index "${SP_OUT}/tier1_vs_${SP}.bam"
        rm -f "${SP_OUT}/tier1_vs_${SP}.sam"
        samtools view -F 4 "${SP_OUT}/tier1_vs_${SP}.bam" \
            | awk -v sp="$SP" \
              'BEGIN{OFS="\t"}
               {strand=and($2,16)?"-":"+";
                print $1,$3,$4,$4+length($10),$5,strand,sp}' \
            > "${SP_OUT}/tier1_coords.tsv"
        echo "  Tier 1 hits: $(wc -l < ${SP_OUT}/tier1_coords.tsv)"
    else
        echo "  WARNING: no output for Tier 1 vs $SP - check ${SP_OUT}/tier1_minimap2.log"
        touch "${SP_OUT}/tier1_coords.tsv"
    fi

done

# Step 4: Map Tier 1 and known Y directly to EGII-3.2.1
# Positions in CAJHJT scaffold coordinates match pseudochromosome bar lengths.
echo ""
echo "[$(date)] Step 4: Mapping to EGII-3.2.1 target genome..."

MEDFLY_FA="${RAGTAG_DIR}/target_genome/medfly_long.fa"
[[ ! -f "${MEDFLY_FA}.fai" ]] && samtools faidx "$MEDFLY_FA"

TIER1_MEDFLY="${OUT_DIR}/tier1_vs_medfly.tsv"
if [[ ! -f "$TIER1_MEDFLY" || ! -s "$TIER1_MEDFLY" ]]; then
    echo "  Mapping Tier 1 candidates to EGII-3.2.1..."
    minimap2 -a -x splice -t 8 "$MEDFLY_FA" "$TIER1_FA" \
        2>"${OUT_DIR}/tier1_medfly_minimap2.log" \
    | samtools view -F 4 \
    | awk 'BEGIN{OFS="\t"}{print $1,$3,$4,$4+length($10),$5}' \
    > "$TIER1_MEDFLY"
    echo "  Tier 1 medfly hits: $(wc -l < $TIER1_MEDFLY)"
else
    echo "  Tier 1 medfly mapping already exists"
fi

KNOWN_Y_MEDFLY="${OUT_DIR}/knownY_vs_medfly.tsv"
if [[ ! -f "$KNOWN_Y_MEDFLY" || ! -s "$KNOWN_Y_MEDFLY" ]]; then
    echo "  Mapping known Y sequences to EGII-3.2.1..."
    minimap2 -a -x asm5 -t 8 "$MEDFLY_FA" "$KNOWN_Y_FA" \
        2>"${OUT_DIR}/knownY_medfly_minimap2.log" \
    | samtools view -F 4 \
    | awk 'BEGIN{OFS="\t"}{print $1,$3,$4,$4+length($10),$5}' \
    > "$KNOWN_Y_MEDFLY"
    echo "  Known Y medfly hits: $(wc -l < $KNOWN_Y_MEDFLY)"
else
    echo "  Known Y medfly mapping already exists"
fi

# Step 5: R analysis and ideogram
echo ""
echo "[$(date)] Step 5: R analysis and ideogram..."

Rscript - << 'REOF'
#!/usr/bin/env Rscript
# Two-panel ideogram: inferred pseudochromosomes and unplaced EGII-3.2.1 scaffolds

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2)
  library(readr); library(stringr); library(patchwork)
})

WORK_DIR   <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/02_y_chromosome_pipeline")
PROJ_DIR   <- WORK_DIR
OUT_DIR    <- file.path(WORK_DIR, "results/tier1_candidate_speudochromosome")
RAGTAG_DIR <- file.path(Sys.getenv("PROJECT_ROOT"), "projects/01_pseudo_chromosomes/RagTag")
RES_DIR    <- file.path(PROJ_DIR, "05_integration/results")

species <- c("B_dorsalis","C_capitata","C_quilicii","Z_cucurbitae",
             "B_oleae_Y","B_dorsalis_T2T")

# Colours (Okabe-Ito)
OI_features <- c(
  Tier1    = "#E69F00",
  Tier2    = "#0072B2",
  Tier3    = "#009E73",
  MoY      = "#D55E00",
  Y_repeat = "#CC79A7"
)

shared_theme <- theme_bw(base_size=12) +
  theme(plot.title=element_text(face="bold", size=12),
        panel.grid.minor=element_blank(),
        panel.grid.major.y=element_blank())

# 1. EGII-3.2.1 scaffold lengths
fai_medfly <- read_tsv(
  file.path(RAGTAG_DIR, "target_genome/medfly_long.fa.fai"),
  col_names=c("scaffold","length","offset","bases","bytes"),
  show_col_types=FALSE) %>%
  select(scaffold, length) %>%
  rename(CAJHJT_scaffold=scaffold)

fai <- read_tsv(
  file.path(RAGTAG_DIR,
            "ragtag_runs/all_scaffolds/B_dorsalis/ragtag.scaffold.fasta.fai"),
  col_names=c("scaffold","length","offset","bases","bytes"),
  show_col_types=FALSE) %>%
  select(scaffold, length) %>%
  mutate(scaffold_clean=str_remove(scaffold,"_RagTag$"))

# 2. Scaffold classification
pseudo_table <- read_tsv(
  file.path(RAGTAG_DIR,
            "final_results/all_scaffolds/target_scaffold_pseudochromosome_assignments.tsv"),
  show_col_types=FALSE)

classify_scaffold <- function(scaffold, assignment) {
  if (is.na(assignment)) return("unplaced")
  if (grepl(scaffold, assignment, fixed=TRUE)) return("unplaced")
  return("assigned")
}

pseudo_cols <- intersect(paste0(species,"_pseudochromosome"), colnames(pseudo_table))
n_species_total <- length(pseudo_cols)

scaffold_class <- pseudo_table %>% rename(CAJHJT_scaffold=target_scaffold)
for (sp_col in pseudo_cols) {
  sp_name <- str_remove(sp_col,"_pseudochromosome")
  scaffold_class <- scaffold_class %>%
    mutate(!!paste0("class_",sp_name) := mapply(classify_scaffold,
                                                CAJHJT_scaffold,
                                                .data[[sp_col]]))
}

class_cols <- paste0("class_", str_remove(pseudo_cols,"_pseudochromosome"))
scaffold_class <- scaffold_class %>%
  mutate(
    n_species_unplaced = rowSums(across(all_of(class_cols), ~.=="unplaced")),
    scaffold_evidence = case_when(
      n_species_unplaced == n_species_total ~
        paste0("Unplaced in all ",n_species_total," species (strongest Y evidence)"),
      n_species_unplaced >= n_species_total-1 ~
        paste0("Unplaced in ",n_species_unplaced," species"),
      n_species_unplaced >= 3 ~
        paste0("Unplaced in ",n_species_unplaced," species"),
      n_species_unplaced >= 1 ~
        paste0("Unplaced in ",n_species_unplaced," species"),
      TRUE ~ "Assigned autosomal in all species"
    )
  ) %>%
  select(CAJHJT_scaffold, n_species_unplaced, scaffold_evidence)

write_tsv(scaffold_class,
          file.path(OUT_DIR,"scaffold_classification_all_species.tsv"))

# 3. Consensus pseudochromosome lookup
consensus_lookup <- read_tsv(
  file.path(RAGTAG_DIR,
            "final_results/all_scaffolds/cooccurrence_patterns/target_scaffold_inferred_pseudochromosomes.tsv"),
  show_col_types=FALSE) %>%
  filter(!is.na(inferred_pseudochromosome)) %>%
  select(CAJHJT_scaffold=target_scaffold, inferred_pseudochromosome)

pseudo_order <- consensus_lookup %>%
  distinct(inferred_pseudochromosome) %>%
  arrange(inferred_pseudochromosome) %>%
  mutate(chrom_order=row_number())

consensus_lookup <- consensus_lookup %>%
  left_join(pseudo_order, by="inferred_pseudochromosome")

placed_cajhjt <- consensus_lookup %>% pull(CAJHJT_scaffold)

# 4. Unplaced CAJHJT scaffolds (Panel B)
cajhjt_scaffolds <- fai_medfly %>%
  filter(grepl("^CAJHJT", CAJHJT_scaffold),
         !CAJHJT_scaffold %in% placed_cajhjt) %>%
  left_join(scaffold_class, by="CAJHJT_scaffold") %>%
  mutate(display_label=CAJHJT_scaffold) %>%
  arrange(desc(n_species_unplaced), desc(length)) %>%
  mutate(y_pos=row_number())

# 5. Load tiered shortlist - new tier system
# Strict tiers per locus, one row per strict transcript
shortlist <- read_tsv(file.path(RES_DIR,"genomic_loci_support.tsv"),
                      show_col_types=FALSE) %>%
  filter(tier_strict %in% c("Tier1_strict","Tier2_strict","Tier3_strict")) %>%
  mutate(
    tier = dplyr::recode(tier_strict, Tier1_strict="Tier1", Tier2_strict="Tier2",
                  Tier3_strict="Tier3"),
    methods_label = paste0(
      if_else(has_m1_strict,"M1",""), if_else(has_m2_strict,"M2",""),
      if_else(has_m3_strict,"M3",""), if_else(has_m4_strict_coord,"+M4","")),
    transcript_id = strsplit(paste(m1_strict_transcripts, m2_strict_transcripts,
                                    m3_strict_transcripts, sep=";"), ";")) %>%
  unnest(transcript_id) %>%
  filter(transcript_id != "") %>%
  distinct(transcript_id, .keep_all=TRUE) %>%
  select(transcript_id, tier, methods_label)

cat("[INFO] Tier1:", sum(shortlist$tier=="Tier1"), "\n")
cat("[INFO] Tier2:", sum(shortlist$tier=="Tier2"), "\n")
cat("[INFO] Tier3:", sum(shortlist$tier=="Tier3"), "\n")

# 6. Load genomic positions from medfly mapping
tier1_medfly_path <- file.path(OUT_DIR,"tier1_vs_medfly.tsv")
known_y_path      <- file.path(OUT_DIR,"knownY_vs_medfly.tsv")

if (file.exists(tier1_medfly_path) && file.size(tier1_medfly_path) > 0) {
  tier1_medfly <- read_table(tier1_medfly_path,
                             col_names=c("feature","CAJHJT_scaffold","start","end","mapq"),
                             show_col_types=FALSE) %>%
    filter(mapq >= 20) %>%
    mutate(midpoint=(start+end)/2)
} else {
  tier1_medfly <- tibble()
}

if (file.exists(known_y_path) && file.size(known_y_path) > 0) {
  known_y_medfly <- read_table(known_y_path,
                               col_names=c("feature","CAJHJT_scaffold","start","end","mapq"),
                               show_col_types=FALSE) %>%
    filter(mapq >= 20) %>%
    mutate(midpoint=(start+end)/2,
           seq_type=if_else(grepl("MoY",feature),"MoY","Y_repeat"))
} else {
  known_y_medfly <- tibble()
}

# 7. Build Panel A pseudochromosome sizes
consensus_df <- read_tsv(
  file.path(RAGTAG_DIR,
            "final_results/all_scaffolds/cooccurrence_patterns/target_scaffold_inferred_pseudochromosomes.tsv"),
  show_col_types=FALSE)

bd_assign <- read_tsv(
  file.path(RAGTAG_DIR,
            "final_results/all_scaffolds/target_scaffold_pseudochromosome_assignments.tsv"),
  show_col_types=FALSE)

x_scaffolds <- bd_assign %>%
  filter(grepl("NC_064308", B_dorsalis_pseudochromosome)) %>%
  pull(target_scaffold)

x_pseudochr <- consensus_df %>%
  filter(target_scaffold %in% x_scaffolds, !is.na(inferred_pseudochromosome)) %>%
  count(inferred_pseudochromosome) %>% slice_max(n,n=1) %>%
  pull(inferred_pseudochromosome)

pseudo_sizes <- consensus_df %>%
  filter(!is.na(inferred_pseudochromosome)) %>%
  rename(CAJHJT_scaffold=target_scaffold) %>%
  left_join(fai_medfly, by="CAJHJT_scaffold") %>%
  group_by(inferred_pseudochromosome) %>%
  summarise(total_length=sum(length,na.rm=TRUE), n_scaffolds=n(), .groups="drop") %>%
  arrange(inferred_pseudochromosome) %>%
  mutate(chrom_order=row_number(),
         chr_label=if_else(inferred_pseudochromosome==x_pseudochr,
                           "Pseudo_chrX", inferred_pseudochromosome))

y_len <- fai_medfly %>% filter(CAJHJT_scaffold=="CAJHJT010000009.1") %>% pull(length)
pseudo_sizes <- pseudo_sizes %>%
  bind_rows(tibble(inferred_pseudochromosome="pseudo_Y", total_length=y_len,
                   n_scaffolds=1, chrom_order=max(pseudo_sizes$chrom_order)+1,
                   chr_label="Pseudo_chrY")) %>%
  arrange(chrom_order)

# Scaffold to pseudochromosome lookup for ticks
scaf_to_pseudo <- consensus_df %>%
  filter(!is.na(inferred_pseudochromosome)) %>%
  rename(CAJHJT_scaffold=target_scaffold) %>%
  left_join(pseudo_sizes %>% select(inferred_pseudochromosome, chr_label, chrom_order),
            by="inferred_pseudochromosome") %>%
  select(CAJHJT_scaffold, chr_label, chrom_order) %>%
  bind_rows(tibble(CAJHJT_scaffold="CAJHJT010000009.1",
                   chr_label="Pseudo_chrY",
                   chrom_order=max(pseudo_sizes$chrom_order)))

# 8. Build tick data for Panel A
#    Colour by tier (Tier1/Tier2/Tier3) not by method combination
if (nrow(tier1_medfly) > 0) {
  tier_named <- tier1_medfly %>%
    left_join(shortlist, by=c("feature"="transcript_id")) %>%
    filter(!is.na(tier)) %>%
    left_join(scaf_to_pseudo, by="CAJHJT_scaffold") %>%
    filter(!is.na(chr_label)) %>%
    group_by(feature, chr_label, chrom_order, tier) %>%
    summarise(midpoint=mean(midpoint), .groups="drop")
  
  tier_unplaced <- tier1_medfly %>%
    left_join(shortlist, by=c("feature"="transcript_id")) %>%
    filter(!is.na(tier)) %>%
    inner_join(cajhjt_scaffolds %>%
                 select(CAJHJT_scaffold, y_pos, scaffold_evidence),
               by="CAJHJT_scaffold") %>%
    group_by(feature, CAJHJT_scaffold, y_pos, tier, scaffold_evidence) %>%
    summarise(midpoint=mean(midpoint), .groups="drop")
} else {
  tier_named   <- tibble()
  tier_unplaced <- tibble()
}

if (nrow(known_y_medfly) > 0) {
  known_y_named <- known_y_medfly %>%
    left_join(scaf_to_pseudo, by="CAJHJT_scaffold") %>%
    filter(!is.na(chr_label)) %>%
    group_by(feature, chr_label, chrom_order, seq_type) %>%
    summarise(midpoint=mean(midpoint), .groups="drop")
  
  known_y_unplaced <- known_y_medfly %>%
    inner_join(cajhjt_scaffolds %>%
                 select(CAJHJT_scaffold, y_pos, scaffold_evidence),
               by="CAJHJT_scaffold") %>%
    group_by(feature, CAJHJT_scaffold, y_pos, seq_type, scaffold_evidence) %>%
    summarise(midpoint=mean(midpoint), .groups="drop")
} else {
  known_y_named   <- tibble()
  known_y_unplaced <- tibble()
}

cat("[INFO] Tier ticks on pseudochromosomes:", nrow(tier_named), "\n")
cat("[INFO] Tier ticks on unplaced scaffolds:", nrow(tier_unplaced), "\n")
cat("[INFO] Known Y on pseudochromosomes:", nrow(known_y_named), "\n")
cat("[INFO] Known Y on unplaced scaffolds:", nrow(known_y_unplaced), "\n")

# PANEL A: Pseudochromosomes
n_auto <- sum(!grepl("X|Y", pseudo_sizes$chr_label))
chr_colours <- c(
  setNames(rep("#AAAAAA", n_auto),
           pseudo_sizes$chr_label[!grepl("X|Y", pseudo_sizes$chr_label)]),
  "Pseudo_chrX"="#56B4E9",
  "Pseudo_chrY"="#E69F00")

p_named <- ggplot() +
  geom_rect(data=pseudo_sizes,
            aes(xmin=0, xmax=total_length/1e6,
                ymin=chrom_order-0.4, ymax=chrom_order+0.4, fill=chr_label),
            color="grey30", linewidth=0.4) +
  scale_fill_manual(values=chr_colours, guide="none") +
  {if (nrow(known_y_named) > 0)
    geom_segment(data=known_y_named,
                 aes(x=midpoint/1e6, xend=midpoint/1e6,
                     y=chrom_order-0.4, yend=chrom_order+0.4, color=seq_type),
                 linewidth=2, alpha=0.95)} +
  {if (nrow(tier_named) > 0)
    geom_segment(data=tier_named,
                 aes(x=midpoint/1e6, xend=midpoint/1e6,
                     y=chrom_order-0.4, yend=chrom_order+0.4, color=tier),
                 linewidth=1.2, alpha=0.85)} +
  scale_color_manual(values=OI_features, name="Feature") +
  scale_y_continuous(breaks=pseudo_sizes$chrom_order,
                     labels=pseudo_sizes$chr_label,
                     expand=expansion(add=0.6)) +
  labs(title=paste0("A  Consensus pseudochromosomes (", n_species_total,
                    " tephritid references, EGII-3.2.1 scaffold lengths)"),
       x="Position (Mb)", y=NULL) +
  shared_theme +
  theme(axis.text.y=element_text(size=11, face="bold"), legend.position="right")

# PANEL B: Unplaced CAJHJT scaffolds
colour_palette <- c(
  "#D55E00","#E69F00","#F0E442","#DDDDDD","#EEEEEE","#F5F5F5","#CCCCCC")
names(colour_palette) <- c(
  paste0("Unplaced in all ",n_species_total," species (strongest Y evidence)"),
  paste0("Unplaced in ",n_species_total-1," species"),
  paste0("Unplaced in ",n_species_total-2," species"),
  paste0("Unplaced in ",n_species_total-3," species"),
  paste0("Unplaced in ",n_species_total-4," species"),
  "Unplaced in 1 species",
  "Assigned autosomal in all species")
plot_colours <- colour_palette[names(colour_palette) %in%
                                 unique(cajhjt_scaffolds$scaffold_evidence)]

p_unplaced <- ggplot() +
  geom_rect(data=cajhjt_scaffolds,
            aes(xmin=0, xmax=length/1e3,
                ymin=y_pos-0.35, ymax=y_pos+0.35, fill=scaffold_evidence),
            color="grey40", linewidth=0.3) +
  scale_fill_manual(values=plot_colours,
                    name=paste0("Synteny support\n(",n_species_total," references)")) +
  {if (nrow(known_y_unplaced) > 0)
    geom_segment(data=known_y_unplaced,
                 aes(x=midpoint/1e3, xend=midpoint/1e3,
                     y=y_pos-0.35, yend=y_pos+0.35, color=seq_type),
                 linewidth=2, alpha=0.95)} +
  {if (nrow(tier_unplaced) > 0)
    geom_segment(data=tier_unplaced,
                 aes(x=midpoint/1e3, xend=midpoint/1e3,
                     y=y_pos-0.35, yend=y_pos+0.35, color=tier),
                 linewidth=1.5, alpha=0.9)} +
  scale_color_manual(values=OI_features, name="Feature") +
  scale_y_continuous(breaks=cajhjt_scaffolds$y_pos,
                     labels=cajhjt_scaffolds$display_label,
                     expand=expansion(add=0.5)) +
  labs(title="B  Unplaced CAJHJT scaffolds - Y-chromosome candidates",
       x="Position (kb)", y=NULL) +
  shared_theme +
  theme(axis.text.y=element_text(size=7, colour="grey30"), legend.position="right")

# Highlight Y-linked scaffold
y_candidate <- cajhjt_scaffolds %>% filter(CAJHJT_scaffold=="CAJHJT010000009.1")
if (nrow(y_candidate) > 0) {
  p_unplaced <- p_unplaced +
    geom_rect(data=y_candidate,
              aes(xmin=0, xmax=length/1e3, ymin=y_pos-0.35, ymax=y_pos+0.35),
              fill=NA, color="#D55E00", linewidth=1.2) +
    annotate("text",
             x=max(cajhjt_scaffolds$length)/1e3 * 0.5,
             y=y_candidate$y_pos + 0.6,
             label="Y-linked (B. dorsalis T2T, confidence 1.0)",
             size=2.8, color="#D55E00", fontface="bold", hjust=0)
}

# Combine and save
p_combined <- p_named / p_unplaced +
  plot_layout(heights=c(1,2), guides="collect") &
  theme(legend.position="right")

ggsave(file.path(OUT_DIR,"ideogram_two_panel.pdf"),
       p_combined, width=14, height=14, limitsize=FALSE)
ggsave(file.path(OUT_DIR,"ideogram_two_panel.png"),
       p_combined, width=14, height=14, dpi=180, limitsize=FALSE)

cat("\n[OK] Ideogram saved to", OUT_DIR, "\n")

REOF

echo "[$(date)] DONE"
echo "Key outputs in ${OUT_DIR}:"
echo "  scaffold_classification_all_species.tsv - scaffold synteny across references"
echo "  ideogram_two_panel.pdf/png              - two-panel ideogram"
