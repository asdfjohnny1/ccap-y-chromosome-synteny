#!/bin/bash
#SBATCH --job-name=y_integrate
#SBATCH --output=logs/slurm/05/y_integrate_%j.out
#SBATCH --error=logs/slurm/05/y_integrate_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=7-00:00:00
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=your.email@institution.ac.uk  # set your email here
#SBATCH --partition=compute


# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# Final_y_integrate_and_annotate.slurm
# Maps Method 1-3 transcripts and Method 4 contigs to EGII-3.2.1, annotates the
# transcripts with blastx against the Ccap_2.1 proteins and runs y-integrate.R.
# Tier1 = M1, M2 and M3; Tier2 = any two; Tier3 = one. M4 is reported per locus.
# Inputs: final_candidates/method1-4_candidates.tsv, the female transcriptome, the
# Method 4 contigs, Ccap_2.1 proteins and GFF, and the EGII-3.2.1 FASTA.
# Output: 05_integration/results/


source "$PROJECT_ROOT/projects/02_y_chromosome_pipeline/00_metadata/master_config.sh"
module load mamba
module load python/anaconda/2023.07/3.11.4
module load ncbi-blast/2.16.0+
module load minimap2/2.29
module load samtools
module load R gcc
source activate "${ENV}"

set -euo pipefail

# Paths
WORK_DIR="$PROJECT_ROOT/projects/02_y_chromosome_pipeline"
PROJ_DIR="${WORK_DIR}"
CANDIDATES_DIR="${PROJ_DIR}/05_integration/final_candidates"
RESULTS_DIR="${PROJ_DIR}/05_integration/results"
MAP_DIR="${RESULTS_DIR}/ccap_mapping"
PUB_DIR="${RESULTS_DIR}/pub_plots"
CCAP_DIR="$PROJECT_ROOT/Genomes/Short_Read/short_read_ccap21"
EGII_FA="$PROJECT_ROOT/projects/01_pseudo_chromosomes/RagTag/target_genome/medfly_long.fa"

mkdir -p "${MAP_DIR}" "${PUB_DIR}" \
         "${WORK_DIR}/logs/slurm"

THREADS="${SLURM_CPUS_PER_TASK}"

# Inputs
FEMALE_TXOME="${PROJ_DIR}/01_coverage_enrichment/02_reference/female_transcriptome.fasta"
M4_CONTIGS="${PROJ_DIR}/04_kmer_subtraction/40_method4_kmers/assembly/ymer_contigs-3.fa"
CCAP_GENOME="${CCAP_DIR}/GCF_000347755.3_genomic.fna.gz"
CCAP_PROTEINS="${CCAP_DIR}/GCF_000347755.3_protein.faa.gz"
CCAP_GFF="${CCAP_DIR}/GCF_000347755.3_genomic.gff"

M1="${CANDIDATES_DIR}/method1_candidates.tsv"
M2="${CANDIDATES_DIR}/method2_candidates.tsv"
M3="${CANDIDATES_DIR}/method3_candidates.tsv"
M4="${CANDIDATES_DIR}/method4_candidates.tsv"

# Genomic coordinate overlap window (bp)
OVERLAP_WINDOW=10000

# Step 1: Extract all M1/M2/M3 transcript sequences
echo ""
echo "[$(date)] Step 1: Extracting M1/M2/M3 transcript sequences..."

ALL_IDS="${MAP_DIR}/all_m123_ids.txt"
ALL_FA="${MAP_DIR}/all_m123_transcripts.fasta"
FOUND_IDS="${MAP_DIR}/found_ids.txt"
MISSING_IDS="${MAP_DIR}/missing_ids.txt"
COMBINED_TXOME="${PROJ_DIR}/03_expression_scatter/30_method3_expression/assembly/combined_transcriptome.fasta"

if [[ -f "$ALL_FA" && -s "$ALL_FA" ]]; then
    echo "  [SKIP] all_m123_transcripts.fasta already exists ($(grep -c '^>' $ALL_FA) sequences)"
else

    # Get all unique transcript IDs - skip header and Ycontig_ entries
    awk -F'\t' 'NR>1 && $1 !~ /^Ycontig_/ && $1 != "transcript_id" {print $1}' \
        "$M1" "$M2" "$M3" 2>/dev/null \
        | sort -u > "$ALL_IDS"

    N_IDS=$(wc -l < "$ALL_IDS")
    echo "[INFO] Total unique M1/M2/M3 transcript IDs: ${N_IDS}"

    if [[ $N_IDS -eq 0 ]]; then
        echo "ERROR: No transcript IDs found in method files"
        exit 1
    fi

    # Index both transcriptomes
    samtools faidx "$FEMALE_TXOME"
    [[ -f "$COMBINED_TXOME" ]] && samtools faidx "$COMBINED_TXOME"

    # Extract sequences - try female first, then combined, log failures
    > "$ALL_FA"
    > "$FOUND_IDS"
    > "$MISSING_IDS"

    while read -r id; do
        if samtools faidx "$FEMALE_TXOME" "$id" >> "$ALL_FA" 2>/dev/null; then
            echo "$id" >> "$FOUND_IDS"
        elif [[ -f "$COMBINED_TXOME" ]] && \
             samtools faidx "$COMBINED_TXOME" "$id" >> "$ALL_FA" 2>/dev/null; then
            echo "$id" >> "$FOUND_IDS"
        else
            echo "$id" >> "$MISSING_IDS"
        fi
    done < "$ALL_IDS"

    echo "[OK] Extracted: $(grep -c '^>' $ALL_FA) sequences → ${ALL_FA}"
    echo "[OK] Found:     $(wc -l < $FOUND_IDS)"
    echo "[INFO] Missing: $(wc -l < $MISSING_IDS)"

fi

# Step 2: Map all M1/M2/M3 transcripts to EGII-3.2.1
#         Using EGII-3.2.1 (CAJHJT) - the long-read assembly
#         This gives CAJHJT scaffold coordinates for genomic overlap
echo ""
echo "[$(date)] Step 2: Mapping M1/M2/M3 transcripts to EGII-3.2.1..."

COORDS_M123="${MAP_DIR}/mapping_coordinates.tsv"

minimap2 \
    -a -x splice \
    -t "${THREADS}" \
    --secondary=no \
    "$EGII_FA" \
    "$ALL_FA" \
    2>"${MAP_DIR}/minimap2_m123.log" \
| samtools sort -@ 4 -o "${MAP_DIR}/all_m123_vs_egii.bam"

samtools index "${MAP_DIR}/all_m123_vs_egii.bam"

# Extract coordinates: transcript_id, scaffold, start, end, mapq
samtools view -F 4 "${MAP_DIR}/all_m123_vs_egii.bam" \
    | awk 'BEGIN{OFS="\t"; print "transcript_id\tccap_chr\tccap_start\tccap_end\tmapq"}
           {print $1, $3, $4, $4+length($10), $5}' \
    > "$COORDS_M123"

echo "[OK] M1/M2/M3 mappings: $(wc -l < $COORDS_M123) alignments"

# Step 3: Map M4 Ycontigs to EGII-3.2.1
echo ""
echo "[$(date)] Step 3: Mapping M4 Ycontigs to EGII-3.2.1..."

COORDS_M4="${MAP_DIR}/m4_contig_coordinates.tsv"

if [[ -f "$M4_CONTIGS" && $(grep -c '^>' "$M4_CONTIGS" 2>/dev/null || echo 0) -gt 0 ]]; then
    minimap2 \
        -a -x asm5 \
        -t "${THREADS}" \
        --secondary=no \
        "$EGII_FA" \
        "$M4_CONTIGS" \
        2>"${MAP_DIR}/minimap2_m4.log" \
    | samtools view -F 4 \
    | awk 'BEGIN{OFS="\t"}
           {print $1, $3, $4, $4+length($10), $5}' \
    > "$COORDS_M4"
    echo "[OK] M4 mappings: $(wc -l < $COORDS_M4) Ycontigs"
else
    echo "[INFO] M4 contigs not found at ${M4_CONTIGS} - skipping M4 coordinate mapping"
    touch "$COORDS_M4"
fi

# Step 4: BLASTx all M1/M2/M3 transcripts vs Ccap2.1 proteins
echo ""
echo "[$(date)] Step 4: BLASTx vs Ccap2.1 proteins..."

BLAST_DB="${MAP_DIR}/ccap_proteins"
BLAST_OUT="${MAP_DIR}/blast_vs_ccap.tsv"

if [[ ! -f "${BLAST_DB}.pin" ]]; then
    zcat "$CCAP_PROTEINS" > "${MAP_DIR}/ccap_proteins.faa"
    makeblastdb \
        -in "${MAP_DIR}/ccap_proteins.faa" \
        -dbtype prot \
        -out "$BLAST_DB" \
        2>&1 | tail -3
fi

blastx \
    -query          "$ALL_FA" \
    -db             "$BLAST_DB" \
    -out            "$BLAST_OUT" \
    -outfmt "6 qseqid sseqid pident length qcovs evalue bitscore stitle" \
    -evalue         1e-5 \
    -max_target_seqs 1 \
    -num_threads    "${THREADS}" \
    2>"${MAP_DIR}/blast.log"

echo "[OK] BLAST hits: $(wc -l < $BLAST_OUT)"

# Step 5: Parse GFF for protein → gene name lookup
echo ""
echo "[$(date)] Step 5: Parsing Ccap2.1 GFF for gene names..."

GENE_LOOKUP="${MAP_DIR}/protein_to_gene.tsv"

awk -F'\t' '$3=="CDS" {
    pid=""; gene=""; prod=""
    n=split($9, a, ";")
    for (i=1; i<=n; i++) {
        eq=index(a[i], "="); key=substr(a[i], 1, eq-1); val=substr(a[i], eq+1)
        if (key=="protein_id") pid=val
        else if (key=="gene") gene=val
        else if (key=="product") prod=val
    }
    if (pid != "" && prod != "") print pid "\t" gene "\t" prod
}' "$CCAP_GFF" | sort -u > "$GENE_LOOKUP"

echo "[OK] GFF lookup: $(wc -l < $GENE_LOOKUP) proteins"

# Step 6: R - integrate, tier, annotate, plot
echo ""
echo "[$(date)] Step 6: R integration, tiering, annotation and plots..."

export OVERLAP_WINDOW

export WORK_DIR="${WORK_DIR}"
Rscript "${PROJ_DIR}/05_integration/y-integrate.R"

echo ""
echo "[$(date)] DONE"
echo ""
echo "Key outputs in ${RESULTS_DIR}:"
echo "  master_candidate_table.tsv    - all transcripts"
echo "  tiered_shortlist.tsv          - Tier1/2/3"
echo "  tier1_final.tsv               - Tier1 with annotation"
echo "  genomic_loci_support.tsv      - per-locus method support"
echo "  m4_coordinate_overlap.tsv     - M4 k-mer overlap"
echo "  novel_ycontigs_m4only.tsv     - novel M4 Ycontigs"
echo "  final_candidates_strict.tsv   - strict M1+M2+M3 loci, M4 reported as corroboration"
echo "  final_overlap_candidates.tsv  - the authoritative strict ID/coordinate overlap answer"
echo "  pub_plots/final_overlap_analysis.png - its figure (A/B/C/D)"
echo "  pub_plots/                    - all figures"
