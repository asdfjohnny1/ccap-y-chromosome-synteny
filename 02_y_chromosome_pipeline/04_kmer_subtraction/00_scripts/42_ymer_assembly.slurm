#!/bin/bash
#SBATCH --job-name=04_ymer_assembly
#SBATCH --output=logs/slurm/42/ymer_assembly_%j.out
#SBATCH --error=logs/slurm/42/ymer_assembly_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=150G
#SBATCH --time=7-00:00:00
#SBATCH --mail-user=your.email@institution.ac.uk
#SBATCH --mail-type=FAIL,END 
#SBATCH --partition=compute
# Assembles the Y-mers with ABySS, annotates the contigs with blastx and maps them
# to the female transcriptome.

source "$SLURM_SUBMIT_DIR/00_metadata/approach4_config.sh"
module load mamba 
module load python/anaconda/2023.07/3.11.4
source activate ${ENV}


set -euo pipefail


YMERS_FA="${KMER_DIR}/ymers/ymers.fa"
OUT_DIR="${KMER_DIR}/assembly"
mkdir -p "$OUT_DIR" "${KMER_DIR}/annotation"

if [[ ! -f "$YMERS_FA" ]]; then
    echo "ERROR: Y-mer FASTA not found at $YMERS_FA"
    echo "       Run 41_ymer_subtraction.slurm first."
    exit 1
fi

YMER_COUNT=$(grep -c "^>" "$YMERS_FA" || echo 0)
echo "[$(date)] Y-mers to assemble: $YMER_COUNT"

# ABySS assembly
# ABySS assembles the Y-mer k-mers into longer contigs.
# Use the same k as jellyfish counting.
echo "[$(date)] Running ABySS assembly..."
# c, e and E are off: the input is filtered k-mers, not reads
abyss-pe \
    k="${KMER_K}" \
    name="${OUT_DIR}/ymer_contigs" \
    j="${ABYSS_CPU}" \
    c=0 \
    e=0 \
    E=0 \
    se="$YMERS_FA" \
    2>&1 | tee "${OUT_DIR}/abyss.log"

CONTIGS_FA="${OUT_DIR}/ymer_contigs-unitigs.fa"

# Try alternate ABySS output names
if [[ ! -f "$CONTIGS_FA" ]]; then
    CONTIGS_FA=$(find "$OUT_DIR" -name "*.fa" -o -name "*.fasta" 2>/dev/null | head -1 || true)
fi

if [[ -z "$CONTIGS_FA" || ! -f "$CONTIGS_FA" ]]; then
    echo "ERROR: ABySS assembly output not found. Check ${OUT_DIR}/abyss.log"
    exit 1
fi

echo "[OK] ABySS contigs: $CONTIGS_FA"

# Contig stats
echo "[$(date)] Contig stats..."
N_CONTIGS=$(grep -c "^>" "$CONTIGS_FA" || echo 0)
echo "  Total contigs: $N_CONTIGS"

# Simple N50 via awk
awk '/^>/{if(seq) print length(seq); seq=""} !/^>/{seq=seq$0} END{if(seq) print length(seq)}' \
    "$CONTIGS_FA" \
| sort -rn \
| awk '{sum+=$1; lens[NR]=$1; total+=1}
       END{
           half=sum/2; running=0;
           for(i=1;i<=total;i++){running+=lens[i]; if(running>=half){print "N50="lens[i]; break}}
           print "Total_bp="sum"\nN_contigs="total
       }' \
> "${OUT_DIR}/contig_stats.txt"
cat "${OUT_DIR}/contig_stats.txt"

# BLAST annotation
# Annotate contigs against UniProt SwissProt (or your local nr/custom DB)
echo ""
echo "[$(date)] Running BLAST annotation..."

if [[ -d "$(dirname $BLAST_DB)" ]]; then
    blastx \
        -query   "$CONTIGS_FA" \
        -db      "$BLAST_DB" \
        -out     "${KMER_DIR}/annotation/blast_results.tsv" \
        -outfmt  "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore stitle" \
        -evalue  1e-5 \
        -max_target_seqs 1 \
        -num_threads "${ABYSS_CPU}" \
        2>&1 | tee "${KMER_DIR}/annotation/blast.log"

    echo "[OK] BLAST results: ${KMER_DIR}/annotation/blast_results.tsv"
else
    echo "WARNING: BLAST database not found at $BLAST_DB"
    echo "         Set BLAST_DB in approach4_config.sh, then run BLAST manually:"
    echo "         blastx -query $CONTIGS_FA -db /your/db -out blast_results.tsv -outfmt 6 -evalue 1e-5"
    touch "${KMER_DIR}/annotation/blast_results.tsv"   # empty placeholder
fi

# Map contigs back to reference (if available)
echo ""
echo "[$(date)] Mapping contigs to reference transcriptome..."

REF_TXOME="${PROJECT_DIR}/01_coverage_enrichment/02_reference/female_transcriptome.fasta"   # Approach 1 reference

if [[ -f "$REF_TXOME" ]]; then
    # Minimap2 (handles short assembled contigs well)
    if command -v minimap2 &>/dev/null; then
        minimap2 \
            -a \
            -x asm5 \
            "$REF_TXOME" \
            "$CONTIGS_FA" \
        | samtools sort -o "${OUT_DIR}/contigs_vs_ref.bam"
        samtools index "${OUT_DIR}/contigs_vs_ref.bam"
        samtools flagstat "${OUT_DIR}/contigs_vs_ref.bam" \
            > "${OUT_DIR}/contigs_vs_ref_flagstat.txt"
        cat "${OUT_DIR}/contigs_vs_ref_flagstat.txt"
        echo "[OK] Mapping: ${OUT_DIR}/contigs_vs_ref.bam"
    else
        echo "WARNING: minimap2 not found - skipping contig mapping"
        echo "         Install minimap2 for reference mapping"
    fi
else
    echo "INFO: Female transcriptome not found at $REF_TXOME - skipping contig mapping"
    echo "      (This is expected if Approach 1 hasn't been run yet)"
fi

echo "[$(date)] DONE: Y-mer assembly and annotation complete"
