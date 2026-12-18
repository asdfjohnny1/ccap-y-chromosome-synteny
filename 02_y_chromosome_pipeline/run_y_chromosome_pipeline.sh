#!/bin/bash
set -euo pipefail

# Submits the four methods, integration and pseudo-chromosome enrichment as
# dependent SLURM jobs.
# Needs the RagTag output of 01_pseudo_chromosomes and
# 00_metadata/sample_sheet.tsv (01_coverage_enrichment/00_scripts/making_sample_sheet.sh).
# Usage: bash run_y_chromosome_pipeline.sh

cd "$(dirname "${BASH_SOURCE[0]}")"

export PROJECT_ROOT="/path/to/your/project"

echo "=== [0/6] Project setup ==="
bash 01_coverage_enrichment/00_scripts/00_setup_project.sh

echo ""
echo "=== [1/6] Submitting Method 1 (coverage/M:F ratio) ==="
(cd 01_coverage_enrichment && bash run_method1_pipeline.sh)
source 01_coverage_enrichment/.job_ids
M1_ALIGN_JOB="$ALIGN_JOB"
M1_FINAL_JOB="$FINAL_JOB"

echo ""
echo "=== [2/6] Submitting Method 3 (expression scatter) ==="
(cd 03_expression_scatter && bash run_method3_pipeline.sh)
source 03_expression_scatter/.job_ids
M3_FINAL_JOB="$FINAL_JOB"

echo ""
echo "=== [3/6] Submitting Method 4 (k-mer subtraction) ==="
(cd 04_kmer_subtraction && bash run_method4_pipeline.sh)
source 04_kmer_subtraction/.job_ids
M4_FINAL_JOB="$FINAL_JOB"

echo ""
echo "=== [4/6] Submitting Method 2 (SNP segregation) - waits on Method 1 alignment ==="
(cd 02_sexdetector_snp && DEPENDS_ON="${M1_ALIGN_JOB}" bash run_method2_pipeline.sh)
source 02_sexdetector_snp/.job_ids
M2_FINAL_JOB="$FINAL_JOB"

echo ""
echo "=== [5/6] Submitting integration - waits on all four methods ==="
INTEGRATE_JOB=$(cd 05_integration && mkdir -p logs/slurm/05 && sbatch --parsable \
    --dependency="afterok:${M1_FINAL_JOB}:${M2_FINAL_JOB}:${M3_FINAL_JOB}:${M4_FINAL_JOB}" \
    Final_y_integrate_and_annotate.slurm)
echo "  Integration:                job $INTEGRATE_JOB (after $M1_FINAL_JOB, $M2_FINAL_JOB, $M3_FINAL_JOB, $M4_FINAL_JOB)"

echo ""
echo "=== [6/6] Submitting pseudo-chromosome enrichment - waits on integration ==="
PSEUDOCHROM_JOB=$(cd 06_pseudochrom_enrichment && mkdir -p logs/slurm/06 && sbatch --parsable \
    --dependency="afterok:${INTEGRATE_JOB}" finding_y_chr_genes_pseudo_chromosomes.slurm)
echo "  Pseudo-chromosome enrichment: job $PSEUDOCHROM_JOB (after $INTEGRATE_JOB)"

echo ""
echo "All stages submitted. Nothing runs on incomplete input - every"
echo "dependency above is enforced by SLURM (--dependency=afterok), so a"
echo "failed stage automatically cancels whatever was waiting on it rather"
echo "than running on partial data."
echo ""
echo "Once this pipeline's integration job finishes, run"
echo "../03_tephritid_synteny/run_tephritid_synteny_pipeline.sh to submit FAM18"
echo "validation and the Deschepper ideogram, along with the rest of the"
echo "synteny pipeline (both need 06_pseudochrom_enrichment's known_Y_sequences.fasta,"
echo "so wait for this run to finish first)."
echo ""
echo "Track progress:  squeue -u \$USER"
echo "Each stage's log is under its own <stage>/logs/slurm/<NN>/ directory."
