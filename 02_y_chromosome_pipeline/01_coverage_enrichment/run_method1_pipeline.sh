#!/bin/bash
set -euo pipefail

# Submits Method 1 as dependent SLURM jobs: QC and trimming, female-only Trinity
# assembly, HISAT2 index and alignment, Salmon index and quantification, M:F
# scoring. Usage: bash run_method1_pipeline.sh

cd "$(dirname "${BASH_SOURCE[0]}")"

mkdir -p logs/slurm/{01,02,03,04,05}

echo "=== Submitting Method 1 pipeline ==="

JOB1=$(sbatch --parsable 00_scripts/01_qc_trim.slurm)
echo "  [1/7] QC/trim (array, 57 samples):        job $JOB1"

JOB2=$(sbatch --parsable --dependency=afterok:${JOB1} 00_scripts/02_assemble_female_ref.slurm)
echo "  [2/7] Trinity female-only assembly:       job $JOB2 (after $JOB1)"

JOB3=$(sbatch --parsable --dependency=afterok:${JOB2} 00_scripts/03a_hisat2_index.slurm)
echo "  [3/7] HISAT2 index:                       job $JOB3 (after $JOB2)"

JOB4=$(sbatch --parsable --dependency=afterok:${JOB3} 00_scripts/03b_align.slurm)
echo "  [4/7] HISAT2 align (array, 57 samples):   job $JOB4 (after $JOB3)"

JOB5=$(sbatch --parsable --dependency=afterok:${JOB2} 00_scripts/04a_salmon_index.slurm)
echo "  [5/7] Salmon index:                       job $JOB5 (after $JOB2)"

JOB6=$(sbatch --parsable --dependency=afterok:${JOB1}:${JOB5} 00_scripts/04_salmon_quant.slurm)
echo "  [6/7] Salmon quant (array, 57 samples):   job $JOB6 (after $JOB1, $JOB5)"

JOB7=$(sbatch --parsable --dependency=afterok:${JOB6} 00_scripts/05_mf_ratio_analysis.slurm)
echo "  [7/7] M:F ratio scoring (R):              job $JOB7 (after $JOB6)"

# Job IDs read by run_y_chromosome_pipeline.sh
cat > .job_ids <<EOF
ALIGN_JOB=$JOB4
FINAL_JOB=$JOB7
EOF

echo ""
echo "All stages submitted. Each stage starts only if the previous one"
echo "completes successfully (--dependency=afterok). If any stage fails,"
echo "everything after it is automatically cancelled rather than run on"
echo "incomplete input."
echo ""
echo "Track progress:  squeue -u \$USER"
echo "Check a stage's log under: logs/slurm/<NN>/"
