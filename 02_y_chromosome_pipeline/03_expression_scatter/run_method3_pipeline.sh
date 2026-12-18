#!/bin/bash
set -euo pipefail

# Submits Method 3: combined Trinity assembly, Salmon index, quantification,
# candidate calling. Usage: bash run_method3_pipeline.sh

cd "$(dirname "${BASH_SOURCE[0]}")"

mkdir -p logs/slurm/{30,30b,31}

echo "=== Submitting Method 3 pipeline ==="

JOB1=$(sbatch --parsable 00_scripts/30a_trinity_combined.slurm)
echo "  [1/4] Trinity combined-sample assembly:    job $JOB1"

JOB2=$(sbatch --parsable --dependency=afterok:${JOB1} 00_scripts/30a2_samlon_indexing.slurm)
echo "  [2/4] Salmon index:                        job $JOB2 (after $JOB1)"

JOB3=$(sbatch --parsable --dependency=afterok:${JOB2} 00_scripts/30b_salmon_quant.slurm)
echo "  [3/4] Salmon quant (array, 57 samples):    job $JOB3 (after $JOB2)"

JOB4=$(sbatch --parsable --dependency=afterok:${JOB3} 00_scripts/31_expression_candidates.slurm)
echo "  [4/4] Expression candidate scoring (R):    job $JOB4 (after $JOB3)"

# Job ID read by run_y_chromosome_pipeline.sh
cat > .job_ids <<EOF
FINAL_JOB=$JOB4
EOF

echo ""
echo "All stages submitted. Each stage starts only if the previous one"
echo "completes successfully (--dependency=afterok). If any stage fails,"
echo "everything after it is automatically cancelled rather than run on"
echo "incomplete input."
echo ""
echo "Track progress:  squeue -u \$USER"
echo "Check a stage's log under: logs/slurm/<NN>/"
