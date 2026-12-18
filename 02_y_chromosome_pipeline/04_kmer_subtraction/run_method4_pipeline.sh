#!/bin/bash
set -euo pipefail

# Submits Method 4: k-mer counting, male-specific k-mer subtraction, contig
# assembly, per-contig scoring. Usage: bash run_method4_pipeline.sh

cd "$(dirname "${BASH_SOURCE[0]}")"

mkdir -p logs/slurm/{40,41,42,43}

echo "=== Submitting Method 4 pipeline ==="

JOB1=$(sbatch --parsable 00_scripts/40_jellyfish_count.slurm)
echo "  [1/4] Jellyfish k-mer counting (array, 27 samples): job $JOB1"

JOB2=$(sbatch --parsable --dependency=afterok:${JOB1} 00_scripts/41_ymer_subtraction.slurm)
echo "  [2/4] Y-mer subtraction:                            job $JOB2 (after $JOB1)"

JOB3=$(sbatch --parsable --dependency=afterok:${JOB2} 00_scripts/42_ymer_assembly.slurm)
echo "  [3/4] Y-mer contig assembly:                        job $JOB3 (after $JOB2)"

JOB4=$(sbatch --parsable --dependency=afterok:${JOB3} 00_scripts/43_ymer_candidates.slurm)
echo "  [4/4] Per-contig candidate scoring:                 job $JOB4 (after $JOB3)"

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
