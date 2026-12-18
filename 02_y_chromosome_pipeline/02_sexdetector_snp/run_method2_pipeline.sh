#!/bin/bash
set -euo pipefail

# Submits Method 2: haplotype calling, joint genotyping, FST and heterozygosity
# scans, sex-linkage scoring.
# Needs the Method 1 female transcriptome. Set DEPENDS_ON to colon-separated
# job IDs to queue behind the jobs that produce its inputs.
# Usage: bash run_method2_pipeline.sh

cd "$(dirname "${BASH_SOURCE[0]}")"
source "00_metadata/approach2_config.sh"

DEPENDS_ON="${DEPENDS_ON:-}"
DEP_ARGS=()
if [[ -n "$DEPENDS_ON" ]]; then
    DEP_ARGS=(--dependency="afterok:${DEPENDS_ON}")
elif [[ ! -s "$FEMALE_REF" ]]; then
    echo "ERROR: Female transcriptome not found: $FEMALE_REF" >&2
    echo "Run the Method 1 pipeline first. Not submitting anything." >&2
    exit 1
fi

mkdir -p logs/slurm/{20,21,22,23}

echo "=== Submitting Method 2 pipeline ==="

JOB1=$(sbatch --parsable "${DEP_ARGS[@]}" 00_scripts/20_gatk_haplotypecaller.slurm)
echo "  [1/4] GATK haplotype calling (array, 9 samples): job $JOB1"

JOB2=$(sbatch --parsable --dependency=afterok:${JOB1} 00_scripts/21_gatk_joint_genotype.slurm)
echo "  [2/4] GATK joint genotyping:                      job $JOB2 (after $JOB1)"

JOB3=$(sbatch --parsable --dependency=afterok:${JOB2} 00_scripts/22_fst_heterozygosity.slurm)
echo "  [3/4] FST + heterozygosity scan:                  job $JOB3 (after $JOB2)"

JOB4=$(sbatch --parsable --dependency=afterok:${JOB3} 00_scripts/23_snp_sexlink_analysis.slurm)
echo "  [4/4] Sex-linkage scoring (R):                    job $JOB4 (after $JOB3)"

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
