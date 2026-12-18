#!/bin/bash
set -euo pipefail

# Sets up the environments, downloads the genomes and submits the synteny stages.
# Needs 02_y_chromosome_pipeline run through 05_integration and
# 06_pseudochrom_enrichment. Usage: bash run_tephritid_synteny_pipeline.sh

cd "$(dirname "${BASH_SOURCE[0]}")"

# Read by the two inline steps below
export PROJECT_ROOT="/path/to/your/project"

echo "=== [1/3] Environment setup ==="
bash 02_scripts/00_setup_environments.sh

echo ""
echo "=== [2/3] Downloading tephritid + outgroup reference genomes ==="
bash 02_scripts/01_download_tephritid_genomes.sh

# SLURM needs these log directories to exist at submission time.
mkdir -p logs logs/slurm logs/slurm/04 logs/slurm/05 logs/slurm/06 logs/slurm/07 logs/slurm/08

echo ""
echo "=== [3/3] Submitting stages ==="
CCAP_JOB=$(sbatch --parsable 02_scripts/02_ccap_full_synteny_pipeline.slurm)
echo "  Ccap 3-genome synteny (main/supplementary/Tier-1 marker overlays): job $CCAP_JOB"

SYNTENY_JOB=$(sbatch --parsable 02_scripts/03_synteny_analysis.slurm)
echo "  Broader all-species synteny:                                      job $SYNTENY_JOB"

MULLER_JOB=$(sbatch --parsable --dependency="afterok:${CCAP_JOB}" 02_scripts/07_muller_elements/07_muller_elements.slurm)
echo "  Muller element assignment (after $CCAP_JOB):                      job $MULLER_JOB"

FAM18_COV_JOB=$(sbatch --parsable 02_scripts/04_fam18_validation/FAM18_tier1_candidate_validation.slurm)
echo "  FAM18 coverage validation:                                        job $FAM18_COV_JOB"

FAM18_POS_JOB=$(sbatch --parsable --dependency="afterok:${FAM18_COV_JOB}" 02_scripts/04_fam18_validation/fam18_read_positions.slurm)
echo "  FAM18 read positions (after $FAM18_COV_JOB):                      job $FAM18_POS_JOB"

DESCH_JOB=$(sbatch --parsable 02_scripts/06_deschepper_ideogram/deschepper_ideogram.slurm)
echo "  Deschepper ideogram:                                              job $DESCH_JOB"

MOY_JOB=$(sbatch --parsable --dependency="afterok:${CCAP_JOB}" 02_scripts/05_moy_self_align.sh)
echo "  MoY self-alignment (after $CCAP_JOB):                             job $MOY_JOB"

BUSCO_JOB=$(sbatch --parsable 02_scripts/08_BUSCO_Score/busco_score.slurm)
echo "  BUSCO completeness, all three genomes:                            job $BUSCO_JOB"

echo ""
echo "All jobs submitted. MULLER_JOB and MOY_JOB wait for CCAP_JOB, and"
echo "FAM18_POS_JOB waits for FAM18_COV_JOB; the others run in parallel."
echo ""
echo "Track progress:  squeue -u \$USER"
echo "Each stage's log is under logs/slurm/ (or logs/slurm/<NN>/ for FAM18,"
echo "Deschepper, Muller elements, MoY self-alignment, and BUSCO) in this"
echo "directory."
