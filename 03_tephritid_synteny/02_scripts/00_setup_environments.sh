#!/usr/bin/env bash

# Set this to the root directory where your project files live.
export PROJECT_ROOT="/path/to/your/project"

# 00_setup_environments.sh
# Creates the synteny and BUSCO environments and installs NGenomeSyn.
# Run on a login node.

set -euo pipefail
module load mamba 
module load python/anaconda/2023.07/3.11.4

echo "Creating tephritid_synteny_env..."
if ! mamba env list | grep -q "tephritid_synteny_env"; then
    mamba env create -f $PROJECT_ROOT/projects/00_environment/tephritid_synteny_env.yml
else
    echo "tephritid_synteny_env already exists, skipping creation"
fi

# NGenomeSyn - cloned into the environment's Applications directory
source activate  /path/to/your/envs/tephritid_synteny_env
module load python/anaconda/2023.07/3.11.4
mkdir -p $PROJECT_ROOT/Applications
cd $PROJECT_ROOT/Applications
if [[ ! -d NGenomeSyn ]]; then
    git clone https://github.com/hewm2008/NGenomeSyn.git
else
    echo "NGenomeSyn already cloned, skipping"
fi
chmod +x $PROJECT_ROOT/Applications/NGenomeSyn/bin/NGenomeSyn
export PATH=$PROJECT_ROOT/Applications/NGenomeSyn/bin:$PATH

echo "[OK] tephritid_synteny_env ready"

echo "Creating busco_env..."
if ! mamba env list | grep -q "busco_env"; then
    mamba env create -f $PROJECT_ROOT/projects/00_environment/busco_env.yml
else
    echo "busco_env already exists, skipping creation"
fi
echo "[OK] busco_env ready"

# SLURM needs these log directories to exist before sbatch is called.
SYNTENY_DIR="$PROJECT_ROOT/projects/03_tephritid_synteny"
mkdir -p "${SYNTENY_DIR}/logs" \
         "${SYNTENY_DIR}/logs/slurm" \
         "${SYNTENY_DIR}/logs/slurm/04" \
         "${SYNTENY_DIR}/logs/slurm/05" \
         "${SYNTENY_DIR}/logs/slurm/06" \
         "${SYNTENY_DIR}/logs/slurm/07" \
         "${SYNTENY_DIR}/logs/slurm/08"

echo ""
echo "Done. Environments: tephritid_synteny_env (most scripts), busco_env (08_BUSCO_Score)."
