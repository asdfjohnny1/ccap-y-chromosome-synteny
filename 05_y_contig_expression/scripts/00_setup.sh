#!/bin/bash
# Creates the output folders, checks the environment and fetches R-CQ v1.0.0.
# Run from the stage folder: bash scripts/00_setup.sh
set -euo pipefail
source 00_metadata/config.sh

mkdir -p logs/slurm "$WORK_DIR" "$RESULTS_DIR"

if [[ ! -d "$ENV" ]]; then
    echo "[ERROR] Environment not found. Create it with:" >&2
    echo "  mamba env create -p $ENV -f $REPO_DIR/00_environment/y_contig_expression_env.yml" >&2
    exit 1
fi

if [[ -z "$AUTHOR_CALLS" && ! ( -f "$RCQ_PL" && -s "$RCQ_PL" ) ]]; then
    git clone --depth 1 --branch v1.0.0 https://github.com/DimRallis/R-CQ.git "$(dirname "$RCQ_PL")"
fi
