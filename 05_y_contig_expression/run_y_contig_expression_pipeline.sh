#!/bin/bash
set -euo pipefail

# Submits the stage as dependent SLURM jobs.
# Needs the nf-core/rnaseq STAR alignments and the settings in
# 00_metadata/config.sh. Usage: bash run_y_contig_expression_pipeline.sh

cd "$(dirname "${BASH_SOURCE[0]}")"
source 00_metadata/config.sh

require_file "$GENOME_FA" "EGII-3.2.1 genome"
require_file "$GENOME_GTF" "EGII-3.2.1 annotation"
require_file "$SAMPLE_SHEET" "sample sheet"

N_SAMPLES=0
while IFS=$'\t' read -r sample _; do
    [[ -z "$sample" || "$sample" == "sample_id" ]] && continue
    require_file "$BAM_DIR/${sample}${BAM_SUFFIX}" "nf-core/rnaseq"
    N_SAMPLES=$((N_SAMPLES + 1))
done < "$SAMPLE_SHEET"

bash scripts/00_setup.sh

SPLIT=$(sbatch --parsable scripts/01_split_contigs.slurm)
echo "Contig split and checks:  $SPLIT"

if [[ -n "$AUTHOR_CALLS" ]]; then
    CALLS=$(sbatch --parsable --dependency="afterok:$SPLIT" scripts/05_rcq_calls.slurm)
else
    DOWNLOAD=$(sbatch --parsable --dependency="afterok:$SPLIT" scripts/02_download_dna.slurm)
    INDEX=$(sbatch --parsable --dependency="afterok:$SPLIT" scripts/03_gsnap_index.slurm)
    ALIGN=$(sbatch --parsable --dependency="afterok:$DOWNLOAD:$INDEX" scripts/04_align_dna.slurm)
    CALLS=$(sbatch --parsable --dependency="afterok:$ALIGN" scripts/05_rcq_calls.slurm)
    echo "DNA download:             $DOWNLOAD"
    echo "GSNAP index:              $INDEX"
    echo "DNA alignment:            $ALIGN"
fi
echo "Contig calls and checks:  $CALLS"

INTERVALS=$(sbatch --parsable --dependency="afterok:$CALLS" scripts/06_intervals.slurm)
echo "Intervals:                $INTERVALS"

COUNT=$(sbatch --parsable --array="1-${N_SAMPLES}%10" --dependency="afterok:$INTERVALS" \
    scripts/07_count_rna.slurm)
echo "RNA counts ($N_SAMPLES libraries): $COUNT"

SUMMARY=$(sbatch --parsable --dependency="afterok:$COUNT" scripts/08_summarise.slurm)
echo "Summary and figures:      $SUMMARY"
