#!/usr/bin/env bash
# Collects the final figures of the tephritid synteny stage into final_plots/:
# the A4 synteny figures, the MoY dot plot and the synteny + MoY combined figures.
# Run locally after the HPC pipeline has written ccap_synteny/plots/ and
# chromosome_markers/MoY_self_align/*.paf.
# Usage: bash 02_scripts/11_final_plots.sh
set -euo pipefail

STAGE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPTS="${STAGE_DIR}/02_scripts"
SYNTENY_DIR="${STAGE_DIR}/ccap_synteny/plots"
MOY_DIR="${STAGE_DIR}/chromosome_markers/MoY_self_align"
OUT_DIR="${STAGE_DIR}/final_plots"
mkdir -p "$OUT_DIR"

for f in "${MOY_DIR}/moy_vs_egii.paf" "${MOY_DIR}/moy_vs_deschepper.paf"; do
  [[ -f "$f" && -s "$f" ]] || { echo "ERROR: missing $f (written by 05_moy_self_align.sh)" >&2; exit 1; }
done

Rscript "${SCRIPTS}/05_moy_dotplot.R" "$MOY_DIR"
for ext in pdf png; do cp "${MOY_DIR}/moy_alignment_dotplot.${ext}" "${OUT_DIR}/moy_dotplot.${ext}"; done

for variant in hypothesis neutral rallis; do
  for set in main tier1_candidates; do
    base="${SYNTENY_DIR}/ccap_three_genome_synteny_${set}_${variant}_a4"
    for ext in svg png pdf; do
      [[ -f "${base}.${ext}" && -s "${base}.${ext}" ]] || {
        echo "ERROR: missing ${base}.${ext} (written by 09_synteny_figure_layout.py)" >&2; exit 1; }
      cp "${base}.${ext}" "${OUT_DIR}/synteny_${set}_${variant}.${ext}"
    done
  done
  for layout in side stacked; do
    Rscript "${SCRIPTS}/12_synteny_moy_patchwork.R" \
      "${OUT_DIR}/synteny_main_${variant}.svg" "${OUT_DIR}/synteny_main_${variant}.png" \
      "$MOY_DIR" "${OUT_DIR}/synteny_moy_${variant}_${layout}" "$layout"
  done
done

echo "[OK] Final figures in ${OUT_DIR}"
