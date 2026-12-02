#!/usr/bin/env bash
# Regenerate all self-contained figure pipelines from bundled source/intermediate data.
# Set RUN_ENRICHR=false for fully offline execution of Figures 1 & 6.
# Optional raw-data overrides: KALLISTO_DIR, GENCODE_FASTA, FLOW_DATA_DIR, FIGS3_RAW_CROPS_DIR.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_ROOT"

echo "============================================================"
echo "TSC_HCC_Paper — Reproducibility Suite"
echo "============================================================"

for fig in \
  figure1_rnaseq \
  figure2_phosphoproteomics \
  figure3_akt_flcn_tfe3 \
  figure4_tfe3_necessity_hcc \
  figure5_caragc_hcc \
  figure6_human_hcc \
  figure7_gpnmb_cart \
  figureS1_chromatin \
  figureS2_ilid_optogenetics \
  figureS3_ihc_pathology \
  figureS4_human_survival
do
  echo
  echo ">>> Running ${fig} <<<"
  (cd "$REPO_ROOT/$fig" && bash ./run.sh)
done

echo
echo "============================================================"
echo "All 11 figure pipelines completed successfully."
echo "============================================================"
