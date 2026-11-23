#!/usr/bin/env bash
# Regenerate all self-contained figure pipelines from bundled source/intermediate data.
# Set RUN_ENRICHR=false for fully offline execution of Figures 1 & 6.
# Figure 2 (requires GENCODE vM36 FASTA) and Figure S2 (MATLAB) are skipped unless
# their optional prerequisites are present.
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$REPO_ROOT"

echo "============================================================"
echo "TSC_HCC_Paper — Reproducibility Suite"
echo "============================================================"

for fig in \
  figure1_rnaseq \
  figure3_akt_flcn_tfe3 \
  figure4_tfe3_necessity_hcc \
  figure5_caragc_hcc \
  figure6_human_hcc \
  figure7_gpnmb_cart \
  figureS1_chromatin \
  figureS3_ihc_pathology \
  figureS4_human_survival
do
  echo
  echo ">>> Running ${fig} <<<"
  (cd "$REPO_ROOT/$fig" && bash ./run.sh)
done

if [ -f "${GENCODE_FASTA:-$REPO_ROOT/figure2_phosphoproteomics/data/gencode.vM36.pc_translations.fa}" ]; then
  echo
  echo ">>> Running figure2_phosphoproteomics <<<"
  (cd "$REPO_ROOT/figure2_phosphoproteomics" && bash ./run.sh)
else
  echo
  echo ">>> Skipping figure2_phosphoproteomics (set GENCODE_FASTA or download gencode.vM36.pc_translations.fa; see figure2_phosphoproteomics/README.md) <<<"
fi

echo
echo "============================================================"
echo "All runnable figure pipelines completed successfully."
echo "============================================================"
