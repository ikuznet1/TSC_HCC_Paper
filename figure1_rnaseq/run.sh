#!/usr/bin/env bash
set -euo pipefail
export FIG1_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG1_ROOT"
echo "== Figure 1 (Panels C–F): Mouse Liver Bulk RNA-seq (DESeq2, PCA, Volcanoes, EnrichR) =="
Rscript scripts/01_deseq2_and_plots.R
echo "== Figure 1 (Panels G & I): LAMP1 Densitometry & TFE3/GFP IF Quantification =="
python3 scripts/02_panels_1G_1I_quant.py
