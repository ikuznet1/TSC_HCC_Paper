#!/usr/bin/env bash
set -euo pipefail
FIG3_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "== Figure 3F: pTFE3 S320 Western Blot Quantification (FLCN WT vs S62A) =="
python3 "$FIG3_ROOT/panel_F_ptfe3_wb_quant/scripts/01_plot_fig3F.py"

echo "== Figure 3H: FLCN WT vs S62A GFP-TFE3 IF =="
python3 "$FIG3_ROOT/panels_GH_flcn_s62a_if/scripts/03_plot.py"
python3 "$FIG3_ROOT/panels_GH_flcn_s62a_if/scripts/05_plot_fig3H_broken_axis.py"

echo "== Figure 3I: SC79 CLEAR Target RT-qPCR (TSC KO + FLCN WT vs S62A) =="
python3 "$FIG3_ROOT/panel_I_sc79_qpcr/scripts/01_plot_fig3I_sc79_qpcr.py"

echo "== Figure 3J-K: C2C12 NTC / TSC KO / FLCN KO +/- SC79 Endogenous TFE3 IF =="
python3 "$FIG3_ROOT/panels_JK_sc79_if/scripts/03_plot.py"
