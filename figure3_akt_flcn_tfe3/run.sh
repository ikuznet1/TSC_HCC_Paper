#!/usr/bin/env bash
set -euo pipefail
FIG3_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
echo "== Figure 3H: FLCN WT vs S62A GFP-TFE3 IF =="
python3 "$FIG3_ROOT/panels_GH_flcn_s62a_if/scripts/03_plot.py"
python3 "$FIG3_ROOT/panels_GH_flcn_s62a_if/scripts/05_plot_fig3H_broken_axis.py"
echo "== Figure 3J-K: C2C12 NTC / TSC KO / FLCN KO +/- SC79 Endogenous TFE3 IF =="
python3 "$FIG3_ROOT/panels_JK_sc79_if/scripts/03_plot.py"
