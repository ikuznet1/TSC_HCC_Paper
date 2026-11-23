#!/usr/bin/env bash
set -euo pipefail
export FIG4_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG4_ROOT"
echo "== Figure 4 (R): Panels B, C, F =="
Rscript scripts/01_figure4_panels_BCF.R
echo "== Figure 4 (Python): Publication Vector Panels B, C, F & Stats Audit =="
python3 scripts/02_figure4_panels_BCF.py
