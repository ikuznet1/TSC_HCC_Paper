#!/usr/bin/env bash
set -euo pipefail
export FIG5_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG5_ROOT"
echo "== Figure 5B: In vivo caRagC CLEAR qPCR =="
python3 scripts/01_panelB_invivo_qpcr.py
echo "== Figure 5C: Parse vv061/vv062 AFP ELISA & Liver/Tumor Endpoints =="
python3 scripts/02_panelC_parse_afp.py
python3 scripts/03_panelC_weights_tumors.py
echo "== Figure 5E-F: CPC59402 pS6 IHC Statistics & TOST Equivalence =="
python3 scripts/05_ps6_stats_equivalence.py
echo "== Figure 5B, C, E, F: Standalone Publication Vector Panels =="
python3 scripts/06_build_figure5_panels.py
