#!/usr/bin/env bash
set -euo pipefail
export FIGS2_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIGS2_ROOT"

echo "== Figure S2B: LAMP1-iLID Optogenetic pTFE3 Kinetics =="
python3 scripts/01_fit_ilid_curve.py

echo "== Figure S2D & S2E: caRagC TFE3 IF Quantification & Hepatic qPCR =="
python3 scripts/02_panels_S2D_S2E.py
