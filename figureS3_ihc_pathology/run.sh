#!/usr/bin/env bash
set -euo pipefail
export FIGS3_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIGS3_ROOT"
echo "== Figure S3: CPC35142 (vv011) 5-Stain IHC + H&E Statistical Analysis =="
python3 scripts/05_vv011_stats_and_plots.py
