#!/usr/bin/env bash
set -euo pipefail
export FIGS3_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIGS3_ROOT"
echo "== Figure S3: CPC35143 (vv011) Matched Serial-Section IHC Assembly =="
python3 scripts/06_build_supp_figure3.py "$@"
