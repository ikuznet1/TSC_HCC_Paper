#!/usr/bin/env bash
set -euo pipefail
export FIGS4_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIGS4_ROOT"
Rscript scripts/01_generate_top100_signatures.R
