#!/usr/bin/env bash
set -euo pipefail
export FIG1_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG1_ROOT"
Rscript scripts/01_deseq2_and_plots.R
