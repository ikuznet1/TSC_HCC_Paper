#!/usr/bin/env bash
set -euo pipefail
export FIG6_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG6_ROOT"
Rscript scripts/01_tcga_clca_analysis.R
