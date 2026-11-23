#!/usr/bin/env bash
set -euo pipefail
export FIG2_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG2_ROOT"
Rscript scripts/01_phosphoproteomics_phosr.R
