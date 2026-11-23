#!/usr/bin/env bash
set -euo pipefail
export FIG7_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG7_ROOT"
Rscript scripts/01_gpnmb_flow_and_killing.R
