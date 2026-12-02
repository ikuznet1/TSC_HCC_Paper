#!/usr/bin/env bash
set -euo pipefail
export FIG2_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIG2_ROOT"

FASTA_PATH="${GENCODE_FASTA:-$FIG2_ROOT/data/gencode.vM36.pc_translations.fa}"
if [ -f "$FASTA_PATH" ]; then
  echo "== Figure 2 (R): Panels A-D Mouse Liver TMT10 Phosphoproteomics =="
  Rscript scripts/01_phosphoproteomics_phosr.R
else
  echo "== Skipping Figure 2 Panels A-D (R): missing GENCODE FASTA at $FASTA_PATH =="
  echo "   Download gencode.vM36.pc_translations.fa or set GENCODE_FASTA=/path/to/gencode.vM36.pc_translations.fa (see README.md)."
fi

echo "== Figure 2 (Python): Panels F & G Rapamycin TFE3 IF & Myr-AKT2 qPCR =="
python3 scripts/02_panels_2F_2G.py
