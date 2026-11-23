#!/usr/bin/env bash
# Regenerate Figure S1 from the bundled intermediates.
#
# Everything needed is in data/. The raw sequencing data are NOT bundled - the CUT&RUN fragment BEDs,
# ATAC BAMs and RNA quantifications total several hundred GB and live on external storage. Each panel
# script therefore reads a cached intermediate; the code that would recompute it from raw data is
# still present and will run if the cache is deleted, but it needs the original volumes mounted.
#
# Usage:  ./run.sh              regenerate every panel and assemble
#         ./run.sh assemble     re-assemble from existing panel PDFs only
set -euo pipefail
export FIGS1_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$FIGS1_ROOT"
mkdir -p figures

command -v Rscript >/dev/null || { echo "Rscript not found"; exit 1; }
command -v python3 >/dev/null || { echo "python3 not found"; exit 1; }

if [ "${1:-all}" != "assemble" ]; then
  echo "== checking R packages"
  Rscript -e 'req <- c("ggplot2","data.table","patchwork","GenomicRanges","ggrepel",
                       "TxDb.Mmusculus.UCSC.mm10.knownGene","org.Mm.eg.db",
                       "BSgenome.Mmusculus.UCSC.mm10","Biostrings","Rsamtools","edgeR")
             miss <- req[!vapply(req, requireNamespace, logical(1), quietly=TRUE)]
             if (length(miss)) { cat("missing R packages:", paste(miss, collapse=", "), "\n")
                                 cat("install with BiocManager::install(c(",
                                     paste(sprintf("\"%s\"", miss), collapse=", "), "))\n"); quit(status=1) }
             cat("  all present\n")'
  echo "== checking python packages"
  python3 -c 'import pypdf, reportlab' 2>/dev/null || { echo "pip install pypdf reportlab"; exit 1; }

  # 52 must run after 47: 47 writes the ratio table that 52 draws panel A from.
  for s in 47_final_panels 52_coherence_panel 50_rna_and_atac_panels 49_tracks_grid \
           76_panel_I 72_panel_atac_v2; do
    echo "== $s"
    Rscript "scripts/$s.R" 2>&1 | grep -E '^  [A-J]  S1|^Error|reusing cached' || true
  done
fi

echo "== assembling"
python3 scripts/55_assemble_figure_S1.py
echo
echo "Figure written to figures/Figure_S1_assembled.pdf"
