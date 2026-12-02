#!/usr/bin/env Rscript
# Install CRAN and Bioconductor packages required across Figures 1, 2, 4, 6, 7, S1, S4.
# Tested on R 4.3.3 (macOS arm64 / x86_64 and Linux).

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

cran_pkgs <- c(
  "ggplot2", "dplyr", "tidyr", "stringr", "forcats", "data.table",
  "patchwork", "ggrepel", "RColorBrewer", "viridis", "pheatmap",
  "readxl", "seqinr", "ashr", "enrichR"
)

bioc_pkgs <- c(
  # Figure 1 (RNA-seq)
  "tximport", "DESeq2", "limma", "EnhancedVolcano",
  # Figure 2 (Phosphoproteomics)
  "PhosR", "directPA", "reactome.db", "annotate", "SummarizedExperiment",
  # Figure S1 (CUT&RUN + ATAC-seq)
  "GenomicRanges", "Biostrings", "Rsamtools", "edgeR",
  "TxDb.Mmusculus.UCSC.mm10.knownGene", "org.Mm.eg.db", "BSgenome.Mmusculus.UCSC.mm10"
  # Optional Figure 7 FlowJo parsing (only if FLOW_DATA_DIR is set):
  # "flowCore", "CytoML", "flowWorkspace"
)

install_missing <- function(pkgs, installer) {
  miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss) > 0) {
    message("Installing: ", paste(miss, collapse = ", "))
    installer(miss)
  } else {
    message("All packages in group already installed.")
  }
}

install_missing(cran_pkgs, function(p) install.packages(p, repos = "https://cloud.r-project.org"))
install_missing(bioc_pkgs, function(p) BiocManager::install(p, update = FALSE, ask = FALSE))
cat("R package check/install complete.\n")
