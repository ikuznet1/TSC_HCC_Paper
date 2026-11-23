#!/usr/bin/env Rscript
# ==============================================================================
# Figure 6I & Figure S4 (Panels A–E) — Human HCC Survival Gene-Signature Export
# ==============================================================================
# Deterministically derives the top-100 mouse -> human ortholog signatures from
# the Figure 1 mouse liver RNA-seq DESeq2 contrast tables used to generate the
# TCGA-LIHC Kaplan-Meier overall survival curves (GEPIA2 / TCGA-LIHC):
#   - Fig S4A: Top 100 upregulated genes in Tsc1^LKO vs WT
#   - Fig S4B: Top 100 upregulated genes in Tsc1^LKO vs Tfe3^-/Y
#   - Fig S4C: Top 100 downregulated genes in Tfe3^-/Y vs WT (TFE3-dependent)
#   - Fig 6I:  Top 100 downregulated genes in dKO vs Tsc1^LKO (TFE3-dependent)
#   - Fig S4D: Top 100 upregulated genes in dKO vs Tsc1^LKO
#   - Fig S4E: RRAGD single-gene expression in TCGA-LIHC
#
# Also summarizes the bundled TCGA-LIHC PanCancer Atlas clinical survival table
# (data/TCGA_KM_Survival_Other.txt).
# ==============================================================================

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
}

FIGS4_ROOT <- Sys.getenv("FIGS4_ROOT", normalizePath(file.path(get_script_dir(), "..")))
REPO_ROOT  <- normalizePath(file.path(FIGS4_ROOT, ".."))
FIG1_DATA  <- file.path(REPO_ROOT, "figure1_rnaseq", "data")
DATA_DIR   <- file.path(FIGS4_ROOT, "data")
OUT_DIR    <- file.path(FIGS4_ROOT, "outputs")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

h2m <- read.csv(file.path(DATA_DIR, "human2mouse.csv"), header = FALSE, stringsAsFactors = FALSE)
colnames(h2m) <- c("human_symbol", "mouse_symbol")
h2m <- h2m[!duplicated(h2m$mouse_symbol) & nzchar(h2m$human_symbol), ]

extract_top100 <- function(csv_name, direction = c("up", "down"), out_stem) {
  direction <- match.arg(direction)
  df <- read.csv(file.path(FIG1_DATA, csv_name), stringsAsFactors = FALSE)
  df <- df[!is.na(df$padj) & !is.na(df$log2FoldChange) & !is.na(df$gene) & nzchar(df$gene), ]
  df <- if (direction == "up") df[df$log2FoldChange > 0, ] else df[df$log2FoldChange < 0, ]
  df <- df[order(df$padj, -abs(df$log2FoldChange)), ]
  df <- df[!duplicated(df$gene), ]
  df$human_symbol <- h2m$human_symbol[match(df$gene, h2m$mouse_symbol)]

  top100_mouse <- head(df, 100)
  top100_human <- head(df[!is.na(df$human_symbol), ], 100)

  write.csv(top100_mouse, file.path(OUT_DIR, paste0(out_stem, "_mouse_top100.csv")), row.names = FALSE)
  writeLines(top100_human$human_symbol, file.path(OUT_DIR, paste0(out_stem, "_human_top100.txt")))
  cat(sprintf("[FigS4] %-26s -> %d mouse genes, %d mapped human orthologs\n",
              out_stem, nrow(top100_mouse), nrow(top100_human)))
}

extract_top100("TSC.vs.WT.csv",   "up",   "FigS4A_TSC_vs_WT_up")
extract_top100("TSC.vs.TFE3.csv", "up",   "FigS4B_TSC_vs_TFE3_up")
extract_top100("TFE3.vs.WT.csv",  "down", "FigS4C_TFE3_vs_WT_down")
extract_top100("dKO.vs.TSC.csv",  "down", "Fig6I_dKO_vs_TSC_down")
extract_top100("dKO.vs.TSC.csv",  "up",   "FigS4D_dKO_vs_TSC_up")
writeLines("RRAGD", file.path(OUT_DIR, "FigS4E_RRAGD.txt"))

# Summarize bundled TCGA-LIHC clinical survival table
surv_tbl <- read.delim(file.path(DATA_DIR, "TCGA_KM_Survival_Other.txt"), stringsAsFactors = FALSE)
surv_tbl$OS_MONTHS <- suppressWarnings(as.numeric(surv_tbl$OS_MONTHS))
valid_os <- surv_tbl[!is.na(surv_tbl$OS_MONTHS) & nzchar(surv_tbl$OS_STATUS), ]
n_events <- sum(grepl("^1:", valid_os$OS_STATUS))
cat(sprintf("[FigS4] TCGA-LIHC clinical survival table: N=%d patients (%d with valid OS, %d events)\n",
            nrow(surv_tbl), nrow(valid_os), n_events))
cat("[done] Figure S4 signature export complete ->", OUT_DIR, "\n")
