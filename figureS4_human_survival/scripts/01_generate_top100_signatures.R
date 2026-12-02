#!/usr/bin/env Rscript
# ==============================================================================
# Figure 6I & Figure S4 (Panels A–E) — Human HCC Survival Gene-Signature Export
# ==============================================================================
# Deterministically derives the significant (padj < 0.05) top-100 mouse ->
# human ortholog signatures from the Figure 1 mouse liver RNA-seq DESeq2
# contrast tables used to generate the TCGA-LIHC Kaplan-Meier overall survival
# curves on Kaplan-Meier Plotter (kmplot.com; Pan-cancer RNA-seq -> Liver
# hepatocellular carcinoma / TCGA-LIHC, N = 370, "Auto select best cutoff"):
#   - Fig S4A: Top 100 significant upregulated genes in Tsc1^LKO vs WT
#              (TSC.vs.WT.csv; 99 named mouse genes + 1 unannotated locus -> 96 human orthologs)
#   - Fig S4B: Top 100 significant upregulated genes in dKO vs WT
#              (dKO.vs.WT.csv; 100 mouse genes -> 92 human orthologs; TFE3-independent)
#   - Fig S4C: All 28 significant (padj < 0.05) downregulated genes in Tfe3^-/Y vs WT
#              (TFE3.vs.WT.csv; 28 mouse genes -> 25 human orthologs)
#   - Fig S4D: Top 100 significant upregulated genes in dKO vs Tsc1^LKO
#              (dKO.vs.TSC.csv; 99 named mouse genes + 1 unannotated locus -> 88 human orthologs)
#   - Fig S4E: RRAGD single-gene expression query in TCGA-LIHC
#   - Fig 6I:  Top 100 significant downregulated genes in dKO vs Tsc1^LKO
#              (dKO.vs.TSC.csv; 99 named mouse genes + 1 unannotated locus -> 98 human orthologs;
#               TFE3-dependent signature)
#
# Note: This script reproduces the exact gene-signature query lists submitted
# to kmplot.com. The KM survival curves, hazard ratios, 95% CIs, risk tables,
# and log-rank p-values are computed interactively on kmplot.com; the original
# vector PDF outputs and query lists are archived on Zenodo under
# 06_Figure6_FigureS4_human_HCC_TCGA_CLCA_tables/FigureS4_Fig6I_KMPlotter/.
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
h2m <- h2m[!is.na(h2m$mouse_symbol) & nzchar(h2m$mouse_symbol) &
           !is.na(h2m$human_symbol) & nzchar(h2m$human_symbol), ]
h2m <- h2m[!duplicated(h2m$mouse_symbol), ]

extract_top100 <- function(csv_name, direction = c("up", "down"), out_stem, max_n = 100L) {
  direction <- match.arg(direction)
  df <- read.csv(file.path(FIG1_DATA, csv_name), stringsAsFactors = FALSE)
  df <- df[!is.na(df$padj) & !is.na(df$log2FoldChange) & df$padj < 0.05, ]
  df <- if (direction == "up") df[df$log2FoldChange > 0, ] else df[df$log2FoldChange < 0, ]
  df <- df[order(df$padj, -abs(df$log2FoldChange)), ]

  # Take up to top max_n significant DESeq2 rows (preserving rank-order parity
  # with the Oct 14, 2024 query exports), then map directly to deduplicated
  # human ortholog symbols without back-filling past rank max_n.
  top_mouse <- head(df, max_n)
  has_gene <- !is.na(top_mouse$gene) & nzchar(top_mouse$gene)
  top_mouse$human_symbol <- NA_character_
  top_mouse$human_symbol[has_gene] <- h2m$human_symbol[match(top_mouse$gene[has_gene], h2m$mouse_symbol)]

  human_genes <- unique(top_mouse$human_symbol[!is.na(top_mouse$human_symbol) & nzchar(top_mouse$human_symbol)])

  write.csv(top_mouse, file.path(OUT_DIR, paste0(out_stem, "_mouse.csv")), row.names = FALSE)
  writeLines(human_genes, file.path(OUT_DIR, paste0(out_stem, "_human.txt")))
  cat(sprintf("[FigS4] %-24s -> %3d sig DESeq2 rows (%3d named mouse genes) -> %2d unique human orthologs\n",
              out_stem, nrow(top_mouse), sum(has_gene), length(human_genes)))
}

extract_top100("TSC.vs.WT.csv",  "up",   "FigS4A_TSC_vs_WT_up")
extract_top100("dKO.vs.WT.csv",  "up",   "FigS4B_dKO_vs_WT_up")
extract_top100("TFE3.vs.WT.csv", "down", "FigS4C_TFE3_vs_WT_down")
extract_top100("dKO.vs.TSC.csv", "up",   "FigS4D_dKO_vs_TSC_up")
writeLines("RRAGD", file.path(OUT_DIR, "FigS4E_RRAGD.txt"))
cat(sprintf("[FigS4] %-24s ->   1 single-gene human query (RRAGD)\n", "FigS4E_RRAGD"))
extract_top100("dKO.vs.TSC.csv", "down", "Fig6I_dKO_vs_TSC_down")

cat("[done] Figure S4 / 6I kmplot.com signature export complete ->", OUT_DIR, "\n")
