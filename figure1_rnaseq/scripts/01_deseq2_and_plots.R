#!/usr/bin/env Rscript
# ==============================================================================
# Figure 1 (Panels C, D, E, F) — Mouse Liver Bulk RNA-seq Analysis
# ==============================================================================
# Cohort: 20 murine livers (WT, Tsc1^LKO, Tfe3^-/Y, dKO; n = 5/group, 2 batches).
#
# Execution modes:
#   1. Default (bundled intermediates): reads data/txi_kallisto.rds (gene-level
#      tximport object built from raw double-precision Kallisto abundance.h5
#      pseudo-aligned to mouse mm10/ENSMUST transcriptome, 126,126 transcripts,
#      Kallisto v0.50.1) + data/metadata.csv + data/gene_annotation.tsv.gz to run
#      the full DESeq2 (~Group + Batch, ashr LFC shrinkage), VST + limma batch-
#      corrected PCA (Panel C), CLEAR-highlighted volcano plots (Panel E), and
#      EnrichR ChEA / GO Biological Process dotplots (Panels D & F).
#   2. Raw Kallisto mode: set KALLISTO_DIR=/path/to/01_Figure1_bulk_RNAseq_kallisto_and_QC/kallisto_outputs
#      to re-run tximport directly from raw Kallisto abundance.h5 (or abundance.tsv)
#      files. Automatically resolves reference/t2g_clean.csv and metadata/metadata.csv
#      from the parent Zenodo directory (or inside KALLISTO_DIR / data/) and maps
#      gene symbols using data/gene_annotation.tsv.gz.
#   3. Fallback CSV mode: if txi_kallisto.rds is absent, generates Panels D-F
#      directly from the bundled DESeq2 result tables in data/*.csv.
#
# Bug fixes vs. legacy Figure_3.R:
#   - Fixed dKO.vs.TSC NA filter (previously indexed by dKO.vs.WT$padj) so Hexa
#     (padj = 1.91e-27) is properly capped at -Log10P = 20 and displayed.
#   - Harmonized Panel 1E Log2FC limits to [-2, 2] and -Log10P limits to [0, 25]
#     matching the published Figure 1E panels.
#   - Fixed non-CLEAR legend label assignment and harmonized color to gray.
#   - Replaced hardcoded local machine paths with script-relative paths.
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(EnhancedVolcano)
  library(forcats)
  library(patchwork)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
}

FIG1_ROOT <- Sys.getenv("FIG1_ROOT", normalizePath(file.path(get_script_dir(), "..")))
DATA_DIR  <- file.path(FIG1_ROOT, "data")
OUT_DIR   <- file.path(FIG1_ROOT, "outputs")
FIG_DIR   <- file.path(FIG1_ROOT, "figures")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

KALLISTO_DIR <- Sys.getenv("KALLISTO_DIR", "")
RUN_ENRICHR  <- tolower(Sys.getenv("RUN_ENRICHR", "true")) != "false"

parse_ratio <- function(x) {
  parts <- strsplit(as.character(x), "/")
  vapply(parts, function(p) as.numeric(p[1]) / as.numeric(p[2]), numeric(1))
}

# ==============================================================================
# 1. DESeq2 Differential Expression & Panel C (Batch-Corrected PCA)
# ==============================================================================
txi_rds <- file.path(DATA_DIR, "txi_kallisto.rds")
meta_csv <- file.path(DATA_DIR, "metadata.csv")
gene_annot_gz <- file.path(DATA_DIR, "gene_annotation.tsv.gz")

resolve_first_existing <- function(candidates, label) {
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) {
    stop("Could not locate ", label, "; searched:\n  - ", paste(candidates, collapse = "\n  - "))
  }
  hit[1]
}

run_deseq2 <- FALSE
if (nzchar(KALLISTO_DIR) && dir.exists(KALLISTO_DIR)) {
  kdir <- sub("/+$", "", normalizePath(KALLISTO_DIR, mustWork = TRUE))
  kparent <- dirname(kdir)
  cat("[Fig1] Running tximport from KALLISTO_DIR:", kdir, "\n")
  suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
    library(limma)
  })
  t2g_clean_path <- resolve_first_existing(c(
    file.path(kparent, "reference", "t2g_clean.csv"),
    file.path(kdir, "t2g_clean.csv"),
    file.path(DATA_DIR, "t2g_clean.csv")
  ), "t2g_clean.csv")
  meta_path <- resolve_first_existing(c(
    file.path(kparent, "metadata", "metadata.csv"),
    file.path(kdir, "metadata.csv"),
    meta_csv
  ), "metadata.csv")
  tx2gene <- read.table(t2g_clean_path, sep = ",", stringsAsFactors = FALSE)
  meta <- read.csv(meta_path, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  rownames(meta) <- meta$Number
  meta <- meta[order(meta$Number), ]
  files <- file.path(kdir, paste0(meta$Number, "_output"), "abundance.h5")
  if (!all(file.exists(files))) {
    files <- file.path(kdir, paste0(meta$Number, "_output"), "abundance.tsv")
  }
  stopifnot(all(file.exists(files)))
  txi.kallisto <- tximport(files, type = "kallisto", txOut = FALSE,
                           tx2gene = tx2gene, dropInfReps = TRUE)
  if (file.exists(gene_annot_gz)) {
    gene_an <- read.delim(gzfile(gene_annot_gz), stringsAsFactors = FALSE)
    rownames(gene_an) <- gene_an$ensembl_gene_id
  } else {
    t2g_txt_path <- resolve_first_existing(c(
      file.path(kparent, "reference", "t2g.txt"),
      file.path(kdir, "t2g.txt")
    ), "gene_annotation.tsv.gz or t2g.txt")
    gene_an <- read.csv(t2g_txt_path, sep = "\t", na.strings = "", header = FALSE)
    gene_an <- gene_an[match(unique(gene_an$V2), gene_an$V2), ]
    rownames(gene_an) <- gene_an$V2
  }
  run_deseq2 <- TRUE
} else if (file.exists(txi_rds) && file.exists(meta_csv) && file.exists(gene_annot_gz)) {
  cat("[Fig1] Loading bundled tximport object:", txi_rds, "\n")
  suppressPackageStartupMessages({
    library(DESeq2)
    library(limma)
  })
  txi.kallisto <- readRDS(txi_rds)
  meta <- read.csv(meta_csv, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
  rownames(meta) <- meta$Number
  meta <- meta[order(meta$Number), ]
  gene_an <- read.delim(gzfile(gene_annot_gz), stringsAsFactors = FALSE)
  rownames(gene_an) <- gene_an$ensembl_gene_id
  run_deseq2 <- TRUE
}

if (run_deseq2) {
  meta$Group <- factor(meta$Group)
  ddsSE <- DESeqDataSetFromTximport(txi.kallisto, colData = meta, design = ~ Group + Batch)
  ddsSE <- estimateSizeFactors(ddsSE)
  keep <- rowSums(counts(ddsSE, normalized = TRUE) >= 5) >= 3
  ddsSE <- ddsSE[keep, ]

  ddsSE <- DESeq(ddsSE)
  contrasts <- list(
    TSC.vs.WT   = c("Group", "TSC KO", "WT"),
    TFE3.vs.WT  = c("Group", "TFE3 KO", "WT"),
    TSC.vs.TFE3 = c("Group", "TSC KO", "TFE3 KO"),
    dKO.vs.WT   = c("Group", "dKO", "WT"),
    dKO.vs.TSC  = c("Group", "dKO", "TSC KO"),
    dKO.vs.TFE3 = c("Group", "dKO", "TFE3 KO")
  )
  res_list <- lapply(names(contrasts), function(nm) {
    r <- lfcShrink(ddsSE, contrast = contrasts[[nm]], type = "ashr", quiet = TRUE)
    r_df <- as.data.frame(r)
    if ("gene_symbol" %in% colnames(gene_an)) {
      r_df$gene <- gene_an[rownames(r_df), "gene_symbol"]
    } else {
      r_df$gene <- gene_an[rownames(r_df), "V3"]
    }
    write.csv(r_df, file.path(OUT_DIR, paste0(nm, ".csv")))
    r_df
  })
  names(res_list) <- names(contrasts)

  # Panel C: VST + limma batch-corrected PCA
  vstSE <- vst(ddsSE, blind = FALSE)
  mat <- assay(vstSE)
  mm <- model.matrix(~ Group, colData(vstSE))
  assay(vstSE) <- limma::removeBatchEffect(mat, covariates = colData(vstSE)$Batch, design = mm)

  pca_pdf <- file.path(FIG_DIR, "Fig1C_RNASeq_pca.pdf")
  pdf(pca_pdf, width = 10, height = 4)
  p_pca <- plotPCA(vstSE, intgroup = c("Group"), ntop = 5000) +
    theme_classic() +
    theme(
      axis.ticks.x = element_blank(), axis.ticks.y = element_blank(),
      axis.text.x = element_blank(), axis.text.y = element_blank(),
      axis.title.x = element_text(size = 24), axis.title.y = element_text(size = 24),
      legend.title = element_text(size = 24), legend.text = element_text(size = 24)
    ) +
    labs(color = "Genotype") +
    geom_point(size = 3.5)
  print(p_pca)
  dev.off()
  cat("[saved]", pca_pdf, "\n")
} else {
  cat("[Fig1] Loading bundled DESeq2 result tables from", DATA_DIR, "\n")
  res_list <- list(
    TSC.vs.WT   = read.csv(file.path(DATA_DIR, "TSC.vs.WT.csv"), row.names = 1, stringsAsFactors = FALSE),
    TFE3.vs.WT  = read.csv(file.path(DATA_DIR, "TFE3.vs.WT.csv"), row.names = 1, stringsAsFactors = FALSE),
    TSC.vs.TFE3 = read.csv(file.path(DATA_DIR, "TSC.vs.TFE3.csv"), row.names = 1, stringsAsFactors = FALSE),
    dKO.vs.WT   = read.csv(file.path(DATA_DIR, "dKO.vs.WT.csv"), row.names = 1, stringsAsFactors = FALSE),
    dKO.vs.TSC  = read.csv(file.path(DATA_DIR, "dKO.vs.TSC.csv"), row.names = 1, stringsAsFactors = FALSE),
    dKO.vs.TFE3 = read.csv(file.path(DATA_DIR, "dKO.vs.TFE3.csv"), row.names = 1, stringsAsFactors = FALSE)
  )
}

# ==============================================================================
# 2. Panel E — CLEAR-Highlighted Volcano Plots
# ==============================================================================
clear_genes <- read.csv(file.path(DATA_DIR, "CLEAR_genes.csv"), header = FALSE, stringsAsFactors = FALSE)$V1

plot_clear_volcano <- function(df, out_name, xlim_vals = c(-2, 2), ylim_vals = c(0, 25)) {
  d <- df[!is.na(df$padj), , drop = FALSE]
  d$padj[d$padj < 1e-20] <- 1e-20
  keyvals <- ifelse(d$gene %in% clear_genes, "red", "gray50")
  names(keyvals)[keyvals == "red"]    <- "CLEAR"
  names(keyvals)[keyvals == "gray50"] <- "Not CLEAR"
  opacity <- ifelse(d$gene %in% clear_genes, 1, 0.15)

  out_pdf <- file.path(FIG_DIR, out_name)
  pdf(out_pdf, width = 6, height = 5)
  args <- list(
    toptable = d,
    lab = d$gene,
    FCcutoff = 0.25,
    colCustom = keyvals,
    selectLab = intersect(clear_genes, d$gene),
    drawConnectors = TRUE,
    x = "log2FoldChange",
    y = "padj",
    pCutoff = 0.05,
    xlim = xlim_vals,
    colAlpha = opacity
  )
  if (!is.null(ylim_vals)) args$ylim <- ylim_vals
  p <- do.call(EnhancedVolcano, args) + coord_flip()
  print(p)
  dev.off()
  cat("[saved]", out_pdf, "\n")
}

plot_clear_volcano(res_list$TSC.vs.WT,  "Fig1E_TSC.vs.WT_volcano.pdf",  c(-2, 2), ylim_vals = c(0, 25))
plot_clear_volcano(res_list$dKO.vs.WT,  "Fig1E_dKO.vs.WT_volcano.pdf",  c(-2, 2), ylim_vals = c(0, 25))
plot_clear_volcano(res_list$dKO.vs.TSC, "Fig1E_dKO.vs.TSC_volcano.pdf", c(-2, 2), ylim_vals = c(0, 25))

# ==============================================================================
# 3. Panels D & F — EnrichR GO Biological Process & ChEA Enrichment
# ==============================================================================
if (RUN_ENRICHR && requireNamespace("enrichR", quietly = TRUE)) {
  suppressPackageStartupMessages(library(enrichR))
  tsc_up <- subset(res_list$TSC.vs.WT, !is.na(padj) & padj < 0.05 & log2FoldChange > 0.25 & !is.na(gene))$gene
  dko_up <- subset(res_list$dKO.vs.TFE3, !is.na(padj) & padj < 0.05 & log2FoldChange > 0.25 & !is.na(gene))$gene

  dbs <- c("ChEA_2022", "Reactome_Pathways_2024", "GO_Biological_Process_2023")
  enr_ok <- tryCatch({
    if (isTRUE(getOption("enrichR.live"))) setEnrichrSite("Enrichr")
    enr_tsc <- enrichr(tsc_up, dbs)
    enr_dko <- enrichr(dko_up, dbs)

    make_dot <- function(tbl, title_txt, split_pat) {
      tbl <- tbl[tbl$Adjusted.P.value < 0.05, , drop = FALSE]
      n_show <- min(8, nrow(tbl))
      sub_tbl <- tbl[order(tbl$Combined.Score, decreasing = TRUE), , drop = FALSE][rev(seq_len(n_show)), , drop = FALSE]
      clean_labs <- vapply(strsplit(sub_tbl$Term, split_pat), `[`, character(1), 1)
      ggplot(sub_tbl, aes(
        x = Combined.Score,
        y = fct_inorder(Term),
        color = as.numeric(Adjusted.P.value),
        size = parse_ratio(Overlap)
      )) +
        geom_point() +
        xlab("Combined Score") + ylab("Term") +
        labs(color = "Adjusted P", size = "Overlap") +
        ggtitle(title_txt) +
        scale_y_discrete(labels = fct_inorder(clean_labs)) +
        theme_classic() +
        theme(axis.text = element_text(colour = "black"))
    }

    p1 <- make_dot(enr_tsc$ChEA_2022, "ChEA 2022: Tsc1 LKO vs WT (Up)", "\\s+")
    p2 <- make_dot(enr_dko$ChEA_2022, "ChEA 2022: dKO vs Tfe3 KO (Up)", "\\s+")
    p3 <- make_dot(enr_tsc$GO_Biological_Process_2023, "GO Biological Process: Tsc1 LKO vs WT (Up)", " \\(GO")

    enr_pdf <- file.path(FIG_DIR, "Fig1DF_RNASeq_enrichments.pdf")
    pdf(enr_pdf, width = 6, height = 8)
    print(p1 / p2 / p3)
    dev.off()
    cat("[saved]", enr_pdf, "\n")
    TRUE
  }, error = function(e) {
    message("[Fig1] EnrichR web API unavailable or failed (", conditionMessage(e), "); skipping Panels D & F.")
    FALSE
  })
} else {
  cat("[Fig1] Skipping EnrichR (RUN_ENRICHR=false or enrichR not installed).\n")
}

cat("[done] Figure 1 RNA-seq pipeline finished.\n")
