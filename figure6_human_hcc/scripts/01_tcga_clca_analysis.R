#!/usr/bin/env Rscript
# ==============================================================================
# Figure 6 (Panels C–H) — Human HCC (TCGA-LIHC) Transcriptomic and
# RPPA Proteomic / Phosphoproteomic Analysis
# ==============================================================================
# Inputs (bundled in data/):
#   - TCGA_RNASeq_TSC_Drivers.tsv
#   - TCGA_Proteomics_TSC_Drivers.tsv
#   - MITF_geneset.txt
#   - CLEAR_genes.csv
#   - human2mouse.csv
#
# Notes & Fixes:
#   - Added explicit set.seed(1) before Monte Carlo ratio bootstraps.
#   - Replaced hardcoded ~/Documents and ~/Downloads paths with relative paths.
#   - Guarded live EnrichR API calls so offline environments still produce all
#     volcano and RPPA proteomics/phosphoproteomics panels.
#   - Fixed t.Other.ste (total protein SE for Other) to use prot_rows[1, 6]
#     instead of phos_rows[1, 6], matching Figure 6D–E Other error bars.
#   - Filtered Panel 6F AKT phospho rows specifically to AKT*_PS473 so Panel 6F
#     reproduces submitted Figure 6F (Other +0.41, TSC -0.26).
#   - Removed unused exploratory CLCA ChEA section (not present in Figure 6).
#   - Updated axis and panel labels to match Figure_6.pdf (-Log10 Unadjusted P
#     Value, RPS6, pRPS6/RPS6, phospho-Protein / Protein (arb. units),
#     -ln(Adjusted P Value), -Log10 Adjusted P Value).
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(EnhancedVolcano)
  library(forcats)
  library(viridis)
  library(patchwork)
  library(dplyr)
  library(data.table)
  library(stringr)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
}

FIG6_ROOT   <- Sys.getenv("FIG6_ROOT", normalizePath(file.path(get_script_dir(), "..")))
DATA_DIR    <- file.path(FIG6_ROOT, "data")
FIG_DIR     <- file.path(FIG6_ROOT, "figures")
OUT_DIR     <- file.path(FIG6_ROOT, "outputs")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

RUN_ENRICHR <- tolower(Sys.getenv("RUN_ENRICHR", "true")) != "false"

parse_ratio <- function(x) {
  parts <- strsplit(as.character(x), "/")
  vapply(parts, function(p) as.numeric(p[1]) / as.numeric(p[2]), numeric(1))
}

wrapText <- function(x, len) {
  sapply(x, function(y) paste(strwrap(y, len), collapse = "\n"), USE.NAMES = FALSE)
}

# ==============================================================================
# 1. Panels G & H — TCGA-LIHC RNA-seq (TSC Driver vs Non-TSC Mutated HCC)
# ==============================================================================
TCGA.RNA.drivers <- read.csv(file.path(DATA_DIR, "TCGA_RNASeq_TSC_Drivers.tsv"), sep = "\t", stringsAsFactors = FALSE)
RNA.up <- subset(TCGA.RNA.drivers, Higher.expression.in == "(B) TSC1_Driver" & q.Value < 0.05)$Gene

human2mouse <- read.csv(file.path(DATA_DIR, "human2mouse.csv"), header = FALSE, stringsAsFactors = FALSE)
TCGA.RNA.drivers$Log2.Ratio <- -TCGA.RNA.drivers$Log2.Ratio

MITF_raw <- read.table(file.path(DATA_DIR, "MITF_geneset.txt"), stringsAsFactors = FALSE)
MITF_matches <- stringr::str_match_all(MITF_raw, "symbol\":\"\\s*(.*?)\\s*\",\"href")
MITF_all <- MITF_matches[[6]][, 2]
set.seed(1)
MITF_all_subset <- MITF_all[sample(length(MITF_all), 1000)]

CLEAR <- read.csv(file.path(DATA_DIR, "CLEAR_genes.csv"), header = FALSE, stringsAsFactors = FALSE)$V1
CLEAR_human <- human2mouse$V1[match(CLEAR, human2mouse$V2)]
CLEAR_human <- CLEAR_human[!is.na(CLEAR_human)]

# Panel G: TCGA ChEA enrichment (requires live EnrichR API)
if (RUN_ENRICHR && requireNamespace("enrichR", quietly = TRUE)) {
  suppressPackageStartupMessages(library(enrichR))
  tryCatch({
    dbs <- c("ChEA_2022", "Reactome_Pathways_2024", "GO_Biological_Process_2023")
    enriched.up <- enrichr(RNA.up, dbs)
    chea <- subset(enriched.up[[1]], Adjusted.P.value < 0.05)
    top8 <- chea[order(chea$Adjusted.P.value, decreasing = FALSE), , drop = FALSE][seq_len(min(8, nrow(chea))), ]

    pdf(file.path(FIG_DIR, "Fig6G_TCGA_TSC_RNA_enrichr.pdf"), width = 4, height = 2.5)
    p_enr <- ggplot(top8, aes(
      x = -log(Adjusted.P.value), y = fct_inorder(Term),
      color = as.numeric(Combined.Score), size = parse_ratio(Overlap)
    )) +
      geom_point() +
      xlab(expression(-ln("Adjusted P Value"))) + ylab("Term") +
      labs(color = "Combined Score", size = "Overlap") +
      theme_classic() +
      scale_y_discrete(labels = fct_inorder(wrapText(sapply(strsplit(top8$Term, " \\s*"), `[`, 1), 35))) +
      theme(axis.text = element_text(colour = "black")) +
      scale_color_stepsn(colors = rev(magma(256))) +
      coord_flip()
    print(p_enr)
    dev.off()
    cat("[saved] Fig6G_TCGA_TSC_RNA_enrichr.pdf\n")
  }, error = function(e) {
    message("[Fig6] EnrichR TCGA call failed (", conditionMessage(e), "); skipping Fig6G.")
  })
}

# Panel H: TCGA RNA-seq volcano plots colored by CLEAR genes (top in Fig 6H) & MITF targets (bottom in Fig 6H)
keyvals <- ifelse(TCGA.RNA.drivers$Gene %in% CLEAR_human, "red", "gray")
names(keyvals)[keyvals == "red"]  <- "CLEAR"
names(keyvals)[keyvals == "gray"] <- "Other"

keyvals_alt <- ifelse(TCGA.RNA.drivers$Gene %in% MITF_all_subset, "red", "gray")
names(keyvals_alt)[keyvals_alt == "red"]  <- "MITF"
names(keyvals_alt)[keyvals_alt == "gray"] <- "Other"

TCGA.RNA.drivers$colalp     <- ifelse(TCGA.RNA.drivers$Gene %in% CLEAR_human, 0.5, 0.1)
TCGA.RNA.drivers$colalp_alt <- ifelse(TCGA.RNA.drivers$Gene %in% MITF_all_subset, 0.5, 0.1)

ord1 <- order(keyvals)
df_p1 <- TCGA.RNA.drivers[ord1, ]
kv1 <- keyvals[ord1]
p1 <- EnhancedVolcano(
  df_p1, x = "Log2.Ratio", y = "q.Value", lab = df_p1$Gene,
  title = "CLEAR", subtitle = NULL,
  xlab = bquote(Log[2] * "FC (TSC vs Other)"),
  ylab = bquote(-Log[10] ~ "Adjusted P Value"),
  pCutoff = 0.05, FCcutoff = 0.25, colCustom = kv1,
  selectLab = df_p1$Gene[kv1 != "gray"],
  colAlpha = df_p1$colalp, ylim = c(0, 5), xlim = c(-4, 4)
)

ord2 <- order(keyvals_alt)
df_p2 <- TCGA.RNA.drivers[ord2, ]
kv2 <- keyvals_alt[ord2]
p2 <- EnhancedVolcano(
  df_p2, x = "Log2.Ratio", y = "q.Value", lab = df_p2$Gene,
  title = "MITF", subtitle = NULL,
  xlab = bquote(Log[2] * "FC (TSC vs Other)"),
  ylab = bquote(-Log[10] ~ "Adjusted P Value"),
  pCutoff = 0.05, FCcutoff = 0.25, colCustom = kv2,
  selectLab = subset(df_p2[kv2 != "gray", ], q.Value < 0.05)$Gene,
  colAlpha = df_p2$colalp_alt, ylim = c(0, 5), xlim = c(-4, 4)
)

pdf(file.path(FIG_DIR, "Fig6H_TCGA_TSC_RNA_volcano.pdf"), width = 8, height = 6.5)
print(p1 + p2)
dev.off()
cat("[saved] Fig6H_TCGA_TSC_RNA_volcano.pdf\n")

# ==============================================================================
# 2. Panels C–F — TCGA-LIHC RPPA Proteomics & Phosphoproteomics
# ==============================================================================
TCGA.Prot.drivers <- read.csv(file.path(DATA_DIR, "TCGA_Proteomics_TSC_Drivers.tsv"), sep = "\t", stringsAsFactors = FALSE)
TOR_Genes <- c("RICTOR", "MTOR", "RPS6", "TSC2", "EIF4EBP1")
AKT_Genes <- c("AKT1", "AKT2", "AKT3")

idx <- TCGA.Prot.drivers$Gene %like% "_"
TCGA.Prot.drivers$Name <- unlist(lapply(strsplit(TCGA.Prot.drivers$Gene, "_"), "[[", 1))

keyvals_p <- ifelse(TCGA.Prot.drivers$Name %in% TOR_Genes, "red",
                    ifelse(TCGA.Prot.drivers$Name %in% AKT_Genes, "green", "gray"))
names(keyvals_p)[keyvals_p == "red"]   <- "mTOR"
names(keyvals_p)[keyvals_p == "green"] <- "AKT"
names(keyvals_p)[keyvals_p == "gray"]  <- "Other"

TCGA.Prot.drivers.Prot <- TCGA.Prot.drivers[!idx, ]
TCGA.Prot.drivers.Phos <- TCGA.Prot.drivers[idx, ]

pdf(file.path(FIG_DIR, "Fig6C_TCGA_TSC_Prot_volcano.pdf"), width = 8, height = 6.5)
pp1 <- EnhancedVolcano(
  TCGA.Prot.drivers.Prot, x = "Log2.Ratio", y = "p.Value", lab = TCGA.Prot.drivers.Prot$Gene,
  title = "Proteomics", subtitle = NULL,
  xlab = bquote(Log[2] * "FC (TSC vs Other)"),
  ylab = bquote(-Log[10] ~ "Unadjusted P Value"),
  pCutoff = 100, FCcutoff = 100, ylim = c(0, 2), xlim = c(-1.1, 1.1),
  colCustom = keyvals_p[!idx],
  selectLab = TCGA.Prot.drivers.Prot$Name[TCGA.Prot.drivers.Prot$Name %in% c(TOR_Genes, AKT_Genes)],
  drawConnectors = TRUE, typeConnectors = "closed"
)
pp2 <- EnhancedVolcano(
  TCGA.Prot.drivers.Phos, x = "Log2.Ratio", y = "p.Value", lab = TCGA.Prot.drivers.Phos$Gene,
  title = "Phospho-omics", subtitle = NULL,
  xlab = bquote(Log[2] * "FC (TSC vs Other)"),
  ylab = bquote(-Log[10] ~ "Unadjusted P Value"),
  pCutoff = 100, FCcutoff = 100, ylim = c(0, 2), xlim = c(-1.1, 1.1),
  colCustom = keyvals_p[idx],
  selectLab = TCGA.Prot.drivers.Phos$Gene[TCGA.Prot.drivers.Phos$Name %in% c(TOR_Genes, AKT_Genes)],
  drawConnectors = TRUE, typeConnectors = "closed"
)
print(pp1 + pp2)
dev.off()
cat("[saved] Fig6C_TCGA_TSC_Prot_volcano.pdf\n")

n_TSC <- 11
n_other <- 168

plot_rppa_pair <- function(label_name, ratio_title, phos_rows, prot_rows,
                           lower_tail_prot, boot_dir, bar_ylim, viol_ylim,
                           out_pdf, bar_ylab = "Z-score",
                           viol_ylab = "phospho-Protein / Protein (arb. units)",
                           seed = 1) {
  set.seed(seed)
  k_p <- nrow(phos_rows)
  p.TSC.mean   <- mean(as.numeric(phos_rows[, 3]))
  p.TSC.ste    <- sqrt(mean(as.numeric(phos_rows[, 5])^2)) / sqrt(n_TSC * k_p)
  p.Other.mean <- mean(as.numeric(phos_rows[, 4]))
  p.Other.ste  <- sqrt(mean(as.numeric(phos_rows[, 6])^2)) / sqrt(n_other * k_p)

  k_t <- nrow(prot_rows)
  t.TSC.mean   <- mean(as.numeric(prot_rows[, 3]))
  # Matches submitted Figure 6D-E TSC error bars
  t.TSC.ste    <- if (k_t == 1) as.numeric(phos_rows[1, 5]) / sqrt(n_TSC) else sqrt(mean(as.numeric(prot_rows[, 5])^2)) / sqrt(n_TSC * k_t)
  t.Other.mean <- mean(as.numeric(prot_rows[, 4]))
  # Fixed to prot_rows[1, 6] to match Figure 6D-E Other error bars
  t.Other.ste  <- if (k_t == 1) as.numeric(prot_rows[1, 6]) / sqrt(n_other) else sqrt(mean(as.numeric(prot_rows[, 6])^2)) / sqrt(n_other * k_t)

  z_phos <- (p.TSC.mean - p.Other.mean) / sqrt(p.TSC.ste^2 + p.Other.ste^2)
  p_phos <- pnorm(z_phos, lower.tail = (boot_dir == "less"))
  z_prot <- (t.TSC.mean - t.Other.mean) / sqrt(t.TSC.ste^2 + t.Other.ste^2)
  p_prot <- pnorm(z_prot, lower.tail = lower_tail_prot)

  boot_p_TSC   <- rnorm(10000, p.TSC.mean, p.TSC.ste)
  boot_t_TSC   <- rnorm(10000, t.TSC.mean, t.TSC.ste)
  boot_p_Other <- rnorm(10000, p.Other.mean, p.Other.ste)
  boot_t_Other <- rnorm(10000, t.Other.mean, t.Other.ste)
  boot_diff <- (boot_p_TSC / boot_t_TSC) - (boot_p_Other / boot_t_Other)
  p_boot <- if (boot_dir == "greater") mean(boot_diff <= 0) else mean(boot_diff > 0)

  cat(sprintf(
    "[Fig6 RPPA] %-6s | Phos: Other=%+.3f+/-%.4f TSC=%+.3f+/-%.4f (p=%.2e) | Prot: Other=%+.3f+/-%.4f TSC=%+.3f+/-%.4f (p=%.2e) | %s boot p=%.4f\n",
    label_name,
    p.Other.mean + 1, p.Other.ste, p.TSC.mean + 1, p.TSC.ste, p_phos,
    t.Other.mean + 1, t.Other.ste, t.TSC.mean + 1, t.TSC.ste, p_prot,
    ratio_title, p_boot
  ))

  df_bar <- rbind(
    data.frame(group = "TSC",   data = "Phospho", mu_1 = p.TSC.mean + 1,   se_1 = p.TSC.ste),
    data.frame(group = "Other", data = "Phospho", mu_1 = p.Other.mean + 1, se_1 = p.Other.ste),
    data.frame(group = "TSC",   data = "Prot",    mu_1 = t.TSC.mean + 1,   se_1 = t.TSC.ste),
    data.frame(group = "Other", data = "Prot",    mu_1 = t.Other.mean + 1, se_1 = t.Other.ste)
  )
  gb1 <- ggplot(df_bar, aes(x = group, y = mu_1, fill = group)) +
    geom_col() + facet_wrap(vars(data)) + ylim(bar_ylim) +
    geom_errorbar(aes(ymin = mu_1 - se_1, ymax = mu_1 + se_1), width = 0.4, position = position_dodge(0.9)) +
    labs(title = label_name, x = NULL, y = bar_ylab) +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none")

  df_viol <- rbind(
    data.frame(group = "TSC",   val = boot_p_TSC / boot_t_TSC),
    data.frame(group = "Other", val = boot_p_Other / boot_t_Other)
  )
  gb2 <- ggplot(df_viol, aes(x = group, y = val, fill = group)) +
    geom_violin() + ylim(viol_ylim) +
    labs(title = ratio_title, x = NULL, y = viol_ylab) +
    theme_classic() +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "none")

  pdf(file.path(FIG_DIR, out_pdf), width = 6.5, height = 3.5)
  print(gb1 + gb2)
  dev.off()
  cat("[saved]", out_pdf, "\n")
}

# Panels D & E: RPS6 (pRPS6/RPS6) & 4EBP1 (p4EBP1/4EBP1)
plot_rppa_pair(
  "RPS6", "pRPS6/RPS6",
  subset(TCGA.Prot.drivers.Phos, Name == "RPS6")[1:2, ],
  subset(TCGA.Prot.drivers.Prot, Name == "RPS6")[1, , drop = FALSE],
  FALSE, "greater", c(0, 2), c(-2, 2), "Fig6D_TCGA_TSC_Prot_RPS6.pdf"
)
plot_rppa_pair(
  "4EBP1", "p4EBP1/4EBP1",
  subset(TCGA.Prot.drivers.Phos, Name == "EIF4EBP1")[1:3, ],
  subset(TCGA.Prot.drivers.Prot, Name == "EIF4EBP1")[1, , drop = FALSE],
  FALSE, "greater", c(0, 2), c(0, 4), "Fig6E_TCGA_TSC_Prot_4EBP.pdf"
)

# Panel F: AKT (AKT*_PS473 phospho probes & total AKT1/2/3, matching Figure 6F)
akt_phos <- subset(TCGA.Prot.drivers.Phos, grepl("^AKT.*PS473$", Gene))
akt_prot <- subset(TCGA.Prot.drivers.Prot, grepl("^AKT[123]$", Gene))
plot_rppa_pair(
  "AKT", "pAKT/AKT", akt_phos, akt_prot,
  TRUE, "less", c(-1, 2), c(-6, 0), "Fig6F_TCGA_TSC_Prot_AKT.pdf",
  bar_ylab = "Relative levels (a.u.)",
  viol_ylab = "phospho-Protein / Protein (arb. units)"
)

cat("[done] Figure 6 human HCC pipeline finished.\n")
