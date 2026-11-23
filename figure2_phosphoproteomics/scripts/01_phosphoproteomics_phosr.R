#!/usr/bin/env Rscript
# ==============================================================================
# Figure 2 (Panels A, B, C, D) — Mouse Liver TMT10 Phosphoproteomics (PhosR)
# ==============================================================================
# Inputs (bundled in data/):
#   - Phosphoproteomics_peptides.csv   (Proteome Discoverer 3.1 peptide report)
#   - Phospho_omics_mapping.csv        (UniProt accession -> mouse gene symbol)
#
# External reference required for flanking 31-aa kinase-motif extraction:
#   - gencode.vM36.pc_translations.fa  (set via GENCODE_FASTA env var, or place
#     in figure2_phosphoproteomics/data/gencode.vM36.pc_translations.fa).
#     Download from:
#     https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.pc_translations.fa.gz
#
# Bug fixes vs. legacy Figure_5.r:
#   - Replaced all hardcoded /Users/ikuz paths with script-relative paths.
#   - Fixed variable-name typo `geneSet` -> `geneset` in pathway enrichment block.
# ==============================================================================

suppressPackageStartupMessages({
  library(PhosR)
  library(stringr)
  library(org.Mm.eg.db)
  library(seqinr)
  library(ggplot2)
  library(limma)
  library(directPA)
  library(reactome.db)
  library(annotate)
  library(EnhancedVolcano)
  library(viridis)
  library(pheatmap)
  library(RColorBrewer)
  library(SummarizedExperiment)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) > 0) dirname(normalizePath(f[1])) else getwd()
}

FIG2_ROOT <- Sys.getenv("FIG2_ROOT", normalizePath(file.path(get_script_dir(), "..")))
DATA_DIR  <- file.path(FIG2_ROOT, "data")
FIG_DIR   <- file.path(FIG2_ROOT, "figures")
OUT_DIR   <- file.path(FIG2_ROOT, "outputs")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

GENCODE_FASTA <- Sys.getenv("GENCODE_FASTA", file.path(DATA_DIR, "gencode.vM36.pc_translations.fa"))
if (!file.exists(GENCODE_FASTA)) {
  stop(
    "Missing GENCODE mouse protein-coding translations FASTA:\n  ", GENCODE_FASTA, "\n",
    "Download & gunzip from:\n",
    "  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.pc_translations.fa.gz\n",
    "and place it at ", file.path(DATA_DIR, "gencode.vM36.pc_translations.fa"),
    " (or set GENCODE_FASTA=/path/to/gencode.vM36.pc_translations.fa)."
  )
}

cat("[Fig2] Reading GENCODE translations:", GENCODE_FASTA, "\n")
translations <- read.fasta(file = GENCODE_FASTA, seqtype = "AA")
names(translations) <- unlist(lapply(str_split(names(translations), "\\|"), "[[", 7))

# ==============================================================================
# 1. Load & Parse Phosphopeptide Report
# ==============================================================================
data <- read.csv(file.path(DATA_DIR, "Phosphoproteomics_peptides.csv"))
data <- data[data$Modifications.in.Master.Proteins != "", ]
data <- data[!is.na(data$Abundances..Normalized...F1..131..Sample..KO), ]

# Split multi-phosphorylated peptides into site-level rows
mods <- data$Modifications.in.Master.Proteins
mods <- unlist(lapply(str_split(mods, "\\];"), "[[", 1))
phos_sites_peptide <- unlist(lapply(str_split(mods, "xPhospho"), "[[", 1))
phos_sites_peptide <- as.numeric(unlist(lapply(str_split(phos_sites_peptide, "\\ "), "[[", 2)))
mods <- unlist(lapply(str_split(mods, "xPhospho "), "[[", 2))
mods <- gsub("\\[|\\]", "", mods)
mods <- str_split(mods, ";\\ ")
to_pad <- phos_sites_peptide - unlist(lapply(mods, length))
for (i in which(to_pad > 0)) {
  mods[[i]] <- c(mods[[i]], rep("S", to_pad[i]))
}

mods <- unlist(mods)
site <- suppressWarnings(as.numeric(gsub("[A-Z]", "", mods)))
residue <- gsub("[0-9]", "", mods)

abundances <- as.matrix(data[, 20:29])
peptide <- data$Annotated.Sequence
master.protein <- data$Positions.in.Master.Proteins

abundances <- abundances[rep(seq_along(phos_sites_peptide), phos_sites_peptide), ]
peptide <- peptide[rep(seq_along(phos_sites_peptide), phos_sites_peptide)]
master.protein <- master.protein[rep(seq_along(phos_sites_peptide), phos_sites_peptide)]

keep_valid <- !is.na(site)
abundances <- abundances[keep_valid, ]
residue <- residue[keep_valid]
peptide <- peptide[keep_valid]
master.protein <- master.protein[keep_valid]
site <- site[keep_valid]

sample_names <- unlist(lapply(str_split(colnames(abundances), "F1"), "[[", 2))
sample_names <- gsub("Sample..", "_", sample_names)
sample_names <- gsub("\\..", "", sample_names)
sample_group <- unlist(lapply(str_split(sample_names, "_"), "[[", 2))
colnames(abundances) <- sample_names

peptide <- gsub("\\[|\\]|\\.|-", "", peptide)
master.protein <- unlist(lapply(str_split(master.protein, "\\ "), "[[", 1))

mapping <- read.csv(file.path(DATA_DIR, "Phospho_omics_mapping.csv"))
gene_symbols <- unlist(lapply(str_split(mapping[match(master.protein, mapping$Entry), "Entry.Name"], "_"), "[[", 1))
alt_symbols  <- unlist(lapply(str_split(mapping[match(master.protein, mapping$Entry), "Gene.Names"], "\\ "), "[[", 1))

labels <- paste0(gene_symbols, ";", residue, site, ";", peptide)
n_occur <- data.frame(table(labels), stringsAsFactors = FALSE)

keep <- integer(nrow(n_occur))
abundances_final <- matrix(NA_real_, nrow = nrow(n_occur), ncol = ncol(abundances))
for (j in seq_len(nrow(n_occur))) {
  idx <- which(labels == n_occur$labels[j])
  keep[j] <- idx[1]
  abundances_final[j, ] <- if (length(idx) > 1) colSums(abundances[idx, , drop = FALSE]) else abundances[idx, ]
}
colnames(abundances_final) <- colnames(abundances)
rownames(abundances_final) <- labels[keep]
residue <- residue[keep]
peptide <- peptide[keep]
site <- site[keep]
symbols <- gene_symbols[keep]
alt_symbols <- alt_symbols[keep]

# Extract 31-aa flanking sequences (+/- 15 aa around phosphosite)
flanking <- character(length(site))
for (i in seq_along(site)) {
  gene_to_pull <- str_to_title(alt_symbols[i])
  idx <- which(names(translations) == gene_to_pull)
  if (length(idx) == 0) {
    flanking[i] <- paste(rep("-", 31), collapse = "")
    next
  }
  candidate_translations <- lapply(translations[idx], paste, collapse = "")
  matched <- unlist(candidate_translations[grepl(peptide[i], candidate_translations, fixed = TRUE)])
  if (length(matched) == 0) {
    partial_pep <- substr(peptide[i], 2, nchar(peptide[i]) - 2)
    matched <- unlist(candidate_translations[grepl(partial_pep, candidate_translations, fixed = TRUE)])
  }
  if (length(matched) == 0) {
    flanking[i] <- paste(rep("-", 31), collapse = "")
    next
  }
  ok_pos <- substr(matched, site[i], site[i]) == residue[i]
  if (any(ok_pos)) {
    tp <- paste0(paste(rep("-", 15), collapse = ""), matched[ok_pos][1], paste(rep("-", 15), collapse = ""))
    flanking[i] <- substr(tp, site[i], site[i] + 30)
  } else {
    site_t <- site[i] + 1
    ok_pos <- substr(matched, site_t, site_t) == residue[i]
    if (!any(ok_pos)) {
      idy <- gregexpr(peptide[i], matched, fixed = TRUE)
      offset <- gregexpr("S", peptide[i])[[1]][1] - 1
      idy <- unlist(lapply(idy, "[[", 1)) + offset
      idz <- which.min(abs(idy - site[i]))
      site_t <- idy[idz]
      tp <- paste0(paste(rep("-", 15), collapse = ""), matched[idz], paste(rep("-", 15), collapse = ""))
      flanking[i] <- substr(tp, site_t, site_t + 30)
    } else if (!grepl(peptide[i], matched[ok_pos][1], fixed = TRUE)) {
      flanking[i] <- paste(rep("-", 31), collapse = "")
    } else {
      tp <- paste0(paste(rep("-", 15), collapse = ""), matched[ok_pos][1], paste(rep("-", 15), collapse = ""))
      flanking[i] <- substr(tp, site_t, site_t + 30)
    }
  }
}

# ==============================================================================
# 2. Panel A — RUV Batch Correction & PCA
# ==============================================================================
ppe <- PhosphoExperiment(
  assays = list(Quantification = as.matrix(log(abundances_final + 1))),
  Sequence = flanking, GeneSymbol = symbols, Residue = residue, Site = site
)
ppe_filtered <- selectGrps(ppe, sample_group, 0.5, n = 1)

sites_all <- paste0(GeneSymbol(ppe_filtered), ";", Residue(ppe_filtered), Site(ppe_filtered), ";")
design <- model.matrix(~ sample_group - 1)
data("SPSs")
ctl <- which(sites_all %in% SPSs)
ppe_norm_all <- RUVphospho(ppe_filtered, M = design, k = 2, ctl = ctl)

g_pca <- plotQC(
  SummarizedExperiment::assay(ppe_norm_all, "normalised"),
  grps = sample_group, labels = colnames(ppe_filtered), panel = "pca"
) + ggplot2::ggtitle("After batch correction") + theme_classic()

pdf(file.path(FIG_DIR, "Fig2A_Phospho_omics_PCA.pdf"), width = 5, height = 4)
print(g_pca)
dev.off()

# ==============================================================================
# 3. Panel B — Differential Phosphorylation (excluding knocked-out TSC1)
# ==============================================================================
not_TSC1 <- which(symbols != "TSC1")
ppe_no_tsc1 <- PhosphoExperiment(
  assays = list(Quantification = as.matrix(log(abundances_final[not_TSC1, ] + 1))),
  Sequence = flanking[not_TSC1], GeneSymbol = symbols[not_TSC1],
  Residue = residue[not_TSC1], Site = site[not_TSC1]
)
sites <- paste0(GeneSymbol(ppe_no_tsc1), ";", Residue(ppe_no_tsc1), Site(ppe_no_tsc1), ";")
ctl <- which(sites %in% SPSs)
ppe_norm <- RUVphospho(ppe_no_tsc1, M = design, k = 2, ctl = ctl)

data("PhosphoSitePlus")
X <- model.matrix(~ sample_group - 1)
fit <- lmFit(SummarizedExperiment::assay(ppe_norm, "normalised"), X)
contrast.matrix1 <- makeContrasts(sample_groupKO - sample_groupControl, levels = X)
fit1 <- contrasts.fit(fit, contrast.matrix1)
table.KOvsCNTRL <- topTable(eBayes(fit1), number = Inf)
write.csv(table.KOvsCNTRL, file.path(OUT_DIR, "phospho_KO_vs_Control_limma.csv"))

label_plot_a <- paste0(
  lapply(str_split(rownames(table.KOvsCNTRL), ";"), "[[", 1), "_",
  lapply(str_split(rownames(table.KOvsCNTRL), ";"), "[[", 2)
)

pdf(file.path(FIG_DIR, "Fig2B_Phospho_omics_volcano_without_TSC1.pdf"), width = 4, height = 8)
print(EnhancedVolcano(
  table.KOvsCNTRL, lab = label_plot_a,
  x = "logFC", y = "adj.P.Val", pCutoff = 0.05,
  FCcutoff = 0.1, ylim = c(0, 7), xlim = c(-2.5, 2.5)
))
dev.off()

# ==============================================================================
# 4. Panels C & D — Kinase-Substrate Scoring, Signalomes & AKT vs mTOR Density
# ==============================================================================
phospho <- SummarizedExperiment::assay(ppe_norm, "normalised")
phospho.mean <- meanAbundance(phospho, grps = sample_group)
aov <- matANOVA(mat = phospho, grps = sample_group)
idx <- (aov < 0.05) & (rowSums(phospho.mean > 0.5) > 0)
phospho.reg <- phospho[idx, , drop = FALSE]
phos.std <- standardise(phospho.reg)
rownames(phos.std) <- paste0(GeneSymbol(ppe_norm), ";", Residue(ppe_norm), Site(ppe_norm), ";")[idx]
phos.seq <- Sequence(ppe_norm)[idx]

pdf(file.path(FIG_DIR, "Fig2C_Kinase_substrate_relationship_without_TSC1.pdf"), width = 8, height = 8)
phos.matrices <- kinaseSubstrateScore(
  substrate.list = PhosphoSite.mouse, mat = phos.std, seqs = phos.seq,
  numMotif = 5, numSub = 1, verbose = FALSE
)
dev.off()

pdf(file.path(FIG_DIR, "Kinase_activity_by_sample.pdf"), width = 8, height = 8)
heatmap(phos.matrices$ksActivityMatrix)
dev.off()

set.seed(1)
phos.predMat <- kinaseSubstratePred(phos.matrices, top = 30, inclusion = 10, verbose = FALSE)
phos.predMat <- phos.predMat[unique(rownames(phos.predMat)), ]

pdf(file.path(FIG_DIR, "Kinase_module_circle.pdf"), width = 8, height = 8)
Signalomes_results <- Signalomes(
  KSR = phos.matrices, predMatrix = phos.predMat, exprsMat = phos.std,
  module_res = 8, KOI = c("MTOR", "AKT1"), verbose = FALSE
)
dev.off()

my_color_palette <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Accent"))
kinase_all_color <- my_color_palette(ncol(phos.matrices$combinedScoreMatrix))
names(kinase_all_color) <- colnames(phos.matrices$combinedScoreMatrix)
kinase_signalome_color <- kinase_all_color[colnames(phos.predMat)]

pdf(file.path(FIG_DIR, "Kinase_bubble.pdf"), width = 8, height = 4)
print(plotSignalomeMap(signalomes = Signalomes_results, color = kinase_signalome_color) +
  scale_size_continuous(range = c(0, 10)))
dev.off()

pdf(file.path(FIG_DIR, "Kinase_network.pdf"), width = 8, height = 8)
plotKinaseNetwork(KSR = phos.matrices, predMatrix = phos.predMat, threshold = 0.9, color = kinase_all_color, type = "chord")
dev.off()

# Panel D: Distribution of logFC across AKT vs mTOR signalome substrates
new_names <- paste0(
  unlist(lapply(str_split(rownames(table.KOvsCNTRL), ";"), "[[", 1)), ";",
  unlist(lapply(str_split(rownames(table.KOvsCNTRL), ";"), "[[", 2)), ";"
)
get_mean_lfc <- function(annot_names) {
  vapply(annot_names, function(s) mean(table.KOvsCNTRL$logFC[which(new_names == s)]), numeric(1))
}
AKT_changes  <- get_mean_lfc(rownames(Signalomes_results$Signalomes$AKT1$annotation))
MTOR_changes <- get_mean_lfc(rownames(Signalomes_results$Signalomes$MTOR$annotation))

df_dens <- rbind(
  data.frame(group = "AKT",  value = AKT_changes),
  data.frame(group = "MTOR", value = MTOR_changes)
)
write.csv(df_dens, file.path(OUT_DIR, "AKT_vs_MTOR_substrate_logFC.csv"), row.names = FALSE)

pdf(file.path(FIG_DIR, "Fig2D_Kinase_density.pdf"), width = 7.5, height = 3)
print(
  ggplot(df_dens, aes(value, colour = group, fill = group)) +
    geom_density(alpha = 0.1, bw = 0.1) +
    theme_classic() +
    xlim(-1.25, 1.25)
)
dev.off()

cat("[done] Figure 2 phosphoproteomics pipeline finished.\n")
