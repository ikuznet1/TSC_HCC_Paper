#!/usr/bin/env Rscript
# 70 — Out-of-sample RNA agreement for ATAC-differential loci (dKO vs TFE3 KO).
#
# Upstream provenance script generating data/70_atac_rna_agreement.csv (input to Panel S1I via
# 72_panel_atac_v2.R). Requires data/21_top_regions.csv and bulk RNA-seq kallisto quantifications.
#
# Environment variables:
#   FIGS1_ROOT  package root (default: current working directory)
#   RNA_DIR     directory containing <mouse>_output/abundance.tsv files
#   TX2GENE     path to transcript-to-gene TSV mapping file
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: no stochastic step
ROOT <- Sys.getenv("FIGS1_ROOT", ".")
OUT  <- file.path(ROOT, "data")
RNA  <- Sys.getenv("RNA_DIR", "")
T2G  <- Sys.getenv("TX2GENE", "")
if (!nzchar(RNA) || !dir.exists(RNA))
  stop("Set RNA_DIR to the directory of per-mouse kallisto <mouse>_output/abundance.tsv files.")
if (!nzchar(T2G) || !file.exists(T2G))
  stop("Set TX2GENE to the path of the transcript-to-gene TSV mapping file.")

R <- fread(file.path(OUT,"21_top_regions.csv"))[FDR < 0.1]
gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene); seqlevels(gg) <- sub("^chr","",seqlevels(gg))
gg$symbol <- unname(suppressMessages(AnnotationDbi::mapIds(org.Mm.eg.db,names(gg),"SYMBOL","ENTREZID")))
gg <- gg[!is.na(gg$symbol)]; tss <- resize(gg,1,fix="start")
near <- function(S){ G <- GRanges(as.character(S$seqnames), IRanges(S$start,S$end))
  nn <- distanceToNearest(G,tss); ok <- !is.na(subjectHits(nn)) & mcols(nn)$distance<25000
  unique(gg$symbol[subjectHits(nn)[ok]]) }
closing <- near(R[direction=="down"]); opening <- near(R[direction=="up"])

t2g <- fread(T2G, header=FALSE, col.names=c("tx","symbol"))[symbol != ""]
MOUSE <- c("1741","1746","1751","1708","1744","1754"); GEN <- c(rep("TFE3",3), rep("dKO",3))
mat <- NULL
for (s in MOUSE){
  a <- fread(file.path(RNA, sprintf("%s_output", s), "abundance.tsv"))
  a[, tx := sub("[.].*$","", target_id)]
  g <- merge(a, t2g, by="tx")[, .(n=sum(est_counts)), by=symbol]
  v <- setNames(g$n, g$symbol)
  mat <- if (is.null(mat)) as.matrix(v) else cbind(mat, v[rownames(mat)]) }
colnames(mat) <- MOUSE; mat[is.na(mat)] <- 0
cpm <- t(t(mat)/colSums(mat))*1e6; cpm <- cpm[rowMeans(cpm) >= 1, ]
lfc <- log2((rowMeans(cpm[, MOUSE[GEN=="dKO"]])+1) / (rowMeans(cpm[, MOUSE[GEN=="TFE3"]])+1))

cl <- intersect(closing, names(lfc)); op <- intersect(opening, names(lfc))
oth <- lfc[!names(lfc) %in% c(cl, op)]
cat("== RNA, dKO vs TFE3 KO (same contrast as the ATAC) ==\n\n")
cat(sprintf("%-22s %5s  %14s  %10s\n", "set", "n", "median log2FC", "p"))
for (nm in c("closing (ATAC down)","opening (ATAC up)")){
  v <- if (grepl("closing", nm)) lfc[cl] else lfc[op]
  cat(sprintf("%-22s %5d  %+14.3f  %10.4g\n", nm, length(v), median(v),
              wilcox.test(v, oth)$p.value)) }
cat(sprintf("%-22s %5d  %+14.3f  %10s\n", "all other genes", length(oth), median(oth), "-"))

D <- data.table(gene=cl, lfc=round(lfc[cl],3),
                cpm_TFE3=round(rowMeans(cpm[cl, MOUSE[GEN=="TFE3"], drop=FALSE])),
                cpm_dKO =round(rowMeans(cpm[cl, MOUSE[GEN=="dKO"],  drop=FALSE])))[order(lfc)]
E <- data.table(gene=op, lfc=round(lfc[op],3))[order(-lfc)]
cat(sprintf("\n%d of %d closing genes go down; binomial p = %.3g\n",
            sum(D$lfc < 0), nrow(D), binom.test(sum(D$lfc<0), nrow(D))$p.value))
cat(sprintf("%d of %d opening genes go up; binomial p = %.3g\n",
            sum(E$lfc > 0), nrow(E), binom.test(sum(E$lfc>0), nrow(E))$p.value))
fwrite(rbind(D[, .(gene, lfc, dir="closing")], E[, .(gene, lfc, dir="opening")]),
       file.path(OUT,"70_atac_rna_agreement.csv"))
cat("\nDONE 70.\n")
