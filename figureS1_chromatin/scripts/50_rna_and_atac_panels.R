#!/usr/bin/env Rscript
# 50 — Panel S1F (RNA concordance of genes near gained vs unchanged histone-mark regions).
#
# Comparison is gained (FDR < 0.1, logFC > 0) versus unchanged (FDR > 0.5), collapsed to one
# observation per 1-Mb locus so linked regions near the same gene are not double-counted.
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(patchwork)
})
# --- portable paths -------------------------------------------------------------------------------

# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
source(file.path(ROOT, "scripts", "_theme_S1.R"))
set.seed(20260809)                 # ANALYSIS_OK[seed]: no stochastic step; set for reproducibility
OUT <- file.path(ROOT, "data")
FIG <- file.path(ROOT, "figures")
th <- s1_theme()
stars <- function(p) ifelse(p < 1e-4, "***", ifelse(p < 1e-3, "**", ifelse(p < .05, "*", "n.s.")))
sv <- function(p,f,w,h){ ggsave(file.path(FIG,f),p,width=w,height=h,units="in",device=cairo_pdf)
                          cat("  wrote",f,"\n") }

## ---------- S1F (slot G): RNA response of genes near gained vs unchanged regions -----------------
suppressPackageStartupMessages({
  library(GenomicRanges); library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db)
})
BOXCACHE <- file.path(OUT, "50_rna_boxdata.csv")
if (file.exists(BOXCACHE)) {
  BOX <- fread(BOXCACHE); S <- fread(file.path(OUT,"50_rna_concordance_locus.csv"))
  cat("  reusing cached RNA concordance\n")
} else {
RES <- readRDS(file.path(OUT,"33_res.rds"))
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- rep(c("WT","TSC","TFE3","dKO"), each=3)
RNA_DIR <- Sys.getenv("RNA_DIR", "")
TX2GENE <- Sys.getenv("TX2GENE", "")
if (!nzchar(TX2GENE) || !file.exists(TX2GENE) || !nzchar(RNA_DIR) || !dir.exists(RNA_DIR)) {
  stop("Panel S1F cache (data/50_rna_boxdata.csv) is missing; set TX2GENE and RNA_DIR to recompute from kallisto quantifications.")
}
t2g <- fread(TX2GENE, header=FALSE, col.names=c("tx","symbol"))[symbol != ""]
mat <- NULL
for (s in MOUSE){
  a <- fread(file.path(RNA_DIR, sprintf("%s_output", s), "abundance.tsv"))
  a[, tx := sub("[.].*$","", target_id)]
  g <- merge(a, t2g, by="tx")[, .(n=sum(est_counts)), by=symbol]
  v <- setNames(g$n, g$symbol)
  mat <- if (is.null(mat)) as.matrix(v) else cbind(mat, v[rownames(mat)])
}
colnames(mat) <- MOUSE; mat[is.na(mat)] <- 0
cpm <- t(t(mat)/colSums(mat))*1e6
keep <- rowMeans(cpm) >= 1
cpm <- cpm[keep, ]
gm <- function(g) rowMeans(cpm[, MOUSE[GENO==g], drop=FALSE])
rna <- data.table(symbol=rownames(cpm), lfc=log2((gm("TSC")+1)/(gm("WT")+1)))

gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlevels(gg) <- sub("^chr","", seqlevels(gg))
gg$symbol <- unname(suppressMessages(AnnotationDbi::mapIds(org.Mm.eg.db, names(gg),"SYMBOL","ENTREZID")))
gg <- gg[!is.na(gg$symbol) & gg$symbol %in% rna$symbol]
tss <- resize(gg, 1, fix="start")

res <- list()
for (mk in c("H3K27Ac","H3K4me3")){
  k <- RES[[paste0(mk,"_TSC_WT")]]; tb <- k$tab
  cls <- ifelse(tb$FDR < 0.1 & tb$logFC > 0, "gained", ifelse(tb$FDR > 0.5, "unchanged", NA))
  ok  <- !is.na(cls)
  nn  <- distanceToNearest(k$gr[ok], tss)
  sel <- !is.na(subjectHits(nn)) & mcols(nn)$distance < 25000
  D <- data.table(symbol = gg$symbol[subjectHits(nn)[sel]],
                  class  = cls[ok][queryHits(nn)[sel]],
                  chr    = as.character(seqnames(k$gr[ok]))[queryHits(nn)[sel]],
                  mid    = start(k$gr[ok])[queryHits(nn)[sel]])
  D <- merge(D, rna, by="symbol")
  # a gene assigned to both classes by different regions is dropped, not double-counted
  D <- D[, if (uniqueN(class) == 1L) .SD[1] else .SD[0], by=symbol]
  D[, locus := paste(chr, mid %/% 1e6)]
  L <- D[, .(lfc=median(lfc), class=class[1]), by=.(locus, class)]
  g <- L[class=="gained", lfc]; u <- L[class=="unchanged", lfc]
  p <- wilcox.test(g, u)$p.value
  res[[mk]] <- data.table(mark=if (mk=="H3K27Ac") "H3K27ac" else mk,
                          class=c("gained","unchanged"),
                          n=c(length(g), length(u)), med=c(median(g), median(u)), p=p)
  assign(paste0("L_", mk), L)
  cat(sprintf("[%s] %d gained loci vs %d unchanged loci, median RNA log2FC %+.3f vs %+.3f, p=%.2g\n",
              mk, length(g), length(u), median(g), median(u), p))
}
S <- rbindlist(res)
fwrite(S, file.path(OUT,"50_rna_concordance_locus.csv"))
BOX <- rbindlist(list(
  data.table(mark="H3K27ac", L_H3K27Ac[, .(class, lfc)]),
  data.table(mark="H3K4me3", L_H3K4me3[, .(class, lfc)])))
fwrite(BOX, BOXCACHE)
}
BOX[, mark := factor(mark, levels=c("H3K27ac","H3K4me3"))]
BOX[, class := factor(class, levels=c("unchanged","gained"))]
ANN <- unique(S[, .(mark, p)]); ANN[, lab := stars(p)]
ANN[, y := BOX[, quantile(lfc, .93)]]
ANN[, mark := factor(mark, levels=c("H3K27ac","H3K4me3"))]
pG <- ggplot(BOX, aes(x=class, y=lfc, fill=class)) +
  geom_hline(yintercept=0, linewidth=.25, colour="grey60") +
  geom_boxplot(width=.5, outlier.size=.1, outlier.colour="grey75", linewidth=.2) +
  geom_text(data=ANN, aes(x=1.5, y=y, label=lab), inherit.aes=FALSE, size=S1_GEOM) +
  facet_wrap(~mark) +
  scale_fill_manual(values=c(unchanged="#BDBDBD", gained="#D7191C"), guide="none") +
  coord_cartesian(ylim=BOX[, quantile(lfc, c(.02,.98))]) +
  labs(x=NULL, y="RNA log2FC,\nTSC LKO vs WT",
       title="Transcription follows the mark") +
  th + theme(strip.text=element_text(), axis.text.x=element_text())
s1_save(pG, "S1G_rna_concordance.pdf", "G")
cat("\nDONE 50.\n")
