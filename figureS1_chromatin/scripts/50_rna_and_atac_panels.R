#!/usr/bin/env Rscript
# 50 — S1G (RNA concordance) and S1I (ATAC), the two panels not covered by 47 or 49.
#
# S1G IS A CORRECTED VERSION OF AN EARLIER PANEL. The previous concordance test compared genes near
# regions GAINING the mark against genes near regions LOSING it. The spike-in analysis showed the
# "lost" class is not a loss at all - those regions rise 1.17-fold (H3K27ac) against an external
# reference, they just rise less than the genome-wide 1.92-fold, and TMM scaling then records them
# as decreases. Contrasting gained against lost therefore measured a gradient within a single
# upward shift while describing it as opposite regulation. The comparison here is gained versus
# UNCHANGED (FDR > 0.5), which asks the question the text actually makes: do genes whose regulatory
# regions gain the mark change transcription relative to genes whose regions do not.
#
# Observations are collapsed to one per 1-Mb locus. Regions are not independent - several fall near
# one gene, and neighbouring genes share domains - so the region-level p-value (1.3e-135 for H3K27ac)
# counts the same biological event repeatedly. Collapsing costs three orders of magnitude and is the
# honest number.
#
# S1I EXISTS BECAUSE THE TEXT CITES AN ATAC RESULT WITH NO PANEL BEHIND IT. It shows why only one of
# the four ATAC contrasts is testable. Separability is the fraction of genotype label assignments
# that sequencing depth alone would recover: at 1.0 depth and genotype are the same variable and no
# differential result can be attributed to biology. WT versus Tsc1-null sits at exactly 1.0 (every WT
# library is deeper than every Tsc1-null library), which is why that comparison is not reported.
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(patchwork)
})
# --- portable paths -------------------------------------------------------------------------------

VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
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

## ---------- S1G: RNA response of genes near gained vs unchanged regions --------------------------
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
t2g <- fread(Sys.getenv("TX2GENE", unset = stop(
       "Panel G's cache (data/50_rna_boxdata.csv) is missing, so this script is trying to recompute ",
       "from the raw RNA quantifications. Those are not distributed - they are ~12 GB of kallisto ",
       "output. Restore the cache, or set TX2GENE and RNA_DIR to point at the originals.")),
             header=FALSE, col.names=c("tx","symbol"))[symbol != ""]
mat <- NULL
for (s in MOUSE){
  a <- fread(sprintf(file.path(Sys.getenv("RNA_DIR", file.path(VOL, "TSC_RNASeq")),
                             "%s_output", "abundance.tsv"), s))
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

## ---------- S1I: which ATAC contrasts are testable, and the one result ----------------------------
ID <- fread(file.path(OUT,"02_atac_identifiability.csv"))
ID[, pair := paste(a, "vs", b)]
LBL <- c("WT vs TSC"="Tsc1-KO\nvs WT", "WT vs dKO"="DKO\nvs WT", "WT vs TFE3"="Tfe3-KO\nvs WT",
         "TSC vs TFE3"="Tfe3-KO\nvs Tsc1-KO", "TSC vs dKO"="DKO\nvs Tsc1-KO",
         "TFE3 vs dKO"="DKO vs\nTfe3-KO")
ID <- ID[pair %in% names(LBL)]
ID[, lab := LBL[pair]]
ID <- ID[order(-separability)]
ID[, lab := factor(lab, levels=lab)]
pI1 <- ggplot(ID, aes(x=lab, y=separability, fill=identifiable)) +
  geom_col(width=.65) +
  geom_hline(yintercept=1, linetype=2, linewidth=.3, colour="#D7191C") +
  annotate("text", x=1.0, y=1.045, label="depth alone recovers the genotype", size=S1_GEOM,
           hjust=0, colour="#D7191C") +
  scale_fill_manual(values=c(`TRUE`="#2C7BB6", `FALSE`="#BDBDBD"),
                    labels=c(`TRUE`="testable", `FALSE`="confounded"), name=NULL) +
  scale_y_continuous(limits=c(0,1.12), breaks=c(0,.5,1), expand=c(0,0)) +
  labs(x=NULL, y="depth separability",
       title="Only the Tfe3-null background is testable in ATAC") +
  th + theme(axis.text.x=element_text(), legend.position="bottom",
             legend.key.size=unit(3,"mm"), legend.text=element_text())
F <- fread(file.path(OUT,"21_fdr_ladder.csv"))
Fl <- melt(F, id.vars="FDR", measure.vars=c("up","down"), variable.name="dir", value.name="n")
Fl[, dir := factor(dir, levels=c("up","down"),
                   labels=c("more accessible in dKO","less accessible in dKO"))]
pI2 <- ggplot(Fl[FDR <= 0.2], aes(x=factor(FDR), y=n, fill=dir)) +
  geom_col(position=position_dodge(width=.7), width=.6) +
  geom_text(aes(label=n), position=position_dodge(width=.7), vjust=-.3, size=S1_GEOM) +
  scale_fill_manual(values=c("#B07AA1","#4D4D4D"), name=NULL) +
  scale_y_continuous(expand=expansion(mult=c(0,.28))) +
  labs(x="FDR threshold", y="differentially accessible regions",
       title="DKO vs Tfe3-KO, the one testable contrast") +
  th + theme(legend.position="bottom", legend.key.size=unit(3,"mm"),
             legend.text=element_text())
# S1I (ATAC identifiability) retired: the panel is not used in the figure.
# sv(pI1 | pI2, "S1I_atac_identifiability.pdf", 6.4, 2.7)
cat("\nDONE 50.\n")
