#!/usr/bin/env Rscript
# 19 — ATAC differential accessibility using genome-wide csaw sliding windows.
#
# Upstream provenance script generating data/19_atac_csaw.rds (which feeds
# 21_tfe3ko_vs_dko_full.R -> data/21_top_regions.csv -> Panel S1I).
# Requires raw Tn5-shifted ATAC BAM files and an mm10 blacklist BED file.
#
# Environment variables:
#   FIGS1_ROOT      package root (default: current working directory)
#   ATAC_BAM_DIR    directory containing 1.shifted.bam .. 12.shifted.bam
#   MM10_BLACKLIST  path to GRCm38/mm10 blacklist BED file
#
# WHY WINDOWS, NOT PEAKS. Calling peaks on the same libraries that are then tested selects regions
# using the data under test (double-dipping), which inflates false positives. csaw's design avoids
# this: count genome-wide in sliding windows, apply an INDEPENDENT filter (fold-enrichment over
# 10 kb background bins via filterWindowsGlobal), test, then merge windows into regions and
# combine p-values.
#
# CONTRAST. TFE3 KO vs dKO only. Both genotypes are Tfe3-null, isolating the effect of Tsc1
# loss on a TFE3-null background (the sole ATAC pair with matched library complexity and
# non-confounded depth).
suppressPackageStartupMessages({
  library(csaw); library(edgeR); library(GenomicRanges); library(rtracklayer)
  library(SummarizedExperiment); library(Rsamtools)
})
set.seed(20260809)                    # ANALYSIS_OK[seed]: fixed for reproducibility
ROOT <- Sys.getenv("FIGS1_ROOT", ".")
OUT  <- file.path(ROOT, "data")
A    <- Sys.getenv("ATAC_BAM_DIR", "")
BL   <- Sys.getenv("MM10_BLACKLIST", "")
if (!nzchar(A) || !dir.exists(A))
  stop("Set ATAC_BAM_DIR to the directory containing Tn5-shifted ATAC BAMs (1.shifted.bam..12.shifted.bam).")
if (!nzchar(BL) || !file.exists(BL))
  stop("Set MM10_BLACKLIST to the path of the GRCm38/mm10 blacklist BED file.")

MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- rep(c("WT","TSC","TFE3","dKO"), each=3)
STD <- as.character(1:19)
WIN <- 150L; SPACING <- 50L; BIN_BG <- 10000L   # 10kb bins estimate local background
FOLD_BG <- log2(3)                              # csaw convention: >=3x over background
TN5_EXT <- 1L; FDR_CUT <- 0.1
info <- data.frame(mouse=MOUSE, geno=GENO, bam=file.path(A, sprintf("%d.shifted.bam", 1:12)),
                   stringsAsFactors=FALSE)
sub <- info[info$geno %in% c("TFE3","dKO"),]
stopifnot(nrow(sub)==6, all(file.exists(sub$bam)))

blk <- import(BL); seqlevels(blk) <- sub("^chr","",seqlevels(blk))
blk <- blk[seqnames(blk) %in% STD]; seqlevels(blk) <- seqlevelsInUse(blk)
param <- readParam(pe="none", dedup=FALSE, minq=0, discard=blk, restrict=STD)
cat("[counting windows]\n")
win <- windowCounts(sub$bam, ext=TN5_EXT, width=WIN, spacing=SPACING, param=param)
colnames(win) <- sub$mouse
cat(sprintf("  %d raw windows | library totals %s\n", nrow(win),
            paste(sprintf("%.1fM", colSums(assay(win))/1e6), collapse=" ")))

## ---- INDEPENDENT FILTER: fold over local background from 10kb bins ---------------------------
cat("[independent filter] fold-enrichment over 10kb-bin background\n")
bins <- windowCounts(sub$bam, bin=TRUE, width=BIN_BG, param=param)
filt <- filterWindowsGlobal(win, bins)
keep <- filt$filter > FOLD_BG
cat(sprintf("  kept %d of %d windows (%.2f%%) at >= %gx over background\n",
            sum(keep), nrow(win), 100*mean(keep), 2^FOLD_BG))
win <- win[keep,]
stopifnot(nrow(win) > 1000)

## ---- differential test under two independent normalisations ----------------------------------
grp <- factor(sub$geno, levels=c("TFE3","dKO")); des <- model.matrix(~grp)
merged <- mergeWindows(rowRanges(win), tol=500, max.width=5000)
run_de <- function(y, nm){
  y <- estimateDisp(y, des); fit <- glmQLFit(y, des, robust=TRUE)
  res <- glmQLFTest(fit, coef=2)
  comb <- combineTests(merged$ids, res$table)
  data.frame(norm=nm, windows=nrow(win), regions=length(comb$FDR),
             sig=sum(comb$FDR<FDR_CUT),
             up=sum(comb$FDR<FDR_CUT & comb$direction=="up"),
             down=sum(comb$FDR<FDR_CUT & comb$direction=="down"),
             median_lfc=median(res$table$logFC))
}
y_comp <- asDGEList(win); y_comp$samples$norm.factors <- normFactors(win, se.out=FALSE)
y_loess <- asDGEList(normOffsets(win, span=0.3, se.out=TRUE))
de <- rbind(run_de(y_comp,"composition (normFactors)"), run_de(y_loess,"trended loess (span=.3)"))
cat("\n=============== dKO vs TFE3 KO : Tsc1 loss on a TFE3-null background ===============\n")
print(de, row.names=FALSE, digits=4)
cat("  positive logFC = more accessible in dKO (i.e. attributable to Tsc1 loss)\n")

## ---- exact permutation: all 20 possible 3v3 labelings -----------------------------------------
m <- assay(win); libs <- colSums(m); cb <- combn(6,3)
stat <- function(i){ a <- rowSums(m[,i,drop=FALSE])/sum(libs[i]); b <- rowSums(m[,-i,drop=FALSE])/sum(libs[-i])
  mean(abs(log2((a+1e-9)/(b+1e-9)))) }
obs <- stat(which(sub$geno=="dKO")); nul <- apply(cb,2,stat)
cat(sprintf("\n[exact permutation] mean|lfc| = %.4f | rank %d of %d | p = %.3f (floor %.2f)\n",
            obs, sum(nul>=obs-1e-12), ncol(cb), sum(nul>=obs-1e-12)/ncol(cb), 1/ncol(cb)))

## ---- detectable effect bound ------------------------------------------------------------------
y <- estimateDisp(asDGEList(win), des)
bcv <- sqrt(y$common.dispersion)
cat(sprintf("[power] common BCV = %.3f at n=3v3; a null here bounds the effect, it does not prove absence\n", bcv))
saveRDS(list(win=win, de=de, info=sub), file.path(OUT,"19_atac_csaw.rds"))
cat("\nDONE 19.\n")
