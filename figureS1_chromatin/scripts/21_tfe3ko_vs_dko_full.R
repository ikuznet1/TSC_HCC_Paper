#!/usr/bin/env Rscript
# 21 — TFE3 KO vs dKO: full differential accessibility analysis of the identifiable ATAC contrast.
#
# Upstream provenance script generating data/21_top_regions.csv (input to Panel S1I via
# 70_atac_rna_agreement.R and 72_panel_atac_v2.R) and data/21_regions.rds.
# Requires data/19_atac_csaw.rds from 19_atac_csaw_proper.R.
#
# Environment variables:
#   FIGS1_ROOT        package root (default: current working directory)
#   ENCODE_LIVER_DIR  (optional) directory containing ENCODE mouse liver BEDs
#                     (H3K27Ac_ENCFF279KZY.bed, H3K4me1_ENCFF470XUZ.bed, H3K4me3_ENCFF692VTG.bed)
suppressPackageStartupMessages({
  library(csaw); library(edgeR); library(GenomicRanges); library(rtracklayer)
  library(SummarizedExperiment)
})
set.seed(20260809)                    # ANALYSIS_OK[seed]: fixed for reproducibility
ROOT <- Sys.getenv("FIGS1_ROOT", ".")
OUT  <- file.path(ROOT, "data")
ENC  <- Sys.getenv("ENCODE_LIVER_DIR", "")
STD  <- as.character(1:19)
FDR_LADDER <- c(0.05, 0.1, 0.2, 0.3, 0.5)
rds <- file.path(OUT,"19_atac_csaw.rds")
if (!file.exists(rds))
  stop("Missing data/19_atac_csaw.rds - run 19_atac_csaw_proper.R with ATAC_BAM_DIR set first.")
z <- readRDS(rds); win <- z$win; info <- z$info
cat(sprintf("[input] %d filtered windows x %d libraries\n", nrow(win), ncol(win)))
print(info[,c("mouse","geno")], row.names=FALSE)

grp <- factor(info$geno, levels=c("TFE3","dKO")); des <- model.matrix(~grp)
y <- asDGEList(win); y$samples$norm.factors <- normFactors(win, se.out=FALSE)
y <- estimateDisp(y, des)
fit <- glmQLFit(y, des, robust=TRUE)
res <- glmQLFTest(fit, coef=2)
merged <- mergeWindows(rowRanges(win), tol=500, max.width=5000)
comb <- combineTests(merged$ids, res$table)
best <- getBestTest(merged$ids, res$table)
regions <- merged$regions
mcols(regions) <- cbind(as.data.frame(mcols(regions)), as.data.frame(comb))
regions$best_logFC <- res$table$logFC[best$rep.test]
cat(sprintf("\n[regions] %d merged regions from %d windows\n", length(regions), nrow(win)))

## ---- 1. FDR ladder ----------------------------------------------------------------------------
cat("\n=============== FDR LADDER (dKO vs TFE3 KO) ===============\n")
lad <- do.call(rbind, lapply(FDR_LADDER, function(q)
  data.frame(FDR=q, sig=sum(regions$FDR<q),
             up=sum(regions$FDR<q & regions$direction=="up"),
             down=sum(regions$FDR<q & regions$direction=="down"))))
print(lad, row.names=FALSE)
cat("  'up' = more accessible in dKO, i.e. attributable to Tsc1 loss on a Tfe3-null background.\n")
cat(sprintf("  smallest FDR attained anywhere: %.4f | smallest p: %.2e\n",
            min(regions$FDR), min(regions$PValue)))

## ---- 2. detectable effect size ----------------------------------------------------------------
bcv <- sqrt(y$common.dispersion)
n <- 3; alpha <- 0.05
mde <- 2^((qnorm(1-alpha/2)+qnorm(0.8)) * bcv * sqrt(2/n))
cat(sprintf("\n=============== DETECTABLE EFFECT ===============\n"))
cat(sprintf("  common BCV = %.3f ; at n=3v3, 80%% power, alpha=0.05 -> MDE ~ %.2f-fold\n", bcv, mde))
cat(sprintf("  observed |logFC| distribution: median %.3f, 90th pct %.3f, max %.3f\n",
            median(abs(res$table$logFC)), quantile(abs(res$table$logFC),.9), max(abs(res$table$logFC))))

## ---- 3. exact permutation (design floor is 1/20 = 0.05) ---------------------------------------
m <- assay(win); libs <- colSums(m); cb <- combn(6,3)
stat <- function(i){ a <- rowSums(m[,i,drop=FALSE])/sum(libs[i]); b <- rowSums(m[,-i,drop=FALSE])/sum(libs[-i])
  mean(abs(log2((a+1e-9)/(b+1e-9)))) }
obs <- stat(which(info$geno=="dKO")); nul <- apply(cb,2,stat)
cat(sprintf("\n[exact permutation] mean|lfc| %.4f | rank %d/%d | p=%.3f (floor %.2f)\n",
            obs, sum(nul>=obs-1e-12), ncol(cb), sum(nul>=obs-1e-12)/ncol(cb), 1/ncol(cb)))

## ---- 4. top regions and optional ENCODE liver overlap check -----------------------------------
ord <- order(regions$PValue)
top <- regions[ord][seq_len(min(200, length(regions)))]
cat(sprintf("\n=============== TOP 200 REGIONS BY P-VALUE ===============\n"))
if (nzchar(ENC) && dir.exists(ENC)) {
  NPC <- c("chrom","start","end","name","score","strand","fc","pval","qval","summit")
  rdb <- function(f){ x <- read.table(f, sep="\t", quote="", comment.char="#", col.names=NPC)
    g <- GRanges(sub("^chr","",x$chrom), IRanges(x$start+1L,x$end)); g <- g[seqnames(g) %in% STD]
    seqlevels(g) <- seqlevelsInUse(g); reduce(g) }
  known <- reduce(c(rdb(file.path(ENC,"H3K27Ac_ENCFF279KZY.bed")),
                    rdb(file.path(ENC,"H3K4me1_ENCFF470XUZ.bed")),
                    rdb(file.path(ENC,"H3K4me3_ENCFF692VTG.bed"))))
  cat(sprintf("  in ENCODE liver elements: %.1f%%  (all regions: %.1f%%)\n",
              100*mean(overlapsAny(top, known)), 100*mean(overlapsAny(regions, known))))
}
cat(sprintf("  direction: %d up / %d down in dKO\n",
            sum(top$direction=="up"), sum(top$direction=="down")))
cpm_w <- cpm(y, log=TRUE)
ridx <- split(seq_len(nrow(win)), merged$ids)
sep_frac <- vapply(ord[seq_len(min(200,length(regions)))], function(r){
  v <- colMeans(cpm_w[ridx[[r]], , drop=FALSE])
  mean(outer(v[info$geno=="dKO"], v[info$geno=="TFE3"], ">")) }, 0)
cat(sprintf("  per-mouse separation of top regions: %.0f%% show complete 3-vs-3 separation\n",
            100*mean(sep_frac %in% c(0,1))))
out <- as.data.frame(top)
want <- intersect(c("seqnames","start","end","num.tests","nWindows","PValue","FDR","direction","best_logFC"),
                  colnames(out))
write.csv(out[, want, drop=FALSE], file.path(OUT,"21_top_regions.csv"), row.names=FALSE)
saveRDS(regions, file.path(OUT,"21_regions.rds"))
cat("\nDONE 21.\n")
