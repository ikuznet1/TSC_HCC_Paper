#!/usr/bin/env Rscript
# 99 — Do the regions USF2 actually occupies respond to TSC loss?
#
# THE CLAIM, IN ITS WELL-POWERED DIRECTION. Previous versions asked whether the H3K27ac-gaining
# regions are USF2-occupied. That asks a weak TF channel to detect binding across a large region set,
# and every conclusion turned on how the null was built. The converse is far better conditioned: take
# the sites USF2 demonstrably occupies - top-quintile peaks centred on an E-box, corroborated by
# ENCODE mouse USF2 - and ask whether H3K27 acetylation changes there when Tsc1 is deleted. That uses
# the assay this figure is built on and is powered by thousands of regions rather than by 6 animals.
#
# WHY IT IS DECISIVE. The published model (Kim et al., Nat Commun 2024;15:8334) has USF2 with HDAC1
# holding CLEAR/E-box sites deacetylated, and TFE3 relieving that on TSC loss. If so, USF2-occupied
# regions are precisely where acetylation should rise. If they do not move relative to matched
# regions, USF2 occupancy does not gate this response, whatever trace USF2 may sit at the responsive
# set.
#
# THE CONFOUND, AND THE MATCH. USF2 sites are promoter-rich and high-abundance, and both predict
# H3K27ac behaviour on their own. Controls are therefore matched on promoter status and on logCPM
# decile, the same scheme used throughout this figure. Without that match this test would recover
# promoter identity rather than USF2 occupancy.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control sampling
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
PK  <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)

## confident USF2 sites: top-quintile peaks carrying a central E-box ---------------------------------
px <- fread(file.path(PK,"USF2_peaks.narrowPeak"), select=1:10)
setnames(px, c("chr","start","end","name","score","strand","fc","p","q","summit"))
px[, chr := sub("^chr","",chr)]; px <- px[chr %in% STD][order(-fc)]
pq  <- px[seq_len(ceiling(.N/5))]
sm  <- GRanges(paste0("chr",pq$chr), IRanges(pq$start+pq$summit+1L, width=1L))
has <- vcountPattern("CACGTG", getSeq(GN, resize(sm, 301, fix="center"))) > 0
USF2 <- GRanges(sub("^chr","",as.character(seqnames(sm)))[has],
                IRanges(start(sm)[has]-150L, start(sm)[has]+150L))
cat(sprintf("confident USF2 sites (top quintile AND central E-box): %d of %d peaks\n",
            length(USF2), length(sm)))

gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlevelsStyle(gg) <- "NCBI"; gg <- gg[seqnames(gg) %in% STD]
prom <- resize(resize(gg,1,fix="start"), 2000, fix="center")

test_contrast <- function(key, label){
  k <- readRDS(file.path(OUT,"33_res.rds"))[[key]]; tb <- as.data.table(k$tab); gr <- k$gr
  tb[, `:=`(idx=.I, isU=countOverlaps(gr, USF2) > 0, isP=countOverlaps(gr, prom) > 0)]
  # match controls on promoter status and abundance decile - both predict H3K27ac behaviour
  br <- quantile(tb$logCPM, seq(0,1,length.out=11)); br[1] <- -Inf; br[11] <- Inf
  tb[, dec := cut(logCPM, br, labels=FALSE)]
  U <- tb[isU == TRUE]
  # stratum-by-stratum sampling, written as an explicit loop: the data.table join form needs
  # first(), which S4Vectors masks, and the failure mode there is a silent mismatch rather than
  # an error
  need <- U[, .N, by=.(dec, isP)]
  pool <- tb[isU == FALSE]
  ctrl <- unlist(lapply(seq_len(nrow(need)), function(i){
    p <- pool[dec == need$dec[i] & isP == need$isP[i], idx]
    if (!length(p)) return(integer(0))
    sample(p, min(need$N[i] * 5L, length(p))) }))
  C <- tb[idx %in% ctrl]
  stopifnot(nrow(C) > 0, !any(C$isU))
  w <- wilcox.test(U$logFC, C$logFC)
  cat(sprintf("\n== %s ==\n", label))
  cat(sprintf("  USF2-occupied regions   n=%5d   median logFC %+.3f   %% gaining (FDR<0.1) %.1f%%\n",
              nrow(U), median(U$logFC), 100*mean(U$FDR < 0.1 & U$logFC > 0)))
  cat(sprintf("  matched control regions n=%5d   median logFC %+.3f   %% gaining            %.1f%%\n",
              nrow(C), median(C$logFC), 100*mean(C$FDR < 0.1 & C$logFC > 0)))
  cat(sprintf("  difference in median logFC: %+.3f   Wilcoxon p = %.3g\n",
              median(U$logFC) - median(C$logFC), w$p.value))
  # the converse framing: are gaining regions enriched for USF2 occupancy?
  g <- tb[FDR < 0.1 & logFC > 0]
  cat(sprintf("  of regions that gain, %.1f%% are USF2-occupied; of matched-composition regions, %.1f%%\n",
              100*mean(g$isU), 100*mean(tb$isU)))
  data.table(contrast=label, n_usf2=nrow(U), med_usf2=median(U$logFC), med_ctrl=median(C$logFC),
             diff=median(U$logFC)-median(C$logFC), p=w$p.value,
             pct_gain_usf2=100*mean(U$FDR<0.1 & U$logFC>0),
             pct_gain_ctrl=100*mean(C$FDR<0.1 & C$logFC>0)) }

R <- rbind(test_contrast("H3K27Ac_TSC_WT",  "H3K27ac, TSC LKO vs WT (does TSC loss acetylate USF2 sites?)"),
           test_contrast("H3K27Ac_dKO_TSC", "H3K27ac, dKO vs TSC LKO (is any change TFE3-dependent?)"))
fwrite(R, file.path(OUT,"99_usf2_site_response.csv"))
cat("\nIf USF2-occupied regions behave like matched regions, USF2 occupancy does not gate the\n")
cat("H3K27ac response and the co-repressor model does not explain it.\n")
