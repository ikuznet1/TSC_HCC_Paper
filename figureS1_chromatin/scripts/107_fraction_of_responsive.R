#!/usr/bin/env Rscript
# 107 — What share of the H3K27ac response could USF2/HDAC1 occupancy explain?
#
# WHY THIS REPLACES THE "EXPECTED IF BOUND" REFERENCE. The panel drew a band at 100%, the level of
# each factor's own binding sites, as the value expected if the published model were right. That is a
# strawman: the model would be satisfied by a subset of responsive regions at partial occupancy, and
# nobody claims every responsive region is occupied as densely as the factor's best sites. Testing
# against it makes the negative look stronger than it is. The interpretable quantity is instead the
# fraction of responsive regions that carry a site at all, which needs no assumed occupancy level.
#
# THE CONFOUND, STATED PLAINLY. This is peak overlap, and peak calling is depth- and
# accessibility-thresholded, so more accessible regions are more likely to be called at equal true
# occupancy - and the responsive regions ARE more accessible. Earlier in this analysis the same
# metric gave OR 11.4 against an unmatched background, 3.57 matched, and 1.09 by focal signal, so it
# cannot carry the quantitative claim on its own. It is reported here as a descriptive companion to
# the signal-based bound, against a promoter- and abundance-matched comparator, with both the
# confident and the full peak sets so the reader can see how much the answer depends on that choice.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control sampling, as in 75/91
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
PK  <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)

k <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]
tb <- as.data.table(k$tab); gr <- k$gr
gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlevelsStyle(gg) <- "NCBI"; gg <- gg[seqnames(gg) %in% STD]
prom <- resize(resize(gg,1,fix="start"), 2000, fix="center")
tb[, `:=`(idx=.I, isP=countOverlaps(gr, prom) > 0)]
tb[, gain := FDR < 0.1 & logFC > 0]
br <- quantile(tb$logCPM, seq(0,1,length.out=11)); br[1] <- -Inf; br[11] <- Inf
tb[, dec := cut(logCPM, br, labels=FALSE)]

# comparator: unchanged regions matched to the gaining set on promoter status and abundance decile
G <- tb[gain == TRUE]; pool <- tb[FDR > 0.5]
need <- G[, .N, by=.(dec, isP)]
ctrl <- unlist(lapply(seq_len(nrow(need)), function(i){
  p <- pool[dec == need$dec[i] & isP == need$isP[i], idx]
  if (!length(p)) return(integer(0)); sample(p, min(need$N[i], length(p))) }))
C <- tb[idx %in% ctrl]
cat(sprintf("gaining regions %s | matched unchanged regions %s\n",
            format(nrow(G), big.mark=","), format(nrow(C), big.mark=",")))

peaks <- function(t, confident){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  if (confident) x <- x[seq_len(ceiling(.N/5))]
  s <- GRanges(paste0("chr",x$chr), IRanges(x$start+x$summit+1L, width=1L))
  if (confident && t == "USF2"){
    h <- vcountPattern("CACGTG", getSeq(GN, resize(s, 301, fix="center"))) > 0; s <- s[h] }
  GRanges(sub("^chr","",as.character(seqnames(s))), IRanges(start(s)-150L, start(s)+150L)) }

for (t in c("USF2","HDAC1")) for (conf in c(TRUE, FALSE)){
  S <- peaks(t, conf)
  fg <- mean(countOverlaps(gr[G$idx], S) > 0); fc <- mean(countOverlaps(gr[C$idx], S) > 0)
  tab <- matrix(c(sum(countOverlaps(gr[G$idx], S) > 0), nrow(G)-sum(countOverlaps(gr[G$idx], S) > 0),
                  sum(countOverlaps(gr[C$idx], S) > 0), nrow(C)-sum(countOverlaps(gr[C$idx], S) > 0)),
                nrow=2)
  ft <- fisher.test(tab)
  cat(sprintf("\n%-6s %-18s sites %s\n", t, if (conf) "(confident set)" else "(full peak set)",
              format(length(S), big.mark=",")))
  cat(sprintf("   responsive regions carrying a site : %5.1f%%\n", 100*fg))
  cat(sprintf("   matched unchanged regions          : %5.1f%%\n", 100*fc))
  cat(sprintf("   odds ratio %.2f (95%% CI %.2f-%.2f), p = %.2g\n",
              ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value)) }
cat("\nEven at its largest, the share of responsive regions carrying a site bounds how much of the\n")
cat("H3K27ac response this mechanism could account for.\n")
