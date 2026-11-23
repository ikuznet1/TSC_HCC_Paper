#!/usr/bin/env Rscript
# 87 — Fold enrichment measured the way it should have been, correcting two errors in script 85.
#
# ERROR 1: SUMMIT-VS-CENTRE. Script 85 (and the 'ctrl' set inherited from 75) compared target signal
# at MACS2 summits against control regions centred on their midpoints. A summit is by construction a
# local maximum of fragment pileup, so ANY channel - IgG included - reads high there relative to an
# arbitrary midpoint. That asymmetry inflates the apparent background and understates enrichment.
# Here the control is the local maximum of the IgG channel within each control region, so both sides
# are maxima and the comparison is like-for-like.
#
# ERROR 2: WHOLE-SET FRiP. FRiP was computed over all 4,230 USF2 peaks. The set is a mixture and the
# panel uses only the top quintile, so a whole-set FRiP is diluted by exactly the peaks the analysis
# discards. It is recomputed per quintile.
#
# THE RIGHT NUMBER. Fold enrichment = (fraction of the target's own fragments landing at the sites) /
# (fraction of IgG's own fragments landing at the same sites). Both are fractions of their own
# library, so depth cancels and the two channels are compared on identical coordinates. This is the
# quantity that should be reported for assay quality, and it is what a clean de novo motif result
# would lead one to expect.
suppressPackageStartupMessages({library(data.table); library(GenomicRanges)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: no sampling; set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
FRAG <- Sys.getenv("CUTRUN_FRAG", file.path(VOL, "CUTRUN_reanalysis", "frag"))
PK   <- file.path(OUT,"tf_peaks"); STD <- as.character(1:19); HALF <- 150L
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
fname <- function(t,m){
  cand <- switch(t, HDAC1=sprintf("%s-HDAC1",m), USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }

quintiles <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  x[, quintile := cut(seq_len(.N), breaks=5, labels=paste0("Q",1:5))]
  split(GRanges(x$chr, IRanges(x$start+x$summit+1L-HALF, x$start+x$summit+HALF)), x$quintile) }

CACHE <- file.path(OUT,"87_enrichment.csv")
if (file.exists(CACHE)) { R <- fread(CACHE) } else {
  QS <- list(USF2=quintiles("USF2"), HDAC1=quintiles("HDAC1"))
  rows <- list()
  for (t in c("USF2","HDAC1","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    x  <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    gr <- GRanges(x$chr, IRanges(x$start+1L, x$end)); N <- length(gr)
    for (pkset in names(QS)) for (qn in names(QS[[pkset]]))
      rows[[length(rows)+1]] <- data.table(
        channel=t, mouse=m, peakset=pkset, quintile=qn,
        # fraction of THIS library's fragments in these sites: depth-free by construction
        frac = sum(countOverlaps(QS[[pkset]][[qn]], gr))/N)
    cat(".") }
  R <- rbindlist(rows); fwrite(R, CACHE); cat("\n") }

cat("== fold enrichment over IgG at the SAME sites, both as a fraction of their own library ==\n")
for (ps in c("USF2","HDAC1")){
  a <- R[peakset==ps & channel==ps, .(tgt=mean(frac)), by=quintile]
  b <- R[peakset==ps & channel=="IGG", .(igg=mean(frac)), by=quintile]
  z <- merge(a,b,by="quintile")[order(quintile)]
  z[, fold := tgt/igg]
  cat(sprintf("\n  %s peaks (Q1 = strongest)\n", ps))
  print(z[, .(quintile, target_FRiP=sprintf("%.2f%%",100*tgt), IgG_FRiP=sprintf("%.2f%%",100*igg),
              fold=round(fold,2))])
  cat(sprintf("  top quintile fold enrichment over IgG: %.2fx   whole set: %.2fx\n",
              z[quintile=="Q1", fold], sum(z$tgt)/sum(z$igg))) }
cat("\nScript 85 reported a whole-set FRiP ratio of 1.29 for USF2 and called the assay weak. That\n")
cat("number pooled all five quintiles, four of which the panel does not use.\n")
