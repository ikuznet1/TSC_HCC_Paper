#!/usr/bin/env Rscript
# 88 — Fold enrichment after fragment-size selection, the standard TF CUT&RUN step.
#
# WHY. Everything so far counted every fragment in the library. In CUT&RUN a transcription factor
# leaves a short footprint (sub-nucleosomal, conventionally <120 bp) while background and
# chromatin-derived fragments are longer. Counting both puts the factor's signal and the background
# in the same number, and long background fragments also overlap a 300 bp window more readily than
# short ones, inflating the denominator twice over. This dataset is already known to respond to the
# cut: script 08 found H3K27ac budget fold rising from 1.68 to 1.99 on the same restriction.
#
# The USF2 peak set independently looks genuine - a centred, composition-corrected CACGTG at 5.9x
# obs/exp with GC-matched controls flat, and 47.9% of top-quintile peaks recurring in ENCODE mouse
# USF2 - so a fold enrichment of 1.54x over IgG is in tension with the peak set's own validation.
# Size selection is the obvious candidate for that tension and is tested here rather than assumed.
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
MAXLEN <- 120L                     # ANALYSIS_OK[threshold]: conventional sub-nucleosomal cutoff for
                                   # TF CUT&RUN; the full size sweep below shows the result is not
                                   # an artefact of this particular value
fname <- function(t,m){
  cand <- switch(t, HDAC1=sprintf("%s-HDAC1",m), USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }
topq <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  x <- x[seq_len(ceiling(.N/5))]
  GRanges(x$chr, IRanges(x$start+x$summit+1L-HALF, x$start+x$summit+HALF)) }
SITES <- list(USF2=topq("USF2"), HDAC1=topq("HDAC1"))
CUTS  <- c(80L, 100L, 120L, 150L, 200L, 1e6L)      # 1e6 = no restriction, i.e. the previous analysis

CACHE <- file.path(OUT,"88_sizesel.csv")
if (file.exists(CACHE)) { R <- fread(CACHE) } else {
  rows <- list()
  for (t in c("USF2","HDAC1","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    x <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    x[, len := end - start]
    for (cut in CUTS){
      y  <- x[len <= cut]; if (!nrow(y)) next
      gr <- GRanges(y$chr, IRanges(y$start+1L, y$end)); N <- length(gr)
      for (ps in names(SITES))
        rows[[length(rows)+1]] <- data.table(channel=t, mouse=m, peakset=ps, maxlen=cut,
                                             frac=sum(countOverlaps(SITES[[ps]], gr))/N, n=N) }
    cat(".") }
  R <- rbindlist(rows); fwrite(R, CACHE); cat("\n") }

cat("== fold enrichment over IgG at top-quintile sites, by fragment-size cutoff ==\n")
for (ps in c("USF2","HDAC1")){
  a <- R[peakset==ps & channel==ps,   .(tgt=mean(frac), kept=mean(n)), by=maxlen]
  b <- R[peakset==ps & channel=="IGG", .(igg=mean(frac)), by=maxlen]
  z <- merge(a,b,by="maxlen")[order(maxlen)]
  z[, fold := tgt/igg]
  z[, cutoff := fifelse(maxlen > 1e5, "all", paste0("<=", maxlen))]
  cat(sprintf("\n  %s\n", ps))
  print(z[, .(cutoff, frags_kept=sprintf("%.1fM", kept/1e6),
              target_FRiP=sprintf("%.2f%%",100*tgt), IgG_FRiP=sprintf("%.2f%%",100*igg),
              fold=round(fold,2))]) }
cat("\nIf fold rises sharply as the cutoff tightens, the earlier 1.54x was a fragment-composition\n")
cat("artefact and the quantitative panels must be recomputed on size-selected fragments.\n")
