#!/usr/bin/env Rscript
# 79 — Species-matched validation of our USF2 peaks: no liftOver, no ortholog step.
#
# The published USF2/TFEB work (Kim et al., Nat Commun 2024;15:8334) keeps every ChIP comparison
# within one species rather than converting between them, which avoids the ambiguity that flat
# symbol-to-symbol ortholog tables introduce. ENCODE's mouse USF2 ChIP-seq is already on mm10, the
# same assembly as our CUT&RUN, so our peaks can be compared to it directly.
#
# The comparators are erythroleukaemia (MEL) and B-lymphoma (CH12) rather than liver, so only the
# cell-type-invariant core of USF2 binding should be shared and the absolute overlap will be modest.
# What matters is the CONTRAST: our USF2 peaks should overlap ENCODE USF2 more than our HDAC1 peaks
# do. HDAC1 has no mouse ENCODE dataset, so it can serve only as the negative here - it cannot be
# validated this way, which is stated rather than worked around.
suppressPackageStartupMessages({library(data.table); library(GenomicRanges)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: random control regions
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
ENC <- file.path(OUT,"encode_mouse"); PK <- file.path(OUT,"tf_peaks"); STD <- as.character(1:19)
rdenc <- function(f){
  x <- fread(cmd=sprintf("gzip -dc %s", shQuote(file.path(ENC,f))), select=1:3,
             col.names=c("chr","start","end"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD]
  reduce(GRanges(x$chr, IRanges(x$start+1L, x$end))) }
E <- reduce(c(rdenc("USF2_MEL_mm10.bed.gz"), rdenc("USF2_CH12_mm10.bed.gz")))
cat(sprintf("ENCODE mouse USF2 (MEL + CH12, mm10): %s merged regions, %.2f Mb\n\n",
            format(length(E),big.mark=","), sum(as.numeric(width(E)))/1e6))
ours <- function(t, top=TRUE){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  if (top) x <- x[seq_len(ceiling(.N/5))]
  GRanges(x$chr, IRanges(x$start+x$summit+1L-150L, x$start+x$summit+150L)) }
# control: the H3K27ac-tested regions, i.e. accessible liver chromatin, so the comparison is not
# simply "peaks are in open chromatin"
acc <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]$gr
cat(sprintf("%-30s %7s %14s %10s\n","peak set","n","%% hitting ENCODE USF2","fold vs accessible"))
base <- mean(countOverlaps(resize(acc[sample(length(acc), 5000)], 300, fix="center"), E) > 0)
for (t in c("USF2","HDAC1")){
  P <- ours(t); fr <- mean(countOverlaps(P, E) > 0)
  cat(sprintf("%-30s %7d %19.1f%% %10.2fx\n", paste("ours", t), length(P), 100*fr, fr/base)) }
cat(sprintf("%-30s %7d %19.1f%% %10s\n", "accessible liver regions", 5000, 100*base, "1.00x (ref)"))
cat("\nMEL and CH12 are not liver, so only cell-type-invariant USF2 sites are shared; the contrast\n")
cat("between our two peak sets is the informative quantity, not the absolute percentage.\n")
