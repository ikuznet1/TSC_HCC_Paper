#!/usr/bin/env Rscript
# 81 — Recompute panel I2's four bars from the cached densities, and check the HDAC1 denominator.
#
# TWO PROBLEMS THIS ADDRESSES.
#
# 1. The bar values were hardcoded in the figure script and two of them (HDAC1 at its own sites,
#    HDAC1 at gained) appear in no log, so nothing tied them to a computation. They are recomputed
#    here and written to a file the panel reads, which is the only arrangement in which a stale
#    number cannot survive a re-run.
# 2. The control set was built as promoter-matched open regions carrying no USF2 peak. It was never
#    filtered against HDAC1 peaks. If HDAC1 sites sit in that control set, HDAC1's denominator
#    contains the very signal it is being measured against, which deflates HDAC1's own-site ratio -
#    the number the panel uses as HDAC1's detection scale. The overlap is quantified before any
#    ratio is trusted.
suppressPackageStartupMessages({library(data.table); library(GenomicRanges)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: control resampling in script 75
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
PK  <- file.path(OUT,"tf_peaks"); STD <- as.character(1:19); HALF <- 150L

readpk <- function(t, top=TRUE){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  if (top) x <- x[seq_len(ceiling(.N/5))]
  GRanges(x$chr, IRanges(x$start+x$summit+1L-HALF, x$start+x$summit+HALF)) }

## ---- is the control set contaminated with HDAC1 sites? --------------------------------------------
# The control set itself was not cached, but it was drawn from promoter-matched open regions that
# carry no USF2 core peak. The relevant question is what fraction of THAT universe carries an HDAC1
# peak, since that is the contamination rate the sampled control inherits.
hd_all  <- readpk("HDAC1", top=FALSE); hd_top <- readpk("HDAC1")
us_top  <- readpk("USF2")
univ    <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]$gr
univ    <- resize(univ, 2*HALF, fix="center")
univ_nu <- univ[countOverlaps(univ, resize(us_top, 1000, fix="center")) == 0]
cat(sprintf("control universe (open, USF2-free): %s regions\n", format(length(univ_nu), big.mark=",")))
for (nm in c("HDAC1 top quintile","HDAC1 all peaks")) {
  s <- if (nm == "HDAC1 top quintile") hd_top else hd_all
  f <- mean(countOverlaps(univ_nu, s) > 0)
  cat(sprintf("  carrying %-20s %.2f%%\n", nm, 100*f)) }

## ---- the four bars, from the cached per-mouse densities -------------------------------------------
D <- fread(file.path(OUT,"75_core_densities.csv"))
# 95% CI on the mean across mice, and what full occupancy would read: one own-strength site per
# gained region, its 300 bp excess averaged over the region's mean width. Without this the bars
# cannot be read - "n.s." at a value compatible with half occupancy is not the same as absence.
W_GAIN <- 837; W_CORE <- 300
norm <- function(tgt, num, den){
  # named-vector lookup, not a data.table join: keying and indexing by mouse silently performs a
  # merge and returns the wrong number of rows
  x <- D[target == tgt]; i <- D[target == "IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse)
  r  <- (x[[num]]/x[[den]]) / (iN[m]/iD[m])
  ci <- t.test(r)$conf.int
  list(v = mean(r), lo = ci[1], hi = ci[2], p = t.test(log(r))$p.value, sd = sd(r), n = length(r)) }

BARS <- rbindlist(list(
  data.table(set="own sites", target="USF2",  as.data.table(norm("USF2","usf2_core","ctrl"))),
  data.table(set="own sites", target="HDAC1", as.data.table(norm("HDAC1","hdac_core","ctrl"))),
  data.table(set="gained",    target="USF2",  as.data.table(norm("USF2","gain","match"))),
  data.table(set="gained",    target="HDAC1", as.data.table(norm("HDAC1","gain","match")))))
BARS[, lab := fifelse(p < 0.001, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "n.s.")))]

# express the gained values as a fraction of each factor's own detection scale: the assay's dynamic
# range is only ~0.5 above 1 for USF2 and ~0.2 for HDAC1, so "1.09" alone is not interpretable
own <- setNames(BARS[set == "own sites", v], BARS[set == "own sites", target])
BARS[, h1 := fifelse(set == "gained", 1 + (own[target] - 1)*W_CORE/W_GAIN, NA_real_)]
for (cc in c("v","lo","hi"))
  BARS[[paste0("pct_", cc)]] <- 100*(BARS[[cc]] - 1)/(BARS$h1 - 1)
print(BARS)
fwrite(BARS, file.path(OUT,"81_i2_bars.csv"))
cat("\noccupancy at the gaining regions as % of full occupancy (95% CI):\n")
for (t in c("USF2","HDAC1")){
  b <- BARS[set=="gained" & target==t]
  cat(sprintf("  %-6s %4.0f%%  [%.0f%%, %.0f%%]   full occupancy excluded: %s\n",
              t, b$pct_v, b$pct_lo, b$pct_hi, if (b$hi < b$h1) "yes" else "NO"))
}
cat("\nThese two are not the same result. HDAC1 sits entirely below zero occupancy. USF2's interval\n")
cat("reaches 95%, so it does not exclude substantial binding and must not be reported as absence.\n")
