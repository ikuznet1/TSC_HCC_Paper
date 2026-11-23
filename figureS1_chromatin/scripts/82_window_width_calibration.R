#!/usr/bin/env Rscript
# 82 — Is panel I2's negative an artefact of window width?
#
# THE PROBLEM. The two comparisons in I2 are not measured over comparable windows. A factor is
# measured at its own sites in 300 bp windows centred on summits, but at the H3K27ac-gaining regions
# over the raw csaw regions, which are kilobase-scale. USF2 is a point source. Averaging one ~300 bp
# footprint over a 2 kb region divides its excess by roughly 2000/300, so a factor that occupied
# every gained region exactly as densely as it occupies its own sites would STILL return a value far
# below its own-site value. Comparing 1.088 against 1.534 therefore compares two different
# measurements, and the "17% of own-site excess" figure derived from it is not interpretable.
#
# THE FIX. Compute what the metric returns under the alternative hypothesis - one USF2 site per
# gained region, of the same strength as the median own-site - and compare the observed value to
# THAT, not to the own-site value. Two independent routes are used and must agree:
#
#   analytic   propagate the measured own-site excess density through the observed width ratio
#   direct     re-measure the gained regions in 300 bp windows, so both sides use the same width
#
# The direct route is the one that decides it; the analytic route exists to show the arithmetic is
# not hiding anything. If the observed value sits near the H1 expectation, the panel's negative
# collapses and must be withdrawn.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control resampling, as in 75
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
FRAG <- Sys.getenv("CUTRUN_FRAG", file.path(VOL, "CUTRUN_reanalysis", "frag"))
PK   <- file.path(OUT,"tf_peaks"); STD <- as.character(1:19); HALF <- 150L
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")

## ---- rebuild the exact region sets used by 75 -----------------------------------------------------
k  <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]
tb <- k$tab
gi <- which(tb$FDR < 0.1 & tb$logFC > 0); ui <- which(tb$FDR > 0.5)
gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlevelsStyle(gg) <- "NCBI"; gg <- gg[seqnames(gg) %in% STD]
prom <- resize(resize(gg,1,fix="start"), 2000, fix="center")
pg <- countOverlaps(k$gr[gi], prom) > 0; pu <- countOverlaps(k$gr[ui], prom) > 0
br <- quantile(tb$logCPM[c(gi,ui)], seq(0,1,length.out=11)); br[1] <- -Inf; br[11] <- Inf
dg <- cut(tb$logCPM[gi], br, labels=FALSE); du <- cut(tb$logCPM[ui], br, labels=FALSE)
sel <- unlist(lapply(1:10, function(d) unlist(lapply(c(TRUE,FALSE), function(pp){
  w <- sum(dg==d & pg==pp, na.rm=TRUE); pool <- which(du==d & pu==pp)
  if (!w || !length(pool)) return(integer(0)); sample(pool, min(w*3, length(pool))) }))))
GAIN <- k$gr[gi]; MATCH <- k$gr[ui][sel]

readpk <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  x[seq_len(ceiling(.N/5))] }
Ut <- readpk("USF2"); Ht <- readpk("HDAC1")
usf2_core <- GRanges(Ut$chr, IRanges(Ut$start+Ut$summit+1L-HALF, Ut$start+Ut$summit+HALF))
univ <- k$gr[countOverlaps(k$gr, prom) > 0]
ctrl <- univ[countOverlaps(univ, resize(usf2_core, 1000, fix="center")) == 0]
ctrl <- resize(ctrl[sample(length(ctrl), min(length(usf2_core), length(ctrl)))], 2*HALF, fix="center")

cat(sprintf("region widths (bp): GAIN median %.0f mean %.0f | MATCH median %.0f mean %.0f\n",
            median(width(GAIN)), mean(width(GAIN)), median(width(MATCH)), mean(width(MATCH))))
cat(sprintf("                    usf2_core %.0f | ctrl %.0f  (both fixed)\n",
            median(width(usf2_core)), median(width(ctrl))))
cat(sprintf("width ratio GAIN/usf2_core = %.1fx\n\n", mean(width(GAIN))/300))

## ---- narrow re-measurement: 300 bp windows inside the SAME regions ---------------------------------
# One 300 bp window per region, at the region centre, so gained and matched regions are measured on
# exactly the width used for the own-site comparison. Centring is agnostic: it does not use USF2 in
# any way, so it cannot manufacture the enrichment it is testing for.
GAIN_n  <- resize(GAIN,  2*HALF, fix="center")
MATCH_n <- resize(MATCH, 2*HALF, fix="center")

fname <- function(t,m){
  cand <- switch(t, HDAC1=sprintf("%s-HDAC1",m), USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }
SETS <- list(gain=GAIN, match=MATCH, gain_n=GAIN_n, match_n=MATCH_n,
             usf2_core=usf2_core, ctrl=ctrl)
BP <- sapply(SETS, function(s) sum(as.numeric(width(s))))
CACHE <- file.path(OUT,"82_densities.csv")
if (file.exists(CACHE)) { D <- fread(CACHE) } else {
  rows <- list()
  for (t in c("USF2","HDAC1","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    x <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    gr <- GRanges(x$chr, IRanges(x$start+1L, x$end))
    d  <- sapply(SETS, function(s) sum(countOverlaps(s, gr)))/BP
    # explicit columns: data.table(as.list(x)) collapses named scalars into one unnamed column
    rows[[length(rows)+1]] <- do.call(data.table,
      c(list(target=t, mouse=m), as.list(setNames(as.numeric(d), names(SETS)))))
    cat(".", if (length(rows)%%12==0) "\n" else "") }
  D <- rbindlist(rows); fwrite(D, CACHE); cat("\n") }

norm <- function(tgt, num, den){
  x <- D[target==tgt]; i <- D[target=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse); r <- (x[[num]]/x[[den]])/(iN[m]/iD[m])
  c(v=mean(r), p=t.test(log(r))$p.value) }

cat("== USF2, same regions, two window widths ==\n")
wide <- norm("USF2","gain","match"); narrow <- norm("USF2","gain_n","match_n")
own  <- norm("USF2","usf2_core","ctrl")
cat(sprintf("  own sites (300 bp)              %.3f  p=%.3g\n", own["v"], own["p"]))
cat(sprintf("  gained, full regions (%.0f bp)  %.3f  p=%.3g   <- what panel I2 currently shows\n",
            mean(width(GAIN)), wide["v"], wide["p"]))
cat(sprintf("  gained, 300 bp windows          %.3f  p=%.3g   <- width-matched to the own-site bar\n",
            narrow["v"], narrow["p"]))

## ---- what would full occupancy have returned? ------------------------------------------------------
# H1: every gained region carries one USF2 site as strong as the median own site. Its excess density
# is spread over the region width, so the expected value shrinks by 300/width.
e_own <- own["v"] - 1
for (nm in c("full regions","300 bp windows")){
  W <- if (nm=="full regions") mean(width(GAIN)) else 300
  obs <- if (nm=="full regions") wide["v"] else narrow["v"]
  h1  <- 1 + e_own*300/W
  cat(sprintf("\n  under H1 (one own-strength site per region), %s would give %.3f\n", nm, h1))
  cat(sprintf("  observed %.3f  ->  %.0f%% of the H1 expectation\n", obs, 100*(obs-1)/(h1-1))) }
cat("\nIf the observed value approaches the H1 expectation, the panel's negative does not hold.\n")
