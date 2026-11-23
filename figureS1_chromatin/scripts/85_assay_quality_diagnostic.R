#!/usr/bin/env Rscript
# 85 — Is the USF2/HDAC1 CUT&RUN good enough to support panel I, and is the genotype pattern real?
#
# TWO CHALLENGES TO THE PANEL, both of which it must survive or be withdrawn.
#
# A. THE ENRICHMENT IS POOR. USF2 at its own top-quintile summits returns 1.53. A working TF CUT&RUN
#    should give far more than that at its best sites. Either the metric is deflating a good assay or
#    the assay is weak. These are distinguishable: MACS2's own fold-enrichment at those same peaks,
#    and the fraction of fragments in peaks, are computed on the raw data without the matched-control
#    or IgG normalisation. If MACS2 says 5-10x where the panel metric says 1.5x, the metric deflates.
#    If MACS2 also says ~2x, the assay is weak and the panel cannot carry a mechanistic claim.
#
# B. THE GENOTYPE PATTERN IS INCOHERENT. Occupancy is high in WT, low in TSC LKO, LOW IN TFE3 KO, and
#    high again in dKO. No TSC-dependent mechanism produces that: dKO is Tsc1/Tfe3 double null and
#    should track TSC LKO if the effect followed TSC loss, and TFE3 KO should track WT. A pattern
#    that splits {WT, dKO} from {TSC, TFE3} instead of splitting by genotype logic is what a
#    processing batch looks like. This decomposes the ratio into its numerator and denominator to
#    locate where the pattern lives: in the target channel, in the IgG channel, or in both.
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
GENO  <- setNames(rep(c("WT","TSC LKO","TFE3 KO","dKO"), each=3), MOUSE)

## ---- A. is the assay enriching at all? -------------------------------------------------------------
cat("== A. MACS2 fold-enrichment at the peaks the panel uses (no matched control, no IgG step) ==\n")
for (t in c("USF2","HDAC1")){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x <- x[sub("^chr","",chr) %in% STD][order(-fc)]
  tq <- x[seq_len(ceiling(.N/5))]
  cat(sprintf("  %-6s n=%5d  top quintile fold-enrichment: median %.2f  q75 %.2f  max %.2f\n",
              t, nrow(x), median(tq$fc), quantile(tq$fc,.75), max(tq$fc))) }

## ---- FRiP, the standard CUT&RUN quality number ------------------------------------------------------
cat("\n== fraction of fragments in that target's own peaks (FRiP) ==\n")
fname <- function(t,m){
  cand <- switch(t, HDAC1=sprintf("%s-HDAC1",m), USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }
pkgr <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:3,
             col.names=c("chr","start","end"))
  x[, chr := sub("^chr","",chr)]; reduce(GRanges(x$chr, IRanges(x$start+1L, x$end))) }
PKS <- list(USF2=pkgr("USF2"), HDAC1=pkgr("HDAC1"))
CACHE <- file.path(OUT,"85_qc.csv")
if (file.exists(CACHE)) { Q <- fread(CACHE) } else {
  rows <- list()
  for (t in c("USF2","HDAC1","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    x  <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    gr <- GRanges(x$chr, IRanges(x$start+1L, x$end))
    own <- if (t=="IGG") "USF2" else t                 # IgG is scored in USF2's peaks as the floor
    rows[[length(rows)+1]] <- data.table(
      target=t, mouse=m, geno=GENO[[m]], nfrag=length(gr),
      frip=sum(countOverlaps(PKS[[own]], gr))/length(gr))
    cat(".") }
  Q <- rbindlist(rows); fwrite(Q, CACHE); cat("\n") }
print(Q[, .(n=.N, frip=sprintf("%.3f%%", 100*mean(frip)),
            depth=sprintf("%.1fM", mean(nfrag)/1e6)), by=target])

## ---- B. where does the genotype pattern live? -------------------------------------------------------
cat("\n== B. decomposing the genotype pattern: numerator, denominator, ratio ==\n")
D <- fread(file.path(OUT,"75_core_densities.csv"))
OWNSET <- c(USF2="usf2_core", HDAC1="hdac_core")
for (t in names(OWNSET)){
  col <- OWNSET[[t]]
  x <- D[target==t]; i <- D[target=="IGG"]
  ig <- setNames(i[[col]], as.character(i$mouse))
  z <- data.table(mouse=as.character(x$mouse), geno=x$geno,
                  tgt_raw = x[[col]], igg_raw = ig[as.character(x$mouse)])
  z[, ratio := tgt_raw/igg_raw]
  cat(sprintf("\n  %s\n", t))
  print(z[, .(target_density=mean(tgt_raw), igg_density=mean(igg_raw), ratio=mean(ratio)),
          by=geno][match(c("WT","TSC LKO","TFE3 KO","dKO"), geno)])
}
cat("\n== library depth by genotype (a batch would show here too) ==\n")
print(Q[, .(depth_M=round(mean(nfrag)/1e6,1)), by=.(target,geno)][order(target,geno)])
cat("\nIf the dip sits in the IgG denominator rather than the target numerator, the genotype pattern\n")
cat("is a property of the control channel and cannot be read as occupancy.\n")
