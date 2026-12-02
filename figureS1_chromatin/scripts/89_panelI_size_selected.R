#!/usr/bin/env Rscript
# 89 — Sub-nucleosomal (<=120 bp) fragment densities for Panel S1H (HDAC1/USF2/IgG).
#
# Upstream provenance script generating data/89_core_densities_sizesel.csv (input to
# 101_hdac1_vs_igg.R -> 104_correct_genotype_grouping.R -> 76_panel_I.R -> Panel S1H).
# When data/89_core_densities_sizesel.csv already exists, it reuses the cache offline.
# Delete data/89_core_densities_sizesel.csv and set CUTRUN_FRAG to recompute from fragment BEDs.
#
# Environment variables:
#   FIGS1_ROOT   package root (default: current working directory)
#   CUTRUN_FRAG  directory of per-library CUT&RUN *.frag.bed.gz files (only needed if cache deleted)
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control resampling
ROOT <- Sys.getenv("FIGS1_ROOT", ".")
OUT  <- file.path(ROOT, "data")
FRAG <- Sys.getenv("CUTRUN_FRAG", "")
PK   <- file.path(OUT,"tf_peaks"); STD <- as.character(1:19); HALF <- 150L
MAXLEN <- 120L                     # sub-nucleosomal cutoff (<=120 bp)
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- setNames(rep(c("WT","TSC LKO","TFE3 KO","dKO"), each=3), MOUSE)
W_GAIN <- 837; W_CORE <- 300

CACHE <- file.path(OUT,"89_core_densities_sizesel.csv")
if (file.exists(CACHE)) {
  D <- fread(CACHE)
  cat("  reusing cached data/89_core_densities_sizesel.csv\n")
} else {
  if (!nzchar(FRAG) || !dir.exists(FRAG))
    stop("Cache data/89_core_densities_sizesel.csv is absent; set CUTRUN_FRAG to recompute from fragment BEDs.")
  k  <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]; tb <- k$tab
  gi <- which(tb$FDR < 0.1 & tb$logFC > 0); ui <- which(tb$FDR > 0.5)
  gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
  seqlevels(gg) <- sub("^chr", "", seqlevels(gg)); gg <- gg[seqnames(gg) %in% STD]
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
    x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]; x[seq_len(ceiling(.N/5))] }
  Ut <- readpk("USF2"); Ht <- readpk("HDAC1")
  usf2_core <- GRanges(Ut$chr, IRanges(Ut$start+Ut$summit+1L-HALF, Ut$start+Ut$summit+HALF))
  hdac_core <- GRanges(Ht$chr, IRanges(Ht$start+Ht$summit+1L-HALF, Ht$start+Ht$summit+HALF))
  univ <- k$gr[countOverlaps(k$gr, prom) > 0]
  ctrl <- univ[countOverlaps(univ, resize(usf2_core, 1000, fix="center")) == 0]
  ctrl <- resize(ctrl[sample(length(ctrl), min(length(usf2_core), length(ctrl)))], 2*HALF, fix="center")
  SETS <- list(gain=GAIN, match=MATCH, usf2_core=usf2_core, ctrl=ctrl, hdac_core=hdac_core)
  BP   <- sapply(SETS, function(s) sum(as.numeric(width(s))))

  fname <- function(t,m){
    cand <- switch(t, HDAC1=sprintf("%s-HDAC1",m), USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
    f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
    if (length(f)) f[1] else NA_character_ }
  rows <- list()
  for (t in c("USF2","HDAC1","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    x <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    x <- x[end - start <= MAXLEN]
    gr <- GRanges(x$chr, IRanges(x$start+1L, x$end))
    d  <- sapply(SETS, function(s) sum(countOverlaps(s, gr)))/BP
    rows[[length(rows)+1]] <- do.call(data.table,
      c(list(target=t, mouse=m, geno=GENO[[m]]), as.list(setNames(as.numeric(d), names(SETS)))))
    cat(".") }
  D <- rbindlist(rows); fwrite(D, CACHE); cat("\n")
}

norm <- function(tgt, num, den){
  x <- D[target==tgt]; i <- D[target=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse); r <- (x[[num]]/x[[den]])/(iN[m]/iD[m])
  ci <- t.test(r)$conf.int
  list(v=mean(r), lo=ci[1], hi=ci[2], p=t.test(log(r))$p.value, sd=sd(r), n=length(r)) }

BARS <- rbindlist(list(
  data.table(set="own sites", target="USF2",  as.data.table(norm("USF2","usf2_core","ctrl"))),
  data.table(set="own sites", target="HDAC1", as.data.table(norm("HDAC1","hdac_core","ctrl"))),
  data.table(set="gained",    target="USF2",  as.data.table(norm("USF2","gain","match"))),
  data.table(set="gained",    target="HDAC1", as.data.table(norm("HDAC1","gain","match")))))
BARS[, lab := fifelse(p<0.001,"***", fifelse(p<0.01,"**", fifelse(p<0.05,"*","n.s.")))]
own <- setNames(BARS[set=="own sites", v], BARS[set=="own sites", target])
BARS[, h1 := fifelse(set=="gained", 1 + (own[target]-1)*W_CORE/W_GAIN, NA_real_)]
for (cc in c("v","lo","hi")) BARS[[paste0("pct_",cc)]] <- 100*(BARS[[cc]]-1)/(BARS$h1-1)
cat("\n== Size-selected (<=120 bp) enrichment summary ==\n")
print(BARS[, .(set,target,v=round(v,3),lo=round(lo,3),hi=round(hi,3),lab,
               h1=round(h1,3),pct=round(pct_v),pct_lo=round(pct_lo),pct_hi=round(pct_hi))])
cat("\nDONE 89.\n")
