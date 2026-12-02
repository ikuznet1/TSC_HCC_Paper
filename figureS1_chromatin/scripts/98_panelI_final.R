#!/usr/bin/env Rscript
# 98 — The definitive computation behind panel I. Everything on one null basis.
#
# THE CLAIM. The regions that gain H3K27ac when Tsc1 is deleted are not USF2-occupied in the basal
# state, so displacement of a USF2-HDAC1 co-repressor (Kim et al., Nat Commun 2024;15:8334) cannot be
# what raises their acetylation. The model's premise is basal occupancy; without it there is nothing
# to evict and the mechanism is excluded regardless of anything downstream.
#
# THE NULL, AND WHY IT IS THE WHOLE ANALYSIS. Enrichment here is never compared against 1.0, which
# this data violates - control words return 1.05-1.19 depending on the comparison. It is compared
# against the identical contrast computed on control words matched to CACGTG on every property that
# could produce signal without sequence-specific binding: length, GC content, palindromicity, AND a
# central CpG. The CpG match is not optional. Measured against GC-only controls the basal excess at
# the gaining regions is +0.122 (p = 0.014) and looks like the published model is right; measured
# against CpG-matched controls it is +0.052 (p = 0.34). Fifty-seven percent of that apparent signal
# was CpG, and the gaining regions are CpG-island-shifted.
#
# THE QUANTITY. Paired excess within each animal: the E-box contrast minus the mean of the two
# CpG-matched control contrasts. Zero means an E-box behaves exactly like a matched non-E-box word,
# i.e. no sequence-specific occupancy. That zero is earned rather than assumed.
#
# THE GROUPING. Basal = WT + Tfe3-KO, both lacking TFE3 activation, where the model predicts
# occupancy (more so in Tfe3-KO, which has no competitor). Pre-specified, and legitimate to pool
# because the excess is already null-corrected within each animal. n = 6 rather than 3.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control resampling, as in 75/91
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
FRAG <- Sys.getenv("CUTRUN_FRAG", "")
PK   <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)
MAXLEN <- 120L; HALF <- 50L        # ANALYSIS_OK[threshold]: sub-nucleosomal fragments, footprint-sized
                                   # window; scripts 88 and 90 show results flat across 80-150 / 50-150
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- setNames(rep(c("WT","TSC LKO","TFE3 KO","dKO"), each=3), MOUSE)
WORDS <- c(Ebox="CACGTG", cpg1="GACGTC", cpg2="TCCGGA")   # all palindromic, 4/6 GC, central CpG

CACHE <- file.path(OUT,"98_densities.csv")
if (file.exists(CACHE)) {
  D <- fread(CACHE)
  cat("  reusing cached data/98_densities.csv\n")
} else {
  if (!nzchar(FRAG) || !dir.exists(FRAG))
    stop("Cache data/98_densities.csv is absent; set CUTRUN_FRAG to recompute from fragment BEDs.")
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
  px <- fread(file.path(PK,"USF2_peaks.narrowPeak"), select=1:10)
  setnames(px, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  px[, chr := sub("^chr","",chr)]; px <- px[chr %in% STD][order(-fc)]
  pq <- px[seq_len(ceiling(.N/5))]
  BOUND <- GRanges(pq$chr, IRanges(pq$start+pq$summit+1L-150L, pq$start+pq$summit+150L))

  word_sites <- function(regions, word){
    r <- regions; seqlevels(r) <- paste0("chr", seqlevels(r))
    s <- getSeq(GN, r); h <- vmatchPattern(word, s); idx <- rep(seq_along(h), lengths(h))
    if (!length(idx)) return(GRanges())
    ctr <- start(r)[idx] + unlist(lapply(h, start)) + nchar(word)/2 - 1L
    unique(GRanges(sub("^chr","",as.character(seqnames(r)[idx])), IRanges(ctr-HALF, ctr+HALF))) }
  SETS <- list()
  for (nm in names(WORDS)) for (st in c("bound","gained","matched"))
    SETS[[paste(nm,st,sep="_")]] <- word_sites(switch(st, bound=BOUND, gained=GAIN, matched=MATCH),
                                               WORDS[[nm]])
  cat("site counts:\n"); for (nm in names(SETS)) cat(sprintf("  %-14s %6d\n", nm, length(SETS[[nm]])))
  BP <- sapply(SETS, function(s) sum(as.numeric(width(s))))

  fname <- function(t,m){
    cand <- switch(t, USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
    f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
    if (length(f)) f[1] else NA_character_ }
  rows <- list()
  for (t in c("USF2","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    y <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    y <- y[end - start <= MAXLEN]
    gr <- GRanges(y$chr, IRanges(y$start+1L, y$end)); N <- length(gr)
    d <- sapply(SETS, function(s) sum(countOverlaps(s, gr)))/BP
    rows[[length(rows)+1]] <- do.call(data.table,
      c(list(channel=t, mouse=m, geno=GENO[[m]]), as.list(setNames(as.numeric(d), names(SETS)))))
    cat(".") }
  D <- rbindlist(rows); fwrite(D, CACHE); cat("\n") }

ratio <- function(word, set){
  num <- paste(word,set,sep="_"); den <- paste(word,"matched",sep="_")
  x <- D[channel=="USF2"]; i <- D[channel=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse)
  setNames((x[[num]]/x[[den]])/(iN[m]/iD[m]), m) }
mk <- function(set){
  e  <- ratio("Ebox", set)
  cp <- (ratio("cpg1", set) + ratio("cpg2", set))/2
  data.table(mouse=names(e), geno=unname(GENO[names(e)]), set=set,
             ebox=unname(e), ctrl=unname(cp[names(e)]), excess=unname(e - cp[names(e)])) }
X <- rbindlist(lapply(c("bound","gained"), mk))
X[, state := fifelse(geno %in% c("WT","TFE3 KO"), "basal", "TFE3-active")]
fwrite(X, file.path(OUT,"98_panelI_excess.csv"))

rep1 <- function(v, lab){ t <- t.test(v)
  data.table(what=lab, n=length(v), excess=mean(v), lo=t$conf.int[1], hi=t$conf.int[2], p=t$p.value) }
S <- rbind(
  rep1(X[set=="bound"  & state=="basal", excess],       "USF2 at E-boxes it binds (basal)"),
  rep1(X[set=="gained" & state=="basal", excess],       "USF2 at gained-region E-boxes (basal)"),
  rep1(X[set=="gained" & state=="TFE3-active", excess], "USF2 at gained-region E-boxes (TFE3-active)"))
cat("\n== paired E-box excess over CpG-matched control words, within animal ==\n")
print(S[, .(what, n, excess=round(excess,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,2))])
pos <- S[1, excess]; neg <- S[2]
cat(sprintf("\n== power bound, both terms on the same CpG-matched null ==\n"))
cat(sprintf("  positive control %+.3f ; gained %+.3f [%+.3f, %+.3f]\n",
            pos, neg$excess, neg$lo, neg$hi))
cat(sprintf("  gained as %% of positive control: %.0f%%   upper 95%% bound %.0f%%\n",
            100*neg$excess/pos, 100*neg$hi/pos))
cat(sprintf("  -> basal occupancy above %.0f%% of bound-site level is excluded\n", 100*neg$hi/pos))
