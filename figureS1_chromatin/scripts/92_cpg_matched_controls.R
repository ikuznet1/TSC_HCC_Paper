#!/usr/bin/env Rscript
# 92 — Are the E-box results specific to the E-box, or to its CpG?
#
# THE GAP. The control words used so far, CTGCAG and GTGCAC, match CACGTG on length (6), GC content
# (4 of 6) and palindromicity. They do NOT match it on CpG: CACGTG carries a central CpG and neither
# control does. CpG is globally depleted and concentrated in CpG islands and promoters, and the
# gaining regions are promoter-shifted (54% against 23%), so a CpG-bearing word is not interchangeable
# with a non-CpG word of the same GC content. Part of what has been read as E-box specificity could
# be CpG.
#
# THE FIX. GACGTC and TCCGGA are palindromic, 4/6 G+C, AND carry a central CpG - matched to CACGTG on
# every property tested so far plus the one that was missing. Both analyses that rest on the control
# words are re-run with them:
#   (a) the positional profile of panel I1, as observed/expected against local base composition
#   (b) the gained-vs-matched contrast of panel I2, which sets the floor the E-box must clear
#
# If CACGTG stops looking special against CpG-matched words, panel I1's claim is about CpG islands
# rather than about USF2, and the panel must say so.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control resampling, as in 75/91
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
FRAG <- Sys.getenv("CUTRUN_FRAG", file.path(VOL, "CUTRUN_reanalysis", "frag"))
PK   <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)
MAXLEN <- 120L; HALF <- 50L        # ANALYSIS_OK[threshold]: as script 91; flat across 80-150 / 50-150
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
WORDS <- c(Ebox="CACGTG", cpg1="GACGTC", cpg2="TCCGGA", gc1="CTGCAG", gc2="GTGCAC")
cat("word    GC/6  central CpG  palindromic\n")
for (nm in names(WORDS)){ w <- WORDS[[nm]]
  cat(sprintf("%-6s %4d  %11s  %s\n", w, sum(strsplit(w,"")[[1]] %in% c("G","C")),
              if (grepl("CG", substr(w,3,4))) "yes" else "no",
              if (as.character(reverseComplement(DNAString(w))) == w) "yes" else "no")) }

## (a) positional profile at USF2 summits ------------------------------------------------------------
px <- fread(file.path(PK,"USF2_peaks.narrowPeak"), select=1:10)
setnames(px, c("chr","start","end","name","score","strand","fc","p","q","summit"))
px[, chr := sub("^chr","",chr)]; px <- px[chr %in% STD][order(-fc)]
pq <- px[seq_len(ceiling(.N/5))]
sm <- GRanges(paste0("chr",pq$chr), IRanges(pq$start+pq$summit+1L, width=1L))
prof <- function(word){
  brk <- seq(-500, 500, by=50); mids <- head(brk,-1)+25
  oe <- vapply(seq_along(mids), function(i){
    w <- GRanges(seqnames(sm), IRanges(start(sm)+brk[i], start(sm)+brk[i+1]-1L))
    w <- w[start(w) > 0]; s <- getSeq(GN, w)
    obs <- sum(vcountPattern(word, s))
    f <- letterFrequency(s, c("A","C","G","T")); p <- colSums(f)/sum(f)
    obs/(sum(width(s)-5L) * prod(p[strsplit(word,"")[[1]]])) }, numeric(1))
  data.table(x=mids, oe=oe) }
P <- rbindlist(lapply(names(WORDS), function(nm) cbind(word=WORDS[[nm]], class=nm, prof(WORDS[[nm]]))))
cat("\n== (a) positional profile at USF2 summits, obs/exp ==\n")
S <- P[, .(centre=mean(oe[abs(x)<=150]), flank=mean(oe[abs(x)>=400])), by=.(class, word)]
S[, `centre/flank` := round(centre/flank, 2)]
print(S[, .(class, word, centre=round(centre,2), flank=round(flank,2), `centre/flank`)])

## (b) the gained-vs-matched contrast ---------------------------------------------------------------
k  <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]; tb <- k$tab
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
word_sites <- function(regions, word){
  r <- regions; seqlevels(r) <- paste0("chr", seqlevels(r))
  s <- getSeq(GN, r); h <- vmatchPattern(word, s); idx <- rep(seq_along(h), lengths(h))
  if (!length(idx)) return(GRanges())
  ctr <- start(r)[idx] + unlist(lapply(h, start)) + nchar(word)/2 - 1L
  unique(GRanges(sub("^chr","",as.character(seqnames(r)[idx])), IRanges(ctr-HALF, ctr+HALF))) }
SETS <- list()
for (nm in names(WORDS)){
  SETS[[paste0(nm,"_g")]] <- word_sites(GAIN,  WORDS[[nm]])
  SETS[[paste0(nm,"_m")]] <- word_sites(MATCH, WORDS[[nm]]) }
SETS <- SETS[sapply(SETS, length) > 50]
BP <- sapply(SETS, function(s) sum(as.numeric(width(s))))
fname <- function(t,m){
  cand <- switch(t, USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }
CACHE <- file.path(OUT,"92_cpg_densities.csv")
if (file.exists(CACHE)) { D <- fread(CACHE) } else {
  rows <- list()
  for (t in c("USF2","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    y <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    y <- y[end - start <= MAXLEN]
    gr <- GRanges(y$chr, IRanges(y$start+1L, y$end))
    d <- sapply(SETS, function(s) sum(countOverlaps(s, gr)))/BP
    rows[[length(rows)+1]] <- do.call(data.table,
      c(list(channel=t, mouse=m), as.list(setNames(as.numeric(d), names(SETS)))))
    cat(".") }
  D <- rbindlist(rows); fwrite(D, CACHE); cat("\n") }
cat("\n== (b) USF2 at gained-region occurrences vs matched-region occurrences, per word ==\n")
res <- rbindlist(lapply(names(WORDS), function(nm){
  g <- paste0(nm,"_g"); m <- paste0(nm,"_m")
  if (!all(c(g,m) %in% names(D))) return(NULL)
  x <- D[channel=="USF2"]; i <- D[channel=="IGG"]
  iN <- setNames(i[[g]], as.character(i$mouse)); iD <- setNames(i[[m]], as.character(i$mouse))
  mm <- as.character(x$mouse); r <- (x[[g]]/x[[m]])/(iN[mm]/iD[mm]); ci <- t.test(r)$conf.int
  data.table(class=nm, word=WORDS[[nm]], n_gained=length(SETS[[g]]),
             v=mean(r), lo=ci[1], hi=ci[2]) }))
print(res[, .(class, word, n_gained, v=round(v,3), lo=round(lo,3), hi=round(hi,3))])
fwrite(P, file.path(OUT,"92_cpg_profile.csv"))          # full profile, for panel I1
fwrite(S, file.path(OUT,"92_cpg_profile_summary.csv")); fwrite(res, file.path(OUT,"92_cpg_contrast.csv"))
cat("\nCACGTG must beat the CpG-matched words (GACGTC, TCCGGA), not only the GC-matched ones.\n")
