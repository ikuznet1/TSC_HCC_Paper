#!/usr/bin/env Rscript
# 112 — Is the drop in USF2/HDAC1 occupancy at their own sites in TSC LKO a depth artefact?
#
# The panel's left facet shows both factors lower in TSC LKO at their own binding sites (HDAC1 0.84,
# USF2 0.79, p = 0.09 and 0.08). TSC LKO libraries are the deepest in every channel (IgG 8.0M against
# 4.9M in wild type, +63%), and sequencing depth compresses peak-versus-background contrast: peak
# signal saturates while background grows linearly, so a deeper library reads as less enriched at
# equal true occupancy. That is a sufficient explanation for the drop and has to be excluded before
# the drop is reported as biology.
#
# THE TEST. Every library is subsampled, within its own channel, to the minimum size-selected depth
# across the twelve animals, so no genotype is deeper than any other. The panel's two quantities are
# then recomputed. If the drop survives depth matching it is not depth; if it vanishes, the panel
# should not show it.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260811)                 # ANALYSIS_OK[seed]: fragment subsampling and matched-control draw
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
FRAG <- Sys.getenv("CUTRUN_FRAG", file.path(VOL, "CUTRUN_reanalysis", "frag"))
PK   <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)
MAXLEN <- 120L; HALF <- 50L
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- setNames(rep(c("WT","TSC LKO","TFE3 KO","dKO"), each=3), MOUSE)
WORDS <- c(Ebox="CACGTG", cpg1="GACGTC", cpg2="TCCGGA")

k <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]; tb <- as.data.table(k$tab)
gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlevelsStyle(gg) <- "NCBI"; gg <- gg[seqnames(gg) %in% STD]
prom <- resize(resize(gg,1,fix="start"), 2000, fix="center")
ui <- which(tb$FDR > 0.5); gi <- which(tb$FDR < 0.1 & tb$logFC > 0)
pg <- countOverlaps(k$gr[gi], prom) > 0; pu <- countOverlaps(k$gr[ui], prom) > 0
br <- quantile(tb$logCPM[c(gi,ui)], seq(0,1,length.out=11)); br[1] <- -Inf; br[11] <- Inf
dg <- cut(tb$logCPM[gi], br, labels=FALSE); du <- cut(tb$logCPM[ui], br, labels=FALSE)
sel <- unlist(lapply(1:10, function(d) unlist(lapply(c(TRUE,FALSE), function(pp){
  w <- sum(dg==d & pg==pp, na.rm=TRUE); pool <- which(du==d & pu==pp)
  if (!w || !length(pool)) return(integer(0)); sample(pool, min(w*3, length(pool))) }))))
MATCH <- k$gr[ui][sel]
readpk <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]; x[seq_len(ceiling(.N/5))] }
Ht <- readpk("HDAC1"); Ut <- readpk("USF2")
hdac_core <- GRanges(Ht$chr, IRanges(Ht$start+Ht$summit+1L-150L, Ht$start+Ht$summit+150L))
usf2_pk   <- GRanges(Ut$chr, IRanges(Ut$start+Ut$summit+1L-150L, Ut$start+Ut$summit+150L))
univ <- k$gr[countOverlaps(k$gr, prom) > 0]
ctrl <- univ[countOverlaps(univ, resize(hdac_core, 1000, fix="center")) == 0]
ctrl <- resize(ctrl[sample(length(ctrl), min(length(hdac_core), length(ctrl)))], 300, fix="center")
word_sites <- function(regions, word){
  r <- regions; seqlevels(r) <- paste0("chr", seqlevels(r))
  s <- getSeq(GN, r); h <- vmatchPattern(word, s); idx <- rep(seq_along(h), lengths(h))
  if (!length(idx)) return(GRanges())
  ctr <- start(r)[idx] + unlist(lapply(h, start)) + nchar(word)/2 - 1L
  unique(GRanges(sub("^chr","",as.character(seqnames(r)[idx])), IRanges(ctr-HALF, ctr+HALF))) }
SETS <- list(hdac_core=hdac_core, ctrl=ctrl)
for (nm in names(WORDS)){
  SETS[[paste0(nm,"_bound")]]   <- word_sites(usf2_pk, WORDS[[nm]])
  SETS[[paste0(nm,"_matched")]] <- word_sites(MATCH,   WORDS[[nm]]) }
BP <- sapply(SETS, function(s) sum(as.numeric(width(s))))

fname <- function(t,m){
  cand <- switch(t, HDAC1=sprintf("%s-HDAC1",m), USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }
CACHE <- file.path(OUT,"112_depthmatched.csv")
if (file.exists(CACHE)) { D <- fread(CACHE) } else {
  frags <- list()
  for (t in c("USF2","HDAC1","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    y <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    frags[[paste(t,m)]] <- y[end - start <= MAXLEN]; cat(".") }
  cat("\n")
  rows <- list()
  for (t in c("USF2","HDAC1","IGG")){
    ks <- grep(paste0("^",t," "), names(frags), value=TRUE)
    nmin <- min(sapply(ks, function(z) nrow(frags[[z]])))
    cat(sprintf("%s: subsampling all libraries to %s fragments\n", t, format(nmin, big.mark=",")))
    for (z in ks){
      y <- frags[[z]][sample(.N, nmin)]
      gr <- GRanges(y$chr, IRanges(y$start+1L, y$end))
      d <- sapply(SETS, function(s) sum(countOverlaps(s, gr)))/BP
      m <- sub("^.* ", "", z)
      rows[[length(rows)+1]] <- do.call(data.table,
        c(list(target=t, mouse=m, geno=GENO[[m]]), as.list(setNames(as.numeric(d), names(SETS))))) } }
  D <- rbindlist(rows); fwrite(D, CACHE) }

## the panel's two quantities, recomputed on depth-matched libraries ---------------------------------
hd <- {x <- D[target=="HDAC1"]; i <- D[target=="IGG"]
  iv <- setNames(i$hdac_core/i$ctrl, as.character(i$mouse)); m <- as.character(x$mouse)
  data.table(geno=x$geno, v=(x$hdac_core/x$ctrl)/iv[m])}
us <- {x <- D[target=="USF2"]; i <- D[target=="IGG"]
  r <- function(w){ n <- paste0(w,"_bound"); d <- paste0(w,"_matched")
    iv <- setNames(i[[n]]/i[[d]], as.character(i$mouse)); m <- as.character(x$mouse)
    (x[[n]]/x[[d]])/iv[m] }
  data.table(geno=x$geno, v=r("Ebox") - (r("cpg1")+r("cpg2"))/2)}
ep <- function(v,g){ keep <- g %in% c("WT","TSC LKO"); v<-v[keep]; g<-g[keep]
  st <- sapply(combn(6,3,simplify=FALSE), function(z) abs(mean(v[z])-mean(v[-z])))
  mean(st[seq_len(length(st)/2)] >= abs(mean(v[g=="TSC LKO"])-mean(v[g=="WT"]))) }
cat("\n== own-site occupancy after depth matching ==\n")
for (nm in c("HDAC1","USF2")){
  z <- if (nm=="HDAC1") hd else us
  m <- z[, .(v=mean(v)), by=geno]
  cat(sprintf("  %-6s WT %.3f  TSC %.3f  TFE3 %.3f  dKO %.3f | TSC/WT = %.2f  exact p = %.2f\n", nm,
      m[geno=="WT",v], m[geno=="TSC LKO",v], m[geno=="TFE3 KO",v], m[geno=="dKO",v],
      m[geno=="TSC LKO",v]/m[geno=="WT",v], ep(z$v, z$geno))) }
cat("\n  before depth matching these were 0.84 (HDAC1) and 0.79 (USF2).\n")
