#!/usr/bin/env Rscript
# 91 — Panel I, rebuilt on motif-anchored sites. This supersedes 75/81/86/89.
#
# WHY EVERYTHING BEFORE THIS SAT AT 1.0. Every quantitative test in panel I defined "USF2 sites" as
# the top quintile of peaks and measured over +/-150 bp. Script 90 showed that set is 47% E-box
# positive, and that the E-box-positive fraction gives 3.27x over IgG at +/-50 bp against 1.63x for
# the negative fraction. Averaging the two, in a window three times wider than the footprint,
# compresses a real 3.3x signal to 1.7x. With a dynamic range of 0.7 above background, no contrast
# could resolve anything - which is exactly what happened, and why conclusions moved when
# preprocessing moved. The fix is not another normalisation; it is to stop diluting the site set.
#
# DESIGN. Sites are CACGTG occurrences, not peaks. Three sets, all defined identically so that
# sequence, window and centring are held constant and only USF2 occupancy differs:
#   bound      E-boxes inside top-quintile USF2 peaks          - the detection scale
#   gained     E-boxes inside the H3K27ac-gaining regions      - what the model predicts is occupied
#   matched    E-boxes inside the promoter/abundance-matched unchanged regions - the comparator
# A motif-anchored control is essential: script 90 found that centring on ANY GC-matched palindrome
# buys ~2.0x, because motifs sit in cut-prone, nucleosome-depleted sequence. Comparing motif-centred
# sites against midpoint-centred controls would charge that artefact to USF2. Here every set is
# centred on the same word, so it cancels.
#
# The GC-matched words are carried through the identical pipeline as a falsification control: if
# CTGCAG and GTGCAC show the same gained-vs-matched pattern as CACGTG, the pattern is not USF2.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control resampling, as in 75
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
FRAG <- Sys.getenv("CUTRUN_FRAG", file.path(VOL, "CUTRUN_reanalysis", "frag"))
PK   <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)
MAXLEN <- 120L; HALF <- 50L        # ANALYSIS_OK[threshold]: sub-nucleosomal fragments and a footprint
                                   # -sized window; script 88 (80-150 bp) and script 90 (50/75/150 bp)
                                   # both show the result is flat across these choices
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- setNames(rep(c("WT","TSC LKO","TFE3 KO","dKO"), each=3), MOUSE)
WORDS <- c(Ebox="CACGTG", ctrl1="CTGCAG", ctrl2="GTGCAC")

## region sets, as in 75 ----------------------------------------------------------------------------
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
px <- fread(file.path(PK,"USF2_peaks.narrowPeak"), select=1:10)
setnames(px, c("chr","start","end","name","score","strand","fc","p","q","summit"))
px[, chr := sub("^chr","",chr)]; px <- px[chr %in% STD][order(-fc)]
BOUND <- {p <- px[seq_len(ceiling(.N/5))]
          GRanges(p$chr, IRanges(p$start+p$summit+1L-150L, p$start+p$summit+150L))}

## every occurrence of a word inside a region set, as a HALF-bp window centred on the word ----------
word_sites <- function(regions, word){
  r <- regions; seqlevels(r) <- paste0("chr", seqlevels(r))
  s <- getSeq(GN, r); h <- vmatchPattern(word, s)
  idx <- rep(seq_along(h), lengths(h))
  if (!length(idx)) return(GRanges())
  ctr <- start(r)[idx] + unlist(lapply(h, start)) + nchar(word)/2 - 1L
  g <- GRanges(sub("^chr","",as.character(seqnames(r)[idx])), IRanges(ctr-HALF, ctr+HALF))
  unique(g) }

SETS <- list()
for (nm in names(WORDS)){
  SETS[[paste0(nm,"_bound")]]   <- word_sites(BOUND, WORDS[[nm]])
  SETS[[paste0(nm,"_gained")]]  <- word_sites(GAIN,  WORDS[[nm]])
  SETS[[paste0(nm,"_matched")]] <- word_sites(MATCH, WORDS[[nm]]) }
cat("motif-anchored site counts:\n")
for (nm in names(SETS)) cat(sprintf("  %-16s %6d\n", nm, length(SETS[[nm]])))
BP <- sapply(SETS, function(s) sum(as.numeric(width(s))))

fname <- function(t,m){
  cand <- switch(t, HDAC1=sprintf("%s-HDAC1",m), USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }
CACHE <- file.path(OUT,"91_motif_densities.csv")
if (file.exists(CACHE)) { D <- fread(CACHE) } else {
  rows <- list()
  for (t in c("USF2","HDAC1","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    y <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    y <- y[end - start <= MAXLEN]
    gr <- GRanges(y$chr, IRanges(y$start+1L, y$end))
    d <- sapply(SETS, function(s) if (length(s)) sum(countOverlaps(s, gr)) else NA_real_)/BP
    rows[[length(rows)+1]] <- do.call(data.table,
      c(list(target=t, mouse=m, geno=GENO[[m]]), as.list(setNames(as.numeric(d), names(SETS)))))
    cat(".") }
  D <- rbindlist(rows); fwrite(D, CACHE); cat("\n") }

ratio <- function(tgt, num, den){
  x <- D[target==tgt]; i <- D[target=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse); (x[[num]]/x[[den]])/(iN[m]/iD[m]) }
report <- function(tgt, num, den, what){
  r <- ratio(tgt,num,den); ci <- t.test(r)$conf.int
  data.table(target=tgt, what=what, v=mean(r), lo=ci[1], hi=ci[2], p=t.test(log(r))$p.value) }

cat("\n== detection scale: E-boxes in USF2 peaks vs E-boxes in matched unchanged regions ==\n")
S1 <- rbindlist(lapply(c("USF2","HDAC1"), function(t)
  report(t, "Ebox_bound", "Ebox_matched", "bound E-boxes")))
print(S1[, .(target, what, v=round(v,2), lo=round(lo,2), hi=round(hi,2), p=signif(p,2))])

cat("\n== the test: E-boxes in gaining regions vs E-boxes in matched regions ==\n")
S2 <- rbindlist(c(
  lapply(c("USF2","HDAC1"), function(t) report(t, "Ebox_gained", "Ebox_matched", "E-box")),
  lapply(c("ctrl1","ctrl2"), function(w)
    report("USF2", paste0(w,"_gained"), paste0(w,"_matched"), paste0("control ", WORDS[[w]])))))
print(S2[, .(target, what, v=round(v,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,2))])
fwrite(rbind(S1,S2), file.path(OUT,"91_panelI_results.csv"))

cat("\n== genotype, at bound E-boxes (own channel, matched-region denominator) ==\n")
occ <- function(t) data.table(target=t, geno=D[target==t]$geno,
                              v=D[target==t]$Ebox_bound/D[target==t]$Ebox_matched)
G <- rbindlist(lapply(c("USF2","HDAC1","IGG"), occ))
exact_p <- function(v,g){ keep <- g %in% c("WT","TSC LKO"); v<-v[keep]; g<-g[keep]
  st <- sapply(combn(6,3,simplify=FALSE), function(z) abs(mean(v[z])-mean(v[-z])))
  st <- st[seq_len(length(st)/2)]
  mean(st >= abs(mean(v[g=="TSC LKO"])-mean(v[g=="WT"]))) }
S3 <- G[, .(WT=mean(v[geno=="WT"]), TSC=mean(v[geno=="TSC LKO"]), TFE3=mean(v[geno=="TFE3 KO"]),
            dKO=mean(v[geno=="dKO"]), p=exact_p(v,geno)), by=target]
S3[, `TSC/WT` := round(TSC/WT,3)]; print(S3)
fwrite(G, file.path(OUT,"91_i3_occupancy.csv"))
fwrite(S3[, .(target, p, lab=sprintf("p=%.2f", p))], file.path(OUT,"91_i3_pvalues.csv"))
