#!/usr/bin/env Rscript
# 90 — Resolving the contradiction between a strong motif and a weak fold enrichment.
#
# THE CONTRADICTION. Panel I1 shows CACGTG at 5.9x observed/expected centred on USF2 summits, with
# GC-matched control words flat. Yet fragment counting at those same summits gives only 1.7x over
# IgG. A peak set that clean by sequence should not be that weak by signal.
#
# THE RESOLUTION, STATED AS A PREDICTION BEFORE TESTING IT. 5.9x obs/exp corresponds to about 0.29
# expected CACGTG per 300 bp window, i.e. only ~25% of peaks carry a centred E-box. If that quarter
# is genuinely bound and the rest is accessibility background at ~1.0, then 0.25*E + 0.75 = 1.7
# implies E ~ 3.8x at the real sites. On that account both observations are true and the peak set is
# simply a mixture - and every quantitative number in panel I so far has averaged over a set that is
# three-quarters background, which is why they all landed near 1.
#
# A second dilution compounds it: signal was averaged over +/-150 bp when a TF footprint is 50-100 bp.
# MACS2's own summit fold-enrichment is 3.09 against my 1.7 over 300 bp, which is what a sharp peak
# looks like when averaged over a wide window.
#
# THE TEST. Split top-quintile USF2 peaks by whether they carry CACGTG near the summit, and measure
# fold enrichment over IgG in windows centred on the motif itself, across a range of window sizes.
#
# THE CONTROL THAT CAN FALSIFY THIS. The same procedure run on the two GC-matched palindromes
# (CTGCAG, GTGCAC). If centring on ANY word raises the fold enrichment, the effect is an artefact of
# motif-centring - motifs sit in nucleosome-depleted, cut-prone sequence - and not USF2 binding.
# The E-box must beat the control words, not merely beat the peak average.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: no sampling; set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
FRAG <- Sys.getenv("CUTRUN_FRAG", file.path(VOL, "CUTRUN_reanalysis", "frag"))
PK   <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)
MAXLEN <- 120L                     # ANALYSIS_OK[threshold]: sub-nucleosomal; script 88 shows fold is
                                   # flat from 80-150 bp so the cutoff is not load-bearing
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
WORDS <- c(Ebox="CACGTG", ctrl1="CTGCAG", ctrl2="GTGCAC")   # all palindromic, all 4/6 G+C
HALFS <- c(50L, 75L, 150L)
fname <- function(t,m){
  cand <- switch(t, USF2=sprintf("USF2s%s",m), IGG=sprintf("IGGs%s",m))
  f <- file.path(FRAG, paste0(cand,".frag.bed.gz")); f <- f[file.exists(f)]
  if (length(f)) f[1] else NA_character_ }

x <- fread(file.path(PK,"USF2_peaks.narrowPeak"), select=1:10)
setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
x <- x[seq_len(ceiling(.N/5))]
sm  <- GRanges(paste0("chr",x$chr), IRanges(x$start+x$summit+1L, width=1L))
win <- resize(sm, 301, fix="center")
seqs <- getSeq(GN, win)

# for each word: the nearest occurrence to the summit, if any
anchors <- lapply(WORDS, function(w){
  hits <- vmatchPattern(w, seqs)
  off  <- sapply(seq_along(hits), function(i){
    h <- hits[[i]]; if (!length(h)) return(NA_integer_)
    c0 <- start(h) + nchar(w)/2 - 151L                    # offset from summit
    c0[which.min(abs(c0))] })
  off })
cat("fraction of top-quintile USF2 peaks carrying each word within +/-150 bp of the summit:\n")
for (nm in names(WORDS))
  cat(sprintf("  %-6s (%s)  %.1f%%   (n = %d of %d)\n", nm, WORDS[[nm]],
              100*mean(!is.na(anchors[[nm]])), sum(!is.na(anchors[[nm]])), length(sm)))

# region sets: centred on the word where present, on the summit where absent
mk <- function(off, half, present=TRUE){
  keep <- if (present) !is.na(off) else is.na(off)
  ctr  <- start(sm)[keep] + ifelse(present, off[keep], 0L)
  GRanges(seqnames(sm)[keep], IRanges(ctr-half, ctr+half)) }
SETS <- list()
for (nm in names(WORDS)) for (h in HALFS)
  SETS[[sprintf("%s_pos_%d", nm, h)]] <- mk(anchors[[nm]], h, TRUE)
for (h in HALFS) SETS[[sprintf("Ebox_neg_%d", h)]] <- mk(anchors[["Ebox"]], h, FALSE)
SETS <- SETS[sapply(SETS, length) > 0]
for (nm in names(SETS)) seqlevels(SETS[[nm]]) <- sub("^chr","",seqlevels(SETS[[nm]]))
BP <- sapply(SETS, function(s) sum(as.numeric(width(s))))

CACHE <- file.path(OUT,"90_motif_enrichment.csv")
if (file.exists(CACHE)) { D <- fread(CACHE) } else {
  rows <- list()
  for (t in c("USF2","IGG")) for (m in MOUSE){
    f <- fname(t,m); if (is.na(f)) next
    y <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
    y <- y[end - start <= MAXLEN]
    gr <- GRanges(y$chr, IRanges(y$start+1L, y$end)); N <- length(gr)
    d <- sapply(SETS, function(s) sum(countOverlaps(s, gr)))/N     # fraction of own library
    rows[[length(rows)+1]] <- do.call(data.table,
      c(list(channel=t, mouse=m), as.list(setNames(as.numeric(d), names(SETS)))))
    cat(".") }
  D <- rbindlist(rows); fwrite(D, CACHE); cat("\n") }

cat("\n== fold enrichment over IgG, windows centred on the word (size-selected fragments) ==\n")
res <- rbindlist(lapply(names(SETS), function(s){
  u <- mean(D[channel=="USF2"][[s]]); i <- mean(D[channel=="IGG"][[s]])
  data.table(set=s, fold=u/i) }))
res[, c("word","status","half") := tstrsplit(set, "_")]
res[, half := as.integer(half)]
print(dcast(res, word + status ~ half, value.var="fold")[order(status, word)])
cat("\ncolumns are half-window in bp. 'Ebox pos' vs 'Ebox neg' separates genuine sites from the\n")
cat("accessibility fraction; 'ctrl1/ctrl2 pos' test whether centring on any GC-matched word does it.\n")
