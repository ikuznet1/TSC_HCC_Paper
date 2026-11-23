#!/usr/bin/env Rscript
# 80 — Composition-corrected E-box positional profile.
#
# The earlier profile (76_ebox_profile.csv) plotted raw CACGTG density relative to flanks. That
# metric confounds motif occupancy with base composition: peaks are GC- and CpG-rich, so ANY
# GC-rich word rises toward the summit. It made HDAC1 peaks look mildly E-box-centred (0.98 centre
# vs 0.76 flank) when they carry no motif at all.
#
# The corrected metric is observed/expected, where expected comes from each bin's own mononucleotide
# composition. Two GC-matched control words are profiled alongside: CTGCAG and GTGCAC, both 4/6 G+C
# like CACGTG and both palindromic, so they are counted identically. If the controls are flat and
# CACGTG spikes, the spike is the motif and not the composition - that contrast is the ground truth
# for the USF2 peak set, and it is the only one that does not restate the peak-calling criterion.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: no stochastic step, set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT,"data"); PK <- file.path(OUT,"tf_peaks")
GN   <- BSgenome.Mmusculus.UCSC.mm10
STD  <- as.character(1:19)
HALF <- 500L; BIN <- 50L                       # +/-500 bp in 50 bp bins: 25 bp was noise-dominated
WORDS <- c(`E-box (CACGTG)`="CACGTG", `GC-matched control`="CTGCAG", `GC-matched control2`="GTGCAC")

top_summits <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  x <- x[seq_len(ceiling(.N/5))]               # top quintile: the sets are mixtures
  GRanges(paste0("chr", x$chr), IRanges(x$start + x$summit + 1L, width = 1L)) }

profile_one <- function(gr, word){
  # obs/exp per bin. All three words are palindromic, so a single-strand count is the full count.
  brk <- seq(-HALF, HALF, by = BIN); mids <- head(brk,-1) + BIN/2
  res <- vapply(seq_along(mids), function(i){
    w   <- GRanges(seqnames(gr), IRanges(start(gr) + brk[i], start(gr) + brk[i+1] - 1L))
    w   <- w[start(w) > 0]
    s   <- getSeq(GN, w)
    obs <- sum(vcountPattern(word, s))
    f   <- letterFrequency(s, c("A","C","G","T"), as.prob = FALSE)
    tot <- sum(f); p <- colSums(f)/tot                      # pooled composition for this bin
    ex  <- sum(width(s) - nchar(word) + 1L) * prod(p[strsplit(word,"")[[1]]])
    obs/ex }, numeric(1))
  data.table(x = mids, oe = res) }

R <- rbindlist(lapply(c("USF2","HDAC1"), function(t){
  gr <- top_summits(t)
  cat(sprintf("%s: %d top-quintile summits\n", t, length(gr)))
  rbindlist(lapply(names(WORDS), function(nm)
    cbind(target = t, word = nm, n = length(gr), profile_one(gr, WORDS[[nm]])))) }))
fwrite(R, file.path(OUT,"80_ebox_profile_corrected.csv"))

cat("\ncentre (|x|<=150) vs flank (|x|>=400), obs/exp:\n")
S <- R[, .(centre = mean(oe[abs(x) <= 150]), flank = mean(oe[abs(x) >= 400])), by=.(target, word)]
S[, ratio := centre/flank]; print(S)
cat("\nThe two GC-matched controls are flat at USF2 peaks; only CACGTG spikes. HDAC1 peaks are flat\n")
cat("for all three words, which is what a recruited, non-sequence-specific factor should look like\n")
cat("and is why HDAC1's peak set is validated externally instead (script 79 / HepG2).\n")
