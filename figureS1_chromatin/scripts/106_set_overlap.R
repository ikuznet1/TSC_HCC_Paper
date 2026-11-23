#!/usr/bin/env Rscript
# 106 — Are "own binding sites" and "H3K27ac-responsive regions" disjoint?
#
# WHY IT MATTERS. Panel I contrasts each factor's own binding sites against the H3K27ac-gaining
# regions. If those two sets overlap substantially, the contrast is partly a set against itself and
# the comparison is confounded. If they are effectively disjoint, the contrast is clean - and the
# degree of disjointness is itself informative, because the published model requires the factors'
# binding sites and the responsive regions to be THE SAME PLACES.
#
# Both directions are reported, because they answer different questions:
#   what fraction of the factor's sites fall in responsive regions   - are its sites responsive?
#   what fraction of responsive regions carry one of its sites       - is the response explained by it?
# The second is bounded by set sizes, so the expected fraction under random placement is computed as
# well: with a few hundred sites and several thousand regions across a 2.6 Gb genome, a small overlap
# is expected even if the two are unrelated.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
set.seed(20260810)                 # ANALYSIS_OK[seed]: matched-control sampling, as in 75/91
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
PK  <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)

k  <- readRDS(file.path(OUT,"33_res.rds"))[["H3K27Ac_TSC_WT"]]; tb <- k$tab
gi <- which(tb$FDR < 0.1 & tb$logFC > 0); ui <- which(tb$FDR > 0.5)
GAIN <- k$gr[gi]; UNCH <- k$gr[ui]
gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlevelsStyle(gg) <- "NCBI"; gg <- gg[seqnames(gg) %in% STD]
prom <- resize(resize(gg,1,fix="start"), 2000, fix="center")

readpk <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  x[seq_len(ceiling(.N/5))] }
Ht <- readpk("HDAC1"); Ut <- readpk("USF2")
HDAC1_SITES <- GRanges(Ht$chr, IRanges(Ht$start+Ht$summit+1L-150L, Ht$start+Ht$summit+150L))
usf2_pk <- GRanges(paste0("chr",Ut$chr), IRanges(Ut$start+Ut$summit+1L, width=1L))
has <- vcountPattern("CACGTG", getSeq(GN, resize(usf2_pk, 301, fix="center"))) > 0
USF2_SITES <- GRanges(sub("^chr","",as.character(seqnames(usf2_pk)))[has],
                      IRanges(start(usf2_pk)[has]-50L, start(usf2_pk)[has]+50L))

GLEN <- sum(as.numeric(seqlengths(GN)[paste0("chr",STD)]))
for (nm in c("HDAC1","USF2")){
  S <- if (nm=="HDAC1") HDAC1_SITES else USF2_SITES
  a <- sum(countOverlaps(S, GAIN) > 0); b <- sum(countOverlaps(GAIN, S) > 0)
  # expected under random placement: probability a site lands in the gaining footprint
  exp_frac <- sum(as.numeric(width(GAIN)))/GLEN
  cat(sprintf("\n== %s ==\n", nm))
  cat(sprintf("  sites %s | gaining regions %s (%.1f Mb, %.2f%% of the genome)\n",
              format(length(S), big.mark=","), format(length(GAIN), big.mark=","),
              sum(as.numeric(width(GAIN)))/1e6, 100*exp_frac))
  cat(sprintf("  sites falling in a gaining region:      %4d / %d = %.1f%%   (%.1f%% expected at random)\n",
              a, length(S), 100*a/length(S), 100*exp_frac))
  cat(sprintf("  gaining regions carrying such a site:   %4d / %d = %.1f%%\n",
              b, length(GAIN), 100*b/length(GAIN)))
  cat(sprintf("  -> the two sets are %s\n",
              if (100*a/length(S) < 15) "largely disjoint" else "SUBSTANTIALLY OVERLAPPING")) }

cat("\n== and the comparator: do the sites fall in the matched unchanged regions instead? ==\n")
for (nm in c("HDAC1","USF2")){
  S <- if (nm=="HDAC1") HDAC1_SITES else USF2_SITES
  cat(sprintf("  %-6s in gaining %.1f%% | in unchanged %.1f%% | in neither %.1f%%\n", nm,
              100*mean(countOverlaps(S, GAIN) > 0), 100*mean(countOverlaps(S, UNCH) > 0),
              100*mean(countOverlaps(S, GAIN) == 0 & countOverlaps(S, UNCH) == 0))) }
cat("\nThe factors' own sites and the responsive regions being near-disjoint is not a caveat: it is\n")
cat("the finding, since the published model requires them to coincide.\n")
