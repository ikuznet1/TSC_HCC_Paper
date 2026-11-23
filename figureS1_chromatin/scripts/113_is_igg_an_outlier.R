#!/usr/bin/env Rscript
# 113 — Is IgG's rise at these sites real chromatin opening, or reaction variation?
#
# THE QUESTION. At USF2's and HDAC1's own binding sites, absolute density in TSC LKO relative to wild
# type is 1.55x for USF2 and 2.10x for HDAC1, but 2.4-3.3x for IgG. If IgG measures chromatin
# availability, then availability rose more than factor signal did and occupancy per unit
# accessibility genuinely fell - the factors ARE going down. If instead IgG's rise is peculiar to that
# reaction, dividing by it manufactures a loss.
#
# THE ARBITER. Input would settle it directly, but only two Input libraries exist (both Tfe3-KO/dKO),
# and ATAC is unusable for this contrast because wild-type and TSC LKO ATAC are 96-99% duplicates with
# depth perfectly confounded. What remains is the strongest available test: every OTHER antibody in
# the same experiment. If chromatin opened at these sites, all eight channels should rise together.
# If IgG alone rises steeply while the rest move modestly, IgG is the outlier and is not a valid
# denominator here.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10)
})
set.seed(20260811)                 # ANALYSIS_OK[seed]: no resampling; set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
VOL  <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
FRAG <- Sys.getenv("CUTRUN_FRAG", file.path(VOL, "CUTRUN_reanalysis", "frag"))
PK   <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)
MAXLEN <- 120L
MOUSE <- c("1706","1749","1750","1747","1748","1755")          # WT and TSC LKO only
GENO  <- setNames(rep(c("WT","TSC LKO"), each=3), MOUSE)
CH <- c(USF2="USF2s%s", TFE3="TFE3s%s", MYC="MYCs%s", IGG="IGGs%s",
        H3K27ac="H3K27Acs%s", HDAC1="%s-HDAC1", HDAC2="HDAC2s%s", H3K4me3="%s-H3K4me3")

readpk <- function(t){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]; x[seq_len(ceiling(.N/5))] }
Ut <- readpk("USF2"); Ht <- readpk("HDAC1")
us <- GRanges(paste0("chr",Ut$chr), IRanges(Ut$start+Ut$summit+1L, width=1L))
h  <- vcountPattern("CACGTG", getSeq(GN, resize(us, 301, fix="center"))) > 0
SETS <- list(
  `USF2 E-box sites` = GRanges(sub("^chr","",as.character(seqnames(us)))[h],
                               IRanges(start(us)[h]-150L, start(us)[h]+150L)),
  `HDAC1 peaks`      = GRanges(Ht$chr, IRanges(Ht$start+Ht$summit+1L-150L, Ht$start+Ht$summit+150L)))
BP <- sapply(SETS, function(s) sum(as.numeric(width(s))))

rows <- list()
for (nm in names(CH)) for (m in MOUSE){
  f <- file.path(FRAG, paste0(sprintf(CH[[nm]], m), ".frag.bed.gz"))
  if (!file.exists(f)) { cat(sprintf("[missing] %s %s\n", nm, m)); next }
  y <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
  y <- y[end - start <= MAXLEN]
  gr <- GRanges(y$chr, IRanges(y$start+1L, y$end)); N <- length(gr)
  d <- sapply(SETS, function(s) sum(countOverlaps(s, gr)))/BP/(N/1e6)
  rows[[length(rows)+1]] <- do.call(data.table,
    c(list(channel=nm, mouse=m, geno=GENO[[m]]), as.list(setNames(as.numeric(d), names(SETS)))))
  cat(".") }
D <- rbindlist(rows); fwrite(D, file.path(OUT,"113_all_channels.csv")); cat("\n")

for (s in names(SETS)){
  cat(sprintf("\n== TSC LKO / WT in absolute depth-normalised density, at %s ==\n", s))
  z <- D[, .(wt=mean(get(s)[geno=="WT"]), tsc=mean(get(s)[geno=="TSC LKO"])), by=channel]
  z[, ratio := tsc/wt][order(-ratio)]
  print(z[order(-ratio), .(channel, ratio=round(ratio,2))])
  o <- z[channel=="IGG", ratio]; others <- z[channel!="IGG", ratio]
  cat(sprintf("   IgG %.2f vs median of the other seven channels %.2f  -> IgG is %s\n",
              o, median(others), if (o > max(others)) "THE HIGHEST of all channels" else
                                 if (o > quantile(others,.75)) "high but not extreme" else "typical")) }
cat("\nIf IgG rises no more than the other antibodies, chromatin opened and dividing by IgG is right.\n")
cat("If IgG is the extreme outlier, it is reaction variation and a poor denominator.\n")
