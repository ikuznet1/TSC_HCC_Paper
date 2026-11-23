#!/usr/bin/env Rscript
# 100 — Does HDAC1 occupancy fall at the responsive regions when TSC is lost?
#
# THE QUESTION, AND WHY IT IS FIRST. The published model (Kim et al., Nat Commun 2024;15:8334) has
# TFE3 displacing a USF2-HDAC1 co-repressor on TSC loss; HDAC1 leaves, and H3K27 acetylation rises.
# The mechanistic step that must happen is HDAC1 going down at the responsive regions. That is a
# within-factor, across-genotype question and needs no sequence null: HDAC1 has no motif and is
# recruited, so testing it for E-box specificity - as an earlier version of this analysis did before
# discarding it - asks it for something it does not do.
#
# TWO DESIGN CONSTRAINTS, both learned from failures earlier in this analysis.
#   1. NOT IgG-denominated. IgG density at these regions is 3.6-fold higher in TSC LKO than in wild
#      type, because IgG tracks accessibility and these are the regions whose accessibility rises.
#      Dividing by IgG converts that background increase into an apparent loss of occupancy, which is
#      how a previous version manufactured a two-fold "eviction". The metric here is within-library:
#      HDAC1 at the gaining regions over HDAC1 at the promoter- and abundance-matched unchanged
#      regions, in the same animal, so depth and any uniform shift cancel.
#   2. IgG CARRIED THROUGH IDENTICALLY as the control. If the IgG channel shows the same genotype
#      pattern, the pattern belongs to the regions and not to HDAC1.
#
# TWO PREDICTIONS ARE TESTED, because the model makes both:
#   (a) HDAC1 falls in TSC LKO relative to wild type at the responsive regions;
#   (b) that fall is TFE3-dependent, so the dKO restores it toward wild type.
# With n = 3 per genotype the exact permutation floor is p = 0.100; effect sizes and intervals are
# reported alongside, because no comparison at this n can reach 0.05 whatever the truth.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: permutation is exhaustive, not sampled
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D <- fread(file.path(OUT,"89_core_densities_sizesel.csv"))    # size-selected, per mouse
GORD <- c("WT","TSC LKO","TFE3 KO","dKO")

# within-library ratio: no IgG in the denominator
occ <- function(tgt, num, den)
  data.table(target=tgt, geno=D[target==tgt]$geno, mouse=D[target==tgt]$mouse,
             v=D[target==tgt][[num]]/D[target==tgt][[den]])

exact_p <- function(v, g, a, b){
  keep <- g %in% c(a,b); v <- v[keep]; g <- g[keep]
  if (sum(g==a)!=3 || sum(g==b)!=3) return(NA_real_)
  st <- sapply(combn(6,3,simplify=FALSE), function(z) abs(mean(v[z])-mean(v[-z])))
  st <- st[seq_len(length(st)/2)]
  mean(st >= abs(mean(v[g==b]) - mean(v[g==a]))) }

for (setpair in list(c("gain","match","the H3K27ac-gaining regions"),
                     c("hdac_core","ctrl","HDAC1's own peaks (specificity check)"))){
  num <- setpair[1]; den <- setpair[2]
  cat(sprintf("\n================ %s ================\n", setpair[3]))
  for (tgt in c("HDAC1","USF2","IGG")){
    X <- occ(tgt, num, den)
    m <- X[, .(mean=mean(v), sd=sd(v)), by=geno][match(GORD, geno)]
    cat(sprintf("\n  %s\n", tgt))
    print(m[, .(geno, occupancy=round(mean,3), sd=round(sd,3))])
    p1 <- exact_p(X$v, X$geno, "WT", "TSC LKO")
    p2 <- exact_p(X$v, X$geno, "TSC LKO", "dKO")
    cat(sprintf("   (a) TSC LKO / WT  = %.2f   exact p = %.2f  (floor 0.100)\n",
                m[geno=="TSC LKO", mean]/m[geno=="WT", mean], p1))
    cat(sprintf("   (b) dKO     / TSC = %.2f   exact p = %.2f   [model predicts restoration]\n",
                m[geno=="dKO", mean]/m[geno=="TSC LKO", mean], p2)) } }

cat("\n\n== the model's prediction, stated as a pass/fail ==\n")
H <- occ("HDAC1","gain","match"); I <- occ("IGG","gain","match")
hr <- mean(H[geno=="TSC LKO", v])/mean(H[geno=="WT", v])
ir <- mean(I[geno=="TSC LKO", v])/mean(I[geno=="WT", v])
cat(sprintf("  HDAC1 at responsive regions, TSC/WT = %.2f\n", hr))
cat(sprintf("  IgG   at the same regions,    TSC/WT = %.2f   <- the control\n", ir))
cat(sprintf("  HDAC1 relative to its own control channel: %.2f\n", hr/ir))
cat("\n  A ratio at or above 1 means HDAC1 does not leave, and the model's mechanistic step fails.\n")
