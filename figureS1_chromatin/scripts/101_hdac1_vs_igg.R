#!/usr/bin/env Rscript
# 101 — HDAC1 against IgG: the decisive quantity, and the panel's numbers.
#
# WHAT SCRIPT 100 SHOWED. At the H3K27ac-gaining regions, HDAC1 and IgG move by the same factor when
# Tsc1 is deleted (1.37 and 1.37). Both channels rise because those regions become more accessible,
# which is what this figure's other panels report. So the quantity that carries information is not
# HDAC1's own change but HDAC1 RELATIVE TO IgG in the same animal: how much more than a non-specific
# antibody does the HDAC1 antibody find there?
#
# WHY THIS IS THE RIGHT NORMALISATION HERE, WHEN IT WAS WRONG BEFORE. Earlier this analysis divided
# by IgG at fixed sites and compared genotypes, which fails because IgG itself changes with genotype
# for reasons unrelated to occupancy. Here IgG is used differently: both channels are first expressed
# as a within-library ratio (region set over matched regions), which removes depth and any uniform
# shift, and only then is HDAC1's ratio compared to IgG's ratio in the SAME animal. That asks whether
# HDAC1 exceeds a non-specific antibody at these regions, which is the question, and it is immune to
# the accessibility change because the accessibility change enters both channels equally.
#
# The comparison is run in two region sets:
#   gaining regions  - where the model requires HDAC1 to be present and then to leave
#   HDAC1's own peaks - the positive control, where the antibody must exceed IgG if it works at all
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: permutation is exhaustive, not sampled
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D <- fread(file.path(OUT,"89_core_densities_sizesel.csv"))
GORD <- c("WT","TSC LKO","TFE3 KO","dKO")

rel_to_igg <- function(tgt, num, den){
  x <- D[target==tgt]; i <- D[target=="IGG"]
  iv <- setNames(i[[num]]/i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse)
  data.table(target=tgt, geno=x$geno, mouse=m, v=(x[[num]]/x[[den]])/iv[m]) }

exact_p <- function(v, g, a, b){
  keep <- g %in% c(a,b); v <- v[keep]; g <- g[keep]
  if (sum(g==a)!=3 || sum(g==b)!=3) return(NA_real_)
  st <- sapply(combn(6,3,simplify=FALSE), function(z) abs(mean(v[z])-mean(v[-z])))
  mean(st[seq_len(length(st)/2)] >= abs(mean(v[g==b]) - mean(v[g==a]))) }

RES <- list()
for (sp in list(c("gain","match","H3K27ac-gaining regions"),
                c("hdac_core","ctrl","HDAC1's own peaks (positive control)"))){
  X <- rel_to_igg("HDAC1", sp[1], sp[2])
  m <- X[, .(v=mean(v), sd=sd(v)), by=geno][match(GORD, geno)]
  cat(sprintf("\n== HDAC1 relative to IgG, %s ==\n", sp[3]))
  print(m[, .(geno, HDAC1_over_IgG=round(v,3), sd=round(sd,3))])
  # is HDAC1 above IgG at all, in the basal state?
  b <- X[geno %in% c("WT","TFE3 KO"), v]; t <- t.test(b, mu=1)
  cat(sprintf("   basal (WT + Tfe3-KO): %.3f  95%% CI [%.3f, %.3f]  vs 1.0  p = %.3f\n",
              mean(b), t$conf.int[1], t$conf.int[2], t$p.value))
  cat(sprintf("   TSC LKO / WT = %.2f   exact p = %.2f (floor 0.100)\n",
              m[geno=="TSC LKO", v]/m[geno=="WT", v], exact_p(X$v, X$geno, "WT", "TSC LKO")))
  X[, set := sp[3]]; RES[[length(RES)+1]] <- X }
R <- rbindlist(RES); fwrite(R, file.path(OUT,"101_hdac1_vs_igg.csv"))

cat("\n\n== the model's two requirements, as pass/fail ==\n")
g <- R[set=="H3K27ac-gaining regions"]; o <- R[set %like% "own peaks"]
cat(sprintf("  1. HDAC1 present at the responsive regions in the basal state?\n"))
cat(sprintf("     HDAC1/IgG = %.2f (1.0 = indistinguishable from a non-specific antibody)  -> %s\n",
            mean(g[geno %in% c("WT","TFE3 KO"), v]),
            if (t.test(g[geno %in% c("WT","TFE3 KO"), v], mu=1)$p.value < 0.05) "PRESENT" else "NO"))
cat(sprintf("  2. HDAC1 falls there when Tsc1 is deleted?\n"))
cat(sprintf("     TSC/WT = %.2f  -> %s\n", mean(g[geno=="TSC LKO", v])/mean(g[geno=="WT", v]),
            if (mean(g[geno=="TSC LKO", v]) < mean(g[geno=="WT", v])*0.9) "FALLS" else "NO"))
cat(sprintf("  positive control: at HDAC1's own peaks, HDAC1/IgG = %.2f in the basal state\n",
            mean(o[geno %in% c("WT","TFE3 KO"), v])))
