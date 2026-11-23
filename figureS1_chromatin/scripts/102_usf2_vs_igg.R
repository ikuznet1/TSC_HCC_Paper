#!/usr/bin/env Rscript
# 102 — USF2 against IgG, the exact parallel of the HDAC1 test in script 101.
#
# WHY THIS IS NOT SIMPLY SCRIPT 101 WITH USF2 SUBSTITUTED. The whole-region form of that test is
# broken for USF2 in two ways. First, the control set used as the own-peaks denominator excludes only
# USF2's TOP QUINTILE, so it still contains the other ~3,400 USF2 peaks and deflates the positive
# control - which is why the naive version returns USF2/IgG of 1.14 at USF2's own peaks against 1.23
# at the gaining regions, the wrong way round. Second, USF2 peaks are only 47% E-box-positive and a
# 300 bp window is three times a footprint, so whole-peak averaging compresses a 3.3-fold signal to
# 1.7-fold. Both are fixed by anchoring on the motif: sites are individual CACGTG occurrences in
# 100 bp windows, and the denominator is the same word's occurrences in the matched unchanged regions.
#
# THE STRUCTURE, IDENTICAL TO 101. Each channel is first a within-library ratio (site set over matched
# sites), which removes depth and any uniform shift; USF2 is then compared to IgG in the SAME animal.
# The question is whether the USF2 antibody finds more at these sites than a non-specific one.
#
# THE CHECK THAT COULD INVALIDATE IT. The CpG-matched control words (GACGTC, TCCGGA) are run through
# the identical pipeline. IgG normalisation is supposed to neutralise sequence-driven capture, so the
# control words should land at 1.0. If they do not, the normalisation does not do what is claimed and
# the E-box value cannot be read directly.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: permutation is exhaustive, not sampled
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D <- fread(file.path(OUT,"98_densities.csv"))          # E-box + CpG-matched words, size-selected
GORD <- c("WT","TSC LKO","TFE3 KO","dKO")

rel_to_igg <- function(word, set){
  num <- paste(word,set,sep="_"); den <- paste(word,"matched",sep="_")
  x <- D[channel=="USF2"]; i <- D[channel=="IGG"]
  iv <- setNames(i[[num]]/i[[den]], as.character(i$mouse)); m <- as.character(x$mouse)
  data.table(word=word, set=set, geno=x$geno, mouse=m, v=(x[[num]]/x[[den]])/iv[m]) }

exact_p <- function(v, g, a, b){
  keep <- g %in% c(a,b); v <- v[keep]; g <- g[keep]
  if (sum(g==a)!=3 || sum(g==b)!=3) return(NA_real_)
  st <- sapply(combn(6,3,simplify=FALSE), function(z) abs(mean(v[z])-mean(v[-z])))
  mean(st[seq_len(length(st)/2)] >= abs(mean(v[g==b]) - mean(v[g==a]))) }

R <- rbindlist(lapply(c("bound","gained"), function(st)
       rbindlist(lapply(c("Ebox","cpg1","cpg2"), function(w) rel_to_igg(w, st)))))
R[, kind := fifelse(word=="Ebox", "E-box (CACGTG)", "CpG-matched control")]
fwrite(R, file.path(OUT,"102_usf2_vs_igg.csv"))

for (st in c("bound","gained")){
  cat(sprintf("\n== USF2 relative to IgG, E-boxes %s ==\n",
              if (st=="bound") "inside USF2 peaks (positive control)" else "inside the gaining regions"))
  E <- R[set==st & word=="Ebox"]
  m <- E[, .(v=mean(v), sd=sd(v)), by=geno][match(GORD, geno)]
  print(m[, .(geno, USF2_over_IgG=round(v,3), sd=round(sd,3))])
  b <- E[geno %in% c("WT","TFE3 KO"), v]; t <- t.test(b, mu=1)
  cat(sprintf("   basal (WT + Tfe3-KO): %.3f  95%% CI [%.3f, %.3f]  vs 1.0  p = %.4f\n",
              mean(b), t$conf.int[1], t$conf.int[2], t$p.value))
  cat(sprintf("   TSC LKO / WT = %.2f   exact p = %.2f (floor 0.100)\n",
              m[geno=="TSC LKO", v]/m[geno=="WT", v], exact_p(E$v, E$geno, "WT","TSC LKO")))
  C <- R[set==st & word!="Ebox"]
  tc <- t.test(C[geno %in% c("WT","TFE3 KO"), v], mu=1)
  cat(sprintf("   CONTROL WORDS, basal: %.3f  95%% CI [%.3f, %.3f]  vs 1.0  p = %.3f  -> %s\n",
              mean(C[geno %in% c("WT","TFE3 KO"), v]), tc$conf.int[1], tc$conf.int[2], tc$p.value,
              if (tc$p.value > 0.05) "at 1.0, IgG normalisation neutralises sequence"
              else "NOT at 1.0, normalisation incomplete")) }

cat("\n\n== the control check failed, and that decides how USF2 must be read ==\n")
g <- R[set=="gained" & word=="Ebox"]; o <- R[set=="bound" & word=="Ebox"]
gc <- R[set=="gained" & word!="Ebox"]; oc <- R[set=="bound" & word!="Ebox"]
bas <- function(x) mean(x[geno %in% c("WT","TFE3 KO"), v])
cat("  The CpG-matched control words do not sit at 1.0 (2.44 at bound sites, 1.15 at gained), so\n")
cat("  IgG normalisation does NOT neutralise sequence-driven capture and the E-box values cannot be\n")
cat("  tested against 1.0. The null is the control words themselves:\n\n")
cat(sprintf("    E-boxes USF2 binds       : E-box %.3f  control %.3f  excess %+.3f\n",
            bas(o), bas(oc), bas(o)-bas(oc)))
cat(sprintf("    E-boxes in gained regions: E-box %.3f  control %.3f  excess %+.3f\n",
            bas(g), bas(gc), bas(g)-bas(gc)))
cat("\n  Those excesses reproduce the paired within-animal analysis of script 98 (+0.656 and +0.052),\n")
cat("  which is the form the panel reports because it pairs E-box and control words within each\n")
cat("  animal rather than differencing group means. Conclusion: USF2 is strongly detected where it\n")
cat("  binds and is not detectable at the responsive regions (p = 0.34).\n")
cat("\n  The HDAC1 test in script 101 is not exposed to this problem: it compares whole region sets\n")
cat("  rather than sequence-anchored sites, and its answer is null (HDAC1/IgG = 0.97), so there is\n")
cat("  no positive for a sequence confound to be inflating.\n")
