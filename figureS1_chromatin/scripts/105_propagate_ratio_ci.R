#!/usr/bin/env Rscript
# 105 — Propagate the uncertainty in the denominator of the "% of own binding-site occupancy" bound.
#
# THE PROBLEM. The panel reports that occupancy above 10% (HDAC1) and 19% (USF2) of own-binding-site
# level is excluded. Those came from dividing the numerator's confidence interval by the POINT
# ESTIMATE of the positive control, as though the positive control were known exactly. It is not: it
# is a mean over twelve animals with its own spread. Ignoring that makes the bound too narrow, and
# the bound is the panel's headline claim, so it should not be optimistic.
#
# THE FIX. A ratio of two estimated quantities needs either Fieller's theorem or a bootstrap. A
# bootstrap over animals is used here because it makes no distributional assumption and handles the
# paired structure directly: animals are resampled with replacement, and both the numerator (the
# responsive-region measurement) and the denominator (the positive control) are recomputed from the
# same resampled animals in each replicate, so any correlation between them is preserved.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: bootstrap resampling; 20000 replicates
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
# read from the sources, which retain the mouse identifier that 104's summary table dropped; the
# bootstrap must resample ANIMALS and keep each animal's two measurements together
H <- fread(file.path(OUT,"101_hdac1_vs_igg.csv"))[, .(factor="HDAC1", mouse, geno,
      set=fifelse(grepl("own peaks", set), "pc", "rr"), v)]
U <- fread(file.path(OUT,"98_panelI_excess.csv"))[, .(factor="USF2", mouse, geno,
      set=fifelse(set=="bound", "pc", "rr"), v=excess)]
P <- rbind(H, U)
NULL0 <- c(HDAC1 = 1, USF2 = 0)
B <- 20000L

# The panel's claim is about the genotypes in which TFE3 cannot act (WT, Tfe3-KO, dKO), since TSC LKO
# cannot discriminate - absence there is what the model predicts. The bound printed on the panel must
# therefore be computed on that group, not on all twelve animals.
for (grp in c("all 12 animals","TFE3 cannot act (WT, Tfe3-KO, dKO)"))
for (f in c("HDAC1","USF2")){
  n0 <- NULL0[[f]]
  d  <- P[factor==f]
  if (grp != "all 12 animals") d <- d[geno != "TSC LKO"]
  wide <- dcast(d, geno + mouse ~ set, value.var="v")
  wide <- wide[!is.na(pc) & !is.na(rr)]
  stopifnot(nrow(wide) %in% c(9L, 12L))   # one row per animal, both measurements present
  pt <- 100*(mean(wide$rr) - n0)/(mean(wide$pc) - n0)
  bs <- replicate(B, { i <- sample(nrow(wide), replace=TRUE)
                       100*(mean(wide$rr[i]) - n0)/(mean(wide$pc[i]) - n0) })
  ci <- quantile(bs, c(.025,.975), na.rm=TRUE)
  # the naive bound the panel currently prints, for comparison
  t  <- t.test(wide$rr, mu=n0)
  naive <- 100*(t$conf.int[2] - n0)/(mean(wide$pc) - n0)
  cat(sprintf("\n%s | %s  (n = %d animals)\n", f, grp, nrow(wide)))
  cat(sprintf("  point estimate            %6.1f%%\n", pt))
  cat(sprintf("  bootstrap 95%% CI          [%.0f%%, %.0f%%]   <- denominator uncertainty included\n",
              ci[1], ci[2]))
  cat(sprintf("  naive bound now on panel   %.0f%%            <- denominator treated as exact\n", naive))
  cat(sprintf("  -> upper bound is %s than printed\n",
              if (ci[2] > naive) sprintf("%.0f points WIDER", ci[2]-naive) else "no wider")) }
cat("\nThe honest figure to quote is the bootstrap upper bound.\n")
