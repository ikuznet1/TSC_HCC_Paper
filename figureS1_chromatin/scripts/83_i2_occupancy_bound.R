#!/usr/bin/env Rscript
# 83 — How much occupancy at the gaining regions do the data actually exclude?
#
# The panel says "neither factor at gained regions". That is a claim about an interval, not a point,
# and the point estimate alone cannot support it. Calibrated against what full occupancy would
# return (script 82: one own-strength site per region, its 300 bp excess spread over the region's
# mean 837 bp, giving 1.191), the observed 1.088 is not near zero - it is about half. The question is
# what the confidence interval excludes.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: no resampling; set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
# 75's cache carries hdac_core, which 82's does not. Each factor must be scaled against ITS OWN
# sites: using usf2_core for HDAC1 measures HDAC1 at USF2 sites (1.06), a co-occupancy quantity,
# and understates HDAC1's detection scale (1.19).
D <- fread(file.path(OUT,"75_core_densities.csv"))
OWNSET <- c(USF2="usf2_core", HDAC1="hdac_core")

ratios <- function(tgt, num, den){
  x <- D[target==tgt]; i <- D[target=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse); (x[[num]]/x[[den]])/(iN[m]/iD[m]) }

W_GAIN <- 837; W_CORE <- 300
for (tgt in c("USF2","HDAC1")){
  own <- ratios(tgt, OWNSET[[tgt]], "ctrl")        # detection scale, 300 bp, own sites
  gn  <- ratios(tgt, "gain", "match")              # the tested quantity, full regions
  e_own <- mean(own) - 1
  h1    <- 1 + e_own * W_CORE / W_GAIN             # value if EVERY gained region carried such a site
  ci    <- t.test(gn)$conf.int
  f     <- function(v) 100*(v-1)/(h1-1)            # % of full occupancy
  cat(sprintf("\n== %s ==\n", tgt))
  cat(sprintf("  own sites (300 bp)                    %.3f\n", mean(own)))
  cat(sprintf("  full occupancy would read             %.3f\n", h1))
  cat(sprintf("  observed at gained regions            %.3f  95%% CI [%.3f, %.3f]\n",
              mean(gn), ci[1], ci[2]))
  cat(sprintf("  as %% of full occupancy                %.0f%%   95%% CI [%.0f%%, %.0f%%]\n",
              f(mean(gn)), f(ci[1]), f(ci[2])))
  cat(sprintf("  full occupancy excluded at 95%%?       %s\n",
              if (ci[2] < h1) "YES" else "NO - the data are compatible with it"))
}
cat("\nThe detection scale is measured at TOP-QUINTILE summits, the strongest sites in the set. If\n")
cat("binding at the gaining regions were weaker than that, full occupancy would read lower and the\n")
cat("observed fraction would be correspondingly higher. The bound is therefore optimistic.\n")
