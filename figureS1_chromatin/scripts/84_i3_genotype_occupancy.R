#!/usr/bin/env Rscript
# 84 — Panel I3: per-mouse occupancy at each factor's OWN sites, by genotype, with exact p.
#
# TWO DEFECTS THIS REPLACES.
#
# 1. WRONG REGION SET FOR HDAC1. The panel measured both factors at usf2_core, so the facet labelled
#    HDAC1 was showing HDAC1 at USF2 sites - a co-occupancy quantity (1.06) - not HDAC1 at its own
#    sites (1.19). For a claim about whether HDAC1 is displaced when TSC is lost, the sites that
#    matter are HDAC1's own. The axis label said "occupancy at USF2 sites", so the plot was not
#    mislabelled, but it did not measure what its title claimed.
# 2. HARDCODED P-VALUES. p = 0.30 and 0.20 were written into the figure script. A p-value that does
#    not move when its data move is not a p-value; both are recomputed here and written to a file.
#
# THE TEST. n = 3 per genotype, so the only honest test is the exact permutation: enumerate every
# distinct 3v3 relabelling of the six WT and TSC LKO animals (C(6,3)/2 = 10) and rank the observed
# difference among them. Its floor is p = 0.100 - no comparison at this n can reach 0.05 whatever
# the effect size - which is why the panel reports a bounded negative rather than a null result.
# Leave-one-out is deliberately not used: with three animals, removing one destabilises the estimate
# whether or not an effect is real, so its instability carries no information.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: permutation is exhaustive, not sampled; set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D <- fread(file.path(OUT,"75_core_densities.csv"))

# each factor at ITS OWN sites; IgG in the same animal is the denominator, so the ratio is free of
# per-library depth
OWNSET <- c(USF2 = "usf2_core", HDAC1 = "hdac_core")

occupancy <- function(tgt){
  col <- OWNSET[[tgt]]
  x <- D[target == tgt]; i <- D[target == "IGG"]
  ig <- setNames(i[[col]], as.character(i$mouse))       # named lookup, not a data.table join
  data.table(target = tgt, mouse = x$mouse, geno = x$geno,
             v = x[[col]] / ig[as.character(x$mouse)]) }

G <- rbindlist(lapply(names(OWNSET), occupancy))

# exact permutation, TSC LKO vs WT: all C(6,3)/2 = 10 distinct labellings of the six animals
exact_p <- function(v, g){
  keep <- g %in% c("WT","TSC LKO"); v <- v[keep]; g <- g[keep]
  stopifnot(sum(g == "WT") == 3, sum(g == "TSC LKO") == 3)
  combs <- combn(6, 3, simplify = FALSE)
  stat  <- sapply(combs, function(k) abs(mean(v[k]) - mean(v[-k])))
  stat  <- stat[seq_len(length(stat)/2)]                # each split appears twice, mirrored
  obs   <- abs(mean(v[g == "TSC LKO"]) - mean(v[g == "WT"]))
  mean(stat >= obs) }

P <- G[, .(p = exact_p(v, geno),
           wt = mean(v[geno == "WT"]), tsc = mean(v[geno == "TSC LKO"])), by = target]
P[, ratio := tsc/wt]
P[, lab := sprintf("p=%.2f", p)]
print(P)
fwrite(G, file.path(OUT,"84_i3_occupancy.csv"))
fwrite(P, file.path(OUT,"84_i3_pvalues.csv"))

cat("\nwithin-group coefficient of variation (bounds what this design could have detected):\n")
print(G[, .(cv = sd(v)/mean(v)), by = .(target, geno)][, .(cv = mean(cv)), by = target])
cat("\nFloor of the exact test at n=3 is p=0.100, so neither result can reach 0.05 by construction.\n")
