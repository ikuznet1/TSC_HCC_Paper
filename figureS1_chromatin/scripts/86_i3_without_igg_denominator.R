#!/usr/bin/env Rscript
# 86 — Panel I3 recomputed without a genotype-dependent denominator.
#
# WHY THE PREVIOUS I3 WAS INVALID. It plotted target density at a factor's own sites divided by IgG
# density at the same sites, per animal. Script 85 decomposed that ratio and found the genotype
# pattern lives in the DENOMINATOR: TSC LKO IgG density at USF2's sites is 0.284 against 0.079 in
# wild type, 3.6-fold higher, while USF2's own signal there is HIGHEST in TSC LKO (0.395 vs 0.231).
# IgG tracks accessibility, and TSC LKO chromatin is more accessible at exactly these regions - that
# is the paper's own finding - so dividing by IgG does not control the confounder, it converts an
# increase in background into an apparent loss of occupancy. The "two-fold lower in TSC LKO" was an
# artefact of that division.
#
# THE REPLACEMENT. Measure the factor at its own sites against promoter-matched control sites in the
# SAME animal and the SAME channel. Sequencing depth cancels because both terms come from one
# library, and a uniform accessibility shift cancels because it raises both terms. This is the same
# ratio-of-region-sets structure used in I2, which is why I2 was not affected by this problem.
#
# The IgG channel is then run through the identical calculation as a negative control: if IgG shows
# the same genotype pattern, the pattern is a property of the regions, not of the factor.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: exhaustive permutation, not sampled
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D <- fread(file.path(OUT,"75_core_densities.csv"))
OWNSET <- c(USF2="usf2_core", HDAC1="hdac_core", IGG="usf2_core")   # IgG scored in USF2's sites

occ <- function(tgt){
  col <- OWNSET[[tgt]]; x <- D[target==tgt]
  data.table(target=tgt, mouse=as.character(x$mouse), geno=x$geno, v=x[[col]]/x$ctrl) }
G <- rbindlist(lapply(names(OWNSET), occ))

exact_p <- function(v, g){
  keep <- g %in% c("WT","TSC LKO"); v <- v[keep]; g <- g[keep]
  stopifnot(sum(g=="WT")==3, sum(g=="TSC LKO")==3)
  st <- sapply(combn(6,3,simplify=FALSE), function(k) abs(mean(v[k])-mean(v[-k])))
  st <- st[seq_len(length(st)/2)]                      # each split appears twice, mirrored
  mean(st >= abs(mean(v[g=="TSC LKO"]) - mean(v[g=="WT"]))) }

S <- G[, .(WT=mean(v[geno=="WT"]), TSC=mean(v[geno=="TSC LKO"]),
           TFE3=mean(v[geno=="TFE3 KO"]), dKO=mean(v[geno=="dKO"]),
           p=exact_p(v, geno)), by=target]
S[, `TSC/WT` := TSC/WT]
print(S)
fwrite(G, file.path(OUT,"86_i3_occupancy.csv"))   # IgG kept: it is shown as the floor
P <- S[, .(target, p, lab=sprintf("p=%.2f", p))]
fwrite(P, file.path(OUT,"86_i3_pvalues.csv"))

cat("\nIgG row is the negative control: it is scored in USF2's sites by the identical calculation.\n")
cat("A genotype pattern that also appears in IgG belongs to the regions, not to the factor.\n")
cat(sprintf("\nprevious (IgG-denominated) TSC/WT was 0.56 (USF2) and 0.46 (HDAC1); now %.2f and %.2f\n",
            S[target=="USF2", `TSC/WT`], S[target=="HDAC1", `TSC/WT`]))
