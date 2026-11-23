#!/usr/bin/env Rscript
# 104 — Grouping the genotypes by TFE3 activity, which earlier scripts got wrong.
#
# THE ERROR. Scripts 96-98 split the animals into "basal" (WT + Tfe3-KO) and "TFE3-active"
# (TSC LKO + dKO). The dKO is Tsc1/Tfe3 double-null: mTORC1 is active but there is no TFE3 protein at
# all, so it cannot be TFE3-active. It belongs with the genotypes where the published model predicts
# the co-repressor stays in place, not with the one where it predicts eviction.
#
# THE CORRECT GROUPING, by whether TFE3 can act:
#   TFE3 ACTIVE    TSC LKO                 n = 3   model predicts USF2/HDAC1 evicted here
#   NO TFE3 ACTION WT, Tfe3-KO, dKO        n = 9   model predicts USF2/HDAC1 retained in all three
# This is better powered than the previous 6-versus-6 and is the grouping the rest of the figure
# already uses, where dKO reverts to a wild-type-like state.
#
# HOW POOLING SHOULD WORK, which is the question this answers. Pool WITHIN a group to ask whether the
# factor is present, because that gains power and the model makes one prediction for all three
# no-TFE3 genotypes. Split BETWEEN groups to ask whether occupancy changes, because that comparison
# IS the genotype effect. Pooling all twelve would dilute a real displacement toward the null and
# could manufacture a negative. Heterogeneity among the three no-TFE3 genotypes is tested first, since
# pooling them is only legitimate if they agree.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: permutation is exhaustive, not sampled
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
H <- fread(file.path(OUT,"101_hdac1_vs_igg.csv"))[, .(factor="HDAC1", geno,
        set=fifelse(grepl("own peaks", set), "positive control", "responsive regions"), v, null0=1)]
U <- fread(file.path(OUT,"98_panelI_excess.csv"))[, .(factor="USF2", geno,
        set=fifelse(set=="bound", "positive control", "responsive regions"), v=excess, null0=0)]
X <- rbind(H, U)
X[, tfe3 := fifelse(geno == "TSC LKO", "TFE3 active", "no TFE3 action")]

for (f in c("HDAC1","USF2")) for (st in c("positive control","responsive regions")){
  Z <- X[factor==f & set==st]; n0 <- Z$null0[1]
  cat(sprintf("\n== %s, %s ==\n", f, st))
  print(Z[, .(mean=round(mean(v),3), sd=round(sd(v),3), n=.N), by=geno][
          match(c("WT","TFE3 KO","dKO","TSC LKO"), geno)])
  nt <- Z[tfe3=="no TFE3 action", v]; ta <- Z[tfe3=="TFE3 active", v]
  # do the three no-TFE3 genotypes agree? pooling them is only legitimate if they do
  kw <- kruskal.test(v ~ geno, data=Z[tfe3=="no TFE3 action"])
  cat(sprintf("   heterogeneity among WT/Tfe3-KO/dKO: Kruskal p = %.2f  -> %s\n", kw$p.value,
              if (kw$p.value > 0.05) "agree, pooling legitimate" else "DISAGREE, do not pool"))
  t1 <- t.test(nt, mu=n0)
  cat(sprintf("   present without TFE3 action (n=%d)? %.3f  95%% CI [%.3f, %.3f]  vs %g  p = %.3f\n",
              length(nt), mean(nt), t1$conf.int[1], t1$conf.int[2], n0, t1$p.value))
  t2 <- t.test(ta, nt)
  cat(sprintf("   TSC LKO vs those (displacement)?  %.3f vs %.3f   p = %.2f\n",
              mean(ta), mean(nt), t2$p.value)) }

cat("\n\n== the model's two requirements, under the corrected grouping ==\n")
for (f in c("HDAC1","USF2")){
  Z <- X[factor==f]; n0 <- Z$null0[1]
  nt <- Z[set=="responsive regions" & tfe3=="no TFE3 action", v]
  ta <- Z[set=="responsive regions" & tfe3=="TFE3 active", v]
  pc <- Z[set=="positive control", v]
  cat(sprintf("  %-6s positive control %.3f (p=%.2g)\n", f, mean(pc), t.test(pc, mu=n0)$p.value))
  cat(sprintf("         1. present where TFE3 cannot act? %.3f  p = %.2f  -> %s\n",
              mean(nt), t.test(nt, mu=n0)$p.value,
              if (t.test(nt, mu=n0)$p.value < 0.05) "PRESENT" else "NO"))
  cat(sprintf("         2. lost when TFE3 is active?      %.3f  p = %.2f  -> %s\n",
              mean(ta), t.test(ta, nt)$p.value,
              if (t.test(ta, nt)$p.value < 0.05) "LOST" else "NO"))
  cat(sprintf("         occupancy excluded above %.0f%% of positive-control level\n",
              100*(t.test(nt, mu=n0)$conf.int[2]-n0)/(mean(pc)-n0))) }
fwrite(X, file.path(OUT,"104_panelI_grouped.csv"))
