#!/usr/bin/env Rscript
# 103 — The statistics the panel annotates, computed on exactly the animals the panel plots.
#
# The previous version annotated basal-restricted p-values (n = 6) onto crossbars drawn over all
# twelve mice, and gave HDAC1 no test at all while giving USF2 one. Both are fixed here: each panel
# is tested on all twelve animals, which is what it shows and is the conservative choice for a
# "is it there" question, and the basal-restricted values the published model specifically predicts
# are reported alongside for the legend.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: no sampling; set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")

H <- fread(file.path(OUT,"101_hdac1_vs_igg.csv"))     # HDAC1 / IgG, null = 1
U <- fread(file.path(OUT,"98_panelI_excess.csv"))     # USF2 paired E-box excess, null = 0

tst <- function(v, mu, lab, grp){ t <- t.test(v, mu=mu)
  data.table(panel=lab, group=grp, n=length(v), est=mean(v),
             lo=t$conf.int[1], hi=t$conf.int[2], p=t$p.value) }
basal <- function(g) g %in% c("WT","TFE3 KO")

R <- rbind(
  tst(H[grepl("own peaks", set), v], 1, "HDAC1", "own peaks (all 12)"),
  tst(H[!grepl("own peaks", set), v], 1, "HDAC1", "gaining regions (all 12)"),
  tst(H[grepl("own peaks", set) & basal(geno), v], 1, "HDAC1", "own peaks (basal)"),
  tst(H[!grepl("own peaks", set) & basal(geno), v], 1, "HDAC1", "gaining regions (basal)"),
  tst(U[set=="bound",  excess], 0, "USF2", "E-boxes it binds (all 12)"),
  tst(U[set=="gained", excess], 0, "USF2", "gaining regions (all 12)"),
  tst(U[set=="bound"  & basal(geno), excess], 0, "USF2", "E-boxes it binds (basal)"),
  tst(U[set=="gained" & basal(geno), excess], 0, "USF2", "gaining regions (basal)"))
print(R[, .(panel, group, n, est=round(est,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,3))])
fwrite(R, file.path(OUT,"103_panelI_stats.csv"))

cat("\n== what the panel annotates (all 12 animals, matching the points drawn) ==\n")
for (pn in c("HDAC1","USF2")){
  a <- R[panel==pn & group %like% "all 12"]
  cat(sprintf("  %-6s positive control %.3f (p=%.3g) ; responsive regions %.3f (p=%.2f)\n",
              pn, a[1, est], a[1, p], a[2, est], a[2, p])) }
cat("\n== power bound on each negative, against its own positive control ==\n")
for (pn in c("HDAC1","USF2")){
  a <- R[panel==pn & group %like% "all 12"]
  null0 <- if (pn=="HDAC1") 1 else 0
  cat(sprintf("  %-6s occupancy above %.0f%% of positive-control level is excluded\n",
              pn, 100*(a[2, hi]-null0)/(a[1, est]-null0))) }
