#!/usr/bin/env Rscript
# 97 — Is the basal USF2 signal at gained E-boxes an E-box effect or a CpG effect?
#
# Script 96 found a small but significant basal excess at the gained regions (+0.122, p = 0.014, 9%
# of the positive control) that is absent when TFE3 is active. That is the direction the published
# model predicts, so it must not be accepted on a null that cannot support it.
#
# THE PROBLEM WITH THAT NULL. Script 96 subtracted CTGCAG and GTGCAC, which match CACGTG on length,
# GC content and palindromicity but NOT on CpG. CACGTG contains a central CpG; CpG is concentrated at
# CpG islands, and the gaining regions are promoter- and CpG-island-shifted. Script 92 already showed
# the gap this opens: in this very contrast the CpG-matched words return 1.111 and 1.115 while the
# GC-only words return 1.052 and 1.104. An excess of +0.122 measured against the GC-only words could
# be CpG rather than E-box, and would shrink to about +0.02 against CpG-matched ones.
#
# THE TEST. Recompute the same paired excess per animal using GACGTC and TCCGGA - palindromic, 4/6
# G+C, and carrying a central CpG - as the controls. If the basal excess survives, there is genuine
# low-level USF2 occupancy at these regions in the basal state and the panel's claim must change. If
# it collapses, the signal was CpG and the model's premise fails.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: exhaustive permutation, not sampled
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D  <- fread(file.path(OUT,"92_cpg_densities.csv"))      # per-mouse, per-word, gained and matched
GEN <- fread(file.path(OUT,"91_motif_densities.csv"))[target=="USF2", .(mouse, geno)]
G   <- setNames(GEN$geno, as.character(GEN$mouse))

ratio <- function(word){                                 # word_g / word_m, IgG-corrected, per mouse
  num <- paste0(word,"_g"); den <- paste0(word,"_m")
  x <- D[channel=="USF2"]; i <- D[channel=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse)
  setNames((x[[num]]/x[[den]])/(iN[m]/iD[m]), m) }

E  <- ratio("Ebox")
CP <- (ratio("cpg1") + ratio("cpg2"))/2                  # CpG-matched: GACGTC, TCCGGA
GC <- (ratio("gc1")  + ratio("gc2"))/2                   # GC-only, as used by script 96
X  <- data.table(mouse=names(E), geno=unname(G[names(E)]),
                 ebox=unname(E), cpg_ctrl=unname(CP[names(E)]), gc_ctrl=unname(GC[names(E)]))
X[, `:=`(excess_vs_cpg = ebox - cpg_ctrl, excess_vs_gc = ebox - gc_ctrl)]
X[, basal := geno %in% c("WT","TFE3 KO")]
fwrite(X, file.path(OUT,"97_excess_by_null.csv"))

report <- function(v, lab){ t <- t.test(v)
  data.table(group=lab, n=length(v), excess=mean(v), lo=t$conf.int[1], hi=t$conf.int[2], p=t$p.value) }
for (nm in c("excess_vs_gc","excess_vs_cpg")){
  cat(sprintf("\n== paired excess using %s controls ==\n",
              if (nm=="excess_vs_gc") "GC-only (CTGCAG, GTGCAC) - script 96's null"
              else "CpG-MATCHED (GACGTC, TCCGGA) - the correct null"))
  S <- rbind(report(X[basal  == TRUE ][[nm]], "basal (WT + Tfe3-KO)"),
             report(X[basal  == FALSE][[nm]], "TFE3-active (TSC + dKO)"),
             report(X[geno == "WT"][[nm]],    "  WT alone"),
             report(X[geno == "TFE3 KO"][[nm]], "  Tfe3-KO alone"))
  print(S[, .(group, n, excess=round(excess,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,2))]) }

cat("\n== the decisive comparison ==\n")
b <- X[basal==TRUE, excess_vs_cpg]
cat(sprintf("  basal excess over CpG-matched controls: %+.3f  95%% CI [%+.3f, %+.3f]  p = %.3f\n",
            mean(b), t.test(b)$conf.int[1], t.test(b)$conf.int[2], t.test(b)$p.value))
cat(sprintf("  the same quantity over GC-only controls: %+.3f\n", mean(X[basal==TRUE, excess_vs_gc])))
cat(sprintf("  difference attributable to CpG: %+.3f\n",
            mean(X[basal==TRUE, excess_vs_gc]) - mean(b)))
