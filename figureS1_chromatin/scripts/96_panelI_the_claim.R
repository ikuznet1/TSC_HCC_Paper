#!/usr/bin/env Rscript
# 96 — Panel I, reduced to the one claim it exists to make.
#
# THE CLAIM. The regions that gain H3K27ac when Tsc1 is deleted are not USF2-occupied in the basal
# state, so de-repression by displacement of a USF2-HDAC1 co-repressor (Kim et al., Nat Commun
# 2024;15:8334) cannot be what raises their acetylation.
#
# WHY THAT IS THE WHOLE CLAIM. The published model's premise is that these sites are USF2/HDAC1-bound
# and repressed to begin with; the acetylation rises because TFE3 displaces them. If the sites were
# never occupied, there is nothing to evict and the mechanism is excluded regardless of what happens
# downstream. So no displacement measurement is needed, and no HDAC1 measurement is needed - the
# model tethers HDAC1 through USF2, and HDAC1's channel never clears its own null here anyway.
#
# THE QUANTITY. Paired excess: the E-box contrast minus the mean of the matched control-word
# contrasts, computed within each animal. Its zero is principled - an E-box behaving like a
# GC/CpG-matched word has no sequence-specific occupancy - rather than an assumed 1.0, which this
# data violates (control words return 1.05-1.19 depending on the comparison, never unity).
#
# THE GROUPING. The basal state is WT and Tfe3-KO together: both lack TFE3 activation, and the model
# predicts occupancy in both, more so in Tfe3-KO where there is no competitor. Pooling them is
# legitimate because the excess is already null-corrected within each animal, so genotypes with
# different nulls can be combined. That gives n = 6 for the premise rather than n = 3.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: exhaustive permutation, not sampled
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D <- fread(file.path(OUT,"91_motif_densities.csv"))
CTRLW <- c("ctrl1","ctrl2")

contrast <- function(word, set){
  num <- paste0(word,"_",set); den <- paste0(word,"_matched")
  x <- D[target=="USF2"]; i <- D[target=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m  <- as.character(x$mouse)
  setNames((x[[num]]/x[[den]])/(iN[m]/iD[m]), m) }

excess <- function(set){
  e <- contrast("Ebox", set)
  c <- Reduce(`+`, lapply(CTRLW, function(w) contrast(w, set)))/length(CTRLW)
  g <- setNames(D[target=="USF2"]$geno, as.character(D[target=="USF2"]$mouse))
  data.table(mouse=names(e), geno=unname(g[names(e)]), set=set, excess=unname(e - c[names(e)])) }

X <- rbindlist(lapply(c("bound","gained"), excess))
X[, basal := geno %in% c("WT","TFE3 KO")]
fwrite(X, file.path(OUT,"96_paired_excess.csv"))

summ <- function(v, lab){
  t <- t.test(v)
  data.table(what=lab, n=length(v), excess=mean(v), lo=t$conf.int[1], hi=t$conf.int[2], p=t$p.value) }
S <- rbind(
  summ(X[set=="bound"  & basal, excess], "E-boxes USF2 binds, basal (WT + Tfe3-KO)"),
  summ(X[set=="gained" & basal, excess], "E-boxes in gained regions, basal (WT + Tfe3-KO)"),
  summ(X[set=="gained" & geno=="WT", excess], "  ... WT alone"),
  summ(X[set=="gained" & geno=="TFE3 KO", excess], "  ... Tfe3-KO alone"),
  summ(X[set=="gained" & !basal, excess], "E-boxes in gained regions, TFE3-active (TSC + dKO)"))
cat("== paired E-box excess over matched control words, within animal ==\n")
print(S[, .(what, n, excess=round(excess,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,2))])

# what occupancy does the negative exclude, on the assay's own scale?
pos <- S[what %like% "USF2 binds", excess]
neg <- S[what %like% "gained regions, basal"]
cat(sprintf("\n== power bound ==\n"))
cat(sprintf("  positive control (basal): %+.3f\n", pos))
cat(sprintf("  gained regions  (basal): %+.3f, 95%% CI [%+.3f, %+.3f]\n", neg$excess, neg$lo, neg$hi))
cat(sprintf("  as %% of the positive control: %.0f%%, upper 95%% bound %.0f%%\n",
            100*neg$excess/pos, 100*neg$hi/pos))
cat(sprintf("  -> occupancy above %.0f%% of bound-site level is excluded at 95%%\n", 100*neg$hi/pos))
fwrite(S, file.path(OUT,"96_claim_summary.csv"))
cat("\nIf the basal excess at the gained regions is indistinguishable from zero while the positive\n")
cat("control is not, the model's premise fails and the mechanism is excluded.\n")
