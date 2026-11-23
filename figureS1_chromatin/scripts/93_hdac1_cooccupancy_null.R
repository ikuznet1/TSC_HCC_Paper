#!/usr/bin/env Rscript
# 93 — Is HDAC1's enrichment at USF2's E-boxes real co-occupancy, or just "peaks are peaks"?
#
# THE CLAIM UNDER TEST. HDAC1 gives 1.36-fold at E-boxes inside USF2 peaks against E-boxes in the
# matched unchanged regions (p = 7e-05), which was read as the USF2-HDAC1 co-occupancy the published
# model describes.
#
# WHY IT NEEDS A NULL. USF2 peaks are, by construction, regions of high signal and high
# accessibility - that is what being called a peak means. Any channel should read higher inside them
# than in matched regions, whether or not the factor is recruited there. Exactly this problem was
# just found for the gained-vs-matched contrast, where all four control words sat at 1.05-1.12 rather
# than at 1.0, so the empirical null was not unity. The same test has to be applied here.
#
# THE TEST. Run the identical bound-vs-matched contrast on the GC- and CpG-matched control words. If
# HDAC1 reads ~1.36 at control words inside USF2 peaks too, the enrichment is a property of the peak
# regions and not of the E-box, and the co-occupancy claim must be withdrawn. USF2 itself is included
# as the positive reference: it should beat its own control words by a wide margin, since it binds
# the E-box directly.
suppressPackageStartupMessages({library(data.table)})
set.seed(20260810)                 # ANALYSIS_OK[seed]: no sampling; set for reproducibility
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
D <- fread(file.path(OUT,"91_motif_densities.csv"))
WORDS <- c(Ebox="CACGTG", ctrl1="CTGCAG", ctrl2="GTGCAC")

contrast <- function(tgt, word, set="bound"){
  num <- paste0(word,"_",set); den <- paste0(word,"_matched")
  if (!all(c(num,den) %in% names(D))) return(NULL)
  x <- D[target==tgt]; i <- D[target=="IGG"]
  iN <- setNames(i[[num]], as.character(i$mouse)); iD <- setNames(i[[den]], as.character(i$mouse))
  m <- as.character(x$mouse); r <- (x[[num]]/x[[den]])/(iN[m]/iD[m])
  ci <- t.test(r)$conf.int
  data.table(target=tgt, set=set, class=word, word=WORDS[[word]],
             v=mean(r), lo=ci[1], hi=ci[2], p=t.test(log(r))$p.value) }

R <- rbindlist(lapply(c("bound","gained"), function(st)
       rbindlist(lapply(c("USF2","HDAC1"), function(t)
         rbindlist(lapply(names(WORDS), function(w) contrast(t,w,st)))))))
cat("== bound-vs-matched contrast, by word (the E-box row is the claim; the others are the null) ==\n")
print(R[, .(target, set, word, v=round(v,3), lo=round(lo,3), hi=round(hi,3), p=signif(p,2))])

cat("\n== does the E-box beat its own empirical null? ==\n")
for (st in c("bound","gained")) for (t in c("USF2","HDAC1")){
  e <- R[target==t & set==st & class=="Ebox"]; n <- R[target==t & set==st & class!="Ebox"]
  cat(sprintf("  %-6s %-6s E-box %.3f [%.3f, %.3f]   null %s  ->  %s\n", t, st, e$v, e$lo, e$hi,
              paste(sprintf("%.3f", n$v), collapse=", "),
              if (e$lo > max(n$v)) "CLEARS" else "does NOT clear")) }
# the null each point must be read against, for the figure
NULLS <- R[class!="Ebox", .(null_lo=min(v), null_hi=max(v)), by=.(target,set)]
fwrite(NULLS, file.path(OUT,"93_nulls.csv")); cat("\nper-point empirical nulls:\n"); print(NULLS)
fwrite(R, file.path(OUT,"93_bound_contrast_by_word.csv"))
cat("\nControl-word site counts inside USF2 peaks are small (180 and 50 against 500 E-boxes), so the\n")
cat("null is estimated less precisely than the claim it is testing; the comparison is of point\n")
cat("estimates against the E-box confidence interval.\n")
