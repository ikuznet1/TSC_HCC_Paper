#!/usr/bin/env Rscript
# 76 — Panel I. The USF2-HDAC1 co-repressor is not at the regions that respond.
#
# THE CLAIM. A published model has TFE3 displacing a USF2-HDAC1 co-repressor on TSC loss, so that
# HDAC1 leaves and H3K27 acetylation rises (Kim et al., Nat Commun 2024;15:8334). That is a rival
# explanation for panels A-H. It requires two things at the regions that gain acetylation: HDAC1
# present in the basal state, and HDAC1 leaving when Tsc1 is deleted. Neither holds.
#
#   I1  HDAC1, THE EFFECTOR. Expressed relative to IgG in the same animal. That normalisation is
#       essential and is not the one an earlier version used: at these regions IgG density rises
#       1.37-fold in TSC LKO, because the regions become more accessible - this figure's own finding
#       - and HDAC1 rises by exactly the same 1.37-fold. Dividing HDAC1 by IgG at fixed sites and
#       comparing genotypes would convert that shared background into a fake eviction; expressing
#       each channel first as a within-library ratio (region set over matched regions) and only then
#       comparing HDAC1 to IgG in the same animal asks the right question: does the HDAC1 antibody
#       find more there than a non-specific one? At HDAC1's own peaks it does (1.31, 95% CI
#       1.10-1.53). At the gaining regions it does not (0.97, 95% CI 0.90-1.03), in any genotype, and
#       nothing changes with TSC loss (0.99). The interval excludes occupancy above ~10% of
#       own-peak level.
#   I2  USF2, THE TETHER. Paired E-box excess over CpG-matched control words within each animal, so
#       zero means an E-box behaves like a matched non-E-box word. USF2 is strongly detected at the
#       E-boxes it binds and is absent at the E-boxes inside the gaining regions. The CpG match is
#       load-bearing: against GC-only controls the basal excess at gaining regions is +0.122
#       (p = 0.014) and appears to support the model; against CpG-matched controls it is +0.052
#       (p = 0.34), because the gaining regions are CpG-island-shifted.
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(patchwork)
})
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
source(file.path(ROOT, "scripts", "_theme_S1.R"))
th <- s1_theme()
set.seed(20260810)                 # ANALYSIS_OK[seed]: jitter only
OUT <- file.path(ROOT, "data")
FIG <- file.path(ROOT, "figures")

## Shared scale: occupancy as a percentage of each factor's own positive control ---------------------
# The two factors are measured in different units - HDAC1 as a ratio to IgG with a null at 1, USF2 as
# a paired E-box excess with a null at 0 - so on their raw scales a reader cannot see that 0.97 and
# +0.02 mean the same thing. Both are put on one scale here: (observed - null) / (positive control -
# null), as a percentage. 100% means "as occupied as at that factor's own binding sites", which is
# exactly what the published model predicts for the genotypes in which TFE3 cannot act, and 0% means
# absent. The positive control is plotted as data rather than asserted, so the evidence that each
# antibody detects its factor stays visible; its points scatter around 100% by construction but the
# spread is real between-animal variation.
P104 <- fread(file.path(OUT,"104_panelI_grouped.csv"))
NULL0 <- c(HDAC1 = 1, USF2 = 0)
P104[, null0 := NULL0[factor]]
PC <- P104[set=="positive control", .(pc = mean(v)), by=factor]
P104 <- merge(P104, PC, by="factor")
P104[, pct := 100*(v - null0)/(pc - null0)]
P104[, factor := factor(factor, levels=c("HDAC1","USF2"))]
P104[, geno := factor(c("WT"="WT","TSC LKO"="TSC","TFE3 KO"="TFE3","dKO"="dKO")[geno],
                      levels=c("WT","TSC","TFE3","dKO"))]
FC <- c(HDAC1="#2C7BB6", USF2="#D7191C")

## One plot, both site classes treated identically ---------------------------------------------------
# The positive control is split by genotype for the same reason the responsive regions are. It is not
# only consistency: both factors decline modestly at their own binding sites in TSC LKO (HDAC1 0.86,
# USF2 0.80 of wild type, p = 0.09 and 0.08 at the n = 3 permutation floor), and pooling hides that.
# It also matters mechanically, because the percentage scale divides by a single pooled
# positive-control mean; if that denominator varied by genotype and were hidden, the responsive-region
# percentages would silently inherit the variation. Normalising per genotype instead would remove the
# genotype effect by construction, so the pooled denominator is kept and its variation is shown.
P104[, set := factor(fifelse(set=="positive control", "at their own binding sites",
                             "at H3K27ac-responsive regions"),
                     levels=c("at their own binding sites","at H3K27ac-responsive regions"))]

# Programmatic per-genotype two-sided one-sample t-tests vs. 0 (equivalent to v vs. null0; n = 3).
# Thresholds match the manuscript legend: * p < 0.05, ** p < 0.01, n.s. otherwise.
# Notably TSC LKO USF2 at own binding sites has p = 0.00768 -> "**" (same tier as dKO HDAC1 p = 0.00637).
STATS <- P104[, {
  tt <- t.test(pct, mu = 0)
  p  <- tt$p.value
  .(p = p,
    lab = fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "n.s.")),
    is_star = p < 0.05,
    ymax = max(pct))
}, by = .(set, geno, factor)]
STATS[, y  := fifelse(set == "at their own binding sites", -32, pmax(ymax + 18, 22))]
STATS[, hj := fifelse(set == "at their own binding sites", 0.5, 0.0)]
STATS[, vj := fifelse(is_star, 0.72, 0.35)]
STATS[, ff := fifelse(is_star, "bold", "plain")]
STATS[, sz := fifelse(is_star, 9/.pt, S1_GEOM)]

p1 <- ggplot(P104, aes(x=geno, y=pct, colour=factor)) +
  geom_hline(yintercept=0, linetype=2, linewidth=.28, colour="grey45") +
  stat_summary(aes(group=factor), fun=mean, geom="crossbar", width=.5, linewidth=.28,
               colour="grey40", position=position_dodge(width=.7)) +
  geom_point(position=position_dodge(width=.7), size=1.2) +
  geom_text(data=STATS,
            aes(x=geno, y=y, label=lab, group=factor, hjust=hj, vjust=vj, fontface=ff, size=sz),
            position=position_dodge(width=.7), angle=90,
            colour="black", inherit.aes=FALSE) +
  scale_size_identity() +
  facet_wrap(~set) +
  scale_colour_manual(values=FC, name=NULL) +
  scale_y_continuous(breaks=c(0,100,200)) +
  coord_cartesian(ylim=c(-60, 215)) +
  labs(x=NULL, y="% of own binding-site occupancy",
       title="Neither USF2 nor HDAC1 occupies responsive regions",
       subtitle="upper 95% bound there: 4% (HDAC1), 13% (USF2) of own-site level") +
  th + theme(legend.position="bottom", legend.key.height=unit(5,"pt"),
             plot.subtitle=element_text(size=S1_SMALL, colour="grey30", margin=margin(b=2)),
             axis.text.x=element_text(angle=40, hjust=1))

s1_save(p1, "S1I_usf2_hdac_axis.pdf", "I")
print(STATS[, .(set, geno, factor, p=signif(p, 4), lab)])
cat("\nDONE 76.\n")
