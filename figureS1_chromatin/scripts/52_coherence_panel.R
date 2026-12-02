#!/usr/bin/env Rscript
# 52 — Panel S1A: within-sample gained:unchanged signal ratio across genotypes.
#
# The gained regions were defined by the TSC LKO versus WT comparison (shaded), so TSC LKO
# exceeding WT is guaranteed by selection. TFE3 KO and dKO are out-of-sample tests showing
# that dKO reverts the TSC-driven redistribution (74% for H3K27ac, 68% for H3K4me3).
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(patchwork)
})
# --- portable paths -------------------------------------------------------------------------------

# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
source(file.path(ROOT, "scripts", "_theme_S1.R"))
set.seed(20260809)                 # ANALYSIS_OK[seed]: no stochastic step in plotting
OUT <- file.path(ROOT, "data")
FIG <- file.path(ROOT, "figures")
GORD <- c("WT","TSC","TFE3","dKO"); GLAB <- S1_GLAB
PAL  <- setNames(c("#4D4D4D","#D7191C","#2C7BB6","#B07AA1"), GLAB[GORD])
th <- s1_theme()
sv <- function(p,f,w,h){ ggsave(file.path(FIG,f),p,width=w,height=h,units="in",device=cairo_pdf)
                          cat("  wrote",f,"\n") }

## ---------- S1A -------------------------------------------------------------------------------
A <- fread(file.path(OUT,"47_gained_unchanged_ratio.csv"))
A[, geno := factor(geno, levels=GLAB[GORD])]
A[, mark := factor(mark, levels=c("H3K27ac","H3K4me3"))]
m <- A[, .(mu=mean(ratio)), by=.(mark,geno)]
revt <- m[, {
  w <- mu[geno=="WT"]; t <- mu[geno=="TSC LKO"]; d <- mu[geno=="dKO"]
  .(lab=sprintf("dKO reverts %.0f%%", 100*(t-d)/(t-w)))}, by=mark]
revt <- merge(revt, A[, .(y=min(ratio) - (max(ratio)-min(ratio))*0.06), by=mark], by="mark")
# the two genotypes that defined the regions are shaded; the two that did not are the test
DEF <- data.table(mark=factor(c("H3K27ac","H3K4me3"), levels=c("H3K27ac","H3K4me3")))
pA <- ggplot(A, aes(x=geno, y=ratio, colour=geno)) +
  geom_rect(data=DEF, aes(xmin=0.45, xmax=2.5, ymin=-Inf, ymax=Inf), inherit.aes=FALSE,
            fill="grey92") +
  stat_summary(fun=mean, geom="crossbar", width=.55, linewidth=.3, colour="grey30") +
  geom_jitter(width=.12, size=.8) +
  geom_text(data=revt, aes(x=2.5, y=y, label=lab), inherit.aes=FALSE, size=S1_GEOM, vjust=1) +
  facet_wrap(~mark, scales="free_y") +
  scale_colour_manual(values=PAL, guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0.16,0.06))) +
  labs(x=NULL, y="signal at gained regions /\nsignal at unchanged regions",
       title="Redistribution reverses without TFE3") +
  th + theme(strip.text=element_text(), axis.text.x=element_text(angle=25, hjust=1),
             plot.subtitle=element_text(colour="grey30"))
s1_save(pA, "S1A_gained_unchanged_ratio.pdf", "A")
print(dcast(m, mark ~ geno, value.var="mu"))
print(revt)
cat("\nDONE 52.\n")
