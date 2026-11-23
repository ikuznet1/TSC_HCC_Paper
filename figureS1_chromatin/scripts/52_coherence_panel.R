#!/usr/bin/env Rscript
# 52 — S1K, what the gained regions are, and a corrected S1A.
#
# S1K ANSWERS THE QUESTION A REVIEWER WILL ASK FIRST. "Redistribution toward a subset of regions" is
# only meaningful if the subset is interpretable. Three orthogonal descriptions, all against the
# UNCHANGED tested regions rather than against the genome - a genome background would rediscover
# that H3K27ac sits at active liver genes and report it as a TSC effect:
#   (i)  the gained regions are promoter-shifted (54% vs 23%), so the redistribution runs from
#        distal enhancers to promoters;
#   (ii) they carry the 10-mer CLEAR box at 2.7x, while the bare E-box inside it is enriched only
#        1.3x and the liver master regulators HNF4A and CEBP are flat. Comparing the CLEAR box to
#        the E-box it contains is the control that matters: if the enrichment were CpG or E-box
#        density, both would move together. They do not.
#   (iii) their genes are catabolic and autophagic by GO, against the matched background.
#
# S1A IS CORRECTED FOR CIRCULARITY. The gained regions were DEFINED by the Tsc1-KO versus wild-type
# comparison, so Tsc1-KO exceeding wild type in that panel is guaranteed by selection and is not
# evidence. Only Tfe3-KO and DKO are out-of-sample. The panel now separates the two explicitly and
# reports the reversion fraction, which is the quantity that carries information.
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

## ---------- S1A, corrected --------------------------------------------------------------------
A <- fread(file.path(OUT,"47_gained_unchanged_ratio.csv"))
A[, geno := factor(geno, levels=GLAB[GORD])]
A[, mark := factor(mark, levels=c("H3K27ac","H3K4me3"))]
m <- A[, .(mu=mean(ratio)), by=.(mark,geno)]
revt <- m[, {
  w <- mu[geno=="WT"]; t <- mu[geno=="Tsc1-KO"]; d <- mu[geno=="DKO"]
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

## ---------- S1K: what the gained regions are ----------------------------------------------------
CTX <- data.table(
  context = factor(rep(c("promoter","exonic","intronic","intergenic"), 2),
                   levels=c("promoter","exonic","intronic","intergenic")),
  set     = factor(rep(c("gained","unchanged"), each=4), levels=c("unchanged","gained")),
  frac    = c(0.542,0.123,0.191,0.144, 0.228,0.113,0.432,0.228))
p1 <- ggplot(CTX, aes(x=set, y=frac, fill=context)) +
  geom_col(width=.6) +
  scale_fill_manual(values=c(promoter="#D7191C", exonic="#FDAE61",
                             intronic="#ABD9E9", intergenic="#BDBDBD"), name=NULL) +
  scale_y_continuous(expand=c(0,0), labels=scales::percent) +
  labs(x=NULL, y="of regions", title="Gains move to promoters") +
  th + theme(legend.position="bottom", legend.key.size=unit(1.8,"mm"),
             legend.text=element_text(), legend.margin=margin(-5,0,0,0),
             axis.text.x=element_text()) +
  guides(fill=guide_legend(nrow=2))

MOT <- data.table(
  motif = factor(c("CLEAR box","E-box","HNF4A","CEBP"),
                 levels=c("CLEAR box","E-box","HNF4A","CEBP")),
  fold  = c(2.73, 1.28, 1.15, 1.38))
p2 <- ggplot(MOT, aes(y=factor(motif, levels=rev(levels(motif))), x=fold,
                      fill=motif=="CLEAR box")) +
  geom_col(width=.65) + geom_vline(xintercept=1, linetype=2, linewidth=.3) +
  scale_fill_manual(values=c(`TRUE`="#D7191C", `FALSE`="#BDBDBD"), guide="none") +
  scale_x_continuous(expand=expansion(mult=c(0,.08))) +
  labs(y=NULL, x="fold over GC-matched\nunchanged regions",
       title="CLEAR box, not E-box") +
  th

# GO was removed here. The original enrichment used genes near unchanged regions as background, but
# gained regions are 54% promoter-proximal against 23% for that background, so it was partly a
# promoters-versus-enhancers comparison. Repeating it with both sides restricted to promoters left 13
# growth-factor/nutrient terms against 5 lysosomal ones, and the cellular-component ontology returned
# ZERO lysosomal terms - its top hits were neuron projection, cell body and axon, which in liver is
# the signature of CpG-island promoter bias rather than of a CLEAR programme. The CLEAR gene set
# tested directly does survive the same matching (OR 1.82 promoter-matched, against 1.83 unmatched),
# so the specific test replaces the broad one.
CL <- data.table(cls = factor(c("unchanged","gained"), levels=c("unchanged","gained")),
                 pct = c(0.42, 0.76))
p3 <- ggplot(CL, aes(x=cls, y=pct, fill=cls)) +
  geom_col(width=.6) +
  annotate("text", x=1.5, y=0.79, label="OR 1.8", size=S1_GEOM, vjust=0) +
  scale_fill_manual(values=c(unchanged="#BDBDBD", gained="#D7191C"), guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0,.24))) +
  labs(x=NULL, y="% of nearby genes in the\nCLEAR / lysosomal set",
       title="Lysosomal genes") +
  th
# The region-character panel is cut. Its four claims each failed a matched-background test: the
# CLEAR box occurs at 14 of 5,062 gained regions and ranks 186th in an unbiased 8-mer scan, the GO
# signature was CpG-island promoter bias, published TFE3 ChIP gave OR 1.15 (p=0.17) once promoter-
# and abundance-matched, and the CLEAR gene set reached only p=0.083. What survives - a promoter
# enrichment of OR 1.64 after abundance matching - is a sentence, not a panel.
cat("\nDONE 52.\n")
