#!/usr/bin/env Rscript
# 47 — Final S1 panel set, rebuilt from scratch.
#
# WHY A REBUILD RATHER THAN MORE PATCHING. Three scripts had been writing overlapping panel letters
# (S1D, S1E and S1G each had two or more claimants), and the content was scientifically stale: every
# profile and heatmap still contained a "lost in Tsc1-KO" block that the spike-in analysis showed to
# be a compositional artefact. Regions in that block do not lose signal against an external
# reference (H3K27ac 1.17x, H3K4me3 0.93x); they simply gain less than the genome-wide average
# (1.92x and 1.39x), and TMM normalisation then scores them as losses. They are removed here.
#
# S1A is the statistic the figure should lead with: the density of the GAINED regions relative to
# regions with no evidence of change, computed WITHIN each sample. Every per-sample scalar - ploidy,
# nuclei counted, spike-in pipetted, library efficiency - multiplies numerator and denominator
# equally and cancels. It is the only quantity here immune to the ploidy confound, which matters
# because the global spike-anchored rise cannot be separated from a change in DNA per nucleus
# without DNA-content data.
#
# Both marks get the same panel types (profile and heatmap each) so they can be compared directly.
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(GenomicRanges)
})
# --- portable paths -------------------------------------------------------------------------------

# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
source(file.path(ROOT, "scripts", "_theme_S1.R"))
set.seed(20260809)                 # ANALYSIS_OK[seed]: even thinning of sorted rows
OUT  <- file.path(ROOT, "data")
FIG  <- file.path(ROOT, "figures")
FRAG <- Sys.getenv("CUTRUN_FRAG", "")
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- rep(c("WT","TSC","TFE3","dKO"), each=3)
GORD <- c("WT","TSC","TFE3","dKO"); GLAB <- S1_GLAB
PAL  <- c(WT="#4D4D4D", TSC="#D7191C", TFE3="#2C7BB6", dKO="#B07AA1")
FLANK <- 2000L; NBIN <- 40L; NROWS <- 500L
# compact sizing: the whole of Figure S1 must fit one page, so type is set explicitly small rather
# than left to scale down at assembly time (scaling panels makes their type inconsistent)
th <- s1_theme()
sv <- function(p,f,w,h){ ggsave(file.path(FIG,f),p,width=w,height=h,units="in",device=cairo_pdf)
                          cat("  wrote",f,"\n") }
RES <- readRDS(file.path(OUT,"33_res.rds"))
ffile <- function(mk,m) if (mk=="H3K4me3") file.path(FRAG,sprintf("%s-H3K4me3.frag.bed.gz",m)) else
                                            file.path(FRAG,sprintf("%ss%s.frag.bed.gz",mk,m))
loadfrag <- function(f){ x <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
  GRanges(x$chr, IRanges(x$start+1L,x$end)) }
lab_of <- function(mk) if (mk=="H3K27Ac") "H3K27ac" else mk

## ---------- S1A: gained:unchanged density ratio, both marks ------------------------------------
RATCACHE <- file.path(OUT, "47_gained_unchanged_ratio.csv")
rows <- list()
if (file.exists(RATCACHE)) {
  cat("  reusing cached gained:unchanged ratios\n")
} else {
if (!nzchar(FRAG) || !dir.exists(FRAG))
  stop("Cache data/47_gained_unchanged_ratio.csv is missing; set CUTRUN_FRAG to recompute from fragment BEDs.")
for (mk in c("H3K27Ac","H3K4me3")){
  k <- RES[[paste0(mk,"_TSC_WT")]]; tb <- k$tab
  gain <- tb$FDR < 0.1 & tb$logFC > 0
  unch <- tb$FDR > 0.5
  have <- sapply(MOUSE, function(m) file.exists(ffile(mk,m)))
  dens <- function(idx) sapply(MOUSE[have], function(m){
    g <- loadfrag(ffile(mk,m))
    sum(countOverlaps(k$gr[idx], g))/sum(as.numeric(width(k$gr[idx]))) })
  rows[[mk]] <- data.table(mark=lab_of(mk), mouse=MOUSE[have], geno=GENO[have],
                           ratio=dens(gain)/dens(unch))
}
}
if (length(rows)) {
  A <- rbindlist(rows)
  A[, geno := factor(geno, levels=GORD, labels=GLAB[GORD])]
  A[, mark := factor(mark, levels=c("H3K27ac","H3K4me3"))]
  fwrite(A, RATCACHE)
}
# S1A itself is drawn by 52_coherence_panel.R, which shades the contrast that defined the
# regions. This script only produces the CSV it reads.

## ---------- S1B-S1E: profile and heatmap per mark, GAINED regions only -------------------------
# Both marks are gathered BEFORE either is drawn, because the two heatmaps share one colour scale.
# Capping each at its own 99th percentile, as before, makes a given colour mean a different signal
# level in each panel, so the reader cannot compare them - which is exactly what a side-by-side
# layout invites them to do.
gather <- function(mk){
  k <- RES[[paste0(mk,"_TSC_WT")]]; tb <- k$tab
  gain <- which(tb$FDR < 0.1 & tb$logFC > 0)
  if (length(gain) < 40) { cat("too few gained for", mk, "\n"); return(NULL) }
  ord <- gain[order(-tb$logCPM[gain])]
  sel <- ord[round(seq(1, length(ord), length.out=min(NROWS, length(ord))))]
  # anchor each region on its own summit, from the mean of ALL libraries (genotype-neutral)
  wide <- resize(k$gr[sel], 2*FLANK + 2000L, fix="center")
  wbin <- unlist(tile(wide, n=NBIN + 20L))
  tot <- NULL
  for (m in MOUSE){ f <- ffile(mk,m); if (!file.exists(f)) next
    g <- loadfrag(f); v <- countOverlaps(wbin, g)/length(g)
    tot <- if (is.null(tot)) v else tot + v }
  Mw <- matrix(tot, nrow=length(wide), ncol=NBIN+20L, byrow=TRUE)
  anc <- start(wide) + round((max.col(Mw, ties.method="first") - 0.5) * (width(wide[1])/(NBIN+20L)))
  ctr <- trim(GRanges(seqnames(k$gr[sel]), IRanges(anc-FLANK, anc+FLANK-1L)))
  ctr <- ctr[width(ctr) == 2*FLANK]
  bins <- unlist(tile(ctr, n=NBIN))
  acc <- NULL
  for (j in seq_along(MOUSE)){ f <- ffile(mk,MOUSE[j]); if (!file.exists(f)) next
    g <- loadfrag(f); v <- countOverlaps(bins, g)/length(g)*1e6
    M <- matrix(v, nrow=length(ctr), ncol=NBIN, byrow=TRUE)
    acc <- rbind(acc, data.table(row=rep(seq_len(nrow(M)),NBIN), bin=rep(seq_len(NBIN),each=nrow(M)),
                                 v=as.vector(M), geno=GENO[j])) }
  D <- acc[, .(v=mean(v)), by=.(geno,row,bin)]
  D[, geno := factor(geno, levels=GORD, labels=GLAB[GORD])]
  cat(sprintf("[%s] %d gained regions displayed\n", lab_of(mk), length(ctr)))
  list(D=D, n=length(ctr))
}
DATCACHE <- file.path(OUT, "47_panel_matrices.rds")
if (file.exists(DATCACHE)) {
  DAT <- readRDS(DATCACHE)
  cat("  reusing cached panel matrices (delete 47_panel_matrices.rds to recompute)\n")
} else {
  if (!nzchar(FRAG) || !dir.exists(FRAG))
    stop("Cache data/47_panel_matrices.rds is missing; set CUTRUN_FRAG to recompute from fragment BEDs.")
  DAT <- list(H3K27Ac=gather("H3K27Ac"), H3K4me3=gather("H3K4me3"))
  saveRDS(DAT, DATCACHE)
}
CAP <- max(sapply(DAT, function(x) quantile(log1p(x$D$v), .99, na.rm=TRUE)))
cat(sprintf("shared colour cap (log1p FPM): %.2f\n", CAP))

draw <- function(mk, prof_file, heat_file, prof_panel, heat_panel){
  D <- DAT[[mk]]$D; n <- DAT[[mk]]$n
  P <- D[, .(v=mean(v)), by=.(geno,bin)]
  pp <- ggplot(P, aes(x=bin, y=v, colour=geno)) + geom_line(linewidth=.5) +
    scale_colour_manual(values=setNames(PAL[GORD], GLAB[GORD]), name=NULL) +
    scale_x_continuous(breaks=c(1,NBIN/2,NBIN), labels=c("-2kb","summit","+2kb")) +
    labs(x=NULL, y="mean FPM", title=lab_of(mk)) +
    th + theme(plot.margin=margin(2,3,2,4), legend.position="bottom",
               legend.key.width=unit(2.4,"mm"), legend.margin=margin(-5,0,0,0),
               legend.key.height=unit(1.8,"mm")) +
    guides(colour=guide_legend(ncol=2))
  s1_save(pp, prof_file, prof_panel)
  D[, vc := pmin(log1p(v), CAP)]
  ph <- ggplot(D, aes(x=bin, y=-row, fill=vc)) + geom_raster() + facet_wrap(~geno, nrow=1) +
    scale_fill_viridis_c(option="magma", direction=-1, name="log FPM",
                         limits=c(0, CAP)) +
    scale_x_continuous(breaks=NBIN/2, labels="summit", expand=c(0,0)) +
    scale_y_continuous(expand=c(0,0)) +
    labs(x=NULL, y=lab_of(mk), title=NULL) +
    th + theme(axis.text.y=element_blank(), axis.ticks.y=element_blank(),
               axis.title.y=element_text(face="bold", size=S1_TITLE),
               panel.spacing.x=unit(1.6,"mm"), plot.margin=margin(1,2,1,2),
               legend.key.width=unit(2.5,"mm"), legend.key.height=unit(3.4,"mm"))
  s1_save(ph, heat_file, heat_panel)
}
draw("H3K27Ac", "S1B_profile_h3k27ac.pdf", "S1D_heatmap_h3k27ac.pdf", "B", "D")
draw("H3K4me3", "S1C_profile_h3k4me3.pdf", "S1E_heatmap_h3k4me3.pdf", "C", "E")

## ---------- S1F: region counts, both marks -----------------------------------------------------
S <- fread(file.path(OUT,"33_differential_summary.csv"))
K <- S[target %in% c("H3K27Ac","H3K4me3")]
K[, mark := ifelse(target=="H3K27Ac","H3K27ac","H3K4me3")]
K[, contrast := factor(contrast, levels=c("TSC_vs_WT","dKO_vs_TSC","dKO_vs_TFE3"),
     labels=c("TSC LKO vs WT","dKO vs TSC LKO","dKO vs TFE3 KO"))]
mde <- 2^((qnorm(0.975)+qnorm(0.8))*0.278*sqrt(2/3))
K[, lb := format(up, big.mark=",")]
pF <- ggplot(K, aes(x=contrast, y=up, fill=contrast)) +
  geom_col(width=.6) + geom_text(aes(label=lb), vjust=-0.25, size=1.5, lineheight=.85) +
  facet_wrap(~mark, scales="free_y") +
  scale_fill_manual(values=c("#D7191C","#B07AA1","#BDBDBD"), guide="none") +
  scale_y_continuous(expand=expansion(mult=c(0,.35))) +
  labs(x=NULL, y="regions gaining\nthe mark (FDR<0.1)", title="Gains require TFE3") +
  th + theme(axis.text.x=element_text(angle=40, hjust=1))
s1_save(pF, "S1F_regions_by_contrast.pdf", "F")
cat("\nDONE 47.\n")
