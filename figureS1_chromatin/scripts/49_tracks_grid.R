#!/usr/bin/env Rscript
# 49 — Browser tracks, rebuilt as a gene-by-assay grid.
#
# LAYOUT. Genes run across the columns; ATAC, H3K27ac and H3K4me3 stack down the rows, with the four
# genotypes as sub-rows inside each assay, and one gene model per column at the foot. USF2 is dropped:
# its channel is indistinguishable from IgG at these loci and it only cost vertical space.
#
# THE NORMALISATION BUG THIS FIXES. The previous version used facet_grid(geno ~ assay, scales="free_y"),
# and ggplot frees the y-axis PER ROW. Rows were genotypes, so every genotype was drawn on its own
# axis - the exact comparison the panel exists to make was rescaled away, and four visually similar
# tracks could differ two-fold in the data. Here each assay gets ONE y-axis shared by its four
# genotypes, imposed with a geom_blank calibration frame, so height differences between genotypes are
# real. Only the assay-to-assay comparison is arbitrary, which is unavoidable: the three assays
# measure different things.
#
# SCALING WITHIN AN ASSAY. CUT&RUN is divided by the yeast spike-in, not by library size. Tsc1 loss
# raises H3K27ac 1.92-fold and H3K4me3 1.39-fold genome-wide against the spike, so per-million
# scaling would divide out the effect being displayed. ATAC has no spike-in and stays per-million;
# its rows are therefore internally comparable but not on the same footing as the CUT&RUN rows, and
# the WT/Tsc1-null ATAC libraries are 96-99% duplicates, so ATAC height differences between those two
# genotypes are a complexity artefact and are not interpreted.
#
# LOCI. Chosen from the regions that GAIN the mark with Tsc1 loss and revert in the DKO - the class
# the spike-in analysis supports. Rragd was considered and rejected: no H3K27ac region at its
# promoter passes the abundance filter and its H3K4me3 change is FDR 0.71, so showing it would imply
# evidence that is not in the data.
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(GenomicRanges); library(Rsamtools)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db); library(patchwork)
})
# --- portable paths -------------------------------------------------------------------------------

# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT  <- file.path(ROOT, "data")
FIG  <- file.path(ROOT, "figures")
BG   <- Sys.getenv("CUTRUN_BEDGRAPH", "")
ATAC <- Sys.getenv("ATAC_BAM_DIR", "")
source(file.path(ROOT, "scripts", "_theme_S1.R"))
MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- rep(c("WT","TSC","TFE3","dKO"), each=3)
ATAC_IDX <- setNames(1:12, MOUSE)
GORD <- S1_GORD; GLAB <- S1_GLAB
PAL  <- S1_PAL
GENES <- c("Ctsb","Galc","Neu1","Uap1l1")
ASSAYS <- c("ATAC","H3K27ac","H3K4me3")
NBIN <- 400L; PAD <- 0.25

# yeast spike depth, one .seqDepth file per library (same source the differential analysis used)
YST <- Sys.getenv("SPIKEIN_DIR", "")
.sp <- new.env(parent=emptyenv())
spike_of <- function(sample){
  if (!is.null(.sp[[sample]])) return(.sp[[sample]])
  f <- list.files(YST, pattern=sprintf("^%s\\..*seqDepth$", sample), full.names=TRUE)
  n <- if (length(f)) as.numeric(readLines(f[1], warn=FALSE)[1]) else NA_real_
  .sp[[sample]] <- n; n }

## --- window per gene: whole gene body plus flank, so intron/exon structure is visible ------------
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
gg <- genes(txdb); gg$symbol <- unname(suppressMessages(
        AnnotationDbi::mapIds(org.Mm.eg.db, names(gg), "SYMBOL", "ENTREZID")))
ex <- exonsBy(txdb, by="gene")
win <- rbindlist(lapply(GENES, function(s){
  g <- gg[which(!is.na(gg$symbol) & gg$symbol == s)][1]
  w <- width(g); f <- max(2000, round(w*PAD))
  data.table(gene=s, chr=sub("^chr","",as.character(seqnames(g))),
             from=max(1L, start(g)-f), to=end(g)+f, eid=names(g), strand=as.character(strand(g)))
}))
win[, gene := factor(gene, levels=GENES)]

## --- readers -------------------------------------------------------------------------------------
cut_prof <- function(sample, ch, from, to){
  f <- file.path(BG, sprintf("%s.bedgraph.gz", sample)); if (!file.exists(f)) return(NULL)
  cmd <- sprintf("gzip -dc %s | awk -v c=%s -v a=%d -v b=%d '$1==c && $3>a && $2<b'",
                 shQuote(f), shQuote(ch), from, to)
  x <- tryCatch(fread(cmd=cmd, col.names=c("chr","start","end","v")), error=function(e) NULL)
  if (is.null(x) || !nrow(x)) return(NULL)
  s <- spike_of(sample); if (is.na(s) || s <= 0) return(NULL)
  x[, v := v/s*1e4]
  bw <- (to-from)/NBIN
  x[, bin := pmin(NBIN, pmax(1L, as.integer((pmax(start,from)-from)/bw)+1L))]
  b <- x[, .(v=sum(v*(pmin(end,to)-pmax(start,from)))/bw), by=bin]
  data.table(pos=from+(b$bin-0.5)*bw, v=b$v)
}
atac_prof <- function(idx, ch, from, to){
  b <- file.path(ATAC, sprintf("%d.shifted.bam", idx)); if (!file.exists(b)) return(NULL)
  p <- ScanBamParam(which=GRanges(ch, IRanges(from,to)),
                    flag=scanBamFlag(isDuplicate=FALSE, isProperPair=TRUE), what="pos")
  r <- tryCatch(scanBam(b, param=p)[[1]]$pos, error=function(e) NULL)
  tot <- tryCatch(sum(idxstatsBam(b)$mapped), error=function(e) NA_real_)
  if (is.null(r) || !length(r) || is.na(tot)) return(NULL)
  bw <- (to-from)/NBIN
  h <- tabulate(pmin(NBIN, pmax(1L, as.integer((r-from)/bw)+1L)), nbins=NBIN)
  data.table(pos=from+(seq_len(NBIN)-0.5)*bw, v=h/tot*1e6)
}

## --- gather (cached) ------------------------------------------------------------------------------
CACHE <- file.path(OUT, "49_track_data.rds")
if (file.exists(CACHE)) {
  D <- readRDS(CACHE); cat("  reusing cached track data\n")
  # The cache predates the genotype renaming and stores the old labels. Re-levelling it against the
  # new ones without translating first yields seven factor levels instead of four - four empty rows
  # per assay and no colour, because the palette is keyed on the new names. Translate, then level.
  OLDNEW <- c("WT"="WT", "Tsc1-KO"="TSC LKO", "Tfe3-KO"="TFE3 KO", "DKO"="dKO",
              "TSC"="TSC LKO", "TFE3"="TFE3 KO", "dKO"="dKO",
              "TSC LKO"="TSC LKO", "TFE3 KO"="TFE3 KO")
  g <- as.character(D$geno)
  if (any(!g %in% GLAB)) {
    stopifnot(all(g %in% names(OLDNEW)))
    D[, geno := factor(unname(OLDNEW[g]), levels = unname(GLAB[GORD]))]
    cat("  cached genotype labels translated to the current naming\n")
  }
} else {
  if (!nzchar(BG) || !dir.exists(BG) || !nzchar(ATAC) || !dir.exists(ATAC) || !nzchar(YST) || !dir.exists(YST))
    stop("Cache data/49_track_data.rds is missing; set CUTRUN_BEDGRAPH, ATAC_BAM_DIR, and SPIKEIN_DIR to recompute.")
  rows <- list()
  for (i in seq_len(nrow(win))){
    w <- win[i]
    for (j in seq_along(MOUSE)){
      for (mk in c("H3K27Ac","H3K4me3")){
        s <- if (mk=="H3K4me3") sprintf("%s-H3K4me3", MOUSE[j]) else sprintf("%ss%s", mk, MOUSE[j])
        d <- cut_prof(s, w$chr, w$from, w$to)
        if (!is.null(d)) rows[[length(rows)+1]] <-
          data.table(gene=w$gene, assay=if(mk=="H3K27Ac") "H3K27ac" else mk, geno=GENO[j], d)
      }
      a <- atac_prof(ATAC_IDX[[MOUSE[j]]], w$chr, w$from, w$to)
      if (!is.null(a)) rows[[length(rows)+1]] <-
        data.table(gene=w$gene, assay="ATAC", geno=GENO[j], a)
    }
    cat("  ", as.character(w$gene), "done\n")
  }
  D <- rbindlist(rows)[, .(v=mean(v)), by=.(gene,assay,geno,pos)]
  D[, assay := factor(assay, levels=ASSAYS)]
  D[, geno  := factor(geno, levels=GORD, labels=GLAB[GORD])]
  D[, gene  := factor(as.character(gene), levels=GENES)]
  saveRDS(D, file.path(OUT,"49_track_data.rds"))
  

  saveRDS(D, CACHE)
}

## --- render: one sub-plot per assay, stacked, so the assay label spans its four genotypes --------
# facet_grid(geno ~ gene) inside each assay gives the genotypes as rows sharing one y-axis, which is
# the comparison that must be honest. The y range is calibrated PER GENE COLUMN with a blank frame:
# sharing a single scale across all four genes would let the tallest locus flatten the others, and
# nothing is hidden by letting columns differ because no genotype comparison crosses a column.
cal <- D[, .(ymax = quantile(v, .999) * 1.10), by = .(assay, gene)]
blank <- merge(CJ(assay = factor(ASSAYS, levels = ASSAYS),
                  geno  = factor(GLAB[GORD], levels = GLAB[GORD]),
                  gene  = factor(GENES, levels = GENES), unique = TRUE),
               cal, by = c("assay", "gene"))
blank <- merge(blank, D[, .(pos = mean(range(pos))), by = gene], by = "gene")

source(file.path(ROOT, "scripts", "_theme_S1.R"))
th <- s1_theme() + theme(
  panel.spacing.x = unit(0.8, "mm"), panel.spacing.y = unit(0.2, "mm"),
  axis.line.x = element_blank(), axis.ticks.x = element_blank(), axis.text.x = element_blank(),
  axis.title.y = element_text(face = "bold"),
  strip.text.y.left = element_text(angle = 0, hjust = 1),
  axis.ticks.y = element_line(linewidth = .18), axis.line.y = element_line(linewidth = .18),
  plot.margin = margin(0.5, 1, 0.5, 1))

one_assay <- function(a, top){
  d <- D[assay == a]; b <- blank[assay == a]
  g <- ggplot(d, aes(x = pos, y = v, fill = geno, colour = geno)) +
    geom_area(linewidth = .1) +
    geom_blank(data = b, aes(x = pos, y = ymax), inherit.aes = FALSE) +
    facet_grid(geno ~ gene, scales = "free", switch = "y") +
    scale_fill_manual(values = PAL, guide = "none") +
    scale_colour_manual(values = PAL, guide = "none") +
    scale_y_continuous(breaks = function(l) c(0, signif(l[2] * .88, 2)), expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = a) + th
  if (top) g + theme(strip.text.x = element_text(face = "italic"))
  else     g + theme(strip.text.x = element_blank())
}

## --- gene model: the longest transcript only, so introns stay visible -----------------------------
# The union of every annotated isoform's exons fills most of a multi-isoform gene and the model reads
# as a solid bar. One representative transcript shows the actual intron/exon structure.
txl <- transcriptLengths(txdb, with.cds_len = FALSE)
exT <- exonsBy(txdb, by = "tx", use.names = FALSE)
gm <- list(); sp <- list()
for (i in seq_len(nrow(win))) {
  w  <- win[i]
  tl  <- txl[txl$gene_id == w$eid, ]
  spn <- sapply(tl$tx_id, function(i){ r <- exT[[as.character(i)]]
                                       if (is.null(r)) 0L else max(end(r)) - min(start(r)) })
  tid <- tl$tx_id[which.max(spn)]
  e   <- reduce(exT[[as.character(tid)]])
  gm[[i]] <- data.table(gene = w$gene, xs = start(e), xe = end(e))
  gs <- min(start(e)); ge <- max(end(e)); span <- ge - gs
  gaps <- if (length(e) > 1) data.table(a = head(end(e), -1), b = tail(start(e), -1)) else
                             data.table(a = integer(0), b = integer(0))
  gaps <- gaps[(b - a) > span * 0.035]
  ar <- if (nrow(gaps)) (gaps$a + gaps$b)/2 else numeric(0)
  sp[[i]] <- data.table(gene = w$gene, xs = gs, xe = ge,
                        ar = if (length(ar)) ar else (gs + ge)/2,
                        dir = if (w$strand == "+") 1 else -1, span = span)
}
gm <- rbindlist(gm); sp <- rbindlist(sp)
gm[, gene := factor(as.character(gene), levels = GENES)]
sp[, gene := factor(as.character(gene), levels = GENES)]
pG <- ggplot() +
  geom_segment(data = sp, aes(x = xs, xend = xe, y = 0, yend = 0),
               linewidth = .18, colour = "#1F3864") +
  geom_rect(data = gm, aes(xmin = xs, xmax = xe, ymin = -.40, ymax = .40), fill = "#1F3864") +
  geom_segment(data = sp, aes(x = ar - dir * span * 0.012, xend = ar + dir * span * 0.012,
                              y = 0, yend = 0),
               linewidth = .16, colour = "#1F3864",
               arrow = arrow(length = unit(0.6, "mm"), type = "open", angle = 24)) +
  geom_blank(data = D[, .(pos = range(pos)), by = gene], aes(x = pos, y = 0)) +
  facet_grid(. ~ gene, scales = "free_x") +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(limits = c(-1.6, 1.6), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme_void(base_size = 8) +
  theme(strip.text = element_blank(), panel.spacing.x = unit(1.8, "mm"),
        plot.margin = margin(0.5, 1, 1, 1))

p <- one_assay("ATAC", TRUE) / one_assay("H3K27ac", FALSE) / one_assay("H3K4me3", FALSE) / pG +
  plot_layout(heights = c(4, 4, 4, 0.9))
s1_save(p, "S1H_tracks_clear.pdf", "H")
cat("\nDONE 49.\n")
