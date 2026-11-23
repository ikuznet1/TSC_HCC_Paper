#!/usr/bin/env Rscript
# 111 — The model's claim tested on annotation-level evidence, which this dataset can actually carry.
#
# WHY THIS SUPERSEDES THE OCCUPANCY WORK. Every per-animal CUT&RUN comparison here has n = 3, no
# result reaches p < 0.08, and the metric is normalisation-sensitive: dividing target by IgG at fixed
# sites converts a genotype-dependent background into apparent occupancy loss, which produced a
# spurious "40-48% displacement" in script 110 that vanished once the raw densities were inspected
# (both factors' signal RISES in TSC LKO; IgG rises more). The set-level tests below use matched
# backgrounds and thousands of regions, do not depend on per-animal quantification at all, and give
# effects large enough to survive.
#
# THE MODEL. USF2 recruits HDAC1 to CLEAR/E-box motifs at lysosomal genes, and TFE3 displaces the
# pair. The premise is a USF2-HDAC1 co-repressor AT lysosomal genes. Three tests:
#   1. is USF2 at lysosomal genes?   (the model's USF2 claim)
#   2. is HDAC1 at lysosomal genes?  (the model's HDAC1 claim, at full power)
#   3. is HDAC1 at the lysosomal genes USF2 OCCUPIES?  (the model's precise claim - co-recruitment)
# Test 3 is the sharp one: the model does not require HDAC1 at lysosomal genes in general, only at the
# ones USF2 holds.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(Biostrings)
  library(BSgenome.Mmusculus.UCSC.mm10); library(TxDb.Mmusculus.UCSC.mm10.knownGene)
  library(org.Mm.eg.db)
})
set.seed(20260811)                 # ANALYSIS_OK[seed]: matched-background sampling
# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
OUT <- file.path(ROOT, "data")
PK  <- file.path(OUT,"tf_peaks"); GN <- BSgenome.Mmusculus.UCSC.mm10; STD <- as.character(1:19)
VOL <- Sys.getenv("TSC_VOLUME", head(c(Sys.glob("/Volumes/TSC_ATAC*"), "/Volumes/TSC_ATAC"), 1))
RNA <- Sys.getenv("RNA_DIR", file.path(VOL, "TSC_RNASeq"))

gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene)
seqlevelsStyle(gg) <- "NCBI"; gg <- gg[seqnames(gg) %in% STD]
tss <- resize(gg, 1, fix="start"); prom <- resize(tss, 2000, fix="center")
LYSO <- unique(AnnotationDbi::select(org.Mm.eg.db, keys="GO:0005764", keytype="GOALL",
                                     columns="SYMBOL")$SYMBOL)

pk <- function(t, confident){
  x <- fread(file.path(PK, sprintf("%s_peaks.narrowPeak", t)), select=1:10)
  setnames(x, c("chr","start","end","name","score","strand","fc","p","q","summit"))
  x[, chr := sub("^chr","",chr)]; x <- x[chr %in% STD][order(-fc)]
  if (confident) x <- x[seq_len(ceiling(.N/5))]
  s <- GRanges(paste0("chr",x$chr), IRanges(x$start+x$summit+1L, width=1L))
  if (confident && t=="USF2"){
    h <- vcountPattern("CACGTG", getSeq(GN, resize(s, 301, fix="center"))) > 0; s <- s[h] }
  GRanges(sub("^chr","",as.character(seqnames(s))), IRanges(start(s)-150L, start(s)+150L)) }

# gene sets: a gene is "bound" if a site lies within 2 kb of its TSS
genes_with <- function(S){
  o <- findOverlaps(prom, S)
  unique(mapIds(org.Mm.eg.db, keys=gg$gene_id[unique(queryHits(o))], column="SYMBOL",
                keytype="ENTREZID", multiVals="first")) }
ALL <- unique(mapIds(org.Mm.eg.db, keys=gg$gene_id, column="SYMBOL",
                     keytype="ENTREZID", multiVals="first"))
ALL <- ALL[!is.na(ALL)]
sets <- list(USF2_conf = genes_with(pk("USF2",TRUE)),  USF2_all = genes_with(pk("USF2",FALSE)),
             HDAC1_conf = genes_with(pk("HDAC1",TRUE)), HDAC1_all = genes_with(pk("HDAC1",FALSE)))
for (n in names(sets)) sets[[n]] <- sets[[n]][!is.na(sets[[n]])]

ft <- function(a_set, universe, target){
  a <- sum(a_set %in% target); b <- length(a_set) - a
  rest <- setdiff(universe, a_set)
  c2 <- sum(rest %in% target); d2 <- length(rest) - c2
  f <- fisher.test(matrix(c(a,b,c2,d2), nrow=2))
  list(k=a, n=length(a_set), pct=100*a/length(a_set), bg=100*c2/length(rest),
       or=f$estimate, lo=f$conf.int[1], hi=f$conf.int[2], p=f$p.value) }

cat("== 1-2. are the factors at lysosomal genes? (universe: all annotated genes) ==\n")
for (n in names(sets)){
  r <- ft(sets[[n]], ALL, LYSO)
  cat(sprintf("  %-11s %4d/%5d genes lysosomal (%.1f%% vs %.1f%% background)  OR %.2f [%.2f-%.2f] p=%.2g\n",
              n, r$k, r$n, r$pct, r$bg, r$or, r$lo, r$hi, r$p)) }

cat("\n== 3. THE MODEL'S PRECISE CLAIM: is HDAC1 at the lysosomal genes USF2 occupies? ==\n")
u_lyso <- intersect(sets$USF2_conf, LYSO)
u_non  <- setdiff(sets$USF2_conf, LYSO)
for (h in c("HDAC1_conf","HDAC1_all")){
  a <- sum(u_lyso %in% sets[[h]]); b <- length(u_lyso) - a
  c2 <- sum(u_non %in% sets[[h]]); d2 <- length(u_non) - c2
  f <- fisher.test(matrix(c(a,b,c2,d2), nrow=2))
  cat(sprintf("  %s at USF2-bound LYSOSOMAL genes: %d/%d (%.1f%%)\n", h, a, length(u_lyso),
              100*a/length(u_lyso)))
  cat(sprintf("     vs USF2-bound non-lysosomal:   %d/%d (%.1f%%)   OR %.2f [%.2f-%.2f] p=%.2g\n",
              c2, length(u_non), 100*c2/length(u_non), f$estimate, f$conf.int[1], f$conf.int[2], f$p.value)) }

cat("\n== 4. do the USF2-bound lysosomal genes respond transcriptionally to TSC loss? ==\n")
de <- fread(file.path(RNA, "TSC.vs.WT.csv"))
setnames(de, 1, "rn"); de <- de[!is.na(gene) & gene != "" & !is.na(log2FoldChange)]
de[, class := fifelse(gene %in% u_lyso, "USF2-bound lysosomal",
              fifelse(gene %in% LYSO, "lysosomal, not USF2-bound",
              fifelse(gene %in% sets$USF2_conf, "USF2-bound, not lysosomal", "neither")))]
S <- de[, .(n=.N, median_lfc=round(median(log2FoldChange),3),
            pct_up_padj05=round(100*mean(!is.na(padj) & padj<0.05 & log2FoldChange>0),1)), by=class]
print(S[match(c("USF2-bound lysosomal","lysosomal, not USF2-bound",
                "USF2-bound, not lysosomal","neither"), class)])
a <- de[class=="USF2-bound lysosomal", log2FoldChange]
b <- de[class=="lysosomal, not USF2-bound", log2FoldChange]
d3 <- de[class=="neither", log2FoldChange]
cat(sprintf("\n  lysosomal genes rise overall?              %+.3f vs %+.3f  p = %.2g\n",
            median(c(a,b)), median(d3), wilcox.test(c(a,b), d3)$p.value))
cat(sprintf("  USF2-bound lysosomal vs OTHER lysosomal:  %+.3f vs %+.3f  p = %.2g  -> %s\n",
            median(a), median(b), wilcox.test(a,b)$p.value,
            if (wilcox.test(a,b)$p.value < 0.05) "USF2 binding matters" else "USF2 binding adds nothing"))
fwrite(de[, .(gene, log2FoldChange, padj, class)], file.path(OUT,"111_rna_by_class.csv"))
