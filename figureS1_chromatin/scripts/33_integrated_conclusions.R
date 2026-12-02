#!/usr/bin/env Rscript
# 33 — Equal-depth differential CUT&RUN binding over ENCODE mouse liver domains & integration.
#
# Upstream provenance script generating data/33_res.rds and data/33_differential_summary.csv,
# which back Panels S1A-F and S1H.
#
# All chromatin contrasts use EQUAL-DEPTH SUBSAMPLING so the H3K27ac sequencing-depth difference
# between WT and TSC LKO is removed by construction rather than modelled away. Histone marks
# (H3K27ac, H3K4me3) are tested over external ENCODE mouse liver domains (no peak-calling
# circularity); USF2 and HDAC1 are tested over their IgG-controlled consensus peaks.
#
# Environment variables:
#   FIGS1_ROOT        package root (default: current working directory)
#   CUTRUN_FRAG       directory of per-library CUT&RUN *.frag.bed.gz files
#   CUTRUN_PEAKS_DIR  directory of per-library blacklist-filtered *_peaks.narrowPeak files
#   ENCODE_LIVER_DIR  directory containing H3K27Ac_ENCFF279KZY.bed & H3K4me3_ENCFF692VTG.bed
#   RNA_DIR           (optional) directory of kallisto <mouse>_output/abundance.tsv files
#   TX2GENE           (optional) transcript-to-gene TSV mapping file
suppressPackageStartupMessages({
  library(GenomicRanges); library(rtracklayer); library(edgeR); library(data.table); library(dplyr)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db)
})
set.seed(20260809)                   # ANALYSIS_OK[seed]: equal-depth subsampling
ROOT <- Sys.getenv("FIGS1_ROOT", ".")
OUT  <- file.path(ROOT, "data")
FRAG <- Sys.getenv("CUTRUN_FRAG", "")
PKD  <- Sys.getenv("CUTRUN_PEAKS_DIR", "")
ENC  <- Sys.getenv("ENCODE_LIVER_DIR", "")
RNA  <- Sys.getenv("RNA_DIR", "")
T2G  <- Sys.getenv("TX2GENE", "")

if (!nzchar(FRAG) || !dir.exists(FRAG))
  stop("Set CUTRUN_FRAG to the directory of per-library CUT&RUN *.frag.bed.gz files.")
if (!nzchar(PKD) || !dir.exists(PKD))
  stop("Set CUTRUN_PEAKS_DIR to the directory of per-library blacklist-filtered *_peaks.narrowPeak files.")
if (!nzchar(ENC) || !dir.exists(ENC))
  stop("Set ENCODE_LIVER_DIR to the directory containing ENCODE liver H3K27ac/H3K4me3 BED files.")

MOUSE <- c("1706","1749","1750","1747","1748","1755","1741","1746","1751","1708","1744","1754")
GENO  <- rep(c("WT","TSC","TFE3","dKO"), each=3)
STD <- as.character(1:19); FDR <- 0.1; MINCNT <- 20L; MAXDIST <- 50000
fragfile <- function(tg,m){ c1 <- file.path(FRAG, paste0(c(sprintf("%ss%s",tg,m), sprintf("%s-%s",m,tg),
                              sprintf("%s%s",tg,m)), ".frag.bed.gz")); c1 <- c1[file.exists(c1)]
  if (!length(c1)) NA_character_ else c1[1] }
loadfrag <- function(f){ x <- fread(cmd=sprintf("gzip -dc %s", shQuote(f)), col.names=c("chr","start","end"))
  GRanges(x$chr, IRanges(x$start+1L,x$end)) }
rdbed <- function(f){ x <- fread(f, select=1:3, col.names=c("chr","start","end"))
  x[, chr := sub("^chr","",chr)]; g <- GRanges(x$chr,IRanges(x$start+1L,x$end))
  g <- g[seqnames(g) %in% STD]; seqlevels(g)<-seqlevelsInUse(g); reduce(g) }
pkcons <- function(tg,k=3L){ ps <- lapply(MOUSE, function(m){
    f <- list.files(PKD, pattern=sprintf("^(%ss?%s|%s-%s|%s%s)_peaks\\.narrowPeak$",tg,m,m,tg,tg,m), full.names=TRUE)
    if (!length(f)) GRanges() else rdbed(f[1]) })
  ok <- vapply(ps,length,0L)>0; if (sum(ok)<k) return(GRanges())
  ps <- ps[ok]
  lv <- Reduce(union, lapply(ps, function(g) as.character(seqnames(seqinfo(g)))))
  lv <- intersect(STD, lv)
  ends <- sapply(lv, function(c) max(c(0, unlist(lapply(ps, function(g) { s <- g[seqnames(g)==c]
              if (length(s)) max(end(s)) else 0 })))))
  covs <- lapply(ps, function(g){ g2 <- g[seqnames(g) %in% lv]
    seqlevels(g2, pruning.mode="coarse") <- lv; seqlengths(g2) <- ends[lv]; coverage(g2) })
  g <- reduce(as(IRanges::slice(Reduce(`+`, covs), lower=k), "GRanges"))   # dplyr masks slice()
  g <- g[seqnames(g) %in% STD & width(g)>=100]; if(length(g)) seqlevels(g)<-seqlevelsInUse(g); g }

REGIONS <- list(
  H3K27Ac = rdbed(file.path(ENC,"H3K27Ac_ENCFF279KZY.bed")),
  H3K4me3 = rdbed(file.path(ENC,"H3K4me3_ENCFF692VTG.bed")),
  USF2    = pkcons("USF2", 3L),
  HDAC1   = pkcons("HDAC1", 2L))
REGIONS <- lapply(REGIONS, function(g) g[width(g) >= 200])
for (n in names(REGIONS)) cat(sprintf("[regions] %-8s %d\n", n, length(REGIONS[[n]])))

de_one <- function(tg, regions, a, b){
  fs <- vapply(MOUSE, function(m) fragfile(tg,m), "")
  sel <- which(GENO %in% c(a,b) & !is.na(fs))
  if (length(sel) < 4) return(NULL)
  gl <- lapply(sel, function(i) loadfrag(fs[i])); names(gl) <- MOUSE[sel]
  mn <- min(vapply(gl, length, 0L))
  cn <- vapply(gl, function(g) countOverlaps(regions, g[sample.int(length(g), mn)]), integer(length(regions)))
  keep <- rowSums(cn) >= MINCNT
  if (sum(keep) < 500) return(NULL)
  grp <- factor(GENO[sel], levels=c(b,a)); des <- model.matrix(~grp)
  y <- DGEList(cn[keep,]); y <- calcNormFactors(y)
  y <- tryCatch(estimateDisp(y,des), error=function(e) estimateDisp(y,des,trend.method="none"))
  fit <- tryCatch(glmQLFit(y,des,robust=TRUE), error=function(e) glmQLFit(y,des,robust=FALSE))
  tt <- glmQLFTest(fit, coef=2)$table; tt$FDR <- p.adjust(tt$PValue,"BH")
  list(gr=regions[keep], tab=tt, depth=mn)
}

# Three contrasts:
#   TSC vs WT   - effect of Tsc1 loss (equal-depth subsampled)
#   dKO vs TSC  - TFE3-dependent arm (both Tsc1-null, differ only in Tfe3)
#   dKO vs TFE3 - TFE3-independent arm (both Tfe3-null, differ only in Tsc1)
CONTRASTS <- list(c("TSC","WT"), c("dKO","TSC"), c("dKO","TFE3"))
RES <- list(); summ <- list()
for (tg in names(REGIONS)) for (ct in CONTRASTS){
  key <- paste(tg, ct[1], ct[2], sep="_")
  r <- de_one(tg, REGIONS[[tg]], ct[1], ct[2]); if (is.null(r)) next
  RES[[key]] <- r
  s <- r$tab$FDR < FDR
  summ[[length(summ)+1]] <- data.frame(target=tg, contrast=sprintf("%s_vs_%s",ct[1],ct[2]),
      depth_M=round(r$depth/1e6,2), tested=nrow(r$tab), sig=sum(s),
      up=sum(s & r$tab$logFC>0), down=sum(s & r$tab$logFC<0), median_lfc=median(r$tab$logFC))
  cat(sprintf("  %-8s %-12s n=%d sig=%d (%d up / %d down)\n", tg, sprintf("%svs%s",ct[1],ct[2]),
      nrow(r$tab), sum(s), sum(s & r$tab$logFC>0), sum(s & r$tab$logFC<0)))
}
S <- rbindlist(summ); fwrite(S, file.path(OUT,"33_differential_summary.csv"))
cat("\n=============== DIFFERENTIAL BINDING (equal-depth) ===============\n")
print(as.data.frame(S), row.names=FALSE, digits=3)

## ---- optional concordance diagnostics with ATAC & RNA -----------------------------------------
atac_rds <- file.path(OUT, "21_regions.rds")
if (file.exists(atac_rds)) {
  cat("\n=============== AGREEMENT WITH ATAC ===============\n")
  atac <- readRDS(atac_rds)
  au <- atac[atac$FDR<0.1 & atac$direction=="up"]; ad <- atac[atac$FDR<0.1 & atac$direction=="down"]
  for (key in names(RES)){
    r <- RES[[key]]; sig <- r$gr[r$tab$FDR < FDR]; lf <- r$tab$logFC[r$tab$FDR < FDR]
    if (!length(sig)) next
    ou <- overlapsAny(sig, au); od <- overlapsAny(sig, ad)
    if (sum(ou)+sum(od) < 5) next
    cat(sprintf("  %-26s at ATAC-up: %d regions median lfc %+.3f | at ATAC-down: %d median %+.3f\n",
        key, sum(ou), median(lf[ou]), sum(od), median(lf[od])))
  }
}

if (nzchar(RNA) && dir.exists(RNA) && nzchar(T2G) && file.exists(T2G)) {
  txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
  gg <- genes(txdb); seqlevels(gg) <- sub("^chr","",seqlevels(gg))
  sym <- suppressMessages(AnnotationDbi::mapIds(org.Mm.eg.db, names(gg),"SYMBOL","ENTREZID"))
  gg$symbol <- unname(sym); gg <- gg[!is.na(gg$symbol) & seqnames(gg) %in% STD]
  tss <- resize(gg,1,fix="start")
  t2g <- read.delim(T2G, header=FALSE, col.names=c("tx","symbol"), stringsAsFactors=FALSE)
  t2g <- t2g[t2g$symbol!="",]
  rm2 <- NULL
  for (s in MOUSE){ a <- read.delim(file.path(RNA,paste0(s,"_output"),"abundance.tsv"))
    a$tx <- sub("\\..*$","",a$target_id)
    g <- a %>% inner_join(t2g,by="tx") %>% group_by(symbol) %>% summarise(n=sum(est_counts),.groups="drop")
    v <- setNames(g$n,g$symbol); rm2 <- if(is.null(rm2)) as.matrix(v) else cbind(rm2, v[rownames(rm2)]) }
  colnames(rm2) <- MOUSE; rm2[is.na(rm2)] <- 0
  cpm <- t(t(rm2)/colSums(rm2))*1e6
  expr <- rownames(cpm)[rowMeans(cpm)>1]
  gmean <- function(g) rowMeans(cpm[expr, MOUSE[GENO==g], drop=FALSE])
  rna <- data.frame(gene=expr, TSC_vs_WT=log2((gmean("TSC")+1)/(gmean("WT")+1)),
                    dKO_vs_TSC=log2((gmean("dKO")+1)/(gmean("TSC")+1)), stringsAsFactors=FALSE)
  cat("\n=============== AGREEMENT WITH RNA (same animals) ===============\n")
  for (key in names(RES)){
    r <- RES[[key]]; s <- r$tab$FDR < FDR; if (sum(s) < 20) next
    ct <- if (grepl("TSC_WT", key)) "TSC_vs_WT" else "dKO_vs_TSC"
    d <- distanceToNearest(r$gr[s], tss)
    ok <- !is.na(subjectHits(d)) & mcols(d)$distance <= MAXDIST
    gn <- tss$symbol[subjectHits(d)[ok]]
    lf <- r$tab$logFC[s][ok]
    dd <- data.frame(gene=gn, chrom_lfc=lf) %>% inner_join(rna[,c("gene",ct)], by="gene")
    names(dd)[3] <- "rna_lfc"
    if (nrow(dd) < 20) next
    up <- dd$rna_lfc[dd$chrom_lfc>0]; dn <- dd$rna_lfc[dd$chrom_lfc<0]
    w <- if (length(up)>=5 && length(dn)>=5) wilcox.test(up,dn)$p.value else NA
    cat(sprintf("  %-26s genes=%d | RNA at gained %+.3f vs lost %+.3f | Wilcoxon p=%.2e | r=%.2f\n",
        key, nrow(dd), median(up), median(dn), w, cor(dd$chrom_lfc, dd$rna_lfc, method="spearman")))
  }
}

## ---- two-arm separability check in H3K4me3 ----------------------------------------------------
cat("\n=============== TWO-ARM SEPARABILITY CHECK IN H3K4me3 ===============\n")
kd <- RES[["H3K4me3_dKO_TSC"]]; ki <- RES[["H3K4me3_dKO_TFE3"]]
if (!is.null(kd) && !is.null(ki)){
  common <- intersect(as.character(kd$gr), as.character(ki$gr))
  id <- match(common, as.character(kd$gr)); ii <- match(common, as.character(ki$gr))
  dep <- kd$tab$FDR[id] < FDR
  ind <- ki$tab$FDR[ii] < FDR
  n <- length(common)
  ov <- sum(dep & ind); exp_ov <- sum(dep)*sum(ind)/n
  ft <- fisher.test(matrix(c(ov, sum(dep)-ov, sum(ind)-ov, n-sum(dep)-sum(ind)+ov), 2))
  cat(sprintf("  common regions: %d | TFE3-dependent: %d | TFE3-independent: %d\n", n, sum(dep), sum(ind)))
  cat(sprintf("  overlap: %d observed vs %.1f expected | OR=%.2f, p=%.3g | Spearman r=%.2f\n",
              ov, exp_ov, ft$estimate, ft$p.value,
              cor(kd$tab$logFC[id], ki$tab$logFC[ii], method="spearman")))
}
saveRDS(RES, file.path(OUT,"33_res.rds"))
cat("\nDONE 33.\n")
