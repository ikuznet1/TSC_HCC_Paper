#!/usr/bin/env Rscript
# 72 — Panel J, rebuilt to two sub-panels.
#
# A single scatter carries both points. Direction is already encoded by the sign of the axes, so
# colour is free to carry what the genes ARE. One point per gene: ATAC log2 fold change against RNA
# log2 fold change in the same comparison. RNA played no part in calling the regions, so the
# agreement is out-of-sample.
#
# Colour is by function rather than by an enrichment database. For 42 genes a GO bar chart would
# assert a programme that eight near-identical Serpina paralogs account for - those terms reach
# q=2.8e-08 and vanish entirely when the paralogs are removed. Naming genes cannot be gamed that way.
#
# Igfbp1 is classed as a secreted plasma protein because that is what it is, even though it moves
# opposite to the rest. It is a fasting- and FoxO-induced hepatokine rather than a constitutive one,
# so the exception is informative and is left visible instead of being reclassified to fit.
#
# The permutation calibration (134 regions against a null median of 39, exceeding all nine permuted
# labellings, exact p pinned at the 0.100 floor by n=3) is stated in the text rather than plotted.
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(patchwork); library(GenomicRanges)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db); library(ggrepel)
})
# --- portable paths -------------------------------------------------------------------------------

# FIGS1_ROOT is set by run.sh. Every path below is relative to it so the package runs anywhere.
ROOT <- Sys.getenv("FIGS1_ROOT")
if (!nzchar(ROOT)) stop("FIGS1_ROOT is not set - run this through ./run.sh, not directly")
source(file.path(ROOT, "scripts", "_theme_S1.R"))
th <- s1_theme()
set.seed(20260810)                 # ANALYSIS_OK[seed]: label repulsion is deterministic once seeded
OUT <- file.path(ROOT, "data")
FIG <- file.path(ROOT, "figures")

R <- fread(file.path(OUT,"21_top_regions.csv"))[FDR < 0.1]
gg <- genes(TxDb.Mmusculus.UCSC.mm10.knownGene); seqlevels(gg) <- sub("^chr","",seqlevels(gg))
gg$symbol <- unname(suppressMessages(AnnotationDbi::mapIds(org.Mm.eg.db,names(gg),"SYMBOL","ENTREZID")))
gg <- gg[!is.na(gg$symbol)]; tss <- resize(gg,1,fix="start")
G <- GRanges(as.character(R$seqnames), IRanges(R$start,R$end))
nn <- distanceToNearest(G, tss)
ok <- !is.na(subjectHits(nn)) & mcols(nn)$distance < 25000
A <- data.table(gene=gg$symbol[subjectHits(nn)[ok]], atac=R$best_logFC[queryHits(nn)[ok]],
                dir=R$direction[queryHits(nn)[ok]])
A <- A[, .SD[which.max(abs(atac))], by=gene]          # strongest region per gene

RN <- fread(file.path(OUT,"70_atac_rna_agreement.csv"))
D <- merge(A, RN[, .(gene, rna=lfc)], by="gene")
D[, dirlab := factor(ifelse(dir=="up","more open in dKO","less open in dKO"),
                     levels=c("less open in dKO","more open in dKO"))]
agree <- D[(atac>0 & rna>0) | (atac<0 & rna<0), .N]
cat(sprintf("%d genes plotted | %d agree in direction (%.0f%%)\n", nrow(D), agree, 100*agree/nrow(D)))
PLASMA <- c("Alb","Fga","Fgb","Fgg","Hrg","Kng1","Apoa1","Igfbp1",
            "Serpina1a","Serpina1b","Serpina1c","Serpina1d","Serpina1e","Serpina3m","Serpina3n")
METAB  <- c("Cyp2e1","Cyp7a1","Bhmt","Adh7","Srd5a2","Thrsp","Treh","Hsd3b3","Zmpste24")
D[, cat := fifelse(gene %in% PLASMA, "secreted plasma protein",
            fifelse(gene %in% METAB,  "hepatocyte metabolism", "other"))]
D[, cat := factor(cat, levels=c("secreted plasma protein","hepatocyte metabolism","other"))]
cat(sprintf("%d plasma protein, %d metabolism, %d other\n",
            sum(D$cat=="secreted plasma protein"), sum(D$cat=="hepatocyte metabolism"),
            sum(D$cat=="other")))
LAB <- c("Alb","Fgg","Fgb","Fga","Serpina1e","Serpina3m","Kng1","Hrg","Apoa1",
         "Bhmt","Thrsp","Cyp2e1","Cyp7a1","Adh7","Igfbp1","Tifa","Btbd19","Nlrc5")
p1 <- ggplot(D, aes(x=atac, y=rna, colour=cat)) +
  geom_hline(yintercept=0, linewidth=.2, colour="grey70") +
  geom_vline(xintercept=0, linewidth=.2, colour="grey70") +
  geom_point(size=1.3) +
  geom_text_repel(data=D[gene %in% LAB], aes(label=gene), size=S1_GEOM, seed=1,
                  min.segment.length=0, segment.size=.15, max.overlaps=30, show.legend=FALSE) +
  scale_colour_manual(values=c("secreted plasma protein"="#D7191C",
                               "hepatocyte metabolism"="#2C7BB6", "other"="#BDBDBD"), name=NULL) +
  labs(x="ATAC log2FC, dKO vs TFE3 KO", y="RNA log2FC,\ndKO vs TFE3 KO",
       title="Loci closing with Tsc1 loss are hepatocyte identity genes, and their transcripts follow") +
  th + theme(legend.position="bottom", plot.title=element_text(size=S1_TITLE))

s1_save(p1, "S1J_atac_identifiability.pdf", "J")
cat("\nDONE 72.\n")
