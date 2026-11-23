# Figure 6 — Human HCC (TCGA-LIHC & CLCA) Transcriptomics & RPPA Proteomics (Panels C–H)

## Run
```bash
./run.sh                    # Full TCGA + CLCA analysis (volcanoes, RPPA, EnrichR ChEA)
RUN_ENRICHR=false ./run.sh  # Offline mode (skips EnrichR web API calls)
```

## Contents
- `scripts/01_tcga_clca_analysis.R`: Reproduces TCGA-LIHC RPPA proteomics/phosphoproteomics volcano (Panel C), RPS6 / 4EBP1 / AKT phosphorylation ratio comparisons (Panels D–F), TCGA/CLCA ChEA enrichment (Panel G), and CLEAR/MITF-highlighted TCGA RNA-seq volcanoes (Panel H).
- `data/`: Bundled TCGA-LIHC and CLCA driver-mutation differential tables, `MITF_geneset.txt`, `CLEAR_genes.csv`, and `human2mouse.csv`.

For Panel I (overall survival for the top 100 TFE3-dependent genes), see `../figureS4_human_survival/`.
