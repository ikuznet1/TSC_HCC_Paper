# Figure 1 — Mouse Liver Bulk RNA-seq (Panels C–F) & Quantification (Panels G, I)

## Run
```bash
# Default bundled mode: DESeq2 from bundled abundance.h5-derived txi_kallisto.rds
# + PCA (1C), EnrichR GO BP & ChEA (1D, 1F), CLEAR volcanoes (1E), and 1G/1I quantification
bash run.sh

# Offline mode (skips EnrichR web API calls for Panels 1D & 1F)
RUN_ENRICHR=false bash run.sh

# Raw Kallisto mode directly from the deposited Zenodo archive
KALLISTO_DIR=/path/to/01_Figure1_bulk_RNAseq_kallisto_and_QC/kallisto_outputs bash run.sh
```

## Contents
- `scripts/00_preprocess_trimmomatic_kallisto.sh`: Upstream Trimmomatic 0.39 + Kallisto v0.50.1 quantification provenance for all 20 mouse livers (`WT`, `TSC KO`, `TFE3 KO`, `dKO`; `n = 5/group`, batches 0 and 1), pseudo-aligned to the mouse transcriptome (`mm10` / `ENSMUST`, `mouse_index.idx`, 126,126 transcripts).
- `scripts/01_deseq2_and_plots.R`:
  - Runs `tximport` (in `KALLISTO_DIR` mode) or loads `data/txi_kallisto.rds` (built from double-precision `abundance.h5`, reproducing all 15,586 filtered genes to machine precision) and executes `DESeq2` (`~ Group + Batch`, `ashr` shrinkage) for all 6 pairwise contrasts (including `TFE3.vs.WT.csv` used downstream by Figure S4).
  - Generates VST + `limma::removeBatchEffect()` PCA with `"Genotype"` legend (`figures/Fig1C_RNASeq_pca.pdf`, Panel 1C).
  - Generates CLEAR-highlighted flipped volcano plots (`xlim = c(-2, 2)`, `-Log10P` capped at 20 on `[0, 25]` axis so `Hexa` in `dKO vs TSC1 KO` is cleanly plotted) (`figures/Fig1E_{TSC.vs.WT,dKO.vs.WT,dKO.vs.TSC}_volcano.pdf`, Panel 1E).
  - Runs EnrichR (`GO_Biological_Process_2023`, `ChEA_2022`) dotplots (`figures/Fig1DF_RNASeq_enrichments.pdf`, Panels 1D & 1F).
- `scripts/02_panels_1G_1I_quant.py`:
  - Reproduces Panel 1G LAMP1 mouse liver immunoblot densitometry (`data/LAMP1Quant.xlsx`; `n = 5, 5, 5, 6`; mean ± SEM; broken x-axis `0 // 15–30`; two-sided Welch's t-test: `TSC1^LKO` vs `WT` `p = 0.00766 **`, `dKO` vs `TSC1^LKO` `p = 0.0338 *`) → `figures/Fig1G_LAMP1_quant.pdf` & `outputs/Fig1G_LAMP1_stats.csv`.
  - Reproduces Panel 1I C2C12 nuclear/cytoplasmic TFE3 and GFP-TFE3 IF boxplots (`data/Fig1I_TFE3_IF_Quant.xlsx`; two-sided Mann-Whitney U test: endogenous `TFE3` `n = 11` NTC vs `n = 11` `TSC1 KO`, exact `p = 0.00104 **` / asymptotic `p = 0.00203 **`; `GFP` `n = 5` NTC vs `n = 15` `TSC1 KO`, exact `p = 0.00155 **`) → `figures/Fig1I_TFE3_GFP_NucCyto_quant.pdf` & `outputs/Fig1I_TFE3_GFP_stats.csv`.
- `data/`:
  - `txi_kallisto.rds`: Gene-level `tximport` object built from the 20 raw Kallisto `abundance.h5` outputs (`mm10`/`ENSMUST`).
  - `metadata.csv`: Clean UTF-8 (no BOM, Unix LF) sample metadata (`Number,Group,Batch`).
  - `gene_annotation.tsv.gz`: `ensembl_gene_id` → `gene_symbol` mapping (used in both bundled and `KALLISTO_DIR` modes).
  - `CLEAR_genes.csv`: 73 mouse CLEAR-pathway gene symbols highlighted in Panel 1E.
  - `{TSC.vs.WT,TFE3.vs.WT,TSC.vs.TFE3,dKO.vs.WT,dKO.vs.TSC,dKO.vs.TFE3}.csv`: Full-precision reference DESeq2 contrast tables (15,586 genes).
  - `LAMP1Quant.xlsx`: Panel 1G LAMP1 Western blot densitometry source data.
  - `Fig1I_TFE3_IF_Quant.xlsx`: Panel 1I endogenous TFE3 & GFP-TFE3 nuclear/cytoplasmic ratio source data.
