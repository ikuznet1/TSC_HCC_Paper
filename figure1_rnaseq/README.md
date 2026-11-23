# Figure 1 — Mouse Liver Bulk RNA-seq (Panels C–F)

## Run
```bash
./run.sh                    # Full DESeq2 from bundled txi_kallisto.rds + PCA, volcanoes, EnrichR
RUN_ENRICHR=false ./run.sh  # Offline mode (skips EnrichR web API calls)
```

## Contents
- `scripts/00_preprocess_trimmomatic_kallisto.sh`: Upstream Trimmomatic 0.39 + Kallisto quantification provenance for all 20 mouse livers (`WT`, `TSC KO`, `TFE3 KO`, `dKO`; `n = 5/group`, batches 0 and 1).
- `scripts/01_deseq2_and_plots.R`: Runs `DESeq2` (`~ Group + Batch`, `ashr` shrinkage), VST + `limma::removeBatchEffect()` PCA (Panel C), CLEAR-highlighted volcano plots (Panel E), and EnrichR GO Biological Process & ChEA enrichment dotplots (Panels D & F).
- `data/`: Bundled gene-level `txi_kallisto.rds`, `metadata.csv`, `gene_annotation.tsv.gz`, `CLEAR_genes.csv`, and reference DESeq2 contrast tables.

Set `KALLISTO_DIR=/path/to/kallisto_outputs` to re-run `tximport` directly from raw Kallisto `abundance.h5`/`abundance.tsv` files.
