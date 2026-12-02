# TSC_HCC_Paper

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24705143.svg)](https://doi.org/10.5281/zenodo.24705143)

Reproducibility code and bundled intermediate source tables for:

> **"TFE3 released from inhibition by AKT/FLCN, rather than canonical mTORC1 activity, drives TSC-deficient HCC and exposes a target for CAR-T cells"**

All scripts have been reorganized to match the current manuscript figure numbering (Figures 1–7 and Figures S1–S4), stripped of machine-specific paths, and paired with compact intermediate tables so that figure panels and statistical analyses can be regenerated directly without requiring terabyte-scale raw sequencing or whole-slide image volumes. Upstream preprocessing and raw-data ingestion scripts are retained alongside each figure with environment-variable overrides.

---

## Quick Start

```bash
# 1. Install Python dependencies (Python >= 3.10)
pip install -r environment/requirements.txt

# 2. Install CRAN & Bioconductor packages (R >= 4.3)
Rscript environment/install_r_packages.R

# 3. Run all self-contained figure pipelines (set RUN_ENRICHR=false for offline mode)
./run_all.sh
```

To regenerate an individual figure, run `./run.sh` inside its directory (e.g. `cd figureS1_chromatin && ./run.sh`).

---

## Repository Map (Manuscript Figures 1–7 & S1–S4)

| Manuscript Figure | Directory | Panels Reproduced by Code | Language | Bundled Data Mode | Upstream Raw Data (Optional) |
|---|---|---|---|---|---|
| **Figure 1** | `figure1_rnaseq/` | 1C (PCA), 1D (GO), 1E (CLEAR volcanoes), 1F (ChEA), 1G (LAMP1 WB quant), 1I (TFE3/GFP IF quant) | R, Python, Bash | `txi_kallisto.rds` + DE tables + 1G/1I Excel tables (`data/`) | FASTQs (`00_preprocess_trimmomatic_kallisto.sh`) / `KALLISTO_DIR` |
| **Figure 2** | `figure2_phosphoproteomics/` | 2A (PCA), 2B (volcano), 2C (kinase-substrate heatmap), 2D (AKT vs mTOR density), 2F (Rapa IF quant), 2G (Myr-AKT2 qPCR) | R, Python | Proteome Discoverer peptides + UniProt map + 2F/2G Excel tables (`data/`) | GENCODE vM36 FASTA (`GENCODE_FASTA`) |
| **Figure 3** | `figure3_akt_flcn_tfe3/` | 3F (pTFE3 WB quant), 3G–H (FLCN WT vs S62A GFP-TFE3 IF, incl. broken y-axis 3H), 3I (SC79 CLEAR qPCR), 3J–K (SC79 endogenous TFE3 IF) | Python | Per-cell measurements, exclusions, WB & qPCR tables (`data/`) | Raw `.tif` / `.lif` confocal images (`RAW_IMG_DIR`, `SC79_LIF_PATH`) |
| **Figure 4** | `figure4_tfe3_necessity_hcc/` | 4B (plasma ALT/AFP), 4C (% hepatocellular tumor), 4F (pS6K/S6K WB quant) | R, Python | `vv011` key, CPC19000 histopathology, ELISA & WB tables | Blinded Aperio WSIs (see Figure S3) |
| **Figure 5** | `figure5_caragc_hcc/` | 5B (CLEAR qPCR), 5C (AFP, liver/body %, % HCC + 2×2 table & one-tailed χ²), 5E–F (pS6 IHC & ±20% TOST) | Python | qPCR, sanitized `vv061` ELISA/weight/tumor tables, CPC59402 slide/tile metrics | Raw Aperio WSIs via `05_ihc_wsi_pipeline/` |
| **Figure 6** | `figure6_human_hcc/` | 6C–F (TCGA RPPA proteomics/phospho: RPS6, 4EBP1, AKT), 6G–H (TCGA RNA-seq ChEA & CLEAR/MITF volcanoes) | R | TCGA-LIHC oncogenic-driver RPPA & RNA-seq summary tables (`data/`) | cBioPortal TCGA-LIHC / CLCA cohort tables (Archive `06`) |
| **Figure 7** | `figure7_gpnmb_cart/` | 7A (GPNMB surface flow cytometry, all 10 HCC lines), 7C–D (xCELLigence CAR-T killing curves: SNU182, SNU878, SNU886) | R | Donor 1 & Donor 2 xCELLigence CSVs for SNU182, SNU878, SNU886 (`data/`) | FlowJo `.wsp`/`.fcs` files (`FLOW_DATA_DIR`) |
| **Figure S1** | `figureS1_chromatin/` | S1A–I (CUT&RUN H3K27ac/H3K4me3/USF2/HDAC1, ATAC-seq, RNA-seq integration) | R, Python | Compact cached intermediates & upstream provenance (`data/`, ~11.8 MB) | Raw CUT&RUN fragment BEDs, ATAC BAMs, Kallisto counts |
| **Figure S2** | `figureS2_ilid_optogenetics/` | S2B (iLID optogenetic TFE3 recruitment kinetics), S2D (caRagC IF quant), S2E (in vivo caRagC CLEAR qPCR) | Python, MATLAB | `Data_All.xlsx`, `Imaging_Quant.xlsx`, `InVivo_caRagC.xlsx`, `vv055.csv` (`data/`) | Raw confocal TIFFs & immunoblots (Archives `09` & `10`) |
| **Figure S3** | `figureS3_ihc_pathology/` | S3 (4-stain matched serial liver IHC panel assembly & SHA-256/uniqueness verification) | Python | Panel provenance CSV/JSON (`data/`) | Raw 24 serial IHC crops (`FIGS3_RAW_CROPS_DIR`, Archive `04`) |
| **Figure S4** | `figureS4_human_survival/` | 6I & S4A–E (Mouse→human ortholog signatures for Kaplan-Meier Plotter TCGA-LIHC survival, n = 370) | R | `human2mouse.csv` + `figure1_rnaseq/data/*.csv` | Kaplan-Meier Plotter (`kmplot.com`, Pan-cancer RNA-seq LIHC, Archive `06`) |

> **Note on purely experimental / schematic panels:** Immunoblot images, schematics, and representative microscopy/gross pathology panels (e.g., 1A–B, 1H, 2E, 2H–I, 3A–E, 3L, 4A, 4D–E, 5A, 5D, 6A–B, 7B, S2A, S2C, S2F) are assembled from primary experimental data (archived on Zenodo) and vector artwork rather than generated programmatically.

---

## Data Availability & Raw-Data Overrides

Source datasets, raw confocal microscopy stacks (`.lif`/`.tif`), FlowJo `.fcs`/`.wsp` files, pathology slide overviews and extracted 20× IHC tiles (CPC35142, CPC59402), uncropped western blots, processed chromatin/transcriptomics/phosphoproteomics intermediates, and a versioned snapshot of this repository are archived on Zenodo (**DOI: [10.5281/zenodo.24705143](https://doi.org/10.5281/zenodo.24705143)**). Raw sequencing reads (bulk RNA-seq, CUT&RUN, ATAC-seq) are deposited separately in NCBI GEO.

Each figure's bundled `data/` directory contains the exact compact source tables or pre-computed intermediates required to reproduce all statistical tests and vector figure panels out of the box. To recompute from raw files, set the relevant environment variable documented in each figure's `README.md` (e.g., `KALLISTO_DIR`, `GENCODE_FASTA`, `CUTRUN_FRAG`, `ATAC_BAM_DIR`, `FLOW_DATA_DIR`, `MACSCOPE_BASE`).

---

## Software Environment

Verified on:
- **R 4.3.3** (`DESeq2`, `tximport`, `ashr`, `limma`, `EnhancedVolcano`, `PhosR`, `edgeR`, `GenomicRanges`, `Biostrings`, `Rsamtools`, `TxDb.Mmusculus.UCSC.mm10.knownGene`, `BSgenome.Mmusculus.UCSC.mm10`, `org.Mm.eg.db`, `ggplot2`, `patchwork`, `dplyr`, `tidyr`, `data.table`, `readxl`, `enrichR`)
- **Python 3.11.6** (`numpy`, `pandas`, `scipy`, `statsmodels`, `matplotlib`, `openpyxl`, `Pillow`, `pypdf`, `reportlab`)
- **MATLAB** with Curve Fitting & Symbolic Math Toolboxes (Figure S2 only)

---

## License

This repository is released under the [MIT License](LICENSE).
