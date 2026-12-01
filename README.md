# TSC_HCC_Paper

Reproducibility code and bundled intermediate source tables for:

> **"TFE3, rather than the anabolic arm of mTORC1, drives TSC-deficient hepatocellular carcinoma and exposes a target for CAR-T cells"**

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
| **Figure 1** | `figure1_rnaseq/` | 1C (PCA), 1D (GO), 1E (CLEAR volcanoes), 1F (ChEA) | R, Bash | `txi_kallisto.rds` + DE tables (`data/`) | FASTQs (`00_preprocess_trimmomatic_kallisto.sh`) / `KALLISTO_DIR` |
| **Figure 2** | `figure2_phosphoproteomics/` | 2A (PCA), 2B (volcano), 2C (kinase-substrate heatmap), 2D (AKT vs mTOR density) | R | Proteome Discoverer peptides + UniProt map (`data/`) | GENCODE vM36 FASTA (`GENCODE_FASTA`) |
| **Figure 3** | `figure3_akt_flcn_tfe3/` | 3G–H (FLCN WT vs S62A GFP-TFE3 IF, incl. broken y-axis 3H), 3J–K (SC79 endogenous TFE3 IF) | Python | Per-cell measurements & exclusions (`data/`) | Raw `.tif` / `.lif` confocal images (`RAW_IMG_DIR`, `SC79_LIF_PATH`) |
| **Figure 4** | `figure4_tfe3_necessity_hcc/` | 4B (plasma ALT/AFP), 4C (% hepatocellular tumor), 4F (pS6K/S6K WB quant) | R, Python | `vv011` key, CPC19000 histopathology, ELISA & WB tables | Blinded Aperio WSIs (see Figure S3) |
| **Figure 5** | `figure5_caragc_hcc/` | 5B (CLEAR qPCR), 5C (AFP, liver/body %, % HCC + 2×2 table & one-tailed χ²), 5E–F (pS6 IHC & ±20% TOST) | Python | qPCR, ELISA, mouse weight/tumor tables, CPC59402 slide/tile metrics | Raw Aperio WSIs via `05_ihc_wsi_pipeline/` |
| **Figure 6** | `figure6_human_hcc/` | 6C–F (TCGA RPPA proteomics/phospho), 6G–H (TCGA/CLCA RNA-seq ChEA & volcanoes) | R | TCGA-LIHC & CLCA driver summary tables (`data/`) | cBioPortal / TCGA-LIHC / CLCA source tables |
| **Figure 7** | `figure7_gpnmb_cart/` | 7A (GPNMB surface flow cytometry), 7C (xCELLigence CAR-T killing curves) | R | Donor 1 & Donor 2 xCELLigence CSVs (`data/`) | FlowJo `.wsp`/`.fcs` files (`FLOW_DATA_DIR`) |
| **Figure S1** | `figureS1_chromatin/` | S1A–I (CUT&RUN H3K27ac/H3K4me3/USF2/HDAC1, ATAC-seq, RNA-seq integration) | R, Python | Full cached intermediates (`data/`, ~13 MB) | Raw CUT&RUN fragment BEDs, ATAC BAMs, Kallisto counts |
| **Figure S2** | `figureS2_ilid_optogenetics/` | S2B (iLID optogenetic TFE3 recruitment kinetics & ODE export model) | MATLAB | `Data_All.xlsx` (`data/`) | Raw time-course immunoblots |
| **Figure S3** | `figureS3_ihc_pathology/` | S3 (CPC35142 5-stain IHC quantification: Ki-67, Arg1, GS, CK19, H&E + stats) | Python | Per-slide, per-mouse, 20× tile CSVs & pathologist summary | Raw Aperio WSIs (`01..04`, `06` scripts) |
| **Figure S4** | `figureS4_human_survival/` | 6I & S4A–E (Top-100 mouse→human ortholog signatures & TCGA-LIHC survival) | R | `human2mouse.csv`, TCGA-LIHC OS clinical table | GEPIA2 / TCGA-LIHC survival web query |

> **Note on purely experimental / schematic panels:** Immunoblot images, schematics, and unquantified microscopy panels (e.g., 1A–B, 1G–I, 2E–I, 3A–F, 3L, 4A, 4D–E, 5A, 5D, 6A–B, 7B, S2A, S2C–F) are assembled from primary experimental data and vector artwork rather than generated programmatically.

---

## Data Availability & Raw-Data Overrides

Raw sequencing reads (RNA-seq, ATAC-seq, CUT&RUN), whole-slide Aperio pathology scans (CPC35142, CPC59402), raw confocal `.lif`/`.tif` microscopy stacks, and FlowJo `.fcs` files exceed GitHub repository size limits and are deposited at GEO / FigShare / Zenodo (DOIs added upon publication).

Each figure's bundled `data/` directory contains the exact compact source tables or pre-computed intermediates required to reproduce all statistical tests and vector figure panels out of the box. To recompute from raw files, set the relevant environment variable documented in each figure's `README.md` (e.g., `KALLISTO_DIR`, `GENCODE_FASTA`, `CUTRUN_FRAG`, `ATAC_BAM_DIR`, `FLOW_DATA_DIR`, `MACSCOPE_BASE`).

---

## Software Environment

Verified on:
- **R 4.3.3** (`DESeq2`, `tximport`, `ashr`, `limma`, `EnhancedVolcano`, `PhosR`, `edgeR`, `GenomicRanges`, `Biostrings`, `Rsamtools`, `TxDb.Mmusculus.UCSC.mm10.knownGene`, `BSgenome.Mmusculus.UCSC.mm10`, `org.Mm.eg.db`, `ggplot2`, `patchwork`, `dplyr`, `tidyr`, `data.table`, `readxl`, `enrichR`)
- **Python 3.11.6** (`numpy`, `pandas`, `scipy`, `statsmodels`, `matplotlib`, `openpyxl`, `Pillow`, `pypdf`, `reportlab`)
- **MATLAB** with Curve Fitting & Symbolic Math Toolboxes (Figure S2 only)

---

## Changelog vs. Initial Upload (December 2025)

1. **Aligned with revised manuscript structure:** Remapped legacy script numbering (`Figure_2.r` → Figure 6, `Figure_3.R` → Figure 1, `Figure_5.r` → Figure 2), removed scripts for analyses dropped from the manuscript (legacy in vivo CRISPR screen `Figure_1.R` and Seq-Scope spatial transcriptomics `Figure_S3.r`), and removed `.DS_Store`.
2. **Added previously missing reproducibility packages:** Migrated the complete self-contained `figureS1_chromatin/` replication package (superseding the legacy 11k-line `Figure_S1.r`), Figure 3 automated IF quantification pipelines (3G–H & 3J–K), Figure 5 `caRagC` qPCR/AFP/pS6 IHC & TOST equivalence suite, Figure 7 GPNMB/CAR-T script, Figure S2 MATLAB scripts, Figure S3 5-stain IHC reanalysis, and Figure S4 signature extraction.
3. **Fixed verified bugs & portability issues:**
   - **Figure 1:** Fixed `dKO.vs.TSC` `padj` NA filter and non-CLEAR volcano legend label.
   - **Figure 2:** Fixed `geneSet` variable typo in Reactome pathway block.
   - **Figure 3:** Added standalone broken y-axis (`0–2.15 // 2.35–5.15`) plot script for Panel 3H (`05_plot_fig3H_broken_axis.py`) resolving the 0–2 range while retaining both FLCN WT outliers.
   - **Figure 4:** Replaced legacy `Figure_4.R` with the bug-fixed implementation resolving mouse `747B` ID collapse (`n = 55`, dKO `2/14 = 14.3%`), post-sac PCR genotype verification for mouse `#741 -> WT`, ALT `1:200` dilution scaling, Panel F axis label/ticks, and `>= 7 pt` publication typography.
   - **Figure 5:** Applied verified data-audit corrections for mouse `#4618` body weight (`"28,3"` → `28.3 g`) and `#4435` verified necrotic HCC, added the Panel 5C 2×2 HCC contingency table (`9/6` vs `12/17`) with one-tailed Pearson χ² (`p = 0.12`), and standardized `>= 7 pt` typography across all panels.
   - **Figure 6:** Fixed syntax error (missing `+`) in AKT RPPA phosphosite mean calculation and seeded Monte Carlo ratio bootstraps.
   - **Figure 7:** Fixed redundant `rep(d$Time, 5)` row recycling and Donor 2 `dil4` SE column reference (`d1$X05_1_STD` → `d2$X05_1_STD`).
   - **All figures:** Replaced all hardcoded local user paths with script-relative paths and environment variables.

---

## License

This repository is released under the [MIT License](LICENSE).
