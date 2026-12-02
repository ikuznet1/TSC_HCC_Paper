# Figure 2 — Mouse Liver TMT10 Phosphoproteomics, Rapamycin TFE3 IF & Myr-AKT2 qPCR (Panels A–D, F, G)

## Prerequisites (Panels A–D)
To run the R phosphoproteomics kinase-substrate pipeline (`scripts/01_phosphoproteomics_phosr.R`), download and decompress the GENCODE mouse vM36 protein-coding translations FASTA (used to extract 31-aa flanking motifs around each localized phosphosite):
```bash
curl -LO https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.pc_translations.fa.gz
gunzip gencode.vM36.pc_translations.fa.gz
mv gencode.vM36.pc_translations.fa data/
```
(Or point to an existing copy via `GENCODE_FASTA=/path/to/gencode.vM36.pc_translations.fa ./run.sh`.)

Panels F and G (`scripts/02_panels_2F_2G.py`) require only the bundled Excel tables in `data/` and run automatically whether or not the GENCODE FASTA is present.

## Run
```bash
./run.sh
```

## Contents
- `scripts/01_phosphoproteomics_phosr.R`: RUV batch correction & PCA (Panel 2A: PC1 38%, PC2 24%), `limma` differential phosphorylation excluding knocked-out TSC1 (Panel 2B: 6,677 phosphosites), `PhosR` kinase-substrate combined-score heatmap (Panel 2C: 18 kinases × 39 phosphosites) & Signalomes, and AKT vs. mTOR substrate log2FC density plot (Panel 2D).
- `scripts/02_panels_2F_2G.py`: Reproduces Panel 2F C2C12 TFE3 Nuc/Cyto immunofluorescence quantification (`Veh` 0.8636 ± 0.1157 SEM, n=14 cells vs. `Rapa` 0.3081 ± 0.0517 SEM, n=3 cells; exact two-sided Mann-Whitney U `p = 0.020588`) and Panel 2G C2C12 qPCR (`GPNMB` 1.000 ± 0.354 vs. 0.195 ± 0.103, `p = 0.0363`; `UAP1L1` 1.000 ± 0.196 vs. 0.670 ± 0.210, `p = 0.1351`), outputting `figures/Fig2F_Rapamycin_TFE3_IF.pdf`, `figures/Fig2G_MyrAKT2_qPCR.pdf`, and summary CSVs in `outputs/`.
- `data/`:
  - `Phosphoproteomics_peptides.csv`: March 13, 2025 Proteome Discoverer 3.1 peptide report (24,857 rows, uppercase `Control`/`KO`, matching `Phosphoproteomics.xlsx` `Peptides` sheet).
  - `Phospho_omics_mapping.csv`: UniProt accession to mouse gene symbol mapping table.
  - `Fig2F_Rapamycin_TFE3_IF_quant.xlsx`: Per-cell Cyto, Nuc, and Nuc/Cyto ratios for Panel 2F (note: cell `K1` is labeled `STD` in the original workbook while its formula `STDEV.S(...)/SQRT(n)` computes SEM).
  - `Fig2G_MyrAKT2_qPCR.xlsx`: Raw CFX384 Cq and ΔΔCt table for Panel 2G (`VT22` `TSC KO` vs. `VT11` `TSC KO + Myr-AKT2`).
