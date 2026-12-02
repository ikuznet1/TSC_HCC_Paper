# Figure 6I & Figure S4 — Human HCC Survival Gene Signatures (Panels A–E)

## Run
```bash
./run.sh
```

## Overview
- `scripts/01_generate_top100_signatures.R` deterministically extracts the significant (`padj < 0.05`, up to top 100 ranked by `padj` then `|log2FoldChange|`) mouse liver RNA-seq DESeq2 gene lists from `../figure1_rnaseq/data/*.csv`, maps them directly to deduplicated human ortholog symbols via `data/human2mouse.csv`, and writes the exact query lists submitted to **Kaplan-Meier Plotter (`kmplot.com`)**.
- **Survival web-server settings:** Kaplan-Meier Plotter (`kmplot.com`) → *Pan-cancer RNA-seq* → *Liver hepatocellular carcinoma* (TCGA-LIHC, **N = 370** patients), overall survival (OS), high/low stratification via **"Auto select best cutoff"** (scanning between lower and upper quartiles).
- **Scope note:** This script reproduces the exact gene-signature query lists. Because the Kaplan-Meier curves, hazard ratios, 95% confidence intervals, risk tables, and log-rank *P* values were generated interactively on `kmplot.com`, the original vector PDF outputs and October 14, 2024 query gene lists are archived on Zenodo under `06_Figure6_FigureS4_human_HCC_TCGA_CLCA_tables/FigureS4_Fig6I_KMPlotter/`.

## Panel Summary

| Panel | Signature / Output Stem | DESeq2 Contrast (`padj < 0.05`) | Mouse Rows (Named) | Unique Human Orthologs | TCGA-LIHC N (Low / High) | HR (95% CI) | Log-rank *P* |
|---|---|---|---:|---:|---|---:|---:|
| **Fig S4A** | `FigS4A_TSC_vs_WT_up` | `TSC.vs.WT.csv` (up, top 100) | 100 (99)* | 96 | 370 (270 / 100) | 1.75 (1.22–2.50) | 0.0019 |
| **Fig S4B** | `FigS4B_dKO_vs_WT_up` | `dKO.vs.WT.csv` (up, top 100; TFE3-independent) | 100 (100) | 92 | 370 (112 / 258) | 1.38 (0.93–2.05) | 0.11 |
| **Fig S4C** | `FigS4C_TFE3_vs_WT_down` | `TFE3.vs.WT.csv` (down, all 28 sig. genes) | 28 (28) | 25 | 370 (206 / 164) | 1.85 (1.31–2.61) | 0.00039 |
| **Fig S4D** | `FigS4D_dKO_vs_TSC_up` | `dKO.vs.TSC.csv` (up, top 100) | 100 (99)* | 88 | 370 (120 / 250) | 0.63 (0.44–0.89) | 0.0091 |
| **Fig S4E** | `FigS4E_RRAGD` | Single-gene `RRAGD` query | — | 1 | 370 (271 / 99) | 1.60 (1.11–2.31) | 0.011 |
| **Fig 6I** | `Fig6I_dKO_vs_TSC_down` | `dKO.vs.TSC.csv` (down, top 100; TFE3-dependent) | 100 (99)* | 98 | 370 (251 / 119) | 1.97 (1.39–2.79) | 9.3e-05 |

*\*Top 100 DESeq2 rows include 1 unannotated Ensembl locus (`ENSMUSG00000121214.1` in S4A and 6I; `ENSMUSG00000121283.1` in S4D) with `gene = NA`, matching the exact October 14, 2024 query lists.*

## Contents
- `run.sh`: Executes `scripts/01_generate_top100_signatures.R`.
- `scripts/01_generate_top100_signatures.R`: Extracts mouse DESeq2 signatures (`outputs/*_mouse.csv`) and deduplicated human ortholog query lists (`outputs/*_human.txt`, plus `outputs/FigS4E_RRAGD.txt`).
- `data/human2mouse.csv`: Human-to-mouse gene-symbol ortholog mapping table.
