# Figure 6 — Human HCC (TCGA-LIHC) Transcriptomics & RPPA Proteomics (Panels C–H)

## Run
```bash
./run.sh                    # Full TCGA-LIHC analysis (volcanoes, RPPA, EnrichR ChEA)
RUN_ENRICHR=false ./run.sh  # Offline mode (skips EnrichR web API call for Panel G)
```

## Contents
- `scripts/01_tcga_clca_analysis.R`: Reproduces:
  - **Panel C** (`Fig6C_TCGA_TSC_Prot_volcano.pdf`): TCGA-LIHC RPPA proteomics and phosphoproteomics volcano plots (`Log2FC (TSC vs Other)` vs. `-Log10 Unadjusted P Value`).
  - **Panels D–E** (`Fig6D_TCGA_TSC_Prot_RPS6.pdf`, `Fig6E_TCGA_TSC_Prot_4EBP.pdf`): `RPS6` (`pRPS6/RPS6`) and `4EBP1` (`p4EBP1/4EBP1`) RPPA phospho/total bar charts (`Z-score`) and bootstrapped ratio violins (`phospho-Protein / Protein (arb. units)`).
  - **Panel F** (`Fig6F_TCGA_TSC_Prot_AKT.pdf`): `AKT` (`AKT_PS473` phospho & total `AKT`) bar charts (`Relative levels (a.u.)`) and `pAKT/AKT` ratio violins.
  - **Panel G** (`Fig6G_TCGA_TSC_RNA_enrichr.pdf`): TCGA-LIHC `ChEA_2022` transcription factor enrichment dot plot (`-ln(Adjusted P Value)`).
  - **Panel H** (`Fig6H_TCGA_TSC_RNA_volcano.pdf`): TCGA-LIHC RNA-seq volcano plots (`Log2FC (TSC vs Other)` vs. `-Log10 Adjusted P Value`) highlighting `CLEAR` genes (top in Figure 6H) and `MITF` targets (bottom in Figure 6H).
- `data/`: Bundled TCGA-LIHC TSC-driver differential tables (`TCGA_Proteomics_TSC_Drivers.tsv`, `TCGA_RNASeq_TSC_Drivers.tsv`), `MITF_geneset.txt`, `CLEAR_genes.csv`, and `human2mouse.csv`.

For Panel A cohort summary tables (CLCA & TCGA-LIHC), see Zenodo Archive 06 (`Figure6A_cohort_counts/`).
For Panel I (overall survival for the top 100 TFE3-dependent genes), see `../figureS4_human_survival/`.
