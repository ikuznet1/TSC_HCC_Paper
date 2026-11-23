# Figure 6I & Figure S4 — Human HCC Survival Gene Signatures (Panels A–E)

## Run
```bash
./run.sh
```

## Contents
- `scripts/01_generate_top100_signatures.R`: Deterministically extracts the top-100 mouse differential expression gene lists from `../figure1_rnaseq/data/*.csv`, maps them to human orthologs via `data/human2mouse.csv`, and writes the exact query lists for TCGA-LIHC Kaplan-Meier survival analysis (GEPIA2 / TCGA-LIHC):
  - `FigS4A_TSC_vs_WT_up`: Top 100 upregulated genes in `Tsc1^LKO` vs. WT
  - `FigS4B_TSC_vs_TFE3_up`: Top 100 upregulated genes in `Tsc1^LKO` vs. `Tfe3^-/Y`
  - `FigS4C_TFE3_vs_WT_down`: Top 100 downregulated genes in `Tfe3^-/Y` vs. WT
  - `Fig6I_dKO_vs_TSC_down`: Top 100 downregulated genes in dKO vs. `Tsc1^LKO` (TFE3-dependent)
  - `FigS4D_dKO_vs_TSC_up`: Top 100 upregulated genes in dKO vs. `Tsc1^LKO`
  - `FigS4E_RRAGD`: Single-gene `RRAGD` survival query
- `data/`: `human2mouse.csv` and `TCGA_KM_Survival_Other.txt` (TCGA-LIHC PanCancer Atlas clinical OS table).
