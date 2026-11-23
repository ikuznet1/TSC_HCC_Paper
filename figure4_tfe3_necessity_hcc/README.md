# Figure 4 — TFE3 Necessity in TSC-Loss Hepatocarcinogenesis (Panels B, C, F)

## Run
```bash
./run.sh
```

## Contents
- `scripts/01_figure4_panels_BCF.R`: Verified R analysis for the 12-month `vv011` cohort reproducing Panel B (1:200 dilution-corrected plasma ALT & AFP, `n = 51`), Panel C (% hepatocellular tumor [adenoma + carcinoma] on blinded CPC19000 histopathology, `n = 55` mice / 82 blocks, with full sensitivity analyses), and Panel F (pS6K & pS6K/S6K western blot quantification, `n = 5/group`).
- `scripts/02_figure4_panels_BCF.py`: Publication-styled Python vector panel builder producing standalone PDFs (`figures/py_panels/Fig4{B,C,F}_*.pdf`) and `outputs/figure4_stats_audit.json`.
- `data/`: `vv011_Key.csv`, `CPC19000_Arany-Li_ER_04-23-2024.csv`, `AFP_ELISA_wayne.xlsx`, `Fig4F_quant.xlsx`, and `vv011_pathologist_mouse_summary.csv`.
