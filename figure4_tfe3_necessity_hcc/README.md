# Figure 4 — TFE3 Necessity in TSC-Loss Hepatocarcinogenesis (Panels B, C, F)

## Run
```bash
./run.sh
```

## Contents
- `scripts/01_figure4_panels_BCF.R`: Verified R analysis for the 12-month `vv011` cohort reproducing Panel B (1:200 dilution-corrected plasma ALT & AFP, `n = 51`), Panel C (% hepatocellular tumor [adenoma + carcinoma] on blinded CPC19000 histopathology, `n = 55` mice / 82 blocks, with full sensitivity analyses), and Panel F (pS6K & pS6K/S6K western blot quantification, `n = 5/group`).
- `scripts/02_figure4_panels_BCF.py`: Publication-styled Python vector panel builder producing standalone PDFs (`figures/py_panels/Fig4{B,C,F}_*.pdf`) and `outputs/figure4_stats_audit.json`.
- `data/`: `vv011_Key.csv`, `CPC19000_Arany-Li_ER_04-23-2024.csv`, `AFP_ELISA_wayne.xlsx` (self-contained internal AST/ALT/AFP tabs), `Fig4F_quant.xlsx`, and `vv011_pathologist_mouse_summary.csv`.

## Cohort & Representative Image Provenance
- **Panels 4B–D (`vv011` 12-month aging cohort, mice `#643–#760`):** Plasma ALT/AFP (`n = 51`), blinded CPC19000 histopathology (`n = 55` mice / 82 blocks; mouse `#741` reassigned `TFE3 KO -> WT` by post-sac liver PCR), and representative `Tsc1^LKO` gross liver photos in Panel 4C from three distinct HCC-bearing mice: `#723` (`IMG_8036.HEIC`, top), `#759` (`IMG_8070.HEIC`, middle), and `#659` (`IMG_8046.HEIC`, bottom).
- **Panels 4E–F (independent 12-month cohorts `vv051`/`vv058`):** Liver Western blots and pS6K/S6K densitometry (`n = 5/group`: WT mice `3755, 3778, 3931, 3933, 3935`; `Tsc1^LKO` mice `3754, 3756, 3759, 3774, 3777`; dKO mice `3745, 3747, 3749, 3758, 3761`).
