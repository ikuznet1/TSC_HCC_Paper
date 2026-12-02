# Figure 5 — Hepatic caRagC Expression Suppresses CLEAR & Preserves Canonical pS6 (Panels B–F)

## Run
```bash
./run.sh
```

## Contents
- `scripts/01_panelB_invivo_qpcr.py`: Panel B — in vivo CLEAR-gene qPCR (`RRAGD`, `GPNMB`, `UAP1L1`, `CTSD`) from `data/InVivo_caRagC.xlsx` (short-term `vv060` cohort shared with Figure S2E, mice `#4346–#4417`, `n = 7` `Tsc1^LKO` vs `n = 10` `Tsc1^LKO + caRagC`). Averages both technical qPCR replicates per gene (cols 3–10 and 14–21) via geometric mean matching the Excel `GEOMEAN` block, normalizes to the geometric mean of three housekeepers (`BACTIN`, `36B4`, `HPRT`), rescales `mean(Tsc1^LKO) = 1.0`, and tests two-sided Mann-Whitney U on ΔCt (`RRAGD ***`, `GPNMB **`, `UAP1L1 ***`, `CTSD **`).
- `scripts/02_panelC_parse_afp.py` & `scripts/03_panelC_weights_tumors.py`: Parse the 12-month `vv061` AFP ELISA, body/liver weights (handling the mouse `#4618` `"28,3"` → `28.3 g` decimal comma at parse time), and gross tumor incidence workbook (`data/vv061_ELISA_AFP_weights_tumors.xlsx`).
- `scripts/05_ps6_stats_equivalence.py`: Full CPC59402 whole-slide pS6 IHC statistical inference, ±20% and ±15% TOST equivalence & non-inferiority testing, tray/tumor multivariable OLS, cage-paired tests, and sensitivity sweeps from bundled per-slide & 20× tile CSVs (`data/cpc59402/`).
- `scripts/06_build_figure5_panels.py`: Publication-styled standalone vector PDF panels (`>= 7 pt` typography) for Panels B, C (serum AFP `674 vs 83 ng/mL`, `p = 0.032`; liver/body `3.8% vs 3.6%`, `n = 7 vs 18`; `% HCC` with aligned 2×2 contingency table `9+/6−` vs `12+/17−` including histology-verified `#4435` necrotic HCC and one-tailed Pearson χ² `p = 0.121`), E (`n = 12 vs 26`, MW `p = 0.081`), and F (5-row ±20% TOST equivalence forest plot).
- `scripts/05_ihc_wsi_pipeline/`: Upstream whole-slide Aperio image ingestion, Beer-Lambert H-DAB color deconvolution, and 304-tile 20× validation scripts (`01..04`; require raw Aperio WSIs via `MACSCOPE_BASE`).
