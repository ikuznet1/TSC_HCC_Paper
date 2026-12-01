# Figure 5 — Hepatic caRagC Expression Suppresses CLEAR & Preserves Canonical pS6 (Panels B–F)

## Run
```bash
./run.sh
```

## Contents
- `scripts/01_panelB_invivo_qpcr.py`: Panel B — in vivo CLEAR-gene qPCR (`RRAGD`, `GPNMB`, `UAP1L1`, `CTSD`) normalized to `BACTIN`/`36B4`/`HPRT` (`data/InVivo_caRagC.xlsx`).
- `scripts/02_panelC_parse_afp.py` & `03_panelC_weights_tumors.py`: Parse 12-month `vv061` AFP ELISA, liver/body weight, and HCC incidence workbooks.
- `scripts/05_ps6_stats_equivalence.py`: Full CPC59402 whole-slide pS6 IHC statistical inference, ±20% and ±15% TOST equivalence & non-inferiority testing, tray/tumor multivariable OLS, cage-paired tests, and sensitivity sweeps from bundled per-slide & 20× tile CSVs (`data/cpc59402/`).
- `scripts/06_build_figure5_panels.py`: Publication-styled standalone vector PDF panels (`>= 7 pt` typography) for Panels B, C (including the 2×2 HCC contingency table `9+/6−` vs `12+/17−` and one-tailed Pearson χ² `p = 0.12`, with verified corrections for `#4618` body weight `"28,3"` → `28.3 g` and `#4435` necrotic HCC), E, and F.
- `scripts/05_ihc_wsi_pipeline/`: Upstream whole-slide Aperio image ingestion, Beer-Lambert H-DAB color deconvolution, and 304-tile 20× validation scripts (`01..04`; require raw Aperio WSIs via `MACSCOPE_BASE`).
