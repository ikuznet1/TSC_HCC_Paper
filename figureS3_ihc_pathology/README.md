# Figure S3 — Multi-Stain IHC & H&E Characterization of `vv011` Livers (CPC35142)

## Run
```bash
./run.sh
```

## Contents
- `scripts/05_vv011_stats_and_plots.py`: Mouse-level statistical analysis across all 5 stains (`Ki-67`, `Arginase-1`, `Glutamine Synthetase`, `Keratin-19`, `H&E`), direct head-to-head CK19/HCC-CCA test against Zhang et al. (*JCI* 2026), pathologist CPC19000 concordance, GS spatial Gini zonation tests, leave-one-mouse-out and tray-confounding audits, and publication-grade summary figures from bundled `data/` tables.
- `scripts/01..04_*.py` & `06_build_supp_figure3.py`: Upstream whole-slide Aperio image ingestion, Ruifrok-Johnston Beer-Lambert H-DAB deconvolution, 20× tile nuclear/CK19 quantification, and matched serial-section panel assembly (require raw Aperio WSIs via `MACSCOPE_BASE`).
- `data/`: Bundled per-slide, per-mouse, and 20× tile quantification tables (`cpc35142_*.csv`), stain vectors, and `vv011_pathologist_mouse_summary.csv`.
