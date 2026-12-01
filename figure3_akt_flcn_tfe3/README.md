# Figure 3 — Automated TFE3 Immunofluorescence Quantification (Panels G–H & J–K)

## Run
```bash
./run.sh
```

## Contents
- `panels_GH_flcn_s62a_if/`: Automated nuclear:cytoplasmic TFE3-GFP quantification in FLCN WT (`AB199`) vs. FLCN S62A (`AB351`) cells (Figure 3G–H).
  - `scripts/01_segment.py`, `02_quantify.py`, `04_cyto_definition.py`: Upstream Cellpose 3.1 segmentation, per-cell intensity measurement, and radial cytoplasm-definition sensitivity (require raw confocal TIFF exports via `RAW_IMG_DIR`).
  - `scripts/03_plot.py`: Reproduces Panel H statistics workbook, Mann-Whitney U tests, linear mixed-effects models, and manual-audit validation directly from bundled `data/`.
  - `scripts/05_plot_fig3H_broken_axis.py`: Reproduces the manuscript Figure 3H broken y-axis plot (`0–2.15 // 2.35–5.15`, resolving the 0–2 distribution while retaining both FLCN WT outliers; WT `n=64`, S62A `n=53`, two-sided Mann-Whitney U `p = 1.22e-8`).
- `panels_JK_sc79_if/`: Automated endogenous TFE3 immunofluorescence quantification in C2C12 NTC (`DA495`), TSC KO (`DA312`), and FLCN KO (`DA291`) cells treated with vehicle or SC79 (10 µM, 1 h; Figure 3J–K).
  - `scripts/00_export_raw.py`, `01_segment.py`, `02_quantify.py`, `04_draw_masks.py`: Upstream Leica `.lif` export and Cellpose segmentation (require raw `.lif` via `SC79_LIF_PATH`).
  - `scripts/03_plot.py`: Reproduces Panels J–K boxplots, per-cell Mann-Whitney U tests, per-image Welch t-tests, and genotype × SC79 interaction models directly from bundled `data/cells_all.csv` and `data/exclusions.csv`.
