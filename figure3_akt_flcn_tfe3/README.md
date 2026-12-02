# Figure 3 — AKT–FLCN–TFE3 Signaling Quantification (Panels F, G–H, I, and J–K)

## Run
```bash
./run.sh
```

## Contents
- `panel_F_ptfe3_wb_quant/`: Densitometry quantification of GFP-TFE3 pTFE3 S320 in FLCN WT vs. FLCN S62A cells (Figure 3F).
  - `data/pTFE3_quant_S62A.xlsx`: Raw densitometry (`Sig`, `Back`, background-normalized `Sub = Sig/Back - 1`, `n = 3` per group). Note that column G is titled `STD` in the original spreadsheet while its Excel formula (`STDEV.S/SQRT(3)`) computes SEM.
  - `scripts/01_plot_fig3F.py`: Reproduces Panel 3F (`FLCN WT: 0.998 ± 0.068` vs. `FLCN S62A: 0.474 ± 0.092`, mean ± SEM; two-sided Student's t-test `p = 0.0101`, `*`) into `figures/Fig3F_pTFE3_ratio.{pdf,png}` and `outputs/Fig3F_pTFE3_quant_summary.csv`.
- `panels_GH_flcn_s62a_if/`: Automated nuclear:cytoplasmic TFE3-GFP quantification in FLCN WT (`AB199`) vs. FLCN S62A (`AB351`) cells (Figure 3G–H).
  - `scripts/01_segment.py`, `02_quantify.py`, `04_cyto_definition.py`: Upstream Cellpose 3.1 segmentation, per-cell intensity measurement, and radial cytoplasm-definition sensitivity (require raw confocal TIFF exports via `RAW_IMG_DIR`).
  - `scripts/03_plot.py`: Reproduces Panel H statistics workbook, Mann-Whitney U tests, linear mixed-effects models, and manual-audit validation directly from bundled `data/`.
  - `scripts/05_plot_fig3H_broken_axis.py`: Reproduces the manuscript Figure 3H broken y-axis plot (`0–2.15 // 2.35–5.15`, resolving the 0–2 distribution while retaining both FLCN WT outliers; WT `n=64`, S62A `n=53`, two-sided Mann-Whitney U `p = 1.22e-8`).
- `panel_I_sc79_qpcr/`: CLEAR/lysosomal target gene RT-qPCR in TSC KO (`DA312`) cells expressing FLCN WT (`AB365`) or FLCN S62A (`AB366`) treated with vehicle or SC79 (Figure 3I).
  - `data/20261007_qPCR_DA312_AB365_AB366_SC79.xlsx`: Raw Bio-Rad CFX384 Cq export (`Gapdh`-normalized `2^-ΔΔCt`, `n = 3` per group).
  - `data/AB365_AB366_SC79.csv`: Processed `2^-ΔΔCt` fold-change table exported from the raw workbook. (Both raw source files retain the original plate-label typo `Cstd` for *Cathepsin D*; `01_plot_fig3I_sc79_qpcr.py` maps `Cstd` → `Ctsd` in all plot labels and outputs.)
  - `scripts/01_plot_fig3I_sc79_qpcr.py`: Computes per-gene `log2(SC79) - mean(log2(vehicle))` means ± SD across all 10 CLEAR genes, verifies consistency against the raw `.xlsx` workbook, performs the exact two-sided binomial sign test (`9/10` genes WT < S62A, `P = 22/1024 = 0.021484 → 0.021`), and generates `figures/Fig3I_SC79_CLEAR_qPCR.{pdf,png}` and `outputs/Fig3I_SC79_CLEAR_qPCR_summary.csv`.
- `panels_JK_sc79_if/`: Automated endogenous TFE3 immunofluorescence quantification in C2C12 NTC (`DA495`), TSC KO (`DA312`), and FLCN KO (`DA291`) cells treated with vehicle or SC79 (10 µM, 1 h; Figure 3J–K).
  - `scripts/00_export_raw.py`, `01_segment.py`, `02_quantify.py`, `04_draw_masks.py`: Upstream Leica `.lif` export and Cellpose segmentation (require raw `.lif` via `SC79_LIF_PATH`).
  - `scripts/03_plot.py`: Reproduces Panels J–K boxplots, per-cell Mann-Whitney U tests, per-image Welch t-tests, and genotype × SC79 interaction models directly from bundled `data/cells_all.csv` and `data/exclusions.csv`.
