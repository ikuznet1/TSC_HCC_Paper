# Figure S2 — iLID Optogenetic TFE3 Recruitment Kinetics, caRagC Immunofluorescence & Hepatic qPCR (Panels B, D, E)

## Overview
Reproduces the quantitative analyses and publication vector panels for **Supplementary Figure 2**:
- **Panel S2B**: LAMP1-iLID / SspB-TFE3 blue-light optogenetic recruitment kinetics (`y = 1 - exp(-t / tau)` nonlinear least-squares fit across `n = 6` biological replicates; `tau = 7.153 min`, 95% CI `[5.505, 8.802]`, `R^2 = 0.6463`).
- **Panel S2D**: Quantification of nuclear-to-cytoplasmic TFE3 immunofluorescence ratio in C2C12 cells (`NTC` n=14, `caRagC` n=13, `TSC KO` n=13, `TSC KO + caRagC` n=16; two-sided Student's t-test `NTC` vs `TSC KO` `p = 0.0024` `**`, `TSC KO` vs `TSC KO + caRagC` `p = 0.0127` `*`).
- **Panel S2E**: Hepatic qPCR expression of TFE3/CLEAR target genes (`PGC1A`, `CTSD`, `UAP1L1`, `GPNMB`, `RRAGD`) in `WT` (n=6; 3 `vv060` + 3 `vv055` mice), `TSC^LKO` (n=7), and `TSC^LKO + caRagC` (n=10) livers (`STDEV.S / sqrt(n)` SEMs and two-sided Student's t-tests).

## Usage
### Python (all quantitative panels: S2B, S2D, S2E)
Requires Python 3 with `numpy`, `pandas`, `scipy`, `openpyxl`, and `matplotlib`:
```bash
bash run.sh
```
Override the input data directory if running directly against extracted Zenodo raw files:
```bash
FIGS2_DATA_DIR=/path/to/data bash run.sh
```

### MATLAB (optional alternative for Panel S2B)
Requires MATLAB with the **Curve Fitting Toolbox**:
```matlab
run('scripts/Build_Curve.m')
```

## Contents
- `run.sh`: End-to-end reproducibility runner generating `figures/` and `outputs/`.
- `scripts/01_fit_ilid_curve.py`: Python nonlinear least-squares exponential fit for Panel S2B (`figures/FigS2B_iLID_curve.pdf`, `outputs/FigS2B_ilid_kinetics_summary.csv`).
- `scripts/Build_Curve.m`: Original MATLAB script for Panel S2B exponential fit (`y = 1 - exp(-t / tau)`).
- `scripts/02_panels_S2D_S2E.py`: Reproduces Panel S2D boxplot (`figures/FigS2D_caRagC_IF_quant.pdf`) and Panel S2E hepatic qPCR bar chart (`figures/FigS2E_caRagC_qPCR.pdf`) with exact summary statistics in `outputs/`.
- `data/Data_All.xlsx`: Quantified LAMP1-iLID pTFE3 (S320) / total TFE3 immunoblot time-course measurements (`Raw_Data` sheet, n=6 replicates; Replicate 5 & Replicate 6 normalization ranges verified).
- `data/Imaging_Quant.xlsx`: Per-cell nuclear and cytoplasmic TFE3 fluorescence quantification for Panel S2D.
- `data/InVivo_caRagC.xlsx`: Hepatic qPCR ΔΔCt quantification for Panel S2E (`Analysis` sheet, with Row 61 `TSC^LKO + caRagC` SEM formulas corrected to `STDEV.S(...)/SQRT(10)`).
- `data/vv055.csv`: Raw Cq table supplying the three additional WT control livers (`4067`, `4072`, `4146`) merged into `InVivo_caRagC.xlsx` (`Analysis` rows 22–24 / 54–56).
