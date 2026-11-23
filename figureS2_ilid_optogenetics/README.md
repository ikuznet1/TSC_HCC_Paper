# Figure S2 — iLID Optogenetic TFE3 Recruitment Kinetics (Panel B)

## Requirements
MATLAB with the **Curve Fitting Toolbox** (`Build_Curve.m`) and **Symbolic Math Toolbox** (`Nuc_export.m`).

## Contents
- `scripts/Build_Curve.m`: Nonlinear least-squares fit (`y = 1 - exp(-t / tau)`) with 95% confidence band to the bundled LAMP1-iLID pTFE3 (S320) time course in `data/Data_All.xlsx`.
- `scripts/Nuc_export.m`: Three-compartment symbolic ODE model (`nuc_tfe3`, `cyto_unphos_tfe3`, `cyto_phos_tfe3`) of nuclear export and lysosomal phosphorylation kinetics.
- `data/Data_All.xlsx`: Quantified immunoblot time-course measurements (`Raw_Data` sheet).
