# Figure 7 — Cell-Surface GPNMB Flow Cytometry & Anti-GPNMB CAR-T Killing (Panels A, C & D)

## Run
```bash
# Panels 7C & 7D (xCELLigence real-time cytotoxicity curves from bundled CSVs)
./run.sh

# Panels 7A, 7C & 7D (also regenerates all 10 Panel 7A flow cytometry histograms;
# requires FlowJo .wsp/.fcs files from Zenodo Archive 07 and Bioconductor packages
# flowCore, CytoML, and flowWorkspace)
FLOW_DATA_DIR=/path/to/07_Figure7_GPNMB_flow_FCS_and_CART_killing/GPNMB ./run.sh
```

## Contents
- `scripts/01_gpnmb_flow_and_killing.R`:
  - **Panel 7A** (when `FLOW_DATA_DIR` is set): Parses FlowJo `.wsp`/`.fcs` files (`586_15 YG-A` PE channel, `Single Cells` gate; acquired on a BD LSRFortessa) using `flowCore`, `CytoML`, and `flowWorkspace` and exports density histograms (`figures/Fig7A_GPNMB_<line>.pdf`) for all 10 HCC lines:
    - 8 TSC-intact lines (`SNU182`, `SNU387`, `SNU398`, `PLC`, `SKHEP1`, `Li-7`, `HUH6`, `HUH7`) from `241223_GPNMB_HCCcellines/` (Dec 23, 2024; goat anti-GPNMB AF2550 1:50 + anti-goat-PE 1:100). Note: the raw workspace for SNU387 carries the filename typo `SNU837.wsp` (Tubes 016–018) and is exported cleanly as `Fig7A_GPNMB_SNU387.pdf`. (An optional antibody-matched Dec 2024 `SNU878.wsp` validation run is retained in Zenodo Archive 07.)
    - 2 TSC-null lines (`SNU878`, `SNU886`) from `djb_250402_CR011-2_SNU878_SNU886/` (Apr 2, 2025; CR011-2 1:500 + anti-rabbit-PE 1:100; legacy folder name `djb_250402_CR011-2_THP1-SKMEL5-SNU878-866` is also auto-detected).
  - **Panels 7C & 7D** (out-of-the-box from bundled `data/`): Plots stacked Donor 1 & Donor 2 xCELLigence real-time cytotoxicity curves with consistent **±95% CI** ribbons (`1.96 * SD / sqrt(n)`) using exact per-condition replicate well counts:
    - `figures/Fig7C_SNU182_killing.pdf` — Panel 7C (`SNU182`, raw lab code `DA478`; Oct 13, 2025; Donors `649` & `659`; E:T `2:1, 1:1, 0.5:1, 0.25:1`; y-axis `0–4`).
    - `figures/Fig7D_SNU878_killing.pdf` — Panel 7D left (`SNU878`; Mar 11, 2025; Donors `Sheldon` & `Amy`; E:T `4:1, 2:1, 1:1, 0.5:1`; y-axis `0–15`).
    - `figures/Fig7D_SNU886_killing.pdf` — Panel 7D right (`SNU886`, raw lab code `DA498`; Oct 13, 2025; Donors `649` & `659`; E:T `2:1, 1:1, 0.5:1, 0.25:1`; y-axis `0–15`).
- `data/`:
  - `SNU182_Killing_Donor_1.csv`, `SNU182_Killing_Donor_2.csv`: Raw unshifted xCELLigence impedance extracted from Columns A–M of `251013DA478_SNU182_GPNMBCART.xlsx` (`Sheet3` = Donor 649, `Sheet4` = Donor 659; without the manual Excel offset).
  - `GPNMB_Killing_Donor_1.csv`, `GPNMB_Killing_Donor_2.csv`: Raw xCELLigence impedance from `250318_SNU878_G2_Sheldon_Amy.xlsx` (`Sheet1` = Donor `Sheldon`, `Sheet2` = Donor `Amy`).
  - `SNU886_Killing_Donor_1.csv`, `SNU886_Killing_Donor_2.csv`: Raw unshifted xCELLigence impedance extracted from Columns A–M of `251013DA498_SNU886_GPNMBCART.xlsx` (`Sheet3` = Donor 649, `Sheet4` = Donor 659; without the manual Excel offset).
