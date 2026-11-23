# Figure 7 — Cell-Surface GPNMB Flow Cytometry & Anti-GPNMB CAR-T Killing (Panels A & C)

## Run
```bash
./run.sh                                          # Panel C (xCELLigence killing curves)
FLOW_DATA_DIR=/path/to/flow_workspaces ./run.sh   # Panels A + C (requires FlowJo .wsp/.fcs)
```

## Contents
- `scripts/01_gpnmb_flow_and_killing.R`: Plots xCELLigence real-time cytotoxicity curves with 95% CI ribbons for Donors 1 & 2 (Panel C) from bundled `data/GPNMB_Killing_Donor_{1,2}.csv`, and optionally renders FlowJo surface-GPNMB PE (`586_15 YG-A`) density histograms (Panel A) when `FLOW_DATA_DIR` is provided.
- `data/`: `GPNMB_Killing_Donor_1.csv` and `GPNMB_Killing_Donor_2.csv`.
