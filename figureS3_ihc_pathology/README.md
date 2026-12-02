# Figure S3 — Matched Serial-Section Liver IHC Characterization (`vv011` / CPC35143)

Reproduces the 6-row × 4-column Supplementary Figure 3 immunohistochemistry grid
(`Ki-67`, `Arginase-1`, `Glutamine Synthetase`, and `Keratin 19`) across 6 distinct
`vv011` mice (2 `TSC+/+ TFE3+/Y` WT, 2 tumor-bearing `TSC^LKO TFE3+/Y`, and 2
non-tumor `TSC^LKO TFE3-/Y`), including physically calibrated 200 µm vector scale
bars and cubic-spline dashed tumor-margin contours (`T`).

## Run

### 1. Bundled provenance check (default, no external downloads required)
```bash
./run.sh
```
Validates `data/Supplementary_Figure_3_provenance.{csv,json}` (24 panels, 6 mice,
4 stains, 24 unique Aperio slide IDs and SHA-256 checksums) and exits cleanly with
status `0`.

### 2. Full offline figure assembly from deposited Zenodo raw crops
Download and extract Zenodo archive `04_Figure4_FigureS3_vv011_pathology_and_IHC_tiles.tar.gz`
(which contains the 24 unannotated `1400 × 1022` px source crops under
`cpc35142_ihc_extracted/figures/supp_figure3/raw_crops/` alongside all 95 whole-slide
overview PNGs), then run:

```bash
FIGS3_RAW_CROPS_DIR=/path/to/cpc35142_ihc_extracted/figures/supp_figure3/raw_crops ./run.sh
```

This verifies every crop's SHA-256 checksum and cross-mouse uniqueness, and generates:
- `figures/Supplementary_Figure_3.pdf` (`6.853 × 7.580` in, 300 DPI, vector overlays & TrueType text)
- `figures/Supplementary_Figure_3.png` (`2056 × 2274` px, 300 DPI)
- `outputs/panel_integrity_check.json`

### 3. Upstream extraction from raw Aperio `.scn` whole-slide scans (optional)
If connected to the Aperio ImageServer via MacScope, crops can also be re-extracted
from level-0 `.scn` slides using whole-tissue silhouette registration:

```bash
OVERVIEWS_INDEX_CSV=/path/to/outputs/overviews/overviews_index.csv \
MACSCOPE_BASE=http://127.0.0.1:8767 \
  ./run.sh --fetch-from-macscope
```

## Contents
- `scripts/06_build_supp_figure3.py`: Offline Figure S3 composite builder (with optional upstream WSI registration/fetch mode).
- `data/Supplementary_Figure_3_provenance.{csv,json}`: Exact panel-level slide provenance (Aperio slide ID, `.scn` filename, level-0 crop coordinates `x0, y0, w0, h0`, clockwise rotation, physical FOV `1674.0 × 1222.02 µm` at `0.270 µm/px`, `200 µm` scale-bar fraction `0.119474`, relative crop path, and SHA-256 checksum).
- `run.sh`: Entry-point wrapper script.
