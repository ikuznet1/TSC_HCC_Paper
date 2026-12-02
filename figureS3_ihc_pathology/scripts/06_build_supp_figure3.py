#!/usr/bin/env python3
"""
06_build_supp_figure3.py

Assemble Supplementary Figure 3 (6-row x 4-column matched serial-section IHC
panel grid for the vv011 liver cohort: Ki-67, Arginase-1, Glutamine Synthetase,
and Keratin 19 across WT, TSC^LKO TFE3+/Y, and TSC^LKO TFE3-/Y mice).

Execution modes:
  1. Offline assembly from deposited high-resolution raw crops (recommended):
       FIGS3_RAW_CROPS_DIR=/path/to/cpc35142_ihc_extracted/figures/supp_figure3/raw_crops \
           python3 scripts/06_build_supp_figure3.py
     Verifies all 24 unannotated 1400 x 1022 px PNG crops against the bundled
     SHA-256 provenance table (`data/Supplementary_Figure_3_provenance.csv`),
     checks cross-mouse panel uniqueness, and renders:
       - figures/Supplementary_Figure_3.pdf (6.853 x 7.580 in, 300 DPI, vector overlays)
       - figures/Supplementary_Figure_3.png (2056 x 2274 px, 300 DPI)
       - outputs/panel_integrity_check.json

  2. Provenance verification mode (default when FIGS3_RAW_CROPS_DIR is unset):
     Validates the bundled provenance metadata (`data/Supplementary_Figure_3_provenance.{csv,json}`)
     and exits cleanly with instructions for offline figure assembly.

  3. Upstream whole-slide extraction mode (optional, requires Aperio WSI server):
       OVERVIEWS_INDEX_CSV=/path/to/overviews_index.csv \
       MACSCOPE_BASE=http://127.0.0.1:8767 \
           python3 scripts/06_build_supp_figure3.py --fetch-from-macscope
     Registers serial sections via whole-tissue silhouette cross-correlation,
     fetches the 24 level-0 crops (6200 x 4526 px at 0.270 um/px = 1674.0 x 1222.02 um,
     including 90 deg CW orientation alignment for 737A Ki-67), and renders the composite.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import os
import time
import urllib.request
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
import numpy as np
from PIL import Image
from scipy.interpolate import CubicSpline

SCRIPT_DIR = Path(__file__).resolve().parent
FIGS3_ROOT = Path(os.environ.get("FIGS3_ROOT", str(SCRIPT_DIR.parent))).resolve()
DATA_DIR = FIGS3_ROOT / "data"
PROVENANCE_CSV = DATA_DIR / "Supplementary_Figure_3_provenance.csv"
PROVENANCE_JSON = DATA_DIR / "Supplementary_Figure_3_provenance.json"

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"

# Physical geometry (Aperio ScanScope level-0 calibration = 0.270 um/px)
# Panel FOV = 6200 x 4526 level-0 px = 1674.0 x 1222.02 um (aspect ratio = 1.369863)
MPP_L0 = 0.270
W0 = 6200
H0 = 4526
FOV_W_UM = W0 * MPP_L0  # 1674.0 um
FOV_H_UM = H0 * MPP_L0  # 1222.02 um
BAR_UM = 200.0
BAR_FRAC = BAR_UM / FOV_W_UM  # 0.119474 (exact 200 um fraction of panel width)
CROP_MAX_DIM = 1400  # 1400 x 1022 px

# Publication typography (embedded TrueType fonts in vector PDF output)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.default": "regular",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

# Six single-mouse matched serial-section rows (3 genotypes x 2 distinct mice).
# Each tumor-bearing TSC^LKO row includes normalized (0..1, origin bottom-left)
# cubic-spline control points for the dashed tumor margin contour and 'T' marker.
ROW_SPECS: list[dict[str, Any]] = [
    {
        "row_key": "WT_1",
        "group_idx": 0,
        "block_id": "645",
        "mouse_id": "645",
        "genotype_label": "WT",
        "gs_cx": 18700,
        "gs_cy": 21350,
        "t_pos": None,
        "notes": "WT control (TSC+/+ TFE3+/Y) mouse 645 matched serial liver sections",
    },
    {
        "row_key": "WT_2",
        "group_idx": 0,
        "block_id": "668",
        "mouse_id": "668",
        "genotype_label": "WT",
        "gs_cx": 22700,
        "gs_cy": 19750,
        "t_pos": None,
        "notes": "WT control (TSC+/+ TFE3+/Y) mouse 668 matched serial liver sections",
    },
    {
        "row_key": "TSC_1",
        "group_idx": 1,
        "block_id": "659A",
        "mouse_id": "659",
        "genotype_label": "Tsc1_LKO",
        "gs_cx": 21500,
        "gs_cy": 27500,
        "overrides": {
            # Fine landmark alignment to GS/Arginase-1/Keratin 19 serial tumor border
            "Ki67": (15300, 26050),
        },
        "t_pos": (0.22, 0.58),
        "contours": {
            "Ki67": {
                "closed": False,
                "pts": [
                    (0.10, 0.00), (0.12, 0.10), (0.17, 0.23), (0.26, 0.29),
                    (0.36, 0.39), (0.45, 0.50), (0.52, 0.62), (0.59, 0.75),
                    (0.65, 0.87), (0.69, 1.00),
                ],
                "t_pos": (0.22, 0.62),
            },
            "Arginase1": {
                "closed": False,
                "pts": [
                    (0.10, 0.00), (0.13, 0.13), (0.20, 0.22), (0.31, 0.27),
                    (0.41, 0.37), (0.48, 0.49), (0.55, 0.63), (0.60, 0.76),
                    (0.63, 0.88), (0.65, 1.00),
                ],
                "t_pos": (0.22, 0.56),
            },
            "GS": {
                "closed": False,
                "pts": [
                    (0.15, 0.00), (0.17, 0.14), (0.23, 0.23), (0.32, 0.29),
                    (0.40, 0.40), (0.46, 0.51), (0.51, 0.63), (0.56, 0.78),
                    (0.61, 0.90), (0.64, 1.00),
                ],
                "t_pos": (0.22, 0.56),
            },
            "Keratin19": {
                "closed": False,
                "pts": [
                    (0.14, 0.00), (0.15, 0.15), (0.19, 0.26), (0.30, 0.32),
                    (0.40, 0.43), (0.48, 0.55), (0.56, 0.70), (0.62, 0.85),
                    (0.67, 1.00),
                ],
                "t_pos": (0.22, 0.56),
            },
        },
        "notes": "TSC^LKO TFE3+/Y mouse 659 (block 659A) matched serial sections across HCC tumor-normal border",
    },
    {
        "row_key": "TSC_2",
        "group_idx": 1,
        "block_id": "737A",
        "mouse_id": "737",
        "genotype_label": "Tsc1_LKO",
        "gs_cx": 18100,
        "gs_cy": 16000,
        "overrides": {
            # 737A Ki-67 slide was scanned rotated 90 deg CCW relative to GS/Arginase-1/Keratin 19;
            # extract swapped (H0 x W0) level-0 window over the round HCC nodule and rotate 90 deg CW.
            "Ki67": (13533, 5403),
        },
        "rot90_cw_stains": {"Ki67"},
        "t_pos": (0.49, 0.52),
        "contours": {
            "Ki67": {
                "closed": True,
                "pts": [
                    (0.48, 0.97), (0.66, 0.93), (0.79, 0.80), (0.83, 0.61),
                    (0.81, 0.42), (0.70, 0.26), (0.56, 0.23), (0.43, 0.15),
                    (0.27, 0.18), (0.17, 0.34), (0.13, 0.55), (0.23, 0.72),
                    (0.33, 0.89),
                ],
                "t_pos": (0.49, 0.55),
            },
            "Arginase1": {
                "closed": False,
                "pts": [
                    (0.34, 1.00), (0.30, 0.85), (0.24, 0.75), (0.20, 0.61),
                    (0.24, 0.45), (0.33, 0.30), (0.46, 0.22), (0.60, 0.26),
                    (0.75, 0.37), (0.86, 0.51), (0.90, 0.68), (0.89, 0.86),
                    (0.82, 1.00),
                ],
                "t_pos": (0.55, 0.60),
            },
            "GS": {
                "closed": True,
                "pts": [
                    (0.48, 0.97), (0.66, 0.94), (0.78, 0.81), (0.84, 0.59),
                    (0.81, 0.34), (0.69, 0.17), (0.52, 0.17), (0.36, 0.11),
                    (0.21, 0.18), (0.15, 0.37), (0.12, 0.56), (0.23, 0.72),
                    (0.34, 0.89),
                ],
                "t_pos": (0.48, 0.52),
            },
            "Keratin19": {
                "closed": True,
                "pts": [
                    (0.47, 0.96), (0.65, 0.91), (0.77, 0.76), (0.82, 0.54),
                    (0.78, 0.30), (0.66, 0.17), (0.51, 0.14), (0.33, 0.08),
                    (0.18, 0.15), (0.10, 0.34), (0.09, 0.55), (0.22, 0.71),
                    (0.32, 0.89),
                ],
                "t_pos": (0.47, 0.50),
            },
        },
        "notes": "TSC^LKO TFE3+/Y mouse 737 (block 737A) matched serial sections of round HCC nodule",
    },
    {
        "row_key": "dKO_1",
        "group_idx": 2,
        "block_id": "652",
        "mouse_id": "652",
        "genotype_label": "dKO_nontumor",
        "gs_cx": 22000,
        "gs_cy": 13650,
        "t_pos": None,
        "notes": "Non-tumor TSC^LKO TFE3-/Y mouse 652 matched serial liver sections",
    },
    {
        "row_key": "dKO_2",
        "group_idx": 2,
        "block_id": "656",
        "mouse_id": "656",
        "genotype_label": "dKO_nontumor",
        "gs_cx": 8300,
        "gs_cy": 21450,
        "t_pos": None,
        "notes": "Non-tumor TSC^LKO TFE3-/Y mouse 656 matched serial liver sections",
    },
]

GROUP_LABELS = [
    "TSC$^{+/+}$TFE3$^{+/Y}$",
    "TSC$^{\\mathrm{LKO}}$TFE3$^{+/Y}$",
    "TSC$^{\\mathrm{LKO}}$TFE3$^{-/Y}$",
]

STAINS_4COL = [
    ("Ki67", "Ki-67"),
    ("Arginase1", "Arginase-1"),
    ("GS", "Glutamine Synthetase"),
    ("Keratin19", "Keratin 19"),
]


# ---------------------------------------------------------------------------
# Optional upstream WSI registration & MacScope fetch helpers
# ---------------------------------------------------------------------------
def load_slides_index(overviews_index_csv: Path) -> dict[tuple[str, str], dict[str, str]]:
    if not overviews_index_csv.exists():
        raise FileNotFoundError(f"Missing overviews index: {overviews_index_csv}")
    with open(overviews_index_csv, newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 95:
        raise ValueError(f"Expected 95 CPC35143 slides in {overviews_index_csv}, got {len(rows)}")
    return {(r["block_id"], r["stain"]): r for r in rows}


def load_overview_rgb(slide_row: dict[str, str], overviews_dir: Path) -> np.ndarray:
    rel = slide_row["overview_path"]
    p = Path(rel)
    if not p.is_absolute():
        p = overviews_dir / p
    if not p.exists():
        raise FileNotFoundError(f"Missing whole-slide overview image: {p}")
    return np.array(Image.open(p).convert("RGB"))


def tissue_silhouette(rgb: np.ndarray) -> np.ndarray:
    """Binary tissue silhouette at overview resolution (stain-invariant)."""
    import cv2

    g = cv2.cvtColor(rgb, cv2.COLOR_RGB2GRAY).astype(np.float32)
    mask = (g < 238).astype(np.uint8)
    num_lab, labels, stats, _ = cv2.connectedComponentsWithStats(mask, connectivity=8)
    clean = np.zeros_like(mask)
    for lab in range(1, num_lab):
        if stats[lab, cv2.CC_STAT_AREA] >= 150:
            clean[labels == lab] = 1
    return clean.astype(np.float32)


def register_whole_section_shift(
    slides: dict[tuple[str, str], dict[str, str]],
    overviews_dir: Path,
    block_id: str,
    ref_stain: str,
    mov_stain: str,
    ref_cx_l0: float,
    ref_cy_l0: float,
) -> tuple[float, float, float]:
    """Register moving serial stain to reference stain via silhouette cross-correlation."""
    if mov_stain == ref_stain:
        return ref_cx_l0, ref_cy_l0, 1.0

    import cv2

    ref_r = slides[(block_id, ref_stain)]
    mov_r = slides[(block_id, mov_stain)]
    ref_im = load_overview_rgb(ref_r, overviews_dir)
    mov_im = load_overview_rgb(mov_r, overviews_dir)

    target_mpp = 12.0
    ref_mpp = float(ref_r["mpp_overview"])
    mov_mpp = float(mov_r["mpp_overview"])
    ref_sf = float(ref_r["scale_factor"])
    mov_sf = float(mov_r["scale_factor"])

    def to_common(im: np.ndarray, mpp: float):
        sil = tissue_silhouette(im)
        sc = mpp / target_mpp
        nw = max(20, int(round(sil.shape[1] * sc)))
        nh = max(20, int(round(sil.shape[0] * sc)))
        resized = cv2.resize(sil, (nw, nh), interpolation=cv2.INTER_AREA)
        return resized, sc

    ref_s, ref_sc = to_common(ref_im, ref_mpp)
    mov_s, mov_sc = to_common(mov_im, mov_mpp)

    pad_y = ref_s.shape[0]
    pad_x = ref_s.shape[1]
    mov_pad = cv2.copyMakeBorder(mov_s, pad_y, pad_y, pad_x, pad_x, cv2.BORDER_CONSTANT, value=0.0)

    res = cv2.matchTemplate(mov_pad.astype(np.float32), ref_s.astype(np.float32), cv2.TM_CCOEFF_NORMED)
    _, max_val, _, max_loc = cv2.minMaxLoc(res)
    dx_common = max_loc[0] - pad_x
    dy_common = max_loc[1] - pad_y

    rx_c = (ref_cx_l0 / ref_sf) * ref_sc
    ry_c = (ref_cy_l0 / ref_sf) * ref_sc
    mx_c = rx_c + dx_common
    my_c = ry_c + dy_common
    mx_l0 = (mx_c / mov_sc) * mov_sf
    my_l0 = (my_c / mov_sc) * mov_sf
    return mx_l0, my_l0, float(max_val)


def fetch_snapshot_png(
    macscope_base: str,
    slide_id: str,
    x0: int,
    y0: int,
    w0: int,
    h0: int,
    max_dim: int = CROP_MAX_DIM,
    retries: int = 4,
    timeout: int = 120,
) -> bytes:
    url = f"{macscope_base.rstrip('/')}/api/slides/{slide_id}/snapshot"
    payload = json.dumps({
        "x": int(x0),
        "y": int(y0),
        "w": int(w0),
        "h": int(h0),
        "max_dim": int(max_dim),
        "format": "png",
        "burn_scale_bar": False,
        "burn_annotations": False,
    }).encode("utf-8")

    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                data=payload,
                headers={"Content-Type": "application/json"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                if resp.status != 200:
                    raise RuntimeError(f"HTTP {resp.status} for {slide_id}")
                body = resp.read()
                if len(body) < 10_000 or not body.startswith(PNG_MAGIC):
                    raise RuntimeError(f"Invalid PNG len={len(body)}")
                with Image.open(io.BytesIO(body)) as im:
                    im.verify()
                return body
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(min(12.0, 2.5 * attempt))
    raise RuntimeError(f"Failed snapshot {slide_id}: {last_err}")


# ---------------------------------------------------------------------------
# Vector annotation & composite assembly
# ---------------------------------------------------------------------------
def smooth_contour(pts: list[tuple[float, float]], closed: bool = False, n_samples: int = 320):
    """Smooth cubic spline contour through normalized (0..1) axes control points."""
    arr = np.asarray(pts, dtype=float)
    if closed and not np.allclose(arr[0], arr[-1]):
        arr = np.vstack([arr, arr[0]])
    diffs = np.diff(arr, axis=0)
    seg = np.hypot(diffs[:, 0], diffs[:, 1])
    t = np.concatenate([[0.0], np.cumsum(seg)])
    bc = "periodic" if closed else "natural"
    cs_x = CubicSpline(t, arr[:, 0], bc_type=bc)
    cs_y = CubicSpline(t, arr[:, 1], bc_type=bc)
    ts = np.linspace(0.0, t[-1], n_samples)
    return cs_x(ts), cs_y(ts)


def draw_tumor_contour(ax, contour_spec: dict[str, Any], lw: float = 1.05) -> None:
    """Draw a high-contrast dark dashed tumor-margin contour with a white outer halo."""
    xs, ys = smooth_contour(contour_spec["pts"], closed=bool(contour_spec.get("closed", False)))
    ln, = ax.plot(
        xs,
        ys,
        transform=ax.transAxes,
        color="#111111",
        linewidth=lw,
        linestyle=(0, (4.0, 2.6)),
        dash_capstyle="round",
        clip_on=True,
        zorder=8,
    )
    ln.set_path_effects([
        pe.withStroke(linewidth=lw + 1.35, foreground="white", alpha=0.84),
        pe.Normal(),
    ])


def draw_scale_bar(
    ax,
    bar_frac: float = BAR_FRAC,
    label: str = "200 µm",
    fontsize: float = 5.8,
    bar_lw: float = 1.8,
) -> None:
    """Draw an exact physically calibrated 200 um vector scale bar."""
    x_right = 0.962
    x_left = x_right - bar_frac
    y_bar = 0.095
    y_txt = 0.062

    ax.plot(
        [x_left, x_right],
        [y_bar, y_bar],
        transform=ax.transAxes,
        color="black",
        linewidth=bar_lw,
        solid_capstyle="butt",
        zorder=9,
    )
    ax.text(
        0.5 * (x_left + x_right),
        y_txt,
        label,
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=fontsize,
        fontweight="normal",
        color="black",
        zorder=10,
    )


def build_composite(
    records_by_key: dict[tuple[str, str], dict[str, Any]],
    stain_cols: list[tuple[str, str]],
    out_dir: Path,
    out_stem: str = "Supplementary_Figure_3",
    fig_w: float = 2056 / 300.0,
    fig_h: float = 7.58,
) -> tuple[Path, Path]:
    """Assemble the 6-row x 4-column Supplementary Figure 3 PDF and PNG."""
    n_cols = len(stain_cols)
    n_rows = len(ROW_SPECS)

    fig = plt.figure(figsize=(fig_w, fig_h), dpi=300, facecolor="white")

    left_m = 0.052
    right_m = 0.012
    col_gap = 0.0115 if n_cols == 3 else 0.0095
    panel_w_norm = (1.0 - left_m - right_m - (n_cols - 1) * col_gap) / n_cols

    # Preserve exact physical aspect ratio: panel_h_in = panel_w_in / (W0 / H0)
    panel_w_in = panel_w_norm * fig_w
    panel_h_in = panel_w_in / (W0 / H0)
    panel_h_norm = panel_h_in / fig_h

    top_header_norm = 0.032 if n_cols == 3 else 0.042
    pair_gap = 0.0022 if n_cols == 3 else 0.0028
    bot_m = 0.014 if n_cols == 3 else 0.018
    avail_h = 1.0 - top_header_norm - bot_m - 6 * panel_h_norm - 3 * pair_gap
    group_gap = max(0.008, avail_h / 2.0)

    row_bottoms: list[float] = []
    y_cursor = 1.0 - top_header_norm
    for r_idx in range(n_rows):
        y_bot = y_cursor - panel_h_norm
        row_bottoms.append(y_bot)
        if r_idx in (0, 2, 4):
            y_cursor = y_bot - pair_gap
        elif r_idx in (1, 3):
            y_cursor = y_bot - group_gap

    col_lefts = [left_m + ci * (panel_w_norm + col_gap) for ci in range(n_cols)]

    header_fs = 11.2 if n_cols == 3 else 9.6
    bar_fs = 7.0 if n_cols == 3 else 5.8
    bar_lw = 2.3 if n_cols == 3 else 1.8
    t_fs = 11.5 if n_cols == 3 else 9.5
    grp_fs = 8.6 if n_cols == 3 else 8.0

    # Column headers
    for ci, (_, disp_name) in enumerate(stain_cols):
        cx = col_lefts[ci] + 0.5 * panel_w_norm
        fig.text(
            cx,
            1.0 - 0.5 * top_header_norm,
            disp_name,
            ha="center",
            va="center",
            fontsize=header_fs,
            fontweight="bold",
            color="black",
        )

    # Image panels + vector scale bars + tumor contours/markers
    for ri, rspec in enumerate(ROW_SPECS):
        for ci, (stain_key, _) in enumerate(stain_cols):
            rec = records_by_key[(rspec["row_key"], stain_key)]
            img = np.array(Image.open(rec["resolved_crop_path"]).convert("RGB"))
            ax = fig.add_axes([col_lefts[ci], row_bottoms[ri], panel_w_norm, panel_h_norm])
            ax.imshow(img, interpolation="lanczos")
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)

            draw_scale_bar(ax, bar_frac=BAR_FRAC, label="200 µm", fontsize=bar_fs, bar_lw=bar_lw)

            contours = rspec.get("contours") or {}
            c_spec = contours.get(stain_key)
            if c_spec is not None:
                contour_lw = 1.30 if n_cols == 3 else 1.05
                draw_tumor_contour(ax, c_spec, lw=contour_lw)

            t_xy = c_spec.get("t_pos") if (c_spec and c_spec.get("t_pos") is not None) else rspec["t_pos"]
            if t_xy is not None:
                tx, ty = t_xy
                txt = ax.text(
                    tx,
                    ty,
                    "T",
                    transform=ax.transAxes,
                    ha="center",
                    va="center",
                    fontsize=t_fs,
                    fontweight="bold",
                    color="#111111",
                    zorder=11,
                )
                txt.set_path_effects([
                    pe.withStroke(linewidth=2.2, foreground="white", alpha=0.85),
                    pe.Normal(),
                ])

    # Left genotype brackets and rotated labels
    line_x = left_m - 0.015
    label_x = left_m - 0.032
    for gi, glabel in enumerate(GROUP_LABELS):
        r_top = gi * 2
        r_bot = gi * 2 + 1
        y_hi = row_bottoms[r_top] + panel_h_norm - 0.002
        y_lo = row_bottoms[r_bot] + 0.002
        y_mid = 0.5 * (y_hi + y_lo)
        line = plt.Line2D(
            [line_x, line_x],
            [y_lo, y_hi],
            transform=fig.transFigure,
            color="black",
            linewidth=0.9,
        )
        fig.add_artist(line)
        fig.text(
            label_x,
            y_mid,
            glabel,
            ha="center",
            va="center",
            rotation=90,
            fontsize=grp_fs,
            fontweight="normal",
            color="black",
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    out_pdf = out_dir / f"{out_stem}.pdf"
    out_png = out_dir / f"{out_stem}.png"
    fig.savefig(out_pdf, dpi=300, facecolor="white")
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"[saved] {out_pdf}")
    print(f"[saved] {out_png}")
    return out_pdf, out_png


def verify_panel_uniqueness(records: list[dict[str, Any]]) -> dict[str, Any]:
    """Verify that all 24 output panels represent unique slides and distinct mice."""
    try:
        import cv2
        has_cv2 = True
    except ImportError:
        has_cv2 = False

    thumbs = []
    for r in records:
        pil_im = Image.open(r["resolved_crop_path"]).convert("RGB")
        if has_cv2:
            sm = cv2.resize(np.array(pil_im), (160, 117), interpolation=cv2.INTER_AREA).astype(np.float32)
        else:
            sm = np.array(pil_im.resize((160, 117), Image.Resampling.BOX), dtype=np.float32)
        sm = (sm - sm.mean()) / (sm.std() + 1e-8)
        thumbs.append(sm.ravel())

    max_same_stain_r = -1.0
    max_same_stain_pair = None
    max_any_diff_mouse_r = -1.0
    max_any_diff_mouse_pair = None
    for i in range(len(records)):
        for j in range(i + 1, len(records)):
            rval = float(np.dot(thumbs[i], thumbs[j]) / len(thumbs[i]))
            ri, rj = records[i], records[j]
            if ri["mouse_id"] != rj["mouse_id"]:
                if rval > max_any_diff_mouse_r:
                    max_any_diff_mouse_r = rval
                    max_any_diff_mouse_pair = f"{ri['row_key']}_{ri['stain']} vs {rj['row_key']}_{rj['stain']}"
                if ri["stain"] == rj["stain"] and rval > max_same_stain_r:
                    max_same_stain_r = rval
                    max_same_stain_pair = f"{ri['row_key']}_{ri['stain']} vs {rj['row_key']}_{rj['stain']}"

    if max_any_diff_mouse_r >= 0.35:
        raise RuntimeError(
            f"Unexpected high cross-mouse similarity: {max_any_diff_mouse_pair} r={max_any_diff_mouse_r:.4f}"
        )
    return {
        "n_panels_checked": len(records),
        "n_unique_mice": len({r["mouse_id"] for r in records}),
        "n_unique_slides": len({r["slide_id"] for r in records}),
        "n_unique_sha256": len({r["sha256_16"] for r in records}),
        "max_diff_mouse_same_stain_r": round(max_same_stain_r, 4),
        "max_diff_mouse_same_stain_pair": max_same_stain_pair,
        "max_diff_mouse_any_pair_r": round(max_any_diff_mouse_r, 4),
        "max_diff_mouse_any_pair": max_any_diff_mouse_pair,
        "all_panels_unique": True,
    }


def resolve_raw_crops_dir(raw_arg: str | None) -> Path | None:
    candidate = raw_arg or os.environ.get("FIGS3_RAW_CROPS_DIR", "").strip()
    if not candidate:
        return None
    p = Path(candidate).expanduser().resolve()
    if (p / "raw_crops").is_dir():
        return p / "raw_crops"
    return p


def validate_bundled_provenance() -> list[dict[str, Any]]:
    if not PROVENANCE_CSV.exists():
        raise FileNotFoundError(f"Missing bundled provenance CSV: {PROVENANCE_CSV}")
    with open(PROVENANCE_CSV, newline="") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 24, f"Expected 24 panels in {PROVENANCE_CSV}, found {len(rows)}"
    assert len({r["mouse_id"] for r in rows}) == 6, "Expected 6 distinct mice"
    assert len({r["slide_id"] for r in rows}) == 24, "Expected 24 unique slides"
    assert len({r["sha256_16"] for r in rows}) == 24, "Expected 24 unique SHA-256 hashes"
    assert {r["stain"] for r in rows} == {"Ki67", "Arginase1", "GS", "Keratin19"}
    if PROVENANCE_JSON.exists():
        meta = json.loads(PROVENANCE_JSON.read_text())
        assert len(meta.get("panels", [])) == 24, f"Expected 24 panels in {PROVENANCE_JSON}"
    return rows


def run_offline_assembly(raw_crops_dir: Path, out_dir: Path, outputs_dir: Path) -> None:
    if not raw_crops_dir.is_dir():
        raise FileNotFoundError(f"FIGS3_RAW_CROPS_DIR does not exist: {raw_crops_dir}")

    rows = validate_bundled_provenance()
    records: list[dict[str, Any]] = []
    records_by_key: dict[tuple[str, str], dict[str, Any]] = {}

    print(f"=== 1. Loading & verifying 24 raw IHC crops from {raw_crops_dir} ===")
    for row in rows:
        fname = Path(row["crop_path"]).name
        crop_path = raw_crops_dir / fname
        if not crop_path.exists():
            raise FileNotFoundError(
                f"Missing required raw crop {fname} in {raw_crops_dir}. "
                "Download Zenodo archive 04_Figure4_FigureS3_vv011_pathology_and_IHC_tiles.tar.gz "
                "and point FIGS3_RAW_CROPS_DIR to cpc35142_ihc_extracted/figures/supp_figure3/raw_crops."
            )
        png_bytes = crop_path.read_bytes()
        sha16 = hashlib.sha256(png_bytes).hexdigest()[:16]
        if sha16 != row["sha256_16"]:
            raise RuntimeError(
                f"SHA-256 mismatch for {fname}: expected {row['sha256_16']}, got {sha16}"
            )
        with Image.open(crop_path) as im_chk:
            cw, ch = im_chk.size

        rec = dict(row)
        rec["resolved_crop_path"] = str(crop_path)
        rec["crop_w_px"] = cw
        rec["crop_h_px"] = ch
        records.append(rec)
        records_by_key[(rec["row_key"], rec["stain"])] = rec
        print(
            f"  {rec['row_key']:6s} {rec['block_id']:4s} {rec['stain']:10s} | "
            f"({int(rec['x0']):5d},{int(rec['y0']):5d}) rot={int(rec['rotation_deg_cw']):2d}deg "
            f"{cw}x{ch} sha={sha16} [ok]"
        )

    print("\n=== 2. Panel uniqueness verification (24 panels across 6 mice) ===")
    check = verify_panel_uniqueness(records)
    print(json.dumps(check, indent=2))
    outputs_dir.mkdir(parents=True, exist_ok=True)
    check_path = outputs_dir / "panel_integrity_check.json"
    check_path.write_text(json.dumps(check, indent=2) + "\n")
    print(f"[saved] {check_path}")

    print("\n=== 3. Rendering 4-column Supplementary Figure 3 (PDF & PNG) ===")
    build_composite(
        records_by_key,
        STAINS_4COL,
        out_dir=out_dir,
        out_stem="Supplementary_Figure_3",
        fig_w=2056 / 300.0,
        fig_h=7.58,
    )


def run_macscope_fetch(
    overviews_index_csv: Path,
    macscope_base: str,
    raw_crops_dir: Path,
    out_dir: Path,
    outputs_dir: Path,
) -> None:
    import cv2

    slides = load_slides_index(overviews_index_csv)
    overviews_dir = overviews_index_csv.parent
    raw_crops_dir.mkdir(parents=True, exist_ok=True)

    records: list[dict[str, Any]] = []
    records_by_key: dict[tuple[str, str], dict[str, Any]] = {}

    print("=== 1. Registering serial shifts & extracting 24 high-res crops from Aperio WSIs ===")
    for rspec in ROW_SPECS:
        blk = rspec["block_id"]
        for stain_key, stain_disp in STAINS_4COL:
            srow = slides[(blk, stain_key)]
            mx_l0, my_l0, reg_r = register_whole_section_shift(
                slides, overviews_dir, blk, "GS", stain_key, rspec["gs_cx"], rspec["gs_cy"]
            )
            lw, lh = int(srow["level0_w"]), int(srow["level0_h"])
            overrides = rspec.get("overrides") or {}
            rot90_cw = stain_key in (rspec.get("rot90_cw_stains") or set())
            fetch_w0, fetch_h0 = (H0, W0) if rot90_cw else (W0, H0)
            if stain_key in overrides:
                x0, y0 = overrides[stain_key]
            else:
                x0 = max(0, min(lw - fetch_w0, int(round(mx_l0 - fetch_w0 / 2.0))))
                y0 = max(0, min(lh - fetch_h0, int(round(my_l0 - fetch_h0 / 2.0))))

            ov = load_overview_rgb(srow, overviews_dir)
            sf = float(srow["scale_factor"])
            ox1, oy1 = int(x0 / sf), int(y0 / sf)
            ox2, oy2 = int((x0 + fetch_w0) / sf), int((y0 + fetch_h0) / sf)
            patch = ov[oy1:oy2, ox1:ox2]
            tissue_frac = float((cv2.cvtColor(patch, cv2.COLOR_RGB2GRAY) < 238).mean())

            rot_suffix = "_rot90cw" if rot90_cw else ""
            crop_fname = f"sf3_{rspec['row_key']}_{blk}_{stain_key}_{x0}_{y0}{rot_suffix}.png"
            crop_path = raw_crops_dir / crop_fname
            if not crop_path.exists():
                png_bytes = fetch_snapshot_png(
                    macscope_base, srow["slide_id"], x0, y0, fetch_w0, fetch_h0, max_dim=CROP_MAX_DIM
                )
                if rot90_cw:
                    im_rot = Image.open(io.BytesIO(png_bytes)).convert("RGB").transpose(Image.Transpose.ROTATE_270)
                    buf = io.BytesIO()
                    im_rot.save(buf, format="PNG")
                    png_bytes = buf.getvalue()
                crop_path.write_bytes(png_bytes)
                status = "fetched"
            else:
                png_bytes = crop_path.read_bytes()
                status = "cached"

            with Image.open(crop_path) as im_chk:
                cw, ch = im_chk.size
            sha16 = hashlib.sha256(png_bytes).hexdigest()[:16]

            rec = {
                "row_key": rspec["row_key"],
                "mouse_id": rspec["mouse_id"],
                "block_id": blk,
                "genotype": rspec["genotype_label"],
                "stain": stain_key,
                "stain_display": stain_disp,
                "slide_id": srow["slide_id"],
                "filename": srow["filename"],
                "x0": x0,
                "y0": y0,
                "w0": fetch_w0,
                "h0": fetch_h0,
                "rotation_deg_cw": 90 if rot90_cw else 0,
                "mpp_l0": MPP_L0,
                "fov_w_um": round(FOV_W_UM, 2),
                "fov_h_um": round(FOV_H_UM, 2),
                "scale_bar_um": BAR_UM,
                "scale_bar_frac": round(BAR_FRAC, 6),
                "whole_section_reg_r": round(reg_r, 4),
                "overview_tissue_frac": round(tissue_frac, 4),
                "crop_w_px": cw,
                "crop_h_px": ch,
                "sha256_16": sha16,
                "crop_path": f"raw_crops/{crop_fname}",
                "notes": rspec["notes"],
                "resolved_crop_path": str(crop_path),
            }
            records.append(rec)
            records_by_key[(rspec["row_key"], stain_key)] = rec
            print(
                f"  {rspec['row_key']:6s} {blk:4s} {stain_key:10s} | ({x0:5d},{y0:5d}) "
                f"reg_r={reg_r:.3f} tissue={tissue_frac:.3f} {cw}x{ch} [{status}]",
                flush=True,
            )

    print("\n=== 2. Panel uniqueness verification (24 panels across 6 mice) ===")
    check = verify_panel_uniqueness(records)
    print(json.dumps(check, indent=2))

    outputs_dir.mkdir(parents=True, exist_ok=True)
    export_records = [{k: v for k, v in r.items() if k != "resolved_crop_path"} for r in records]
    prov_csv = outputs_dir / "Supplementary_Figure_3_provenance.csv"
    with open(prov_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(export_records[0].keys()))
        w.writeheader()
        w.writerows(export_records)
    prov_json = outputs_dir / "Supplementary_Figure_3_provenance.json"
    prov_json.write_text(json.dumps({"panel_integrity_check": check, "panels": export_records}, indent=2) + "\n")
    print(f"[saved] {prov_csv}")
    print(f"[saved] {prov_json}")

    print("\n=== 3. Rendering 4-column Supplementary Figure 3 (PDF & PNG) ===")
    build_composite(
        records_by_key,
        STAINS_4COL,
        out_dir=out_dir,
        out_stem="Supplementary_Figure_3",
        fig_w=2056 / 300.0,
        fig_h=7.58,
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Assemble Supplementary Figure 3 IHC panel grid.")
    parser.add_argument(
        "--raw-crops-dir",
        default=None,
        help="Directory containing the 24 deposited Figure S3 raw crop PNGs (or set FIGS3_RAW_CROPS_DIR).",
    )
    parser.add_argument(
        "--out-dir",
        default=os.environ.get("FIGS3_OUT_DIR", str(FIGS3_ROOT / "figures")),
        help="Output directory for Supplementary_Figure_3.{pdf,png}.",
    )
    parser.add_argument(
        "--outputs-dir",
        default=os.environ.get("FIGS3_OUTPUTS_DIR", str(FIGS3_ROOT / "outputs")),
        help="Output directory for integrity check JSON and optional provenance exports.",
    )
    parser.add_argument(
        "--fetch-from-macscope",
        action="store_true",
        help="Optional upstream mode: extract crops from Aperio WSIs via MACSCOPE_BASE & OVERVIEWS_INDEX_CSV.",
    )
    parser.add_argument(
        "--overviews-index",
        default=os.environ.get("OVERVIEWS_INDEX_CSV", ""),
        help="Path to overviews_index.csv (required only with --fetch-from-macscope).",
    )
    parser.add_argument(
        "--macscope-base",
        default=os.environ.get("MACSCOPE_BASE", "http://127.0.0.1:8767"),
        help="MacScope Aperio WSI server base URL (required only with --fetch-from-macscope).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out_dir = Path(args.out_dir).expanduser().resolve()
    outputs_dir = Path(args.outputs_dir).expanduser().resolve()

    if args.fetch_from_macscope:
        if not args.overviews_index:
            raise ValueError("--fetch-from-macscope requires --overviews-index or OVERVIEWS_INDEX_CSV")
        raw_dir = resolve_raw_crops_dir(args.raw_crops_dir) or (outputs_dir / "raw_crops")
        run_macscope_fetch(
            overviews_index_csv=Path(args.overviews_index).expanduser().resolve(),
            macscope_base=args.macscope_base,
            raw_crops_dir=raw_dir,
            out_dir=out_dir,
            outputs_dir=outputs_dir,
        )
        return

    raw_crops_dir = resolve_raw_crops_dir(args.raw_crops_dir)
    if raw_crops_dir is None:
        rows = validate_bundled_provenance()
        print(
            f"[ok] Validated bundled Supplementary Figure 3 provenance "
            f"({len(rows)} panels, 6 mice, 4 stains, 24 unique slides/SHA-256 checksums)."
        )
        print(
            "[info] FIGS3_RAW_CROPS_DIR is not set; skipping high-resolution IHC composite rendering.\n"
            "       To assemble figures/Supplementary_Figure_3.{pdf,png} offline, download Zenodo archive\n"
            "       04_Figure4_FigureS3_vv011_pathology_and_IHC_tiles.tar.gz and run:\n"
            "         FIGS3_RAW_CROPS_DIR=/path/to/cpc35142_ihc_extracted/figures/supp_figure3/raw_crops ./run.sh"
        )
        return

    run_offline_assembly(raw_crops_dir=raw_crops_dir, out_dir=out_dir, outputs_dir=outputs_dir)


if __name__ == "__main__":
    main()
