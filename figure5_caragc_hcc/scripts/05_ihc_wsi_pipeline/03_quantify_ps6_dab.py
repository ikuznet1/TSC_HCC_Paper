#!/usr/bin/env python3
"""
03_quantify_ps6_dab.py

Rigorous H-DAB IHC quantification of pS6 across all 39 CPC59402 liver slides
(38 verified vv061 slides in primary cohort + Slide33/W34 logged with exclude_flag=True
for full provenance; Macenko stain vectors fitted strictly on the 38 verified slides).

Implements:
  - Per-slide brightfield glass white-point (I0) calibration (p95, plus median/p98 QC
    and fixed I0=255 sensitivity)
  - Empirically calibrated tissue envelope segmentation (excluding outer dust, filling
    enclosed lumens/vessels so edge erosion acts strictly on true tissue/capsule edges)
    and valid parenchyma masking (excluding empty white vessel lumens & extreme black
    ink/dust while retaining pale lavender coagulative necrosis / faint H-only tissue)
  - Capsule / edge-artifact physical erosion sweep: 0, 50, 100, 200, 300 um, plus
    rim (0-150 um) vs interior (>=200 um) quantification
  - Deep radial distance profile (0-200, 200-500, 500-1000, >1000 um + fine rim bins)
    to test central fixation/hypoxia gradient vs localized negative zones
  - pS6-negative zone characterization (fraction/area at DAB < 0.10 & < 0.15, largest
    contiguous negative patch area, Hematoxylin OD & Residual OD & tissue depth inside
    negative vs positive zones to distinguish coagulative necrosis from viable tissue)
  - Viable / stained-compartment DAB OD (within DAB >= 0.10, >= 0.15, >= 0.20) across
    both per-slide summary and the full sensitivity sweep table
  - Color deconvolution:
      1. Primary: Ruifrok & Johnston (2001) H-DAB + orthogonal Residual matrix
      2. Sensitivity: Macenko/SVD data-driven H-DAB vectors (pooled 38-slide & per-batch)
      3. Model-free cross-checks: RGB brownness (OD_B - OD_R) and HSV brown %
  - Spatial heterogeneity (250 um tile-grid IQR/CV, P90-P10, Sarle bimodality, exact
    Hartigan dip test)
  - Diagnostic QC mask overlay PNGs for 9 informative slides (including 4435 & 4433)

Follows .living/conventions/robust-analysis/analysis-conventions.md (strict execution).
"""

from __future__ import annotations

import json
import math
import warnings
import os
from pathlib import Path
from typing import Dict, List, Tuple

import cv2
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage, stats

# Promote runtime warnings (divide-by-zero, invalid values) to errors per strict execution
warnings.filterwarnings("error", category=RuntimeWarning)

SEED = 42

BASE_DIR = Path(os.environ.get("FIG5_ROOT", str(Path(__file__).resolve().parents[2])))
MASTER_TABLE_PATH = BASE_DIR / "outputs" / "cpc59402_master_table.csv"
OVERVIEWS_DIR = BASE_DIR / "outputs" / "overviews"
OVERVIEWS_INDEX_CSV = OVERVIEWS_DIR / "overviews_index.csv"
OVERVIEWS_INDEX_JSON = OVERVIEWS_DIR / "overviews_index.json"

OUT_PER_SLIDE_CSV = BASE_DIR / "outputs" / "ps6_quant_per_slide.csv"
OUT_SWEEPS_CSV = BASE_DIR / "outputs" / "ps6_sensitivity_sweeps.csv"
OUT_STAIN_VECTORS_JSON = BASE_DIR / "outputs" / "ps6_stain_vectors.json"
QC_MASKS_DIR = BASE_DIR / "figures" / "qc_masks"

# Analysis parameters (explicitly documented)
EROSION_DISTANCES_UM = [0, 50, 100, 200, 300]
PRIMARY_EROSION_UM = 200
RIM_MAX_UM = 150.0
FINE_RADIAL_BINS_UM = [(0, 50), (50, 100), (100, 150), (150, 200), (200, 300), (300, 1e9)]
DEEP_RADIAL_BINS_UM = [
    ("0_200", 0.0, 200.0),
    ("200_500", 200.0, 500.0),
    ("500_1000", 500.0, 1000.0),
    ("gt1000", 1000.0, 1e9),
]

OD_THRESHOLDS = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]
HSCORE_CUTOFFS = {
    "std": (0.10, 0.25, 0.45),
    "low": (0.05, 0.15, 0.30),
    "high": (0.15, 0.30, 0.50),
}
GRID_TILE_UM = 250.0
MIN_TILE_VALID_FRAC = 0.50

# Empirically calibrated segmentation thresholds (verified on Slide32/4435, Slide17/4433, Slide36/4562):
# - Brightfield glass & empty vessel lumens have lum >= 250, chroma <= 3, OD_norm <= 0.012
# - Pale lavender coagulative necrosis (4435) has lum ~ 232, chroma ~ 7, OD_norm p10/50 = 0.030/0.062
GLASS_MIN_LUM = 240.0
GLASS_MAX_CHROMA = 8.0
ROUGH_OD_THRESH = 0.022
ROUGH_CHROMA_THRESH = 8.0
VALID_OD_NORM_MIN = 0.022
LUMEN_MAX_CHROMA = 5.0
BLACK_ARTIFACT_MAX_LUM = 22.0
BLACK_ARTIFACT_MAX_CHROMA = 18.0
MIN_COMPONENT_AREA_MM2 = 0.10
ENVELOPE_CLOSING_RADIUS_UM = 25.0


# ---------------------------------------------------------------------------
# Color deconvolution matrices
# ---------------------------------------------------------------------------
def build_stain_matrix(h_vec: np.ndarray, d_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Build 3x3 row-normalized H-DAB-Residual stain matrix and its inverse.

    Row 0: Hematoxylin (unit vector)
    Row 1: DAB (unit vector)
    Row 2: Residual = unit(H x D), strictly orthogonal to the H-DAB plane
    """
    h = np.asarray(h_vec, dtype=np.float64)
    d = np.asarray(d_vec, dtype=np.float64)
    h = h / np.linalg.norm(h)
    d = d / np.linalg.norm(d)
    r = np.cross(h, d)
    r_norm = np.linalg.norm(r)
    assert r_norm > 0.1, f"Degenerate stain vectors (|H x D|={r_norm:.4f})"
    r = r / r_norm
    M = np.vstack([h, d, r])
    M_inv = np.linalg.inv(M)
    err = np.max(np.abs(M @ M_inv - np.eye(3)))
    assert err < 1e-10, f"Stain matrix inversion error {err:.2e}"
    return M, M_inv


# Standard Ruifrok & Johnston (2001) H-DAB vectors (ImageJ / QuPath H-DAB)
H_RUIFROK_RAW = np.array([0.650, 0.704, 0.286], dtype=np.float64)
D_RUIFROK_RAW = np.array([0.268, 0.570, 0.776], dtype=np.float64)
M_RUIFROK, M_RUIFROK_INV = build_stain_matrix(H_RUIFROK_RAW, D_RUIFROK_RAW)


def rgb_to_od(rgb: np.ndarray, i0: np.ndarray) -> np.ndarray:
    """Convert uint8 RGB image (..., 3) to Beer-Lambert optical density using I0."""
    i0_arr = np.asarray(i0, dtype=np.float64)
    assert i0_arr.shape == (3,) and np.all(i0_arr > 100.0) and np.all(i0_arr <= 255.0), (
        f"Implausible I0 white-point: {i0_arr}"
    )
    rgb_f = rgb.astype(np.float64)
    ratio = np.clip(np.maximum(rgb_f, 1.0) / i0_arr, 1.0 / 255.0, 1.0)
    return -np.log10(ratio)


def deconvolve_od(od: np.ndarray, m_inv: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Deconvolve OD (..., 3) into (H_od, DAB_od_raw, Residual_od)."""
    c = od @ m_inv
    return c[..., 0], c[..., 1], c[..., 2]


def fit_macenko_stain_vectors(
    od_pixels: np.ndarray,
    alpha_pct: float = 1.0,
    min_od_norm: float = 0.15,
    max_od_norm: float = 2.50,
) -> Dict[str, object]:
    """Estimate H and DAB stain vectors from pooled OD pixels via SVD (Macenko 2009)."""
    assert od_pixels.ndim == 2 and od_pixels.shape[1] == 3
    od_norm = np.linalg.norm(od_pixels, axis=1)
    keep = (od_norm >= min_od_norm) & (od_norm <= max_od_norm)
    od_filt = od_pixels[keep]
    assert len(od_filt) >= 5000, (
        f"Too few stained pixels for Macenko SVD: {len(od_filt)} (from {len(od_pixels)})"
    )

    gram = (od_filt.T @ od_filt) / float(len(od_filt))
    eigvals, eigvecs = np.linalg.eigh(gram)
    order = np.argsort(eigvals)[::-1]
    eigvals = eigvals[order]
    eigvecs = eigvecs[:, order]
    explained_2d = float((eigvals[0] + eigvals[1]) / np.sum(eigvals))
    assert explained_2d > 0.95, f"Top 2 singular vectors explain only {explained_2d:.4f} of OD energy"

    v1 = eigvecs[:, 0].copy()
    v2 = eigvecs[:, 1].copy()
    if np.dot(v1, od_filt.mean(axis=0)) < 0:
        v1 = -v1

    proj1 = od_filt @ v1
    proj2 = od_filt @ v2
    phi = np.arctan2(proj2, proj1)

    min_phi = float(np.percentile(phi, alpha_pct))
    max_phi = float(np.percentile(phi, 100.0 - alpha_pct))

    vec_a = np.cos(min_phi) * v1 + np.sin(min_phi) * v2
    vec_b = np.cos(max_phi) * v1 + np.sin(max_phi) * v2
    if np.sum(vec_a) < 0:
        vec_a = -vec_a
    if np.sum(vec_b) < 0:
        vec_b = -vec_b
    vec_a = vec_a / np.linalg.norm(vec_a)
    vec_b = vec_b / np.linalg.norm(vec_b)

    h_ref = M_RUIFROK[0]
    d_ref = M_RUIFROK[1]

    if float(np.dot(vec_a, h_ref) + np.dot(vec_b, d_ref)) >= float(np.dot(vec_b, h_ref) + np.dot(vec_a, d_ref)):
        h_est, d_est = vec_a, vec_b
    else:
        h_est, d_est = vec_b, vec_a

    cos_h = float(np.dot(h_est, h_ref))
    cos_d = float(np.dot(d_est, d_ref))
    assert cos_h > 0.85 and cos_d > 0.85, (
        f"Macenko vectors diverge sharply from H-DAB reference: "
        f"cos(H)={cos_h:.4f}, cos(D)={cos_d:.4f}, H={h_est}, D={d_est}"
    )

    M, M_inv = build_stain_matrix(h_est, d_est)
    return {
        "H": h_est.tolist(),
        "D": d_est.tolist(),
        "R": M[2].tolist(),
        "M": M,
        "M_inv": M_inv,
        "n_pixels_used": int(len(od_filt)),
        "explained_2d_energy": explained_2d,
        "angle_to_ruifrok_H_deg": float(np.degrees(np.arccos(np.clip(cos_h, -1.0, 1.0)))),
        "angle_to_ruifrok_D_deg": float(np.degrees(np.arccos(np.clip(cos_d, -1.0, 1.0)))),
        "angle_between_H_and_D_deg": float(np.degrees(np.arccos(np.clip(np.dot(h_est, d_est), -1.0, 1.0)))),
    }


# ---------------------------------------------------------------------------
# Tissue segmentation & white-point calibration
# ---------------------------------------------------------------------------
def segment_slide_overview(rgb: np.ndarray, mpp_overview: float) -> Dict[str, object]:
    """Segment brightfield liver overview into glass background, tissue envelope,
    valid parenchyma (retaining pale necrotic tissue while excluding true empty vessel
    lumens & black dust/ink), and physical Euclidean distance from tissue edge.
    """
    assert rgb.ndim == 3 and rgb.shape[2] == 3 and rgb.dtype == np.uint8, (
        f"Expected uint8 RGB image, got shape={rgb.shape}, dtype={rgb.dtype}"
    )
    h, w, _ = rgb.shape
    rgb_f = rgb.astype(np.float64)
    R, G, B = rgb_f[..., 0], rgb_f[..., 1], rgb_f[..., 2]

    lum = 0.299 * R + 0.587 * G + 0.114 * B
    chroma = np.max(rgb_f, axis=2) - np.min(rgb_f, axis=2)

    exact_white = (rgb[..., 0] == 255) & (rgb[..., 1] == 255) & (rgb[..., 2] == 255)
    exact_black = (rgb[..., 0] <= 5) & (rgb[..., 1] <= 5) & (rgb[..., 2] <= 5)
    frac_exact_255 = float(np.mean(exact_white))

    cand_glass = (lum >= GLASS_MIN_LUM) & (chroma <= GLASS_MAX_CHROMA) & (~exact_black)
    cand_glass_no255 = cand_glass & (~exact_white)

    if frac_exact_255 > 0.005 and int(np.sum(cand_glass_no255)) >= 5000:
        glass_candidates = cand_glass_no255
        excluded_255_for_i0 = True
    else:
        glass_candidates = cand_glass
        excluded_255_for_i0 = False

    n_cand_glass = int(np.sum(glass_candidates))
    assert n_cand_glass >= 1000, (
        f"Too few candidate glass background pixels ({n_cand_glass}) in overview {w}x{h}"
    )

    # Pass 1: Rough background luminance -> initial foreground tissue mask
    l_bg_rough = float(np.percentile(lum[glass_candidates], 95.0))
    od_rough = -np.log10(np.clip(np.maximum(lum, 1.0) / l_bg_rough, 1.0 / 255.0, 1.0))

    black_dust_mask = (
        ((lum < BLACK_ARTIFACT_MAX_LUM) & (chroma < BLACK_ARTIFACT_MAX_CHROMA))
        | ((rgb[..., 0] < 12) & (rgb[..., 1] < 12) & (rgb[..., 2] < 12))
    )

    rough_fg = (
        ((od_rough >= ROUGH_OD_THRESH) | (chroma >= ROUGH_CHROMA_THRESH))
        & (~exact_black)
        & (~black_dust_mask)
    )

    px_area_mm2 = (mpp_overview / 1000.0) ** 2
    min_comp_px = max(20, int(round(MIN_COMPONENT_AREA_MM2 / px_area_mm2)))

    n_labels, labels, stats_cc, _ = cv2.connectedComponentsWithStats(rough_fg.astype(np.uint8), connectivity=8)
    keep_fg = np.zeros((h, w), dtype=bool)
    for lbl in range(1, n_labels):
        if stats_cc[lbl, cv2.CC_STAT_AREA] >= min_comp_px:
            keep_fg[labels == lbl] = True

    assert int(np.sum(keep_fg)) >= 1000, (
        f"Tissue segmentation retained too few pixels ({int(np.sum(keep_fg))})"
    )

    # Macroscopic tissue envelope for capsule/edge erosion:
    # Close tiny (~25 um) capsule fissures and fill strictly enclosed lumens/vessels/cysts
    close_rad_px = max(1, int(round(ENVELOPE_CLOSING_RADIUS_UM / mpp_overview)))
    close_kernel = cv2.getStructuringElement(
        cv2.MORPH_ELLIPSE, (2 * close_rad_px + 1, 2 * close_rad_px + 1)
    )
    closed = cv2.morphologyEx(keep_fg.astype(np.uint8), cv2.MORPH_CLOSE, close_kernel) > 0
    tissue_envelope = ndimage.binary_fill_holes(closed)

    # Pass 2: Calibrate white-point I0 strictly from outer brightfield glass away from tissue
    dilate_rad_px = max(2, int(round(30.0 / mpp_overview)))
    dilate_kernel = cv2.getStructuringElement(
        cv2.MORPH_ELLIPSE, (2 * dilate_rad_px + 1, 2 * dilate_rad_px + 1)
    )
    near_tissue = cv2.dilate(tissue_envelope.astype(np.uint8), dilate_kernel) > 0
    outer_glass = (~near_tissue) & glass_candidates
    if int(np.sum(outer_glass)) < 1000:
        outer_glass = (~tissue_envelope) & glass_candidates
    n_outer_glass = int(np.sum(outer_glass))
    assert n_outer_glass >= 500, f"Insufficient outer glass pixels ({n_outer_glass}) for I0 calibration"

    bg_rgb = rgb_f[outer_glass]
    i0_p95 = np.percentile(bg_rgb, 95.0, axis=0)
    i0_p98 = np.percentile(bg_rgb, 98.0, axis=0)
    i0_med = np.median(bg_rgb, axis=0)

    od_cal = rgb_to_od(rgb, i0_p95)
    od_norm = np.linalg.norm(od_cal, axis=2)

    # Valid tissue parenchyma inside envelope:
    #   - Excludes true empty glass-like lumens/vessels/vacuoles (od_norm < 0.022 & chroma < 5)
    #   - Retains pale lavender coagulative necrosis (od_norm ~ 0.03-0.08, chroma ~ 6-12)
    #   - Excludes extreme black dust/ink artifacts
    lumen_in_envelope = tissue_envelope & (od_norm < VALID_OD_NORM_MIN) & (chroma < LUMEN_MAX_CHROMA)
    dark_artifact_in_envelope = tissue_envelope & (black_dust_mask | exact_black)
    valid_tissue = tissue_envelope & (~lumen_in_envelope) & (~dark_artifact_in_envelope)

    n_env = int(np.sum(tissue_envelope))
    n_valid = int(np.sum(valid_tissue))
    assert n_valid >= 500, f"Valid tissue mask has only {n_valid} px"

    dist_um = ndimage.distance_transform_edt(tissue_envelope) * float(mpp_overview)

    return {
        "tissue_envelope": tissue_envelope,
        "valid_tissue": valid_tissue,
        "lumen_in_envelope": lumen_in_envelope,
        "dark_artifact_in_envelope": dark_artifact_in_envelope,
        "outer_glass": outer_glass,
        "dist_um": dist_um,
        "max_tissue_depth_um": float(np.max(dist_um)),
        "i0_p95": i0_p95,
        "i0_p98": i0_p98,
        "i0_med": i0_med,
        "n_outer_glass": n_outer_glass,
        "frac_exact_255": frac_exact_255,
        "excluded_255_for_i0": excluded_255_for_i0,
        "px_area_mm2": px_area_mm2,
        "tissue_envelope_area_mm2": n_env * px_area_mm2,
        "frac_lumen_in_envelope": float(np.sum(lumen_in_envelope)) / float(n_env),
        "frac_dark_artifact_in_envelope": float(np.sum(dark_artifact_in_envelope)) / float(n_env),
    }


# ---------------------------------------------------------------------------
# Spatial heterogeneity & exact Hartigan dip statistic
# ---------------------------------------------------------------------------
def _gcm_indices(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    hull: List[int] = []
    for i in range(len(x)):
        while len(hull) >= 2:
            i1, i2 = hull[-2], hull[-1]
            if (y[i2] - y[i1]) * (x[i] - x[i2]) >= (y[i] - y[i2]) * (x[i2] - x[i1]):
                hull.pop()
            else:
                break
        hull.append(i)
    return np.array(hull, dtype=np.int64)


def _lcm_indices(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    hull: List[int] = []
    for i in range(len(x)):
        while len(hull) >= 2:
            i1, i2 = hull[-2], hull[-1]
            if (y[i2] - y[i1]) * (x[i] - x[i2]) <= (y[i] - y[i2]) * (x[i2] - x[i1]):
                hull.pop()
            else:
                break
        hull.append(i)
    return np.array(hull, dtype=np.int64)


def hartigan_dip_stat(values: np.ndarray) -> float:
    """Exact Hartigan & Hartigan (1985) dip statistic D(F_n) on 1D array."""
    x = np.sort(np.asarray(values, dtype=np.float64))
    n = len(x)
    if n < 4 or x[-1] == x[0]:
        return 0.0

    low = 0
    high = n - 1
    dip = 0.0

    while high - low > 1:
        xs = x[low : high + 1]
        ys_low = np.arange(low, high + 1, dtype=np.float64) / float(n)
        ys_high = np.arange(low + 1, high + 2, dtype=np.float64) / float(n)

        gcm_idx = _gcm_indices(xs, ys_low)
        lcm_idx = _lcm_indices(xs, ys_high)
        g_vals = np.interp(xs, xs[gcm_idx], ys_low[gcm_idx])
        l_vals = np.interp(xs, xs[lcm_idx], ys_high[lcm_idx])

        d_gcm = float(np.max(l_vals[gcm_idx] - ys_low[gcm_idx]))
        d_lcm = float(np.max(ys_high[lcm_idx] - g_vals[lcm_idx]))
        d_curr = max(d_gcm, d_lcm)
        if d_curr <= dip:
            break

        if d_gcm >= d_lcm:
            k_rel = int(gcm_idx[int(np.argmax(l_vals[gcm_idx] - ys_low[gcm_idx]))])
            lcm_after = lcm_idx[lcm_idx >= k_rel]
            new_low = low + k_rel
            new_high = low + int(lcm_after[0]) if len(lcm_after) > 0 else high
        else:
            k_rel = int(lcm_idx[int(np.argmax(ys_high[lcm_idx] - g_vals[lcm_idx]))])
            gcm_before = gcm_idx[gcm_idx <= k_rel]
            new_low = low + int(gcm_before[-1]) if len(gcm_before) > 0 else low
            new_high = low + k_rel

        left_gap = 0.0
        if new_low > low:
            xl = x[low : new_low + 1]
            yl_hi = np.arange(low + 1, new_low + 2, dtype=np.float64) / float(n)
            yl_lo = np.arange(low, new_low + 1, dtype=np.float64) / float(n)
            gl = _gcm_indices(xl, yl_lo)
            left_gap = float(np.max(yl_hi - np.interp(xl, xl[gl], yl_lo[gl])))
        right_gap = 0.0
        if new_high < high:
            xr = x[new_high : high + 1]
            yr_hi = np.arange(new_high + 1, high + 2, dtype=np.float64) / float(n)
            yr_lo = np.arange(new_high, high + 1, dtype=np.float64) / float(n)
            lr = _lcm_indices(xr, yr_hi)
            right_gap = float(np.max(np.interp(xr, xr[lr], yr_hi[lr]) - yr_lo))

        dip = max(dip, left_gap, right_gap)
        if new_low == low and new_high == high:
            dip = max(dip, d_curr)
            break
        low, high = new_low, new_high

    return 0.5 * dip


def hartigan_dip_pvalue(values: np.ndarray, n_perm: int = 500, rng: np.random.Generator | None = None) -> Tuple[float, float]:
    n = len(values)
    if n < 10:
        return float("nan"), float("nan")
    dip_obs = hartigan_dip_stat(values)
    if rng is None:
        rng = np.random.default_rng(SEED)
    null_dips = np.empty(n_perm, dtype=np.float64)
    for i in range(n_perm):
        null_dips[i] = hartigan_dip_stat(rng.uniform(0.0, 1.0, size=n))
    return dip_obs, float((np.sum(null_dips >= dip_obs) + 1) / (n_perm + 1))


def sarle_bimodality_coeff(values: np.ndarray) -> float:
    n = len(values)
    if n < 4 or float(np.std(values)) < 1e-12:
        return float("nan")
    g = float(stats.skew(values, bias=False))
    k_excess = float(stats.kurtosis(values, fisher=True, bias=False))
    denom = k_excess + 3.0 * ((n - 1) ** 2) / float((n - 2) * (n - 3))
    if denom <= 0:
        return float("nan")
    return float((g * g + 1.0) / denom)


def compute_spatial_grid_metrics(
    dab_map: np.ndarray,
    interior_mask: np.ndarray,
    mpp_overview: float,
    tile_um: float = GRID_TILE_UM,
    rng: np.random.Generator | None = None,
) -> Dict[str, float]:
    h, w = dab_map.shape
    step = max(5, int(round(tile_um / mpp_overview)))
    tile_means: List[float] = []
    for y0 in range(0, h - step + 1, step):
        for x0 in range(0, w - step + 1, step):
            m_sub = interior_mask[y0 : y0 + step, x0 : x0 + step]
            if float(np.mean(m_sub)) >= MIN_TILE_VALID_FRAC:
                d_sub = dab_map[y0 : y0 + step, x0 : x0 + step][m_sub]
                tile_means.append(float(np.mean(d_sub)))

    arr = np.array(tile_means, dtype=np.float64)
    n_tiles = len(arr)
    if n_tiles < 5:
        raise ValueError(
            f"Too few valid {tile_um} um spatial tiles ({n_tiles}) for heterogeneity metrics"
        )
    mean_t = float(np.mean(arr))
    std_t = float(np.std(arr, ddof=1))
    p10, p25, p50, p75, p90 = [float(x) for x in np.percentile(arr, [10, 25, 50, 75, 90])]
    dip_stat, dip_p = hartigan_dip_pvalue(arr, n_perm=500, rng=rng)
    return {
        "n_grid_tiles_250um": int(n_tiles),
        "tile_dab_mean_of_means": mean_t,
        "tile_dab_mean_std": std_t,
        "tile_dab_mean_iqr": p75 - p25,
        "tile_dab_mean_cv": std_t / mean_t if mean_t > 1e-6 else float("nan"),
        "tile_dab_p10": p10,
        "tile_dab_p90": p90,
        "tile_dab_p90_minus_p10": p90 - p10,
        "tile_dab_skewness": float(stats.skew(arr, bias=False)),
        "tile_dab_bimodality_coeff": sarle_bimodality_coeff(arr),
        "tile_dab_hartigan_dip": dip_stat,
        "tile_dab_hartigan_dip_p": dip_p,
        "tile_frac_low_lt010": float(np.mean(arr < 0.10)),
        "tile_frac_high_gt030": float(np.mean(arr > 0.30)),
    }


def compute_negative_zone_metrics(
    dab_map: np.ndarray,
    hem_map: np.ndarray,
    res_raw: np.ndarray,
    interior_mask: np.ndarray,
    dist_um: np.ndarray,
    mpp_overview: float,
    px_area_mm2: float,
) -> Dict[str, float]:
    """Quantify pS6-negative tissue zones (DAB < 0.10 & < 0.15), contiguous negative
    patch geometry, and Hematoxylin/Residual/depth signatures in negative vs positive zones
    (to separate coagulative necrosis/karyolysis from viable pS6-negative tissue).
    """
    n_int = int(np.sum(interior_mask))
    neg010 = interior_mask & (dab_map < 0.10)
    neg015 = interior_mask & (dab_map < 0.15)
    pos015 = interior_mask & (dab_map >= 0.15)

    n_neg010 = int(np.sum(neg010))
    n_neg015 = int(np.sum(neg015))
    n_pos015 = int(np.sum(pos015))

    # Contiguous negative patches (light 25 um opening prevents chaining tiny 1-2px gaps)
    open_r = max(1, int(round(25.0 / mpp_overview)))
    open_k = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * open_r + 1, 2 * open_r + 1))
    neg_opened = cv2.morphologyEx(neg010.astype(np.uint8), cv2.MORPH_OPEN, open_k)
    n_cc, _, cc_stats, _ = cv2.connectedComponentsWithStats(neg_opened, connectivity=8)
    cc_areas_mm2 = [float(cc_stats[i, cv2.CC_STAT_AREA]) * px_area_mm2 for i in range(1, n_cc)]
    largest_cc_mm2 = max(cc_areas_mm2) if cc_areas_mm2 else 0.0
    n_patches_gt05 = int(sum(a >= 0.50 for a in cc_areas_mm2))

    # Hematoxylin, Residual, and depth comparison between negative (<0.10) and positive (>=0.15) zones
    if n_neg010 >= 50:
        nh = hem_map[neg010]
        neg_hem_mean = float(np.mean(nh))
        neg_hem_med = float(np.median(nh))
        neg_hem_std = float(np.std(nh))
        neg_hem_p90 = float(np.percentile(nh, 90.0))
        neg_res_abs = float(np.mean(np.abs(res_raw[neg010])))
        neg_depth_mean = float(np.mean(dist_um[neg010]))
    else:
        neg_hem_mean = neg_hem_med = neg_hem_std = neg_hem_p90 = neg_res_abs = neg_depth_mean = float("nan")

    if n_pos015 >= 50:
        ph = hem_map[pos015]
        pos_hem_mean = float(np.mean(ph))
        pos_hem_med = float(np.median(ph))
        pos_res_abs = float(np.mean(np.abs(res_raw[pos015])))
        pos_depth_mean = float(np.mean(dist_um[pos015]))
    else:
        pos_hem_mean = pos_hem_med = pos_res_abs = pos_depth_mean = float("nan")

    neg_to_pos_hem_ratio = (
        neg_hem_mean / pos_hem_mean
        if (not math.isnan(neg_hem_mean) and not math.isnan(pos_hem_mean) and pos_hem_mean > 1e-6)
        else float("nan")
    )
    neg_minus_pos_depth = (
        neg_depth_mean - pos_depth_mean
        if (not math.isnan(neg_depth_mean) and not math.isnan(pos_depth_mean))
        else float("nan")
    )

    return {
        "neg_frac_lt010_pct": 100.0 * float(n_neg010) / float(n_int),
        "neg_frac_lt015_pct": 100.0 * float(n_neg015) / float(n_int),
        "neg_area_mm2_lt010": float(n_neg010) * px_area_mm2,
        "neg_area_mm2_lt015": float(n_neg015) * px_area_mm2,
        "neg_largest_cc_area_mm2": largest_cc_mm2,
        "neg_largest_cc_frac_of_interior_pct": 100.0 * largest_cc_mm2 / (float(n_int) * px_area_mm2),
        "n_neg_patches_gt05mm2": n_patches_gt05,
        "neg_zone_hem_mean": neg_hem_mean,
        "neg_zone_hem_median": neg_hem_med,
        "neg_zone_hem_std": neg_hem_std,
        "neg_zone_hem_p90": neg_hem_p90,
        "pos_zone_hem_mean": pos_hem_mean,
        "pos_zone_hem_median": pos_hem_med,
        "neg_to_pos_hem_ratio": neg_to_pos_hem_ratio,
        "neg_zone_res_abs_mean": neg_res_abs,
        "pos_zone_res_abs_mean": pos_res_abs,
        "neg_zone_mean_depth_um": neg_depth_mean,
        "pos_zone_mean_depth_um": pos_depth_mean,
        "neg_minus_pos_depth_um": neg_minus_pos_depth,
    }


# ---------------------------------------------------------------------------
# Summary statistics for a given channel & mask
# ---------------------------------------------------------------------------
def compute_dab_summary(
    dab_clipped: np.ndarray,
    mask: np.ndarray,
    hem_clipped: np.ndarray | None = None,
    res_raw: np.ndarray | None = None,
    px_area_mm2: float = 1.0,
    total_valid_px_e0: int = 1,
) -> Dict[str, float]:
    """Compute whole-region AND viable/positive-compartment DAB metrics on masked pixels."""
    n_px = int(np.sum(mask))
    assert n_px > 0, "Empty mask passed to compute_dab_summary"
    d = dab_clipped[mask]
    p10, p25, p50, p75, p90, p95 = [float(v) for v in np.percentile(d, [10, 25, 50, 75, 90, 95])]
    d_mean = float(np.mean(d))
    out: Dict[str, float] = {
        "n_valid_px": n_px,
        "area_mm2": float(n_px) * px_area_mm2,
        "frac_retained": float(n_px) / float(total_valid_px_e0),
        "dab_mean": d_mean,
        "dab_std": float(np.std(d)),
        "dab_median": p50,
        "dab_iqr": p75 - p25,
        "dab_p10": p10,
        "dab_p25": p25,
        "dab_p75": p75,
        "dab_p90": p90,
        "dab_p95": p95,
    }
    # Viable / stained-compartment DAB OD (excluding necrotic / DAB-negative zones)
    for thr, tag in [(0.10, "ge010"), (0.15, "ge015"), (0.20, "ge020")]:
        sel = d >= thr
        if int(np.sum(sel)) >= 20:
            dv = d[sel]
            out[f"viable_dab_mean_{tag}"] = float(np.mean(dv))
            out[f"viable_dab_median_{tag}"] = float(np.median(dv))
        else:
            out[f"viable_dab_mean_{tag}"] = float("nan")
            out[f"viable_dab_median_{tag}"] = float("nan")

    if hem_clipped is not None:
        h = hem_clipped[mask]
        h_mean = float(np.mean(h))
        h_med = float(np.median(h))
        out["hem_mean"] = h_mean
        out["hem_median"] = h_med
        out["hem_iqr"] = float(np.percentile(h, 75) - np.percentile(h, 25))
        out["dab_hem_ratio_mean"] = d_mean / h_mean if h_mean > 1e-6 else float("nan")
        out["dab_hem_ratio_median"] = p50 / h_med if h_med > 1e-6 else float("nan")
    else:
        out["hem_mean"] = float("nan")
        out["hem_median"] = float("nan")
        out["hem_iqr"] = float("nan")
        out["dab_hem_ratio_mean"] = float("nan")
        out["dab_hem_ratio_median"] = float("nan")

    if res_raw is not None:
        r = res_raw[mask]
        out["res_abs_mean"] = float(np.mean(np.abs(r)))
        out["res_abs_p95"] = float(np.percentile(np.abs(r), 95))
        out["res_signed_mean"] = float(np.mean(r))
    else:
        out["res_abs_mean"] = float("nan")
        out["res_abs_p95"] = float("nan")
        out["res_signed_mean"] = float("nan")

    for thr in OD_THRESHOLDS:
        key = f"pct_pos_od{int(round(thr * 100)):03d}"
        out[key] = float(100.0 * np.mean(d >= thr))

    for name, (t1, t2, t3) in HSCORE_CUTOFFS.items():
        f1 = float(np.mean((d >= t1) & (d < t2)))
        f2 = float(np.mean((d >= t2) & (d < t3)))
        f3 = float(np.mean(d >= t3))
        out[f"hscore_{name}"] = 100.0 * (1.0 * f1 + 2.0 * f2 + 3.0 * f3)

    return out


# ---------------------------------------------------------------------------
# Diagnostic QC overlay rendering
# ---------------------------------------------------------------------------
def render_qc_overlay(
    rgb: np.ndarray,
    seg: Dict[str, object],
    dab_map: np.ndarray,
    row_meta: Dict[str, object],
    reason: str,
    out_path: Path,
) -> None:
    """Render 2x2 diagnostic QC figure: original, mask overlay, DAB OD heatmap, rim vs interior hist."""
    valid = seg["valid_tissue"]
    lumen = seg["lumen_in_envelope"]
    dark_art = seg["dark_artifact_in_envelope"]
    dist_um = seg["dist_um"]
    interior = valid & (dist_um >= PRIMARY_EROSION_UM)
    rim_zone = valid & (dist_um < PRIMARY_EROSION_UM)
    rim_0_150 = valid & (dist_um < RIM_MAX_UM)
    neg_int = interior & (dab_map < 0.10)

    gray = cv2.cvtColor(rgb, cv2.COLOR_RGB2GRAY)
    overlay = np.stack([gray, gray, gray], axis=-1).astype(np.float64)
    # Green: pS6+ valid interior; Purple/Magenta: pS6-negative (<0.10) valid interior;
    # Yellow: eroded edge rim; Cyan: excluded lumens; Red: excluded black dust
    overlay[interior & (~neg_int)] = 0.55 * overlay[interior & (~neg_int)] + 0.45 * np.array([40, 200, 80])
    overlay[neg_int] = 0.45 * overlay[neg_int] + 0.55 * np.array([180, 60, 230])
    overlay[rim_zone] = 0.45 * overlay[rim_zone] + 0.55 * np.array([255, 190, 20])
    overlay[lumen] = 0.30 * overlay[lumen] + 0.70 * np.array([0, 210, 255])
    overlay[dark_art] = np.array([240, 30, 30])
    overlay_u8 = np.clip(overlay, 0, 255).astype(np.uint8)

    dab_vis = np.ma.masked_where(~valid, dab_map)

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 11.5), dpi=150)
    title = (
        f"{row_meta['slide_num']} | Sample {row_meta['sample_id']} | "
        f"{row_meta['treatment']} | Tumor={row_meta['tumor']} | "
        f"Batch={row_meta['stain_date']} ({row_meta['tray']})\n"
        f"QC Role: {reason}"
    )
    fig.suptitle(title, fontsize=12, fontweight="bold", y=0.985)

    axes[0, 0].imshow(rgb)
    axes[0, 0].set_title(
        f"A. Original Overview ({rgb.shape[1]}x{rgb.shape[0]} px, {row_meta['mpp_overview_um']:.2f} um/px)\n"
        f"I0_p95 RGB=({row_meta['I0_R']:.1f},{row_meta['I0_G']:.1f},{row_meta['I0_B']:.1f}) | "
        f"MaxDepth={row_meta['max_tissue_depth_um']:.0f} um",
        fontsize=9.5,
    )
    axes[0, 0].axis("off")

    axes[0, 1].imshow(overlay_u8)
    axes[0, 1].set_title(
        f"B. Masks: Green=Int pS6+, Purple=Int Neg(<0.10: {row_meta['neg_frac_lt010_pct']:.1f}%), Yellow=Rim\n"
        f"Cyan=Lumen ({100*row_meta['frac_lumen_in_envelope']:.1f}%), Red=BlackArt ({100*row_meta['frac_dark_artifact_excluded']:.2f}%)",
        fontsize=9.5,
    )
    axes[0, 1].axis("off")

    cmap = plt.cm.magma.copy()
    cmap.set_bad(color="#E8ECEF")
    im = axes[1, 0].imshow(dab_vis, cmap=cmap, vmin=0.0, vmax=0.80)
    axes[1, 0].contour(interior.astype(np.uint8), levels=[0.5], colors=["#00FFFF"], linewidths=0.7)
    cbar = fig.colorbar(im, ax=axes[1, 0], fraction=0.046, pad=0.03)
    cbar.set_label("Ruifrok DAB OD (display 0-0.8)")
    axes[1, 0].set_title(
        f"C. Ruifrok DAB OD Heatmap (cyan={PRIMARY_EROSION_UM}um interior)\n"
        f"Int Med={row_meta['dab_od_median']:.3f}, Mean={row_meta['dab_od_mean']:.3f} | "
        f"Viable(>=0.15)={row_meta['viable_dab_mean_ge015']:.3f}",
        fontsize=9.5,
    )
    axes[1, 0].axis("off")

    ax_h = axes[1, 1]
    bins = np.linspace(0.0, 0.90, 91)
    d_int = dab_map[interior]
    d_rim = dab_map[rim_0_150]
    ax_h.hist(d_int, bins=bins, density=True, alpha=0.65, color="#1F77B4", label=f"Interior >=200um (med={np.median(d_int):.3f})")
    if len(d_rim) > 0:
        ax_h.hist(d_rim, bins=bins, density=True, alpha=0.45, color="#D62728", label=f"Rim 0-150um (med={np.median(d_rim):.3f})")
    for thr in [0.10, 0.25, 0.45]:
        ax_h.axvline(thr, color="black", linestyle="--", linewidth=0.8, alpha=0.6)
    ax_h.set_xlabel("Ruifrok DAB Optical Density")
    ax_h.set_ylabel("Pixel Density")
    ax_h.set_title(
        f"D. Rim vs Interior DAB OD Distribution\n"
        f"Rim-Int={row_meta['rim_minus_interior_dab_od']:+.3f} | "
        f"NegMaxCC={row_meta['neg_largest_cc_area_mm2']:.1f}mm2 | "
        f"Neg/Pos H={row_meta['neg_to_pos_hem_ratio']:.2f}",
        fontsize=9.5,
    )
    ax_h.legend(fontsize=8.5, loc="upper right")
    ax_h.grid(True, alpha=0.25)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Input loading & strict reconciliation
# ---------------------------------------------------------------------------
def load_inputs() -> pd.DataFrame:
    """Load and strictly reconcile master metadata table and cached overview index."""
    assert MASTER_TABLE_PATH.exists(), f"Missing master table: {MASTER_TABLE_PATH}"
    master = pd.read_csv(MASTER_TABLE_PATH, dtype={"slide_id": str, "sample_id": str})
    print(f"[load] master table rows: {len(master)}, cols: {len(master.columns)}")
    assert len(master) == 39, f"Expected 39 slides in master table, got {len(master)}"
    assert master["slide_id"].duplicated().sum() == 0, "Duplicate slide_id in master table"

    if OVERVIEWS_INDEX_CSV.exists():
        ov = pd.read_csv(OVERVIEWS_INDEX_CSV, dtype={"slide_id": str})
    elif OVERVIEWS_INDEX_JSON.exists():
        with open(OVERVIEWS_INDEX_JSON, "r") as f:
            ov = pd.DataFrame(json.load(f))
        ov["slide_id"] = ov["slide_id"].astype(str)
    else:
        raise FileNotFoundError(
            f"Neither {OVERVIEWS_INDEX_CSV} nor {OVERVIEWS_INDEX_JSON} exists"
        )
    print(f"[load] overviews index rows: {len(ov)}, cols: {len(ov.columns)}")
    assert len(ov) == 39, f"Expected 39 slides in overviews index, got {len(ov)}"
    assert ov["slide_id"].duplicated().sum() == 0, "Duplicate slide_id in overviews index"

    def resolve_ov_path(val: str) -> str:
        p = Path(str(val))
        if p.is_absolute() and p.exists():
            return str(p)
        p2 = OVERVIEWS_DIR / p.name
        if p2.exists():
            return str(p2)
        raise FileNotFoundError(f"Overview PNG not found for '{val}'")

    ov["resolved_png_path"] = [resolve_ov_path(v) for v in ov["overview_path"]]

    ov_keep = ["slide_id", "resolved_png_path", "overview_w", "overview_h", "scale_factor", "mpp_overview"]
    merged = master.merge(ov[ov_keep], on="slide_id", how="inner")
    assert len(merged) == 39, (
        f"Master x Overviews inner join produced {len(merged)} rows (expected 39)."
    )

    # Verify required columns
    for req in ["slide_id", "slide_num", "sample_id", "filename", "treatment", "exclude_flag", "stain_date", "tray", "width_px", "height_px", "mpp_x"]:
        assert req in merged.columns, f"Missing required column '{req}' in master table"
        assert int(merged[req].isna().sum()) == 0, f"Unexpected NaN in required column '{req}'"

    # Normalize exclude_flag strictly to bool
    merged["exclude_flag"] = merged["exclude_flag"].astype(bool)
    n_incl = int((~merged["exclude_flag"]).sum())
    n_excl = int(merged["exclude_flag"].sum())
    assert n_incl == 38 and n_excl == 1, f"Expected 38 included + 1 excluded (W34), got {n_incl} + {n_excl}"
    assert int(merged.loc[~merged["exclude_flag"], "tumor"].isna().sum()) == 0, (
        "Unexpected NaN in 'tumor' among verified 38 slides"
    )
    return merged


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------
def main() -> None:
    rng = np.random.default_rng(SEED)
    df = load_inputs()

    slide_cache: Dict[str, Dict[str, object]] = {}
    pooled_od_samples: List[np.ndarray] = []
    batch_od_samples: Dict[str, List[np.ndarray]] = {}

    print("\n=== PASS 1: Segmentation, I0 Calibration & OD Sampling (39 slides; Macenko on 38 verified) ===")
    for idx, row in df.iterrows():
        sid = str(row["slide_id"])
        excl = bool(row["exclude_flag"])
        png_path = Path(row["resolved_png_path"])
        with Image.open(png_path) as im:
            rgb = np.asarray(im.convert("RGB"), dtype=np.uint8)

        oh, ow, _ = rgb.shape
        assert ow == int(row["overview_w"]) and oh == int(row["overview_h"]), (
            f"Slide {sid}: PNG size ({ow}x{oh}) != index ({row['overview_w']}x{row['overview_h']})"
        )

        l0_w = float(row["width_px"])
        l0_h = float(row["height_px"])
        mpp_l0 = float(row["mpp_x"])
        assert 0.20 <= mpp_l0 <= 0.35, f"Slide {sid}: unexpected mpp_x={mpp_l0}"

        mpp_ov_x = mpp_l0 * (l0_w / float(ow))
        mpp_ov_y = mpp_l0 * (l0_h / float(oh))
        assert abs(mpp_ov_x - mpp_ov_y) / mpp_ov_x < 0.01, (
            f"Slide {sid}: anisotropic overview scaling {mpp_ov_x:.4f} vs {mpp_ov_y:.4f}"
        )
        mpp_ov = math.sqrt(mpp_ov_x * mpp_ov_y)
        assert abs(mpp_ov - float(row["mpp_overview"])) / mpp_ov < 0.005, (
            f"Slide {sid}: computed mpp_ov={mpp_ov:.4f} != index {row['mpp_overview']}"
        )

        seg = segment_slide_overview(rgb, mpp_ov)
        od_cal = rgb_to_od(rgb, seg["i0_p95"])

        interior_200 = seg["valid_tissue"] & (seg["dist_um"] >= PRIMARY_EROSION_UM)
        assert int(np.sum(interior_200)) >= 500, (
            f"Slide {sid} ({row['sample_id']}): <500 px remain after {PRIMARY_EROSION_UM}um erosion!"
        )

        # Fit Macenko vectors ONLY on the 38 verified vv061 slides (exclude W34)
        if not excl:
            od_int = od_cal[interior_200]
            n_samp = min(20000, len(od_int))
            sel = rng.choice(len(od_int), size=n_samp, replace=False)
            samp = od_int[sel]
            pooled_od_samples.append(samp)
            batch_od_samples.setdefault(str(row["stain_date"]), []).append(samp)

        slide_cache[sid] = {
            "row": row.to_dict(),
            "rgb": rgb,
            "mpp_ov": mpp_ov,
            "seg": seg,
        }
        flag_str = " [EXCLUDED]" if excl else ""
        print(
            f"  [{idx+1:02d}/39] {row['slide_num']:<11s} ({row['sample_id']:>4s}, {row['treatment']:<11s}): "
            f"{ow}x{oh} mpp={mpp_ov:.2f}um | I0=({seg['i0_p95'][0]:.0f},{seg['i0_p95'][1]:.0f},{seg['i0_p95'][2]:.0f}) | "
            f"env={seg['tissue_envelope_area_mm2']:.1f}mm2 | lumen={100*seg['frac_lumen_in_envelope']:.1f}% | "
            f"maxD={seg['max_tissue_depth_um']:.0f}um{flag_str}"
        )

    print("\n=== PASS 2: Data-Driven Macenko/SVD Stain Vector Estimation (38 verified vv061 slides) ===")
    mac_pooled = fit_macenko_stain_vectors(np.vstack(pooled_od_samples), alpha_pct=1.0)
    print(
        f"  Pooled Macenko ({mac_pooled['n_pixels_used']:,} px, 2D energy={mac_pooled['explained_2d_energy']:.4f}):\n"
        f"    H = {np.round(mac_pooled['H'], 4)} (angle to Ruifrok = {mac_pooled['angle_to_ruifrok_H_deg']:.2f} deg)\n"
        f"    D = {np.round(mac_pooled['D'], 4)} (angle to Ruifrok = {mac_pooled['angle_to_ruifrok_D_deg']:.2f} deg)"
    )

    mac_batches: Dict[str, Dict[str, object]] = {}
    for bkey, samps in sorted(batch_od_samples.items()):
        mb = fit_macenko_stain_vectors(np.vstack(samps), alpha_pct=1.0)
        mac_batches[bkey] = mb
        print(
            f"  Batch {bkey} Macenko ({mb['n_pixels_used']:,} px, 2D energy={mb['explained_2d_energy']:.4f}):\n"
            f"    H = {np.round(mb['H'], 4)} (angle to Ruifrok = {mb['angle_to_ruifrok_H_deg']:.2f} deg)\n"
            f"    D = {np.round(mb['D'], 4)} (angle to Ruifrok = {mb['angle_to_ruifrok_D_deg']:.2f} deg)"
        )

    vectors_json = {
        "fitted_on_n_slides": 38,
        "excluded_slides": ["Slide33/W34"],
        "ruifrok_2001": {
            "H": M_RUIFROK[0].tolist(),
            "D": M_RUIFROK[1].tolist(),
            "R": M_RUIFROK[2].tolist(),
        },
        "macenko_pooled": {k: v for k, v in mac_pooled.items() if k not in ("M", "M_inv")},
        "macenko_per_batch": {
            b: {k: v for k, v in mb.items() if k not in ("M", "M_inv")}
            for b, mb in mac_batches.items()
        },
    }
    OUT_STAIN_VECTORS_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_STAIN_VECTORS_JSON, "w") as f:
        json.dump(vectors_json, f, indent=2)

    print("\n=== PASS 3: Deconvolution, Erosion/Threshold Sweeps, Radial Depth & Negative-Zone Profiling ===")
    per_slide_rows: List[Dict[str, object]] = []
    sweep_rows: List[Dict[str, object]] = []
    primary_dab_maps: Dict[str, np.ndarray] = {}

    fixed_i0 = np.array([255.0, 255.0, 255.0], dtype=np.float64)

    for idx, row in df.iterrows():
        sid = str(row["slide_id"])
        sc = slide_cache[sid]
        rgb = sc["rgb"]
        mpp_ov = sc["mpp_ov"]
        seg = sc["seg"]
        valid = seg["valid_tissue"]
        dist_um = seg["dist_um"]
        px_area_mm2 = seg["px_area_mm2"]
        total_valid_e0 = int(np.sum(valid))

        region_masks: Dict[str, np.ndarray] = {}
        for d_um in EROSION_DISTANCES_UM:
            m = valid & (dist_um >= float(d_um))
            assert int(np.sum(m)) > 100, (
                f"Slide {sid} ({row['sample_id']}): erosion {d_um}um left only {int(np.sum(m))} px"
            )
            region_masks[str(d_um)] = m
        rim_mask = valid & (dist_um < RIM_MAX_UM)
        assert int(np.sum(rim_mask)) > 50, f"Slide {sid}: empty rim mask"
        region_masks["rim_0_150"] = rim_mask

        od_adapt = rgb_to_od(rgb, seg["i0_p95"])
        od_fixed = rgb_to_od(rgb, fixed_i0)

        h_ruif_a, d_ruif_a_raw, r_ruif_a = deconvolve_od(od_adapt, M_RUIFROK_INV)
        h_ruif_a_c = np.maximum(h_ruif_a, 0.0)
        d_ruif_a_c = np.maximum(d_ruif_a_raw, 0.0)
        primary_dab_maps[sid] = d_ruif_a_c

        h_ruif_f, d_ruif_f_raw, r_ruif_f = deconvolve_od(od_fixed, M_RUIFROK_INV)
        h_ruif_f_c, d_ruif_f_c = np.maximum(h_ruif_f, 0.0), np.maximum(d_ruif_f_raw, 0.0)

        h_mp_a, d_mp_a_raw, r_mp_a = deconvolve_od(od_adapt, mac_pooled["M_inv"])
        h_mp_a_c, d_mp_a_c = np.maximum(h_mp_a, 0.0), np.maximum(d_mp_a_raw, 0.0)

        h_mp_f, d_mp_f_raw, r_mp_f = deconvolve_od(od_fixed, mac_pooled["M_inv"])
        h_mp_f_c, d_mp_f_c = np.maximum(h_mp_f, 0.0), np.maximum(d_mp_f_raw, 0.0)

        bkey = str(row["stain_date"])
        h_mb_a, d_mb_a_raw, r_mb_a = deconvolve_od(od_adapt, mac_batches[bkey]["M_inv"])
        h_mb_a_c, d_mb_a_c = np.maximum(h_mb_a, 0.0), np.maximum(d_mb_a_raw, 0.0)

        brown_od_diff = np.maximum(od_adapt[..., 2] - od_adapt[..., 0], 0.0)

        hsv = cv2.cvtColor(rgb, cv2.COLOR_RGB2HSV)
        h_cv, s_cv, v_cv = hsv[..., 0], hsv[..., 1], hsv[..., 2]
        hsv_brown_bool = (((h_cv <= 22) | (h_cv >= 172)) & (s_cv >= 38) & (v_cv <= 217)).astype(np.float64)

        configs = [
            ("ruifrok", "adaptive_p95", d_ruif_a_c, h_ruif_a_c, r_ruif_a),
            ("ruifrok", "fixed_255", d_ruif_f_c, h_ruif_f_c, r_ruif_f),
            ("macenko_pooled", "adaptive_p95", d_mp_a_c, h_mp_a_c, r_mp_a),
            ("macenko_pooled", "fixed_255", d_mp_f_c, h_mp_f_c, r_mp_f),
            ("macenko_batch", "adaptive_p95", d_mb_a_c, h_mb_a_c, r_mb_a),
            ("brown_od_diff", "adaptive_p95", brown_od_diff, None, None),
            ("hsv_brown", "fixed_255", hsv_brown_bool, None, None),
        ]

        summary_lookup: Dict[Tuple[str, str, str], Dict[str, float]] = {}
        for method_name, i0_mode, d_arr, h_arr, r_arr in configs:
            for reg_key, reg_mask in region_masks.items():
                summ = compute_dab_summary(
                    dab_clipped=d_arr,
                    mask=reg_mask,
                    hem_clipped=h_arr,
                    res_raw=r_arr,
                    px_area_mm2=px_area_mm2,
                    total_valid_px_e0=total_valid_e0,
                )
                summary_lookup[(method_name, i0_mode, reg_key)] = summ
                sweep_row = {
                    "slide_id": sid,
                    "slide_num": row["slide_num"],
                    "sample_id": row["sample_id"],
                    "exclude_flag": bool(row["exclude_flag"]),
                    "stain_method": method_name,
                    "i0_mode": i0_mode,
                    "erosion_um": reg_key,
                }
                sweep_row.update(summ)
                sweep_rows.append(sweep_row)

        m_int = region_masks[str(PRIMARY_EROSION_UM)]
        prim = summary_lookup[("ruifrok", "adaptive_p95", str(PRIMARY_EROSION_UM))]
        rim_s = summary_lookup[("ruifrok", "adaptive_p95", "rim_0_150")]
        e0_s = summary_lookup[("ruifrok", "adaptive_p95", "0")]

        # Fine rim radial bins
        radial_cols: Dict[str, float] = {}
        for lo, hi in FINE_RADIAL_BINS_UM:
            if hi > 1e6:
                bmask = valid & (dist_um >= lo)
                bname = f"radial_gt{int(lo)}_dab_mean"
            else:
                bmask = valid & (dist_um >= lo) & (dist_um < hi)
                bname = f"radial_{int(lo)}_{int(hi)}_dab_mean"
            radial_cols[bname] = float(np.mean(d_ruif_a_c[bmask])) if int(np.sum(bmask)) >= 20 else float("nan")

        # Deep radial profile (0-200, 200-500, 500-1000, >1000 um) for fixation/necrosis depth test
        for tag, lo, hi in DEEP_RADIAL_BINS_UM:
            bmask = valid & (dist_um >= lo) & (dist_um < hi)
            n_b = int(np.sum(bmask))
            radial_cols[f"depth_{tag}_n_px"] = n_b
            if n_b >= 50:
                db = d_ruif_a_c[bmask]
                hb = h_ruif_a_c[bmask]
                radial_cols[f"depth_{tag}_dab_mean"] = float(np.mean(db))
                radial_cols[f"depth_{tag}_dab_median"] = float(np.median(db))
                radial_cols[f"depth_{tag}_hem_mean"] = float(np.mean(hb))
                radial_cols[f"depth_{tag}_neg_lt010_pct"] = float(100.0 * np.mean(db < 0.10))
            else:
                radial_cols[f"depth_{tag}_dab_mean"] = float("nan")
                radial_cols[f"depth_{tag}_dab_median"] = float("nan")
                radial_cols[f"depth_{tag}_hem_mean"] = float("nan")
                radial_cols[f"depth_{tag}_neg_lt010_pct"] = float("nan")

        d_subcap = radial_cols["depth_200_500_dab_mean"]
        d_deep = radial_cols["depth_gt1000_dab_mean"]
        radial_cols["dab_deep_gt1000_minus_subcap_200_500"] = (
            d_deep - d_subcap if (not math.isnan(d_deep) and not math.isnan(d_subcap)) else float("nan")
        )

        # Negative-zone & necrosis-vs-viable signature metrics
        neg_metrics = compute_negative_zone_metrics(
            dab_map=d_ruif_a_c,
            hem_map=h_ruif_a_c,
            res_raw=r_ruif_a,
            interior_mask=m_int,
            dist_um=dist_um,
            mpp_overview=mpp_ov,
            px_area_mm2=px_area_mm2,
        )

        # Spatial heterogeneity on 250 um tiles
        spatial = compute_spatial_grid_metrics(
            dab_map=d_ruif_a_c,
            interior_mask=m_int,
            mpp_overview=mpp_ov,
            tile_um=GRID_TILE_UM,
            rng=rng,
        )

        d_raw_int = d_ruif_a_raw[m_int]
        d_clip_int = d_ruif_a_c[m_int]
        i0_p95, i0_med, i0_p98 = seg["i0_p95"], seg["i0_med"], seg["i0_p98"]

        l0_w_mm = float(row["width_px"]) * float(row["mpp_x"]) / 1000.0
        l0_h_mm = float(row["height_px"]) * float(row["mpp_x"]) / 1000.0

        ps_row: Dict[str, object] = {
            "slide_id": sid,
            "slide_num": row["slide_num"],
            "sample_id": row["sample_id"],
            "filename": row["filename"],
            "treatment": row["treatment"],
            "exclude_flag": bool(row["exclude_flag"]),
            "tumor": row["tumor"],
            "stain_date": row["stain_date"],
            "tray": row["tray"],
            # Section geometry & segmentation QC
            "overview_w": int(rgb.shape[1]),
            "overview_h": int(rgb.shape[0]),
            "mpp_overview_um": mpp_ov,
            "level0_width_mm": l0_w_mm,
            "level0_height_mm": l0_h_mm,
            "bbox_area_mm2": l0_w_mm * l0_h_mm,
            "max_tissue_depth_um": seg["max_tissue_depth_um"],
            "tissue_envelope_area_mm2": seg["tissue_envelope_area_mm2"],
            "valid_tissue_area_mm2_e0": e0_s["area_mm2"],
            "valid_interior_area_mm2_e200": prim["area_mm2"],
            "n_valid_px_e0": e0_s["n_valid_px"],
            "n_valid_px_e200": prim["n_valid_px"],
            "frac_retained_e200": prim["frac_retained"],
            "frac_lumen_in_envelope": seg["frac_lumen_in_envelope"],
            "frac_dark_artifact_excluded": seg["frac_dark_artifact_in_envelope"],
            "frac_bg_exact255": seg["frac_exact_255"],
            "excluded_255_for_i0": bool(seg["excluded_255_for_i0"]),
            # White-point calibration QC
            "n_glass_bg_px": seg["n_outer_glass"],
            "I0_R": float(i0_p95[0]),
            "I0_G": float(i0_p95[1]),
            "I0_B": float(i0_p95[2]),
            "I0_lum": float(0.299 * i0_p95[0] + 0.587 * i0_p95[1] + 0.114 * i0_p95[2]),
            "I0_R_minus_B": float(i0_p95[0] - i0_p95[2]),
            "I0_median_R": float(i0_med[0]),
            "I0_median_G": float(i0_med[1]),
            "I0_median_B": float(i0_med[2]),
            "I0_p98_R": float(i0_p98[0]),
            "I0_p98_G": float(i0_p98[1]),
            "I0_p98_B": float(i0_p98[2]),
            # Primary whole-interior DAB OD metrics (Ruifrok, adaptive I0 p95, >=200 um)
            "dab_od_mean": prim["dab_mean"],
            "dab_od_std": prim["dab_std"],
            "dab_od_median": prim["dab_median"],
            "dab_od_iqr": prim["dab_iqr"],
            "dab_od_p10": prim["dab_p10"],
            "dab_od_p25": prim["dab_p25"],
            "dab_od_p75": prim["dab_p75"],
            "dab_od_p90": prim["dab_p90"],
            "dab_od_p95": prim["dab_p95"],
            "dab_od_mean_unclipped": float(np.mean(d_raw_int)),
            "frac_dab_negative": float(np.mean(d_raw_int < 0.0)),
            # Viable / stained-compartment DAB OD (excluding necrotic / DAB-negative zones)
            "viable_dab_mean_ge010": prim["viable_dab_mean_ge010"],
            "viable_dab_median_ge010": prim["viable_dab_median_ge010"],
            "viable_dab_mean_ge015": prim["viable_dab_mean_ge015"],
            "viable_dab_median_ge015": prim["viable_dab_median_ge015"],
            "viable_dab_mean_ge020": prim["viable_dab_mean_ge020"],
            "viable_dab_median_ge020": prim["viable_dab_median_ge020"],
            # Hematoxylin & Residual fit QC
            "hem_od_mean": prim["hem_mean"],
            "hem_od_median": prim["hem_median"],
            "hem_od_iqr": prim["hem_iqr"],
            "dab_to_hem_ratio_mean": prim["dab_hem_ratio_mean"],
            "dab_to_hem_ratio_median": prim["dab_hem_ratio_median"],
            "res_od_abs_mean": prim["res_abs_mean"],
            "res_od_abs_p95": prim["res_abs_p95"],
            "res_od_signed_mean": prim["res_signed_mean"],
            # Thresholded % positive area
            "pct_pos_od005": prim["pct_pos_od005"],
            "pct_pos_od010": prim["pct_pos_od010"],
            "pct_pos_od015": prim["pct_pos_od015"],
            "pct_pos_od020": prim["pct_pos_od020"],
            "pct_pos_od025": prim["pct_pos_od025"],
            "pct_pos_od030": prim["pct_pos_od030"],
            "pct_pos_od040": prim["pct_pos_od040"],
            "pct_pos_od050": prim["pct_pos_od050"],
            # Pseudo H-scores
            "hscore_std": prim["hscore_std"],
            "hscore_low": prim["hscore_low"],
            "hscore_high": prim["hscore_high"],
            # Edge / capsule artifact metrics
            "rim_0_150_dab_od_mean": rim_s["dab_mean"],
            "rim_0_150_dab_od_median": rim_s["dab_median"],
            "e0_dab_od_mean": e0_s["dab_mean"],
            "e0_dab_od_median": e0_s["dab_median"],
            "rim_minus_interior_dab_od": rim_s["dab_mean"] - prim["dab_mean"],
            "rim_to_interior_dab_ratio": rim_s["dab_mean"] / prim["dab_mean"] if prim["dab_mean"] > 1e-6 else float("nan"),
            # Pixel-level distribution shape
            "dab_skewness": float(stats.skew(d_clip_int, bias=False)),
            "dab_kurtosis": float(stats.kurtosis(d_clip_int, fisher=True, bias=False)),
            "dab_bimodality_coeff": sarle_bimodality_coeff(d_clip_int),
            "frac_low_dab_lt010": float(np.mean(d_clip_int < 0.10)),
            "frac_mid_dab_010_030": float(np.mean((d_clip_int >= 0.10) & (d_clip_int < 0.30))),
            "frac_high_dab_gt030": float(np.mean(d_clip_int >= 0.30)),
            # Sensitivity convenience columns (interior >= 200 um)
            "dab_od_mean_fixedI0": summary_lookup[("ruifrok", "fixed_255", str(PRIMARY_EROSION_UM))]["dab_mean"],
            "dab_od_median_fixedI0": summary_lookup[("ruifrok", "fixed_255", str(PRIMARY_EROSION_UM))]["dab_median"],
            "dab_od_mean_macenko_pooled": summary_lookup[("macenko_pooled", "adaptive_p95", str(PRIMARY_EROSION_UM))]["dab_mean"],
            "dab_od_median_macenko_pooled": summary_lookup[("macenko_pooled", "adaptive_p95", str(PRIMARY_EROSION_UM))]["dab_median"],
            "viable_dab_mean_ge015_macenko": summary_lookup[("macenko_pooled", "adaptive_p95", str(PRIMARY_EROSION_UM))]["viable_dab_mean_ge015"],
            "dab_od_mean_macenko_batch": summary_lookup[("macenko_batch", "adaptive_p95", str(PRIMARY_EROSION_UM))]["dab_mean"],
            "dab_od_median_macenko_batch": summary_lookup[("macenko_batch", "adaptive_p95", str(PRIMARY_EROSION_UM))]["dab_median"],
            "brown_od_diff_mean": summary_lookup[("brown_od_diff", "adaptive_p95", str(PRIMARY_EROSION_UM))]["dab_mean"],
            "hsv_brown_pct": 100.0 * summary_lookup[("hsv_brown", "fixed_255", str(PRIMARY_EROSION_UM))]["dab_mean"],
        }
        ps_row.update(radial_cols)
        ps_row.update(neg_metrics)
        ps_row.update(spatial)
        per_slide_rows.append(ps_row)

    per_slide_df = pd.DataFrame(per_slide_rows)
    sweeps_df = pd.DataFrame(sweep_rows)

    # Strict output assertions
    assert len(per_slide_df) == 39, f"Expected 39 per-slide rows, got {len(per_slide_df)}"
    assert per_slide_df["slide_id"].duplicated().sum() == 0
    expected_sweep_rows = 39 * 7 * (len(EROSION_DISTANCES_UM) + 1)
    assert len(sweeps_df) == expected_sweep_rows, (
        f"Expected {expected_sweep_rows} sweep rows, got {len(sweeps_df)}"
    )

    critical_no_nan = [
        "dab_od_mean", "dab_od_median", "dab_od_iqr", "hem_od_mean", "res_od_abs_mean",
        "pct_pos_od015", "hscore_std", "rim_minus_interior_dab_od", "I0_R", "I0_G", "I0_B",
        "valid_interior_area_mm2_e200", "dab_od_mean_macenko_pooled", "tile_dab_p90_minus_p10",
        "neg_frac_lt010_pct", "neg_largest_cc_area_mm2", "viable_dab_mean_ge015",
    ]
    for col in critical_no_nan:
        n_na = int(per_slide_df[col].isna().sum())
        assert n_na == 0, f"Unexpected {n_na} NaN(s) in critical output column '{col}'"

    assert (per_slide_df["dab_od_mean"] >= 0).all() and (per_slide_df["dab_od_mean"] < 2.0).all()
    assert (per_slide_df["pct_pos_od015"] >= 0).all() and (per_slide_df["pct_pos_od015"] <= 100).all()

    OUT_PER_SLIDE_CSV.parent.mkdir(parents=True, exist_ok=True)
    per_slide_df.to_csv(OUT_PER_SLIDE_CSV, index=False)
    sweeps_df.to_csv(OUT_SWEEPS_CSV, index=False)
    print(f"\n[saved] {OUT_PER_SLIDE_CSV} ({len(per_slide_df)} rows, {len(per_slide_df.columns)} cols)")
    print(f"[saved] {OUT_SWEEPS_CSV} ({len(sweeps_df)} rows, {len(sweeps_df.columns)} cols)")

    # Pass 4: Generate 9 informative QC mask overlays (focusing on 38 verified slides, incl. 4435 & 4433)
    print("\n=== PASS 4: Generating Diagnostic QC Mask Overlays ===")
    v38 = per_slide_df[~per_slide_df["exclude_flag"]].copy()
    selected: List[Tuple[str, str]] = []
    used_sids = set()

    def add_pick(sub_df: pd.DataFrame, reason: str) -> None:
        for _, r in sub_df.iterrows():
            s = str(r["slide_id"])
            if s not in used_sids:
                used_sids.add(s)
                selected.append((s, reason))
                return

    # 1. Slide32 / 4435 (mandatory — user question / coagulative tumor necrosis)
    add_pick(v38[v38["sample_id"] == "4435"], "4435 deep-dive (coagulative tumor necrosis / large pS6-neg area)")
    # 2. Slide17 / 4433 (mandatory — extreme pale/cleared cystic/necrotic tumor)
    add_pick(v38[v38["sample_id"] == "4433"], "4433 extreme cleared/pale lesion (high AFP cre tumor)")
    # 3. Highest interior DAB median (38 verified)
    add_pick(v38.sort_values("dab_od_median", ascending=False), "Highest interior DAB OD median")
    # 4. Lowest interior DAB median (excluding 4435/4433 if already picked)
    add_pick(v38.sort_values("dab_od_median", ascending=True), "Lowest interior DAB OD median (additional)")
    # 5. Cohort median baseline (cre+caRagC or overall)
    med_val = float(v38["dab_od_median"].median())
    add_pick(
        v38.assign(_d=(v38["dab_od_median"] - med_val).abs()).sort_values("_d"),
        "Cohort median DAB OD baseline",
    )
    # 6. Strongest edge/capsule artifact
    add_pick(
        v38.sort_values("rim_minus_interior_dab_od", ascending=False),
        "Strongest edge/capsule DAB artifact (Rim - Interior)",
    )
    # 7. Highest spatial heterogeneity (tile P90-P10, not already picked)
    add_pick(
        v38.sort_values("tile_dab_p90_minus_p10", ascending=False),
        "Highest within-slide spatial contrast (tile P90-P10)",
    )
    # 8. Highest deconvolution residual error
    add_pick(
        v38.sort_values("res_od_abs_mean", ascending=False),
        "Highest deconvolution Residual OD (fit QC)",
    )
    # 9. Ensure 10/29 batch and cre non-tumor/baseline covered
    add_pick(
        v38[(v38["stain_date"] == "2026-10-29") & (v38["treatment"] == "cre")].sort_values("dab_od_median"),
        "Batch 10/29 cre representative baseline",
    )

    QC_MASKS_DIR.mkdir(parents=True, exist_ok=True)
    for sid, reason in selected:
        sc = slide_cache[sid]
        rm = per_slide_df[per_slide_df["slide_id"] == sid].iloc[0].to_dict()
        fname = f"qc_{rm['slide_num']}_{rm['sample_id']}_{sid}.png"
        render_qc_overlay(
            rgb=sc["rgb"],
            seg=sc["seg"],
            dab_map=primary_dab_maps[sid],
            row_meta=rm,
            reason=reason,
            out_path=QC_MASKS_DIR / fname,
        )
        print(f"  [qc_png] {fname} — {reason}")

    # Quantitative sanity summary (38 verified vv061 slides)
    print("\n=== PRIMARY SUMMARY (38 Verified vv061 Slides; Interior >=200 um, Ruifrok Adaptive I0) ===")
    for trt, g in v38.groupby("treatment"):
        print(
            f"  {trt:<12s} (n={len(g):2d}): "
            f"WholeInt DAB med={g['dab_od_median'].median():.3f} (mean={g['dab_od_mean'].mean():.3f}+/-{g['dab_od_mean'].std():.3f}) | "
            f"Viable(>=0.15) mean={g['viable_dab_mean_ge015'].mean():.3f}+/-{g['viable_dab_mean_ge015'].std():.3f} | "
            f"Neg(<0.10)={g['neg_frac_lt010_pct'].mean():.1f}% (med {g['neg_frac_lt010_pct'].median():.1f}%) | "
            f"Rim-Int={g['rim_minus_interior_dab_od'].mean():+.3f}"
        )

    print("\n=== TOP 10 SLIDES BY pS6-NEGATIVE FRACTION (DAB < 0.10, Interior >=200 um) ===")
    top_neg = v38.sort_values("neg_frac_lt010_pct", ascending=False).head(10)
    cols_show = [
        "slide_num", "sample_id", "treatment", "tumor", "neg_frac_lt010_pct",
        "neg_largest_cc_area_mm2", "dab_od_mean", "viable_dab_mean_ge015",
        "neg_to_pos_hem_ratio", "neg_minus_pos_depth_um", "dab_deep_gt1000_minus_subcap_200_500",
        "frac_lumen_in_envelope",
    ]
    print(top_neg[cols_show].to_string(index=False))

    print("\n=== METHOD AGREEMENT ACROSS 38 VERIFIED SLIDES (Spearman rho vs Primary Ruifrok DAB Mean) ===")
    for col in [
        "dab_od_mean_fixedI0",
        "dab_od_mean_macenko_pooled",
        "dab_od_mean_macenko_batch",
        "brown_od_diff_mean",
        "hsv_brown_pct",
        "e0_dab_od_mean",
        "viable_dab_mean_ge015",
    ]:
        rho, p = stats.spearmanr(v38["dab_od_mean"], v38[col])
        print(f"  vs {col:<28s}: rho = {rho:.4f} (p = {p:.2e})")


if __name__ == "__main__":
    main()
