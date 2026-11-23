#!/usr/bin/env python3
"""
03_quantify_cpc35142_multistain.py

Stain-specific whole-slide overview H-DAB deconvolution, tissue/edge-erosion masking,
and multi-method sensitivity quantification across all 95 active CPC35143 slides
(75 IHC slides: 18 Arginase-1, 19 GS, 19 Keratin19, 19 Ki67 + 20 H&E slides for
overview geometry & white-point calibration; unrelated CPC18885/557 strictly excluded).

Implements:
  - Per-slide brightfield glass white-point (I0) calibration (p95, plus p98/median QC
    and fixed I0=255 sensitivity)
  - Tissue envelope segmentation (25 um closing + fill-holes so edge erosion acts
    strictly on capsule/tissue boundaries) + valid parenchyma mask (retaining pale
    coagulative necrosis while excluding empty white vessel lumens & black ink/dust)
  - Physical capsule/edge erosion sweep: 0, 100, 200 um (primary = 200 um) + rim 0-150 um
  - Color deconvolution across all 75 IHC slides:
      1. Primary: Ruifrok & Johnston (2001) 2-stain H-DAB + orthogonal Residual
      2. Sensitivity 1: Stain-specific Macenko SVD (fitted per IHC stain with balanced
         H + brown-enriched sampling so sparse stains CK19 & Ki67 yield valid stain axes)
      3. Sensitivity 2: Model-free RGB brownness (OD_B - OD_R)
      4. Sensitivity 3: Fixed I0 = [255, 255, 255]
  - Stain-specific physics metrics:
      * Keratin19 (CK19, 19 slides): % CK19+ interior area (DAB >= 0.20, 0.30, 0.45),
        chromogen brown-filtered CK19+ (DAB >= thr & OD_B-OD_R >= 0.08 & DAB >= 0.5*H)
        to decouple authentic biliary DAB from basophilic mineralized debris (e.g. 659B),
        integrated DAB OD / mm2, connected-component count / mm2, largest patch area (mm2)
      * Glutamine Synthetase (GS, 19 slides): % GS+ interior area (DAB >= 0.25, 0.35, 0.50),
        whole-interior mean/median/p90/p95 DAB OD, GS+ region mean/median DAB OD,
        spatial concentration metrics (exact pixel Gini, pixel excess kurtosis, 250 um
        tile P90-P10 / IQR / CV / Gini / kurtosis), GS+ ring count / mm2 & largest patch
      * Arginase-1 (Arg1, 18 slides; 644 absent): whole-interior mean/median DAB OD,
        viable-compartment (DAB >= 0.15, >= 0.20) DAB OD, % Arg1+ area (>= 0.15, 0.25),
        % Arg1-negative interior area (< 0.10, < 0.15), largest negative patch (mm2),
        and neg/pos Hematoxylin ratio (necrosis/karyolysis verification)
      * Ki67 (19 slides, overview coarse cross-check only; primary is 20x nuclear in 04):
        overview high-DAB fraction (>= 0.25, >= 0.35) & p95/p99 DAB OD
  - Visually inspectable QC mask overlay PNGs across all 4 IHC stains + H&E

Follows .living/conventions/robust-analysis/analysis-conventions.md (strict execution).
"""

from __future__ import annotations

import json
import math
import time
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

# Strict execution: turn numerical warnings into errors
warnings.filterwarnings("error", category=RuntimeWarning)

SEED = 42

BASE_DIR = Path(os.environ.get("FIGS3_ROOT", Path(__file__).resolve().parent.parent))
MASTER_TABLE_PATH = BASE_DIR / "outputs" / "cpc35142_master_table.csv"
OVERVIEWS_INDEX_PATH = BASE_DIR / "outputs" / "overviews" / "overviews_index.csv"
VISUAL_QC_PATH = BASE_DIR / "outputs" / "cpc35142_visual_qc.csv"

OUT_OVERVIEW_SLIDE_CSV = BASE_DIR / "outputs" / "cpc35142_overview_quant_per_slide.csv"
OUT_SENSITIVITY_CSV = BASE_DIR / "outputs" / "cpc35142_sensitivity.csv"
OUT_STAIN_VECTORS_JSON = BASE_DIR / "outputs" / "cpc35142_stain_vectors.json"
QC_MASKS_DIR = BASE_DIR / "figures" / "qc_masks"

# Physical & optical constants (consistent with CPC59402 validated conventions)
EROSION_DISTANCES_UM = [0, 100, 200]
PRIMARY_EROSION_UM = 200
RIM_MAX_UM = 150.0
GRID_TILE_UM = 250.0
MIN_TILE_VALID_FRAC = 0.50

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

# Stain-specific thresholds
CK19_THRESHOLDS = [0.20, 0.30, 0.45]
GS_THRESHOLDS = [0.25, 0.35, 0.50]
ARG1_POS_THRESHOLDS = [0.15, 0.25]
ARG1_NEG_THRESHOLDS = [0.10, 0.15]
KI67_OV_THRESHOLDS = [0.25, 0.35]

# Chromogen brownness gate for artifact-resistant CK19 (rejects purple mineralized debris)
CK19_BROWNFILT_MIN_BROWNNESS = 0.08
CK19_BROWNFILT_MIN_D_OVER_H = 0.50

IHC_STAINS = ["Arginase1", "GS", "Keratin19", "Ki67"]


# ---------------------------------------------------------------------------
# Color deconvolution matrices
# ---------------------------------------------------------------------------
def build_stain_matrix(v1: np.ndarray, v2: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Build 3x3 row-normalized 2-stain + orthogonal residual matrix and its inverse."""
    a = np.asarray(v1, dtype=np.float64)
    b = np.asarray(v2, dtype=np.float64)
    a = a / np.linalg.norm(a)
    b = b / np.linalg.norm(b)
    r = np.cross(a, b)
    r_norm = float(np.linalg.norm(r))
    assert r_norm > 0.1, f"Degenerate stain vectors (|v1 x v2|={r_norm:.4f})"
    r = r / r_norm
    M = np.vstack([a, b, r])
    M_inv = np.linalg.inv(M)
    err = float(np.max(np.abs(M @ M_inv - np.eye(3))))
    assert err < 1e-10, f"Stain matrix inversion error {err:.2e}"
    return M, M_inv


# Standard Ruifrok & Johnston (2001) H-DAB vectors (ImageJ / QuPath H-DAB)
H_RUIFROK_HDAB = np.array([0.650, 0.704, 0.286], dtype=np.float64)
D_RUIFROK_HDAB = np.array([0.268, 0.570, 0.776], dtype=np.float64)
M_RUIFROK_HDAB, M_RUIFROK_HDAB_INV = build_stain_matrix(H_RUIFROK_HDAB, D_RUIFROK_HDAB)

# Standard Ruifrok & Johnston (2001) H&E vectors
H_RUIFROK_HE = np.array([0.650, 0.704, 0.286], dtype=np.float64)
E_RUIFROK_HE = np.array([0.072, 0.990, 0.105], dtype=np.float64)
M_RUIFROK_HE, M_RUIFROK_HE_INV = build_stain_matrix(H_RUIFROK_HE, E_RUIFROK_HE)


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
    """Deconvolve OD (..., 3) into (Stain1_od, Stain2_od, Residual_od)."""
    c = od @ m_inv
    return c[..., 0], c[..., 1], c[..., 2]


def fit_macenko_hdab_balanced(
    od_h_pool: np.ndarray,
    od_d_pool: np.ndarray,
    stain_name: str,
    alpha_pct: float = 1.0,
    min_od_norm: float = 0.15,
    max_od_norm: float = 2.50,
    rng: np.random.Generator | None = None,
) -> Dict[str, object]:
    """Estimate stain-specific H and DAB vectors via Macenko SVD using balanced
    Hematoxylin-rich + brown-enriched interior pixel pools (essential so sparse stains
    like Keratin19 and Ki67 span the physical H-DAB plane cleanly).
    """
    if rng is None:
        rng = np.random.default_rng(SEED)

    def _filt(arr: np.ndarray) -> np.ndarray:
        assert arr.ndim == 2 and arr.shape[1] == 3
        nrm = np.linalg.norm(arr, axis=1)
        return arr[(nrm >= min_od_norm) & (nrm <= max_od_norm)]

    h_f = _filt(od_h_pool)
    d_f = _filt(od_d_pool)
    assert len(h_f) >= 2000, f"{stain_name}: too few H-pool pixels ({len(h_f)})"
    assert len(d_f) >= 500, f"{stain_name}: too few DAB-enriched pixels ({len(d_f)})"

    # Balance both compartments equally (cap each at 80,000 pixels, upsampling rare DAB pool if needed)
    target_n = min(80000, max(len(d_f), 10000))
    idx_h = rng.choice(len(h_f), size=target_n, replace=(len(h_f) < target_n))
    idx_d = rng.choice(len(d_f), size=target_n, replace=(len(d_f) < target_n))
    od_bal = np.vstack([h_f[idx_h], d_f[idx_d]])

    gram = (od_bal.T @ od_bal) / float(len(od_bal))
    eigvals, eigvecs = np.linalg.eigh(gram)
    order = np.argsort(eigvals)[::-1]
    eigvals = eigvals[order]
    eigvecs = eigvecs[:, order]
    explained_2d = float((eigvals[0] + eigvals[1]) / np.sum(eigvals))
    assert explained_2d > 0.95, (
        f"{stain_name}: top 2 singular vectors explain only {explained_2d:.4f} of OD energy"
    )

    v1 = eigvecs[:, 0].copy()
    v2 = eigvecs[:, 1].copy()
    if float(np.dot(v1, od_bal.mean(axis=0))) < 0:
        v1 = -v1

    proj1 = od_bal @ v1
    proj2 = od_bal @ v2
    phi = np.arctan2(proj2, proj1)

    min_phi = float(np.percentile(phi, alpha_pct))
    max_phi = float(np.percentile(phi, 100.0 - alpha_pct))

    vec_a = np.cos(min_phi) * v1 + np.sin(min_phi) * v2
    vec_b = np.cos(max_phi) * v1 + np.sin(max_phi) * v2
    if float(np.sum(vec_a)) < 0:
        vec_a = -vec_a
    if float(np.sum(vec_b)) < 0:
        vec_b = -vec_b
    vec_a = vec_a / np.linalg.norm(vec_a)
    vec_b = vec_b / np.linalg.norm(vec_b)

    h_ref = M_RUIFROK_HDAB[0]
    d_ref = M_RUIFROK_HDAB[1]

    if float(np.dot(vec_a, h_ref) + np.dot(vec_b, d_ref)) >= float(np.dot(vec_b, h_ref) + np.dot(vec_a, d_ref)):
        h_est, d_est = vec_a, vec_b
    else:
        h_est, d_est = vec_b, vec_a

    cos_h = float(np.dot(h_est, h_ref))
    cos_d = float(np.dot(d_est, d_ref))
    assert cos_h > 0.85 and cos_d > 0.85, (
        f"{stain_name}: Macenko vectors diverge from H-DAB ref: "
        f"cos_H={cos_h:.4f}, cos_D={cos_d:.4f}, H={h_est}, D={d_est}"
    )

    M, M_inv = build_stain_matrix(h_est, d_est)
    return {
        "stain": stain_name,
        "H": [float(x) for x in h_est],
        "D": [float(x) for x in d_est],
        "R": [float(x) for x in M[2]],
        "M": M,
        "M_inv": M_inv,
        "n_h_pool_avail": int(len(h_f)),
        "n_d_pool_avail": int(len(d_f)),
        "n_balanced_per_comp": int(target_n),
        "explained_2d_energy": explained_2d,
        "angle_to_ruifrok_H_deg": float(np.degrees(np.arccos(np.clip(cos_h, -1.0, 1.0)))),
        "angle_to_ruifrok_D_deg": float(np.degrees(np.arccos(np.clip(cos_d, -1.0, 1.0)))),
        "angle_between_H_and_D_deg": float(np.degrees(np.arccos(np.clip(np.dot(h_est, d_est), -1.0, 1.0)))),
    }


# ---------------------------------------------------------------------------
# Tissue segmentation & white-point calibration
# ---------------------------------------------------------------------------
def segment_slide_overview(rgb: np.ndarray, mpp_overview: float) -> Dict[str, object]:
    """Segment brightfield liver overview into outer glass, tissue envelope, valid
    parenchyma (retaining pale necrotic tissue while excluding white empty vessel
    lumens & black dust/ink), and Euclidean distance (um) from tissue boundary.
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
        f"Too few candidate glass pixels ({n_cand_glass}) in overview {w}x{h}"
    )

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

    px_area_mm2 = (float(mpp_overview) / 1000.0) ** 2
    min_comp_px = max(20, int(round(MIN_COMPONENT_AREA_MM2 / px_area_mm2)))

    n_labels, labels, stats_cc, _ = cv2.connectedComponentsWithStats(rough_fg.astype(np.uint8), connectivity=8)
    keep_fg = np.zeros((h, w), dtype=bool)
    n_components_kept = 0
    for lbl in range(1, n_labels):
        area_px = int(stats_cc[lbl, cv2.CC_STAT_AREA])
        if area_px < min_comp_px:
            continue
        # Reject colorless off-tissue coverslip bubbles (e.g., 726C H&E bottom-left bubble):
        # true liver tissue (even pale necrotic tissue) has median chroma >= 6 or median OD >= 0.05
        comp_mask = labels == lbl
        med_chroma = float(np.median(chroma[comp_mask]))
        med_od = float(np.median(od_rough[comp_mask]))
        if med_chroma < 4.5 and med_od < 0.045:
            continue
        keep_fg[comp_mask] = True
        n_components_kept += 1

    assert int(np.sum(keep_fg)) >= 1000, (
        f"Tissue segmentation retained too few pixels ({int(np.sum(keep_fg))})"
    )

    close_rad_px = max(1, int(round(ENVELOPE_CLOSING_RADIUS_UM / float(mpp_overview))))
    close_kernel = cv2.getStructuringElement(
        cv2.MORPH_ELLIPSE, (2 * close_rad_px + 1, 2 * close_rad_px + 1)
    )
    closed = cv2.morphologyEx(keep_fg.astype(np.uint8), cv2.MORPH_CLOSE, close_kernel) > 0
    tissue_envelope = ndimage.binary_fill_holes(closed)

    dilate_rad_px = max(2, int(round(30.0 / float(mpp_overview))))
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
        "n_tissue_components": n_components_kept,
        "frac_exact_255": frac_exact_255,
        "excluded_255_for_i0": excluded_255_for_i0,
        "px_area_mm2": px_area_mm2,
        "tissue_envelope_area_mm2": float(n_env) * px_area_mm2,
        "valid_tissue_area_e0_mm2": float(n_valid) * px_area_mm2,
        "frac_lumen_in_envelope": float(np.sum(lumen_in_envelope)) / float(n_env),
        "frac_dark_artifact_in_envelope": float(np.sum(dark_artifact_in_envelope)) / float(n_env),
    }


# ---------------------------------------------------------------------------
# Spatial & stain-specific statistical helpers
# ---------------------------------------------------------------------------
def compute_gini(values: np.ndarray) -> float:
    """Exact Gini coefficient for non-negative 1D array."""
    x = np.asarray(values, dtype=np.float64)
    if len(x) < 2:
        return float("nan")
    x = np.maximum(x, 0.0)
    total = float(np.sum(x))
    if total <= 1e-12:
        return 0.0
    xs = np.sort(x)
    n = len(xs)
    idx = np.arange(1, n + 1, dtype=np.float64)
    return float(np.sum((2.0 * idx - n - 1.0) * xs) / (float(n) * total))


def compute_spatial_tile_metrics(
    dab_map: np.ndarray,
    interior_mask: np.ndarray,
    mpp_overview: float,
    tile_um: float = GRID_TILE_UM,
) -> Dict[str, float]:
    """Compute 250 um spatial grid heterogeneity & zonation metrics across interior."""
    h, w = dab_map.shape
    step = max(5, int(round(tile_um / float(mpp_overview))))
    tile_means: List[float] = []
    for y0 in range(0, h - step + 1, step):
        for x0 in range(0, w - step + 1, step):
            m_sub = interior_mask[y0 : y0 + step, x0 : x0 + step]
            if float(np.mean(m_sub)) >= MIN_TILE_VALID_FRAC:
                tile_means.append(float(np.mean(dab_map[y0 : y0 + step, x0 : x0 + step][m_sub])))

    arr = np.array(tile_means, dtype=np.float64)
    n_tiles = len(arr)
    assert n_tiles >= 5, f"Too few valid {tile_um} um spatial tiles ({n_tiles})"
    mean_t = float(np.mean(arr))
    std_t = float(np.std(arr, ddof=1))
    p10, p25, p50, p75, p90 = [float(v) for v in np.percentile(arr, [10, 25, 50, 75, 90])]
    kurt_t = float(stats.kurtosis(arr, fisher=True, bias=False)) if std_t > 1e-10 else 0.0
    return {
        "n_grid_tiles_250um": int(n_tiles),
        "tile250_dab_mean": mean_t,
        "tile250_dab_std": std_t,
        "tile250_dab_iqr": p75 - p25,
        "tile250_dab_cv": std_t / mean_t if mean_t > 1e-8 else float("nan"),
        "tile250_dab_p10": p10,
        "tile250_dab_p90": p90,
        "tile250_dab_p90_minus_p10": p90 - p10,
        "tile250_dab_gini": compute_gini(arr),
        "tile250_dab_kurtosis": kurt_t,
    }


def cc_metrics_binary(
    binary_mask: np.ndarray,
    interior_area_mm2: float,
    px_area_mm2: float,
    min_px: int = 2,
) -> Tuple[int, float, float]:
    """Count connected components (>= min_px), density per mm2, and largest patch area (mm2)."""
    n_cc, _, cc_stats, _ = cv2.connectedComponentsWithStats(binary_mask.astype(np.uint8), connectivity=8)
    areas_mm2 = [
        float(cc_stats[i, cv2.CC_STAT_AREA]) * px_area_mm2
        for i in range(1, n_cc)
        if int(cc_stats[i, cv2.CC_STAT_AREA]) >= min_px
    ]
    count = len(areas_mm2)
    density = float(count) / interior_area_mm2 if interior_area_mm2 > 1e-9 else float("nan")
    largest = max(areas_mm2) if areas_mm2 else 0.0
    return count, density, largest


def quantify_ihc_channel(
    stain: str,
    dab_c: np.ndarray,
    hem_c: np.ndarray,
    res_raw: np.ndarray,
    brownness: np.ndarray,
    mask: np.ndarray,
    mpp_overview: float,
    px_area_mm2: float,
    include_spatial_grid: bool = True,
) -> Dict[str, float]:
    """Compute common + stain-specific quantitative metrics for a single masked DAB channel."""
    n_px = int(np.sum(mask))
    assert n_px >= 100, f"Mask too small ({n_px} px) for {stain}"
    area_mm2 = float(n_px) * px_area_mm2

    d = dab_c[mask]
    h = hem_c[mask]
    r = res_raw[mask]
    br = brownness[mask]

    p10, p25, p50, p75, p90, p95, p99 = [
        float(v) for v in np.percentile(d, [10, 25, 50, 75, 90, 95, 99])
    ]
    d_mean = float(np.mean(d))
    d_std = float(np.std(d))

    out: Dict[str, float] = {
        "n_valid_px": n_px,
        "area_mm2": area_mm2,
        "dab_od_mean": d_mean,
        "dab_od_median": p50,
        "dab_od_std": d_std,
        "dab_od_iqr": p75 - p25,
        "dab_od_p10": p10,
        "dab_od_p90": p90,
        "dab_od_p95": p95,
        "dab_od_p99": p99,
        "hem_od_mean": float(np.mean(h)),
        "hem_od_median": float(np.median(h)),
        "res_od_abs_mean": float(np.mean(np.abs(r))),
        "rgb_brownness_mean": float(np.mean(br)),
        "rgb_brownness_p95": float(np.percentile(br, 95.0)),
    }

    if stain == "Keratin19":
        # Raw Ruifrok DAB thresholds
        for thr in CK19_THRESHOLDS:
            tag = f"{int(round(thr * 100)):03d}"
            pos_raw = d >= thr
            out[f"ck19_pct_pos_{tag}"] = float(100.0 * np.mean(pos_raw))
            # Brown-filtered CK19+ (decouples authentic brown biliary DAB from purple basophilic mineralization)
            pos_bf = (
                pos_raw
                & (br >= CK19_BROWNFILT_MIN_BROWNNESS)
                & (d >= CK19_BROWNFILT_MIN_D_OVER_H * h)
            )
            out[f"ck19_pct_pos_{tag}_brownfilt"] = float(100.0 * np.mean(pos_bf))

        pos030_map = mask & (dab_c >= 0.30)
        pos030_bf_map = (
            pos030_map
            & (brownness >= CK19_BROWNFILT_MIN_BROWNNESS)
            & (dab_c >= CK19_BROWNFILT_MIN_D_OVER_H * hem_c)
        )
        # Integrated DAB OD per mm2 (sum of DAB OD over CK19+ pixels * px_area_mm2 / interior_area_mm2 = mean DAB*I(pos))
        # Also report sum(DAB_pos) / interior_area_mm2 in OD*mm2 / mm2 = OD units, AND OD*px_um2 / mm2
        # Standard physical definition: integral(DAB dA) / total_interior_area_mm2 = sum(DAB_pos) / n_px (dimensionless OD,
        # equivalently integrated OD*mm2 per mm2). Let's store BOTH integral_OD_mm2_per_mm2 (= sum(d[pos])/n_px)
        # AND total_integrated_OD_mm2 (= sum(d[pos])*px_area_mm2)!
        d_pos030 = dab_c[pos030_map]
        d_pos030_bf = dab_c[pos030_bf_map]
        out["ck19_integrated_dab_030_per_mm2"] = float(np.sum(d_pos030) / float(n_px)) if len(d_pos030) > 0 else 0.0
        out["ck19_integrated_dab_030_brownfilt_per_mm2"] = (
            float(np.sum(d_pos030_bf) / float(n_px)) if len(d_pos030_bf) > 0 else 0.0
        )
        out["ck19_total_integrated_dab_030_od_mm2"] = float(np.sum(d_pos030) * px_area_mm2) if len(d_pos030) > 0 else 0.0

        cc_raw, cc_raw_dens, cc_raw_max = cc_metrics_binary(pos030_map, area_mm2, px_area_mm2, min_px=2)
        cc_bf, cc_bf_dens, cc_bf_max = cc_metrics_binary(pos030_bf_map, area_mm2, px_area_mm2, min_px=2)
        out["ck19_cc_count_030"] = int(cc_raw)
        out["ck19_cc_per_mm2_030"] = cc_raw_dens
        out["ck19_largest_patch_mm2_030"] = cc_raw_max
        out["ck19_cc_count_030_brownfilt"] = int(cc_bf)
        out["ck19_cc_per_mm2_030_brownfilt"] = cc_bf_dens
        out["ck19_largest_patch_mm2_030_brownfilt"] = cc_bf_max

        # Fraction of raw DAB>=0.30 pixels that pass brownness filter (exposes mineralization artifact on 659B!)
        n_raw_030 = int(np.sum(pos030_map))
        n_bf_030 = int(np.sum(pos030_bf_map))
        out["ck19_brownfilt_retention_frac"] = float(n_bf_030) / float(n_raw_030) if n_raw_030 >= 5 else float("nan")
        out["ck19_raw030_mean_hem"] = float(np.mean(hem_c[pos030_map])) if n_raw_030 >= 5 else float("nan")
        out["ck19_raw030_mean_brownness"] = float(np.mean(brownness[pos030_map])) if n_raw_030 >= 5 else float("nan")

    elif stain == "GS":
        for thr in GS_THRESHOLDS:
            tag = f"{int(round(thr * 100)):03d}"
            out[f"gs_pct_pos_{tag}"] = float(100.0 * np.mean(d >= thr))

        gs_pos035_mask = mask & (dab_c >= 0.35)
        d_gs_pos = dab_c[gs_pos035_mask]
        if len(d_gs_pos) >= 20:
            out["gs_pos_region_mean_dab_035"] = float(np.mean(d_gs_pos))
            out["gs_pos_region_median_dab_035"] = float(np.median(d_gs_pos))
        else:
            out["gs_pos_region_mean_dab_035"] = float("nan")
            out["gs_pos_region_median_dab_035"] = float("nan")

        out["gs_spatial_gini"] = compute_gini(d)
        out["gs_pixel_kurtosis"] = float(stats.kurtosis(d, fisher=True, bias=False)) if d_std > 1e-10 else 0.0
        out["gs_pixel_skewness"] = float(stats.skew(d, bias=False)) if d_std > 1e-10 else 0.0

        cc_gs, cc_gs_dens, cc_gs_max = cc_metrics_binary(gs_pos035_mask, area_mm2, px_area_mm2, min_px=3)
        out["gs_ring_cc_count_035"] = int(cc_gs)
        out["gs_ring_cc_per_mm2_035"] = cc_gs_dens
        out["gs_largest_patch_mm2_035"] = cc_gs_max

        if include_spatial_grid:
            grid = compute_spatial_tile_metrics(dab_c, mask, mpp_overview, GRID_TILE_UM)
            for k, v in grid.items():
                out[f"gs_{k}"] = v

    elif stain == "Arginase1":
        for thr in ARG1_POS_THRESHOLDS:
            tag = f"{int(round(thr * 100)):03d}"
            out[f"arg1_pct_pos_{tag}"] = float(100.0 * np.mean(d >= thr))
        for thr in ARG1_NEG_THRESHOLDS:
            tag = f"{int(round(thr * 100)):03d}"
            out[f"arg1_pct_neg_lt{tag}"] = float(100.0 * np.mean(d < thr))

        for thr, tag in [(0.15, "ge015"), (0.20, "ge020")]:
            sel = d >= thr
            if int(np.sum(sel)) >= 50:
                out[f"arg1_viable_dab_mean_{tag}"] = float(np.mean(d[sel]))
                out[f"arg1_viable_dab_median_{tag}"] = float(np.median(d[sel]))
            else:
                out[f"arg1_viable_dab_mean_{tag}"] = float("nan")
                out[f"arg1_viable_dab_median_{tag}"] = float("nan")

        # Contiguous Arg1-negative (<0.10) dropout patches + Hematoxylin necrosis verification
        neg010_map = mask & (dab_c < 0.10)
        pos015_map = mask & (dab_c >= 0.15)
        open_r = max(1, int(round(25.0 / float(mpp_overview))))
        open_k = cv2.getStructuringElement(cv2.MORPH_ELLIPSE, (2 * open_r + 1, 2 * open_r + 1))
        neg_opened = cv2.morphologyEx(neg010_map.astype(np.uint8), cv2.MORPH_OPEN, open_k)
        _, _, neg_largest_mm2 = cc_metrics_binary(neg_opened > 0, area_mm2, px_area_mm2, min_px=5)
        out["arg1_neg_largest_cc_mm2"] = neg_largest_mm2

        n_neg = int(np.sum(neg010_map))
        n_pos = int(np.sum(pos015_map))
        if n_neg >= 50 and n_pos >= 50:
            neg_h = float(np.mean(hem_c[neg010_map]))
            pos_h = float(np.mean(hem_c[pos015_map]))
            out["arg1_neg_zone_hem_mean"] = neg_h
            out["arg1_pos_zone_hem_mean"] = pos_h
            out["arg1_neg_to_pos_hem_ratio"] = neg_h / pos_h if pos_h > 1e-6 else float("nan")
        else:
            out["arg1_neg_zone_hem_mean"] = float("nan")
            out["arg1_pos_zone_hem_mean"] = float("nan")
            out["arg1_neg_to_pos_hem_ratio"] = float("nan")

    elif stain == "Ki67":
        for thr in KI67_OV_THRESHOLDS:
            tag = f"{int(round(thr * 100)):03d}"
            out[f"ki67_ov_pct_pos_{tag}"] = float(100.0 * np.mean(d >= thr))
        # Brown-filtered coarse overview check
        pos25_bf = (d >= 0.25) & (br >= 0.06)
        out["ki67_ov_pct_pos_025_brownfilt"] = float(100.0 * np.mean(pos25_bf))

    return out


# ---------------------------------------------------------------------------
# QC Mask Overlay Rendering (all 4 IHC stains + H&E)
# ---------------------------------------------------------------------------
def render_stain_qc_grid(
    stain: str,
    items: List[Dict[str, object]],
    out_path: Path,
) -> None:
    """Render 4-column diagnostic QC grid for selected representative slides of a stain."""
    n_rows = len(items)
    fig, axes = plt.subplots(n_rows, 4, figsize=(17.0, 3.8 * n_rows), dpi=150)
    if n_rows == 1:
        axes = axes[None, :]

    fig.suptitle(
        f"Overview Masking, 200 um Erosion & Stain-Specific Deconvolution QC — {stain}",
        fontsize=14,
        fontweight="bold",
        y=0.995,
    )

    for i, it in enumerate(items):
        rgb = it["rgb"]
        seg = it["seg"]
        dab = it["dab"]
        hem = it["hem"]
        br = it["brownness"]
        m = it["metrics"]
        role = it["role"]

        valid = seg["valid_tissue"]
        lumen = seg["lumen_in_envelope"]
        dark_art = seg["dark_artifact_in_envelope"]
        dist_um = seg["dist_um"]
        interior = valid & (dist_um >= PRIMARY_EROSION_UM)
        rim = valid & (dist_um < PRIMARY_EROSION_UM)

        # Col 0: Original overview
        axes[i, 0].imshow(rgb)
        axes[i, 0].set_title(
            f"{m['block_id']} ({role})\nI0=({m['I0_R']:.0f},{m['I0_G']:.0f},{m['I0_B']:.0f}) | "
            f"mpp={m['mpp_overview_um']:.1f}um | Area={m['interior_area_e200_mm2']:.1f}mm2",
            fontsize=8.8,
        )
        axes[i, 0].axis("off")

        # Col 1: Tissue / Erosion / Lumen / Dust mask
        gray = cv2.cvtColor(rgb, cv2.COLOR_RGB2GRAY)
        mask_ov = np.stack([gray, gray, gray], axis=-1).astype(np.float64)
        mask_ov[interior] = 0.55 * mask_ov[interior] + 0.45 * np.array([50, 195, 90])
        mask_ov[rim] = 0.40 * mask_ov[rim] + 0.60 * np.array([255, 190, 20])
        mask_ov[lumen] = 0.30 * mask_ov[lumen] + 0.70 * np.array([0, 210, 255])
        mask_ov[dark_art] = np.array([240, 30, 30])
        axes[i, 1].imshow(np.clip(mask_ov, 0, 255).astype(np.uint8))
        axes[i, 1].set_title(
            f"Green=Int>=200um, Yellow=Rim, Cyan=Lumen({100*m['frac_lumen_in_envelope']:.1f}%)\n"
            f"Red=Dust({100*m['frac_dark_artifact_in_envelope']:.2f}%) | MaxDepth={m['max_tissue_depth_um']:.0f}um",
            fontsize=8.5,
        )
        axes[i, 1].axis("off")

        # Col 2: Ruifrok DAB (or H&E Hematoxylin) heatmap
        if stain == "H&E":
            h_vis = np.ma.masked_where(~valid, hem)
            cmap = plt.cm.viridis.copy()
            cmap.set_bad(color="#E8ECEF")
            axes[i, 2].imshow(h_vis, cmap=cmap, vmin=0.0, vmax=0.80)
            axes[i, 2].contour(interior.astype(np.uint8), levels=[0.5], colors=["#FF4444"], linewidths=0.7)
            axes[i, 2].set_title(
                f"Ruifrok H&E Hematoxylin OD\nInt H={m['he_ov_hem_mean']:.3f}, E={m['he_ov_eosin_mean']:.3f}",
                fontsize=8.5,
            )
            axes[i, 2].axis("off")

            e_vis = np.ma.masked_where(~valid, dab)  # here 'dab' holds Eosin for H&E
            cmap2 = plt.cm.magma.copy()
            cmap2.set_bad(color="#E8ECEF")
            axes[i, 3].imshow(e_vis, cmap=cmap2, vmin=0.0, vmax=0.80)
            axes[i, 3].set_title(
                f"Ruifrok H&E Eosin OD (cyan=envelope check)\nComp={m['n_tissue_components']} | PathCarc={m['pathologist_pct_carcinoma']:.0f}%",
                fontsize=8.5,
            )
            axes[i, 3].axis("off")
        else:
            vmax = 0.80 if stain in ("Arginase1", "GS") else 0.60
            dab_vis = np.ma.masked_where(~valid, dab)
            cmap = plt.cm.magma.copy()
            cmap.set_bad(color="#E8ECEF")
            axes[i, 2].imshow(dab_vis, cmap=cmap, vmin=0.0, vmax=vmax)
            axes[i, 2].contour(interior.astype(np.uint8), levels=[0.5], colors=["#00FFFF"], linewidths=0.6)
            axes[i, 2].set_title(
                f"Ruifrok DAB OD (0-{vmax:.1f}, cyan=200um)\nMean={m['dab_od_mean']:.3f}, P95={m['dab_od_p95']:.3f}",
                fontsize=8.5,
            )
            axes[i, 2].axis("off")

            # Col 3: Stain-specific feature overlay
            feat = np.stack([gray, gray, gray], axis=-1).astype(np.float64)
            feat[~valid] = np.array([235, 238, 242])
            if stain == "Keratin19":
                raw_pos = interior & (dab >= 0.30)
                bf_pos = (
                    raw_pos
                    & (br >= CK19_BROWNFILT_MIN_BROWNNESS)
                    & (dab >= CK19_BROWNFILT_MIN_D_OVER_H * hem)
                )
                rej_pos = raw_pos & (~bf_pos)
                # Dilate tiny ducts slightly (2 px) purely for visualization visibility on overview
                k3 = np.ones((3, 3), np.uint8)
                bf_vis = cv2.dilate(bf_pos.astype(np.uint8), k3) > 0
                rej_vis = cv2.dilate(rej_pos.astype(np.uint8), k3) > 0
                feat[rej_vis] = np.array([235, 40, 40])      # Red = rejected basophilic/mineral false pos
                feat[bf_vis] = np.array([15, 220, 60])       # Bright green = authentic brown CK19+
                t3 = (
                    f"Green=Auth CK19+(>=0.30): {m['ck19_pct_pos_030_brownfilt']:.3f}% ({m['ck19_cc_per_mm2_030_brownfilt']:.2f}/mm2)\n"
                    f"Red=Rej Raw(mineral): Raw={m['ck19_pct_pos_030']:.3f}% | MaxPatch={m['ck19_largest_patch_mm2_030_brownfilt']:.3f}mm2"
                )
            elif stain == "GS":
                pos35 = interior & (dab >= 0.35)
                pos25_only = interior & (dab >= 0.25) & (dab < 0.35)
                feat[pos25_only] = 0.35 * feat[pos25_only] + 0.65 * np.array([255, 200, 40])
                feat[pos35] = np.array([235, 95, 10])
                t3 = (
                    f"Orange=GS+(>=0.35): {m['gs_pct_pos_035']:.1f}% | >=0.25: {m['gs_pct_pos_025']:.1f}%\n"
                    f"Gini={m['gs_spatial_gini']:.3f}, Kurt={m['gs_pixel_kurtosis']:.1f}, TileP90-P10={m['gs_tile250_dab_p90_minus_p10']:.3f}"
                )
            elif stain == "Arginase1":
                viab = interior & (dab >= 0.15)
                neg = interior & (dab < 0.10)
                mid = interior & (dab >= 0.10) & (dab < 0.15)
                feat[viab] = 0.55 * feat[viab] + 0.45 * np.array([45, 195, 80])
                feat[mid] = 0.50 * feat[mid] + 0.50 * np.array([255, 200, 40])
                feat[neg] = 0.40 * feat[neg] + 0.60 * np.array([195, 45, 225])
                t3 = (
                    f"Green=Viable(>=0.15): {m['arg1_pct_pos_015']:.1f}% (OD={m['arg1_viable_dab_mean_ge015']:.3f})\n"
                    f"Purple=Neg(<0.10): {m['arg1_pct_neg_lt010']:.1f}% | Neg/Pos H={m['arg1_neg_to_pos_hem_ratio']:.2f}"
                )
            else:  # Ki67
                pos25 = interior & (dab >= 0.25)
                k3 = np.ones((3, 3), np.uint8)
                p_vis = cv2.dilate(pos25.astype(np.uint8), k3) > 0
                feat[p_vis] = np.array([235, 50, 15])
                t3 = (
                    f"Overview Ki67 Coarse Check (primary=20x in 04)\n"
                    f"Red=DAB>=0.25: {m['ki67_ov_pct_pos_025']:.2f}% | >=0.35: {m['ki67_ov_pct_pos_035']:.2f}%"
                )

            axes[i, 3].imshow(np.clip(feat, 0, 255).astype(np.uint8))
            axes[i, 3].set_title(t3, fontsize=8.3)
            axes[i, 3].axis("off")

    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Strict input loading & reconciliation
# ---------------------------------------------------------------------------
def load_inputs() -> pd.DataFrame:
    """Strictly load and join master table (96 -> 95 active), overview index (95), and visual QC (95)."""
    assert MASTER_TABLE_PATH.exists(), f"Missing {MASTER_TABLE_PATH}"
    assert OVERVIEWS_INDEX_PATH.exists(), f"Missing {OVERVIEWS_INDEX_PATH}"
    assert VISUAL_QC_PATH.exists(), f"Missing {VISUAL_QC_PATH}"

    master = pd.read_csv(
        MASTER_TABLE_PATH,
        dtype={"slide_id": str, "block_id": str, "mouse_id": str, "sample_id_ocr": str},
    )
    print(f"[load] master rows={len(master)}, excluded={int(master['exclude_flag'].sum())}")
    assert len(master) == 96, f"Expected 96 rows in master table, got {len(master)}"
    excluded = master[master["exclude_flag"]].copy()
    assert len(excluded) == 1 and str(excluded.iloc[0]["mouse_id"]) == "557", (
        f"Expected exactly 1 excluded slide (mouse 557), got {excluded[['slide_id', 'mouse_id']].to_dict('records')}"
    )
    active = master[~master["exclude_flag"]].copy().reset_index(drop=True)
    assert len(active) == 95, f"Expected 95 active CPC35143 slides, got {len(active)}"
    assert active["slide_id"].duplicated().sum() == 0

    ov = pd.read_csv(OVERVIEWS_INDEX_PATH, dtype={"slide_id": str, "block_id": str, "mouse_id": str})
    assert len(ov) == 95, f"Expected 95 rows in overviews_index.csv, got {len(ov)}"
    assert set(active["slide_id"]) == set(ov["slide_id"]), "slide_id mismatch between master and overviews_index"

    vqc = pd.read_csv(VISUAL_QC_PATH, dtype={"slide_id": str, "block_id": str, "mouse_id": str})
    assert len(vqc) == 95, f"Expected 95 rows in visual_qc.csv, got {len(vqc)}"
    assert set(active["slide_id"]) == set(vqc["slide_id"]), "slide_id mismatch between master and visual_qc"

    df = active.merge(
        ov[[
            "slide_id", "genotype_group", "overview_w", "overview_h",
            "mpp_overview", "scale_factor", "overview_path", "sha256_12",
        ]],
        on="slide_id",
        how="inner",
        validate="one_to_one",
    ).merge(
        vqc[[
            "slide_id", "visual_qc_status", "ck19_intratumoral_call", "ck19_ductular_call",
            "gs_pattern_call", "arg1_tumor_call", "ki67_visual_call",
            "necrosis_flag", "steatosis_flag", "mineralization_flag",
            "fold_tear_flag", "edge_artifact_flag", "stain_smudge_flag",
            "serial_rotation_flag", "slide_specific_artifact",
        ]],
        on="slide_id",
        how="inner",
        validate="one_to_one",
    )
    assert len(df) == 95
    # Verify stain counts
    counts = df["stain"].value_counts().to_dict()
    print(f"[load] verified 95 active slides by stain: {counts}")
    assert counts == {"H&E": 20, "Arginase1": 18, "GS": 19, "Keratin19": 19, "Ki67": 19}, (
        f"Unexpected stain counts: {counts}"
    )
    for p in df["overview_path"]:
        assert Path(p).exists(), f"Missing overview PNG: {p}"
    return df


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    df = load_inputs()

    # -----------------------------------------------------------------------
    # Pass 1: Segment all 95 slides, cache RGB + segmentation + OD pools for Macenko
    # -----------------------------------------------------------------------
    print("\n=== Pass 1: Tissue Segmentation, I0 Calibration & Stain-Specific OD Pooling (95 slides) ===")
    slide_cache: Dict[str, Dict[str, object]] = {}
    macenko_h_pools: Dict[str, List[np.ndarray]] = {s: [] for s in IHC_STAINS}
    macenko_d_pools: Dict[str, List[np.ndarray]] = {s: [] for s in IHC_STAINS}

    for idx, row in df.iterrows():
        sid = str(row["slide_id"])
        stain = str(row["stain"])
        mpp_ov = float(row["mpp_overview"])
        with Image.open(row["overview_path"]) as im:
            rgb = np.asarray(im.convert("RGB"), dtype=np.uint8)
        assert rgb.shape[1] == int(row["overview_w"]) and rgb.shape[0] == int(row["overview_h"]), (
            f"Overview shape mismatch for {sid}: got {rgb.shape[:2]} vs ({row['overview_h']}, {row['overview_w']})"
        )

        seg = segment_slide_overview(rgb, mpp_ov)
        od_cal = rgb_to_od(rgb, seg["i0_p95"])
        slide_cache[sid] = {"rgb": rgb, "seg": seg, "od_cal": od_cal}

        if stain in IHC_STAINS:
            interior = seg["valid_tissue"] & (seg["dist_um"] >= PRIMARY_EROSION_UM)
            h_raw, d_raw, _ = deconvolve_od(od_cal, M_RUIFROK_HDAB_INV)
            br = od_cal[..., 2] - od_cal[..., 0]
            od_int = od_cal[interior]
            h_int = h_raw[interior]
            d_int = d_raw[interior]
            br_int = br[interior]

            # H-dominant interior sample (up to 6,000 px per slide)
            h_sel = (h_int >= 0.15) & (d_int < 0.15)
            h_cands = od_int[h_sel] if int(np.sum(h_sel)) >= 200 else od_int
            if len(h_cands) > 6000:
                h_cands = h_cands[rng.choice(len(h_cands), size=6000, replace=False)]
            macenko_h_pools[stain].append(h_cands)

            # Brown DAB-enriched interior sample (exclude purple mineralization via brownness gate;
            # Ki67 single-nucleus spots suffer partial-volume dilution on ~10 um/px overviews so use 0.16/0.04)
            if stain == "Ki67":
                d_sel = (d_int >= 0.16) & (br_int >= 0.04)
            else:
                d_sel = (d_int >= 0.22) & (br_int >= 0.08)
            if int(np.sum(d_sel)) > 0:
                d_cands = od_int[d_sel]
                if len(d_cands) > 8000:
                    d_cands = d_cands[rng.choice(len(d_cands), size=8000, replace=False)]
                macenko_d_pools[stain].append(d_cands)

    print(f"[pass1] segmented all 95 slides in {time.time() - t0:.1f}s")

    # Fit stain-specific Macenko SVD vectors for each of the 4 IHC stains
    print("\n=== Fitting Stain-Specific Macenko SVD Stain Matrices ===")
    macenko_models: Dict[str, Dict[str, object]] = {}
    stain_vectors_export: Dict[str, object] = {
        "ruifrok_hdab": {
            "H": M_RUIFROK_HDAB[0].tolist(),
            "D": M_RUIFROK_HDAB[1].tolist(),
            "R": M_RUIFROK_HDAB[2].tolist(),
        },
        "ruifrok_he": {
            "H": M_RUIFROK_HE[0].tolist(),
            "E": M_RUIFROK_HE[1].tolist(),
            "R": M_RUIFROK_HE[2].tolist(),
        },
        "macenko_by_stain": {},
    }
    for stain in IHC_STAINS:
        h_pool = np.vstack(macenko_h_pools[stain])
        d_pool = np.vstack(macenko_d_pools[stain])
        mod = fit_macenko_hdab_balanced(h_pool, d_pool, stain, rng=rng)
        macenko_models[stain] = mod
        stain_vectors_export["macenko_by_stain"][stain] = {
            k: v for k, v in mod.items() if k not in ("M", "M_inv")
        }
        print(
            f"  {stain:<10s}: H_pool={mod['n_h_pool_avail']:>6d}, D_pool={mod['n_d_pool_avail']:>6d}, "
            f"2D_var={100*mod['explained_2d_energy']:.2f}%, "
            f"ang(H,ref)={mod['angle_to_ruifrok_H_deg']:.2f}deg, "
            f"ang(D,ref)={mod['angle_to_ruifrok_D_deg']:.2f}deg, "
            f"ang(H,D)={mod['angle_between_H_and_D_deg']:.2f}deg"
        )

    OUT_STAIN_VECTORS_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_STAIN_VECTORS_JSON, "w") as f:
        json.dump(stain_vectors_export, f, indent=2)
    print(f"[saved] {OUT_STAIN_VECTORS_JSON}")

    # -----------------------------------------------------------------------
    # Pass 2: Full stain-specific quantification + sensitivity sweep + QC overlays
    # -----------------------------------------------------------------------
    print("\n=== Pass 2: Stain-Specific Quantification & Sensitivity Grid (95 slides) ===")
    # Select representative slides per stain for visual QC overlay verification:
    # WT (645), dKO non-tumor (656), Tsc1^LKO clean HCC (720), Tsc1^LKO necrotic/mineralized HCC (659B),
    # dKO escaper HCC (726A & 726C), plus steatotic WT 660 for H&E
    qc_blocks_ihc = [
        ("645", "WT clean control"),
        ("656", "dKO non-tumor"),
        ("720", "Tsc1^LKO HCC (scar)"),
        ("659B", "Tsc1^LKO necrotic/min HCC"),
        ("726A", "dKO escaper HCC (rim)"),
        ("726C", "dKO escaper HCC (necrotic)"),
    ]
    qc_blocks_he = [
        ("645", "WT clean control"),
        ("660", "WT 60% steatosis"),
        ("656", "dKO non-tumor"),
        ("720", "Tsc1^LKO HCC"),
        ("659B", "Tsc1^LKO necrotic HCC"),
        ("726C", "dKO escaper HCC + bubble"),
    ]
    qc_collect: Dict[str, Dict[str, Dict[str, object]]] = {s: {} for s in IHC_STAINS + ["H&E"]}

    per_slide_rows: List[Dict[str, object]] = []
    sens_rows: List[Dict[str, object]] = []

    for idx, row in df.iterrows():
        sid = str(row["slide_id"])
        stain = str(row["stain"])
        block_id = str(row["block_id"])
        mpp_ov = float(row["mpp_overview"])
        c = slide_cache[sid]
        rgb = c["rgb"]
        seg = c["seg"]
        od_cal = c["od_cal"]

        valid = seg["valid_tissue"]
        dist_um = seg["dist_um"]
        px_area_mm2 = float(seg["px_area_mm2"])
        interior_200 = valid & (dist_um >= PRIMARY_EROSION_UM)
        rim_150 = valid & (dist_um < RIM_MAX_UM)
        assert int(np.sum(interior_200)) >= 200, f"Interior >=200um too small for {block_id} {stain}"

        rec: Dict[str, object] = {
            "slide_id": sid,
            "filename": row["filename"],
            "block_id": block_id,
            "mouse_id": str(row["mouse_id"]),
            "genotype": row["genotype"],
            "genotype_paper": row["genotype_paper"],
            "genotype_group": row["genotype_group"],
            "dko_tumor_escaper": bool(row["dko_tumor_escaper"]),
            "stain": stain,
            "tray": row["tray"],
            "stain_date": row["stain_date"],
            "dab_species": row["dab_species"],
            "width_px": int(row["width_px"]),
            "height_px": int(row["height_px"]),
            "mpp_x": float(row["mpp_x"]),
            "overview_w": int(row["overview_w"]),
            "overview_h": int(row["overview_h"]),
            "mpp_overview_um": mpp_ov,
            "I0_R": float(seg["i0_p95"][0]),
            "I0_G": float(seg["i0_p95"][1]),
            "I0_B": float(seg["i0_p95"][2]),
            "I0_p98_mean": float(np.mean(seg["i0_p98"])),
            "I0_med_mean": float(np.mean(seg["i0_med"])),
            "n_outer_glass_px": int(seg["n_outer_glass"]),
            "n_tissue_components": int(seg["n_tissue_components"]),
            "tissue_envelope_area_mm2": float(seg["tissue_envelope_area_mm2"]),
            "valid_tissue_area_e0_mm2": float(seg["valid_tissue_area_e0_mm2"]),
            "interior_area_e200_mm2": float(np.sum(interior_200)) * px_area_mm2,
            "frac_retained_e200": float(np.sum(interior_200)) / float(np.sum(valid)),
            "frac_lumen_in_envelope": float(seg["frac_lumen_in_envelope"]),
            "frac_dark_artifact_in_envelope": float(seg["frac_dark_artifact_in_envelope"]),
            "max_tissue_depth_um": float(seg["max_tissue_depth_um"]),
            "pathologist_pct_normal": row["pathologist_pct_normal"],
            "pathologist_pct_adaptive": row["pathologist_pct_adaptive"],
            "pathologist_pct_dysplastic": row["pathologist_pct_dysplastic"],
            "pathologist_pct_adenoma": row["pathologist_pct_adenoma"],
            "pathologist_pct_carcinoma": row["pathologist_pct_carcinoma"],
            "pathologist_has_carcinoma": bool(row["pathologist_has_carcinoma"]),
            "pathologist_has_adenoma": bool(row["pathologist_has_adenoma"]),
            "pathologist_has_necrosis": bool(row["pathologist_has_necrosis"]),
            "pathologist_has_karyocytomegaly": bool(row["pathologist_has_karyocytomegaly"]),
            "afp": row["afp"],
            "alt": row["alt"],
            "afp_edit": row["afp_edit"],
            "visual_qc_status": row["visual_qc_status"],
            "ck19_intratumoral_call": row["ck19_intratumoral_call"],
            "ck19_ductular_call": row["ck19_ductular_call"],
            "gs_pattern_call": row["gs_pattern_call"],
            "arg1_tumor_call": row["arg1_tumor_call"],
            "ki67_visual_call": row["ki67_visual_call"],
            "necrosis_flag": bool(row["necrosis_flag"]),
            "steatosis_flag": bool(row["steatosis_flag"]),
            "mineralization_flag": bool(row["mineralization_flag"]),
            "slide_specific_artifact": row["slide_specific_artifact"],
        }

        if stain == "H&E":
            h_he, e_he, r_he = deconvolve_od(od_cal, M_RUIFROK_HE_INV)
            h_c = np.maximum(h_he, 0.0)
            e_c = np.maximum(e_he, 0.0)
            rec["he_ov_hem_mean"] = float(np.mean(h_c[interior_200]))
            rec["he_ov_hem_median"] = float(np.median(h_c[interior_200]))
            rec["he_ov_eosin_mean"] = float(np.mean(e_c[interior_200]))
            rec["he_ov_eosin_median"] = float(np.median(e_c[interior_200]))
            rec["he_ov_h_to_e_ratio"] = (
                rec["he_ov_hem_mean"] / rec["he_ov_eosin_mean"]
                if rec["he_ov_eosin_mean"] > 1e-6 else float("nan")
            )
            rec["he_ov_res_abs_mean"] = float(np.mean(np.abs(r_he[interior_200])))

            for b_pick, role_lbl in qc_blocks_he:
                if block_id == b_pick:
                    qc_collect["H&E"][b_pick] = {
                        "rgb": rgb, "seg": seg, "dab": e_c, "hem": h_c,
                        "brownness": np.zeros_like(h_c), "metrics": dict(rec), "role": role_lbl,
                    }
        else:
            # Primary: Ruifrok H-DAB on calibrated I0_p95
            h_raw, d_raw, r_raw = deconvolve_od(od_cal, M_RUIFROK_HDAB_INV)
            h_c = np.maximum(h_raw, 0.0)
            d_c = np.maximum(d_raw, 0.0)
            brownness = od_cal[..., 2] - od_cal[..., 0]

            # Sensitivity: Stain-specific Macenko SVD on calibrated I0_p95
            m_mac_inv = macenko_models[stain]["M_inv"]
            hm_raw, dm_raw, rm_raw = deconvolve_od(od_cal, m_mac_inv)
            hm_c = np.maximum(hm_raw, 0.0)
            dm_c = np.maximum(dm_raw, 0.0)

            # Sensitivity: Ruifrok H-DAB on fixed I0 = 255
            od_fix = rgb_to_od(rgb, np.array([255.0, 255.0, 255.0], dtype=np.float64))
            hf_raw, df_raw, rf_raw = deconvolve_od(od_fix, M_RUIFROK_HDAB_INV)
            hf_c = np.maximum(hf_raw, 0.0)
            df_c = np.maximum(df_raw, 0.0)
            br_fix = od_fix[..., 2] - od_fix[..., 0]

            # Primary metrics at erosion = 200 um
            prim = quantify_ihc_channel(
                stain, d_c, h_c, r_raw, brownness, interior_200, mpp_ov, px_area_mm2, include_spatial_grid=True
            )
            for k, v in prim.items():
                if k not in ("n_valid_px", "area_mm2"):
                    rec[k] = v

            # Rim (0-150 um) vs interior edge-artifact audit
            if int(np.sum(rim_150)) >= 50:
                rim_dab = float(np.mean(d_c[rim_150]))
                rec["rim_0_150_dab_mean"] = rim_dab
                rec["rim_minus_interior_dab_mean"] = rim_dab - float(prim["dab_od_mean"])
            else:
                rec["rim_0_150_dab_mean"] = float("nan")
                rec["rim_minus_interior_dab_mean"] = float("nan")

            # Also record Macenko primary-equivalent summary directly on per_slide table for quick cross-check
            mac_200 = quantify_ihc_channel(
                stain, dm_c, hm_c, rm_raw, brownness, interior_200, mpp_ov, px_area_mm2, include_spatial_grid=False
            )
            rec["macenko_dab_od_mean"] = mac_200["dab_od_mean"]
            rec["macenko_dab_od_median"] = mac_200["dab_od_median"]
            if stain == "Keratin19":
                rec["macenko_ck19_pct_pos_030"] = mac_200["ck19_pct_pos_030"]
                rec["macenko_ck19_pct_pos_030_brownfilt"] = mac_200["ck19_pct_pos_030_brownfilt"]
                # Also record 0 um erosion CK19 to check peripheral compressed rim (e.g., 726A!)
                ck_e0 = quantify_ihc_channel(
                    stain, d_c, h_c, r_raw, brownness, valid, mpp_ov, px_area_mm2, include_spatial_grid=False
                )
                rec["ck19_pct_pos_030_e0"] = ck_e0["ck19_pct_pos_030"]
                rec["ck19_pct_pos_030_brownfilt_e0"] = ck_e0["ck19_pct_pos_030_brownfilt"]
            elif stain == "GS":
                rec["macenko_gs_pct_pos_035"] = mac_200["gs_pct_pos_035"]
                rec["macenko_gs_spatial_gini"] = mac_200["gs_spatial_gini"]
            elif stain == "Arginase1":
                rec["macenko_arg1_viable_dab_mean_ge015"] = mac_200["arg1_viable_dab_mean_ge015"]
                rec["macenko_arg1_pct_neg_lt010"] = mac_200["arg1_pct_neg_lt010"]
            elif stain == "Ki67":
                rec["macenko_ki67_ov_pct_pos_025"] = mac_200["ki67_ov_pct_pos_025"]

            # Full sensitivity sweep across (method x erosion)
            method_configs = [
                ("ruifrok_calI0", d_c, h_c, r_raw, brownness),
                ("macenko_calI0", dm_c, hm_c, rm_raw, brownness),
                ("ruifrok_fixI0", df_c, hf_c, rf_raw, br_fix),
                ("rgb_brownness_calI0", np.maximum(brownness, 0.0), h_c, r_raw, brownness),
            ]
            for erosion_um in EROSION_DISTANCES_UM:
                emask = valid if erosion_um == 0 else (valid & (dist_um >= erosion_um))
                for mname, d_map, h_map, r_map, br_map in method_configs:
                    sm = quantify_ihc_channel(
                        stain, d_map, h_map, r_map, br_map, emask, mpp_ov, px_area_mm2, include_spatial_grid=False
                    )
                    srec: Dict[str, object] = {
                        "slide_id": sid,
                        "block_id": block_id,
                        "mouse_id": str(row["mouse_id"]),
                        "genotype_group": row["genotype_group"],
                        "dko_tumor_escaper": bool(row["dko_tumor_escaper"]),
                        "stain": stain,
                        "tray": row["tray"],
                        "method": mname,
                        "erosion_um": int(erosion_um),
                    }
                    srec.update(sm)
                    sens_rows.append(srec)

            for b_pick, role_lbl in qc_blocks_ihc:
                if block_id == b_pick:
                    qc_collect[stain][b_pick] = {
                        "rgb": rgb, "seg": seg, "dab": d_c, "hem": h_c,
                        "brownness": brownness, "metrics": dict(rec), "role": role_lbl,
                    }

        per_slide_rows.append(rec)

    out_df = pd.DataFrame(per_slide_rows)
    sens_df = pd.DataFrame(sens_rows)
    assert len(out_df) == 95, f"Expected 95 rows in overview per-slide table, got {len(out_df)}"
    assert len(sens_df) == 75 * len(EROSION_DISTANCES_UM) * 4, (
        f"Expected {75 * 3 * 4} rows in sensitivity table, got {len(sens_df)}"
    )

    OUT_OVERVIEW_SLIDE_CSV.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(OUT_OVERVIEW_SLIDE_CSV, index=False)
    sens_df.to_csv(OUT_SENSITIVITY_CSV, index=False)
    print(f"[saved] {OUT_OVERVIEW_SLIDE_CSV} ({len(out_df)} rows, {len(out_df.columns)} cols)")
    print(f"[saved] {OUT_SENSITIVITY_CSV} ({len(sens_df)} rows, {len(sens_df.columns)} cols)")

    # Render QC mask overlay PNGs for all 4 IHC stains + H&E
    print("\n=== Rendering Overview QC Mask Overlays ===")
    qc_file_map = {
        "Keratin19": ("qc_overview_ck19.png", qc_blocks_ihc),
        "GS": ("qc_overview_gs.png", qc_blocks_ihc),
        "Arginase1": ("qc_overview_arg1.png", qc_blocks_ihc),
        "Ki67": ("qc_overview_ki67.png", qc_blocks_ihc),
        "H&E": ("qc_overview_he_masks.png", qc_blocks_he),
    }
    for stain, (fname, blk_spec) in qc_file_map.items():
        ordered = [qc_collect[stain][b] for b, _ in blk_spec if b in qc_collect[stain]]
        assert len(ordered) >= 4, f"Too few QC slides collected for {stain}: {len(ordered)}"
        out_p = QC_MASKS_DIR / fname
        render_stain_qc_grid(stain, ordered, out_p)
        print(f"  [saved] {out_p} ({len(ordered)} slides)")

    # Print crisp per-stain summary tables by genotype_group for verification
    print("\n=== OVERVIEW QUANTIFICATION SUMMARY (Erosion = 200 um, Ruifrok Calibrated I0) ===")
    for stain in IHC_STAINS:
        sub = out_df[out_df["stain"] == stain]
        print(f"\n--- {stain} (n={len(sub)} slides) ---")
        if stain == "Keratin19":
            cols = [
                "block_id", "genotype_group", "ck19_pct_pos_020", "ck19_pct_pos_030",
                "ck19_pct_pos_030_brownfilt", "ck19_pct_pos_045", "ck19_cc_per_mm2_030_brownfilt",
                "ck19_largest_patch_mm2_030_brownfilt", "ck19_brownfilt_retention_frac",
            ]
        elif stain == "GS":
            cols = [
                "block_id", "genotype_group", "gs_pct_pos_025", "gs_pct_pos_035", "gs_pct_pos_050",
                "dab_od_mean", "gs_pos_region_mean_dab_035", "gs_spatial_gini",
                "gs_pixel_kurtosis", "gs_tile250_dab_p90_minus_p10",
            ]
        elif stain == "Arginase1":
            cols = [
                "block_id", "genotype_group", "dab_od_mean", "dab_od_median",
                "arg1_viable_dab_mean_ge015", "arg1_pct_pos_015", "arg1_pct_neg_lt010",
                "arg1_neg_largest_cc_mm2", "arg1_neg_to_pos_hem_ratio",
            ]
        else:
            cols = [
                "block_id", "genotype_group", "ki67_ov_pct_pos_025", "ki67_ov_pct_pos_035",
                "dab_od_p95", "dab_od_p99", "rim_minus_interior_dab_mean",
            ]
        print(sub[cols].sort_values(["genotype_group", "block_id"]).to_string(index=False))

    print(f"\n[done] 03_quantify_cpc35142_multistain.py finished in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
