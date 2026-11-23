#!/usr/bin/env python3
"""
04_highres_ki67_ck19_he_20x.py

Full-resolution (20x, 0.27 um/px, 512x512 px = 138.24x138.24 um) cellular morphometry
and IHC verification across CPC35143 via MacScope's snapshot API, followed by
unified 95-slide and 15-mouse aggregation tables.

Modalities quantified at 20x (580 tiles total, cached to outputs/tiles_20x/):
  1. ALL 19 Ki67 slides x 12 equal-area stratified interior tiles = 228 tiles:
       - Combined H+DAB nuclear segmentation (distance-transform watershed calibrated
         to mouse liver nuclear dimensions 6.5-450 um2, with chromatin-ring closing so
         ring-like/speckled Ki67+ nuclei are cleanly segmented alongside solid Ki67+ nuclei)
       - Per-nucleus Ki67+ classification sweeping nuclear p75 DAB OD >= 0.20, 0.30 (primary),
         0.40 gated by deconvolved DAB/H >= 0.45 (which rejects pure Hematoxylin and
         purple basophilic mineralization [D/H ~ 0.11-0.26] while preserving double-stained
         H+DAB Ki67+ nuclei [D/H ~ 0.56-3.5] whose raw RGB OD_B-OD_R cancels near zero!)
       - Outputs per-tile & per-slide Ki67 labeling index (%), Ki67+ nuclei/mm2,
         total nuclei/mm2, and top-quartile hotspot tile Ki67% (top 3 viable tiles)
  2. ALL 20 H&E slides x 10 equal-area stratified interior tiles = 200 tiles:
       - Empirical Macenko SVD H&E deconvolution fitted directly on all 200 20x H&E tiles
         (2D variance 99.87%, H-E angle 27.3 deg; eliminates salmon-pink PennVet eosin
         bleed into Hematoxylin seen with generic Ruifrok E=[0.072,0.990,0.105])
       - Watershed nuclear segmentation (10-500 um2) separating all nuclei and
         hepatocyte-scale nuclei (>= 28 um2, equiv diameter >= 6.0 um)
       - Outputs nuclear density (nuclei/mm2), median & p90 nuclear area (um2), IQR & CV
         (anisokaryosis), % karyomegalic nuclei (>= 90, >= 120 um2), H/E nuclear-to-
         cytoplasmic area ratio, and vacuole/lumen fraction
  3. ALL 19 Keratin19 (CK19) slides x 8 stratified interior tiles = 152 tiles:
       - 4 top CK19+ hotspot tiles (3 brown-filtered + 1 raw-DAB top hotspot exposing
         basophilic mineralization false positives such as 659B) + 4 interior parenchymal tiles
       - Quantifies authentic cytoplasmic brown CK19+ vs raw Ruifrok DAB+ to separate
         portal/peritumoral ductules from intratumoral HCC cores (Zhang et al. JCI 2026)

Final unified deliverables:
  - outputs/cpc35142_20x_tiles.csv (580 rows)
  - outputs/cpc35142_quant_per_slide.csv (all 95 active CPC35143 slides: overview + 20x)
  - outputs/cpc35142_quant_per_mouse.csv (all 15 mice: area-weighted & unweighted across all 5 stains)
  - outputs/cpc35142_stain_vectors.json (updated with empirical 20x Macenko H&E vectors)
  - figures/qc_masks/qc_20x_ki67_nuclei.png
  - figures/qc_masks/qc_20x_he_morphometry.png
  - figures/qc_masks/qc_20x_ck19_validation.png

Follows .living/conventions/robust-analysis/analysis-conventions.md (strict execution).
"""

from __future__ import annotations

import concurrent.futures
import importlib.util
import io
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
import requests
from PIL import Image
from scipy import ndimage, stats
from skimage import feature, measure, morphology, segmentation

warnings.filterwarnings("error", category=RuntimeWarning)

SEED = 42
MACSCOPE_URL = os.environ.get("MACSCOPE_BASE", "http://127.0.0.1:8767")
TILE_SIZE_PX = 512
MPP_20X = 0.27
PX_AREA_UM2 = MPP_20X ** 2  # 0.0729 um^2
TILE_AREA_MM2 = ((TILE_SIZE_PX * MPP_20X) / 1000.0) ** 2  # 0.0191103 mm^2

N_TILES_KI67 = 12
N_TILES_HE = 10
N_TILES_CK19_HOTSPOT = 4
N_TILES_CK19_PARENCHYMA = 4
N_TILES_CK19 = N_TILES_CK19_HOTSPOT + N_TILES_CK19_PARENCHYMA
MIN_TILE_SEP_UM = 250.0
FETCH_WORKERS = 2

# Nuclear segmentation physical bounds (calibrated to 0.27 um/px mouse liver)
MIN_NUC_AREA_KI67_UM2 = 6.5   # ~2.9 um equiv diameter (~89 px): captures compact/mitotic Ki67+ nuclei
MAX_NUC_AREA_KI67_UM2 = 450.0
MIN_NUC_AREA_HE_UM2 = 10.0    # ~3.6 um equiv diameter (~137 px)
MAX_NUC_AREA_HE_UM2 = 500.0
HEP_NUC_MIN_AREA_UM2 = 28.0   # ~6.0 um equiv diameter (hepatocyte-scale nuclei)
KARYOMEGALY_THR1_UM2 = 90.0   # ~10.7 um equiv diameter
KARYOMEGALY_THR2_UM2 = 120.0  # ~12.4 um equiv diameter

KI67_DAB_THRESHOLDS = [0.20, 0.30, 0.40]
KI67_MIN_DH_RATIO = 0.45      # Deconvolved DAB/H gate: pure H is 0.11-0.26, double-stained Ki67+ is 0.56-3.5

BASE_DIR = Path(os.environ.get("FIGS3_ROOT", Path(__file__).resolve().parent.parent))
SCRIPTS_DIR = BASE_DIR / "scripts"
TILES_CACHE_DIR = BASE_DIR / "outputs" / "tiles_20x"
OVERVIEW_SLIDE_CSV = BASE_DIR / "outputs" / "cpc35142_overview_quant_per_slide.csv"
OVERVIEWS_INDEX_CSV = BASE_DIR / "outputs" / "overviews" / "overviews_index.csv"
STAIN_VECTORS_JSON = BASE_DIR / "outputs" / "cpc35142_stain_vectors.json"

OUT_TILES_CSV = BASE_DIR / "outputs" / "cpc35142_20x_tiles.csv"
OUT_QUANT_SLIDE_CSV = BASE_DIR / "outputs" / "cpc35142_quant_per_slide.csv"
OUT_QUANT_MOUSE_CSV = BASE_DIR / "outputs" / "cpc35142_quant_per_mouse.csv"
OUT_20X_SUMMARY_JSON = BASE_DIR / "outputs" / "cpc35142_20x_summary.json"
QC_MASKS_DIR = BASE_DIR / "figures" / "qc_masks"


def load_quant03():
    mod_path = SCRIPTS_DIR / "03_quantify_cpc35142_multistain.py"
    assert mod_path.exists(), f"Missing {mod_path}"
    spec = importlib.util.spec_from_file_location("quant03", str(mod_path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# MacScope 20x Snapshot Fetcher with Disk Caching
# ---------------------------------------------------------------------------
def fetch_tile_20x(slide_id: str, x0: int, y0: int, cache_path: Path) -> np.ndarray:
    """Fetch 512x512 20x PNG tile from MacScope with disk caching and strict verification."""
    if cache_path.exists():
        with Image.open(cache_path) as im:
            arr = np.asarray(im.convert("RGB"), dtype=np.uint8)
        if arr.shape == (TILE_SIZE_PX, TILE_SIZE_PX, 3):
            return arr

    url = f"{MACSCOPE_URL}/api/slides/{slide_id}/snapshot"
    payload = {
        "x": int(x0),
        "y": int(y0),
        "w": TILE_SIZE_PX,
        "h": TILE_SIZE_PX,
        "max_dim": TILE_SIZE_PX,
        "format": "png",
        "burn_scale_bar": False,
        "burn_annotations": False,
    }
    last_err = None
    for attempt in range(4):
        try:
            resp = requests.post(url, json=payload, timeout=60)
            if resp.status_code == 200 and len(resp.content) > 500:
                with Image.open(io.BytesIO(resp.content)) as im:
                    arr = np.asarray(im.convert("RGB"), dtype=np.uint8)
                assert arr.shape == (TILE_SIZE_PX, TILE_SIZE_PX, 3), (
                    f"Slide {slide_id} ({x0},{y0}): expected {(TILE_SIZE_PX, TILE_SIZE_PX, 3)}, got {arr.shape}"
                )
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                cache_path.write_bytes(resp.content)
                return arr
            last_err = RuntimeError(f"HTTP {resp.status_code} ({len(resp.content)}B) for {slide_id} ({x0},{y0})")
        except requests.RequestException as e:
            last_err = e
        time.sleep(0.6 * (attempt + 1))

    raise RuntimeError(f"Failed to fetch 20x tile after 4 attempts: {last_err}")


def fetch_tiles_batch(jobs: List[Tuple[str, int, int, Path]]) -> Dict[Path, np.ndarray]:
    """Fetch a list of tiles using low-concurrency polite thread pool (workers=2)."""
    results: Dict[Path, np.ndarray] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=FETCH_WORKERS) as ex:
        fut_map = {ex.submit(fetch_tile_20x, sid, x0, y0, p): p for (sid, x0, y0, p) in jobs}
        for fut in concurrent.futures.as_completed(fut_map):
            p = fut_map[fut]
            results[p] = fut.result()
    return results


# ---------------------------------------------------------------------------
# Candidate Interior Patch Grid & Stratified Tile Selectors
# ---------------------------------------------------------------------------
def build_interior_candidates(
    valid_tissue: np.ndarray,
    dist_um: np.ndarray,
    mpp_ov: float,
    l0_w: int,
    l0_h: int,
    erosion_um: float,
    min_needed: int,
) -> Tuple[List[Dict[str, object]], int, int, float]:
    """Build candidate interior 512x512 level-0 patch boxes on overview coordinates."""
    oh, ow = valid_tissue.shape
    box_w = max(4, int(round(TILE_SIZE_PX * ow / float(l0_w))))
    box_h = max(4, int(round(TILE_SIZE_PX * oh / float(l0_h))))
    interior = valid_tissue & (dist_um >= erosion_um)

    step_x = max(3, box_w // 2)
    step_y = max(3, box_h // 2)

    all_cands: List[Dict[str, object]] = []
    for y_ov in range(0, oh - box_h + 1, step_y):
        for x_ov in range(0, ow - box_w + 1, step_x):
            m_sub = interior[y_ov : y_ov + box_h, x_ov : x_ov + box_w]
            vfrac = float(np.mean(m_sub))
            if vfrac < 0.30:
                continue
            cx_ov = x_ov + 0.5 * box_w
            cy_ov = y_ov + 0.5 * box_h
            x0_l0 = int(round(cx_ov * (float(l0_w) / float(ow)) - TILE_SIZE_PX / 2.0))
            y0_l0 = int(round(cy_ov * (float(l0_h) / float(oh)) - TILE_SIZE_PX / 2.0))
            x0_l0 = max(0, min(l0_w - TILE_SIZE_PX, x0_l0))
            y0_l0 = max(0, min(l0_h - TILE_SIZE_PX, y0_l0))
            all_cands.append({
                "x_ov": x_ov,
                "y_ov": y_ov,
                "box_w": box_w,
                "box_h": box_h,
                "cx_ov": cx_ov,
                "cy_ov": cy_ov,
                "x0_l0": x0_l0,
                "y0_l0": y0_l0,
                "ov_valid_frac": vfrac,
                "dist_um_center": float(dist_um[min(oh - 1, int(round(cy_ov))), min(ow - 1, int(round(cx_ov)))]),
            })

    used_min_frac = 0.85
    cands = [c for c in all_cands if c["ov_valid_frac"] >= 0.85]
    for fb in [0.70, 0.50, 0.30]:
        if len(cands) >= min_needed * 2:
            break
        used_min_frac = fb
        cands = [c for c in all_cands if c["ov_valid_frac"] >= fb]
    assert len(cands) >= min_needed, (
        f"Too few interior candidates ({len(cands)} < {min_needed}) even at min_frac={used_min_frac}"
    )
    return cands, box_w, box_h, used_min_frac


def select_quantile_stratified_tiles(
    cands: List[Dict[str, object]],
    score_key: str,
    n_tiles: int,
    mpp_ov: float,
    rng: np.random.Generator,
    tile_role: str,
    exclude_centers: List[Tuple[float, float]] | None = None,
) -> List[Dict[str, object]]:
    """Select n_tiles equal-area quantile-stratified spatially separated tiles."""
    min_sep_px = MIN_TILE_SEP_UM / float(mpp_ov)
    pool = list(cands)
    if exclude_centers:
        filtered = [
            c for c in pool
            if min(math.hypot(c["cx_ov"] - ex, c["cy_ov"] - ey) for ex, ey in exclude_centers) >= min_sep_px
        ]
        if len(filtered) >= n_tiles:
            pool = filtered

    pool.sort(key=lambda c: float(c[score_key]))
    strata = np.array_split(np.arange(len(pool)), n_tiles)

    chosen: List[Dict[str, object]] = []
    prior = list(exclude_centers) if exclude_centers else []

    for s_idx, idxs in enumerate(strata):
        shuffled = idxs.copy()
        rng.shuffle(shuffled)
        best_c = None
        best_dist = -1.0
        for ci in shuffled:
            cand = pool[int(ci)]
            refs = prior + [(ch["cx_ov"], ch["cy_ov"]) for ch in chosen]
            if not refs:
                best_c = cand
                break
            min_d = min(math.hypot(cand["cx_ov"] - rx, cand["cy_ov"] - ry) for rx, ry in refs)
            if min_d >= min_sep_px:
                best_c = cand
                break
            if min_d > best_dist:
                best_dist = min_d
                best_c = cand
        assert best_c is not None
        rec = dict(best_c)
        rec["stratum_idx"] = int(s_idx)
        rec["tile_role"] = tile_role
        chosen.append(rec)

    assert len(chosen) == n_tiles
    return chosen


def select_ck19_tiles(
    cands: List[Dict[str, object]],
    mpp_ov: float,
    rng: np.random.Generator,
) -> List[Dict[str, object]]:
    """Select 8 interior CK19 tiles:
      - 3 top brown-filtered CK19+ hotspots + 1 top raw-DAB hotspot (tests mineralization like 659B!)
      - 4 stratified interior parenchymal/intratumoral tiles (separated from hotspots)
    """
    min_sep_px = MIN_TILE_SEP_UM / float(mpp_ov)
    hotspots: List[Dict[str, object]] = []

    by_raw = sorted(cands, key=lambda c: (c["ov_ck19_raw_frac"], c["ov_patch_dab_p95"]), reverse=True)
    by_bf = sorted(cands, key=lambda c: (c["ov_ck19_bf_frac"], c["ov_patch_dab_p95"]), reverse=True)

    def _add_if_far(cand: Dict[str, object], role: str) -> bool:
        for h in hotspots:
            if math.hypot(cand["cx_ov"] - h["cx_ov"], cand["cy_ov"] - h["cy_ov"]) < min_sep_px:
                return False
        rec = dict(cand)
        rec["tile_role"] = role
        rec["stratum_idx"] = len(hotspots)
        hotspots.append(rec)
        return True

    for cand in by_bf:
        if len(hotspots) >= 3:
            break
        _add_if_far(cand, "hotspot_ck19_top")

    added_raw = False
    for cand in by_raw:
        if _add_if_far(cand, "hotspot_ck19_rawtop"):
            added_raw = True
            break
    if not added_raw:
        for cand in by_bf:
            if len(hotspots) >= N_TILES_CK19_HOTSPOT:
                break
            _add_if_far(cand, "hotspot_ck19_top")

    if len(hotspots) < N_TILES_CK19_HOTSPOT:
        used_xy = {(h["x0_l0"], h["y0_l0"]) for h in hotspots}
        for cand in by_bf:
            if len(hotspots) >= N_TILES_CK19_HOTSPOT:
                break
            if (cand["x0_l0"], cand["y0_l0"]) not in used_xy:
                rec = dict(cand)
                rec["tile_role"] = "hotspot_ck19_top"
                rec["stratum_idx"] = len(hotspots)
                hotspots.append(rec)
                used_xy.add((cand["x0_l0"], cand["y0_l0"]))

    assert len(hotspots) == N_TILES_CK19_HOTSPOT

    ex_centers = [(h["cx_ov"], h["cy_ov"]) for h in hotspots]
    paren = select_quantile_stratified_tiles(
        cands=cands,
        score_key="ov_patch_hem_mean",
        n_tiles=N_TILES_CK19_PARENCHYMA,
        mpp_ov=mpp_ov,
        rng=rng,
        tile_role="interior_parenchyma",
        exclude_centers=ex_centers,
    )
    for k, p in enumerate(paren):
        p["stratum_idx"] = N_TILES_CK19_HOTSPOT + k

    return hotspots + paren


# ---------------------------------------------------------------------------
# Empirical Macenko H&E Stain Vector Calibration on 200 Cached 20x H&E Tiles
# ---------------------------------------------------------------------------
def fit_macenko_he_20x(
    he_tile_imgs: List[Tuple[np.ndarray, np.ndarray]],
    quant03,
    alpha_pct: float = 0.1,
) -> Dict[str, object]:
    """Fit data-driven Macenko H&E stain vectors across all 200 20x H&E tiles so
    salmon-pink PennVet Eosin separates cleanly from purple-blue Hematoxylin.
    """
    rng = np.random.default_rng(SEED)
    od_chunks: List[np.ndarray] = []
    for rgb, i0 in he_tile_imgs:
        od = quant03.rgb_to_od(rgb, i0).reshape(-1, 3)
        nrm = np.linalg.norm(od, axis=1)
        od = od[(nrm >= 0.20) & (nrm <= 2.40)]
        if len(od) > 1500:
            od = od[rng.choice(len(od), size=1500, replace=False)]
        if len(od) > 0:
            od_chunks.append(od)
    od_all = np.vstack(od_chunks)
    assert len(od_all) >= 50000, f"Too few stained 20x H&E pixels ({len(od_all)})"

    gram = (od_all.T @ od_all) / float(len(od_all))
    eigvals, eigvecs = np.linalg.eigh(gram)
    order = np.argsort(eigvals)[::-1]
    eigvals = eigvals[order]
    eigvecs = eigvecs[:, order]
    explained_2d = float((eigvals[0] + eigvals[1]) / np.sum(eigvals))
    assert explained_2d > 0.98, f"20x H&E 2D variance only {explained_2d:.4f}"

    v1 = eigvecs[:, 0].copy()
    v2 = eigvecs[:, 1].copy()
    if float(np.dot(v1, od_all.mean(axis=0))) < 0:
        v1 = -v1

    phi = np.arctan2(od_all @ v2, od_all @ v1)
    min_phi = float(np.percentile(phi, alpha_pct))
    max_phi = float(np.percentile(phi, 100.0 - alpha_pct))

    va = np.cos(min_phi) * v1 + np.sin(min_phi) * v2
    vb = np.cos(max_phi) * v1 + np.sin(max_phi) * v2
    if float(va.sum()) < 0:
        va = -va
    if float(vb.sum()) < 0:
        vb = -vb
    va = va / np.linalg.norm(va)
    vb = vb / np.linalg.norm(vb)

    if float(va[0]) >= float(vb[0]):
        h_est, e_est = va, vb
    else:
        h_est, e_est = vb, va

    ang_he = float(np.degrees(np.arccos(np.clip(np.dot(h_est, e_est), -1.0, 1.0))))
    assert ang_he >= 18.0, f"Degenerate Macenko H&E angle: {ang_he:.2f} deg"

    M, M_inv = quant03.build_stain_matrix(h_est, e_est)
    return {
        "H": [float(x) for x in h_est],
        "E": [float(x) for x in e_est],
        "R": [float(x) for x in M[2]],
        "M": M,
        "M_inv": M_inv,
        "alpha_pct": alpha_pct,
        "n_pixels_used": int(len(od_all)),
        "explained_2d_energy": explained_2d,
        "angle_between_H_and_E_deg": ang_he,
    }


# ---------------------------------------------------------------------------
# 20x Tile Valid Mask Helper
# ---------------------------------------------------------------------------
def compute_20x_valid_mask(
    rgb: np.ndarray,
    i0_p95: np.ndarray,
    quant03,
    preserve_dark_dab: bool = False,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (od_cal, valid_mask, lumen_mask, dark_art_mask) for a 512x512 20x RGB tile."""
    assert rgb.shape == (TILE_SIZE_PX, TILE_SIZE_PX, 3) and rgb.dtype == np.uint8
    rgb_f = rgb.astype(np.float64)
    lum = 0.299 * rgb_f[..., 0] + 0.587 * rgb_f[..., 1] + 0.114 * rgb_f[..., 2]
    chroma = np.max(rgb_f, axis=2) - np.min(rgb_f, axis=2)

    od_cal = quant03.rgb_to_od(rgb, i0_p95)
    od_norm = np.linalg.norm(od_cal, axis=2)

    lumen = (od_norm < quant03.VALID_OD_NORM_MIN) & (chroma < quant03.LUMEN_MAX_CHROMA)
    if preserve_dark_dab:
        dark_art = (rgb[..., 0] < 10) & (rgb[..., 1] < 10) & (rgb[..., 2] < 10) & (chroma < 8.0)
    else:
        dark_art = (
            ((lum < quant03.BLACK_ARTIFACT_MAX_LUM) & (chroma < quant03.BLACK_ARTIFACT_MAX_CHROMA))
            | ((rgb[..., 0] < 12) & (rgb[..., 1] < 12) & (rgb[..., 2] < 12))
        )
    valid = (~lumen) & (~dark_art)
    return od_cal, valid, lumen, dark_art


# ---------------------------------------------------------------------------
# 1. 20x Ki67 Nuclear Segmentation & Labeling Index (Deconvolved D/H Calibrated)
# ---------------------------------------------------------------------------
def analyze_ki67_tile_20x(
    rgb: np.ndarray,
    i0_p95: np.ndarray,
    quant03,
) -> Tuple[Dict[str, float], Dict[str, object]]:
    """Segment H+ and DAB+ nuclei on a 20x Ki67 tile and classify Ki67+ across DAB thresholds."""
    od_cal, valid, lumen, dark_art = compute_20x_valid_mask(rgb, i0_p95, quant03, preserve_dark_dab=True)
    n_valid = int(np.sum(valid))
    valid_frac = float(n_valid) / float(TILE_SIZE_PX * TILE_SIZE_PX)
    valid_area_mm2 = float(n_valid) * PX_AREA_UM2 / 1e6

    h_raw, d_raw, r_raw = quant03.deconvolve_od(od_cal, quant03.M_RUIFROK_HDAB_INV)
    h_c = np.maximum(h_raw, 0.0)
    d_c = np.maximum(d_raw, 0.0)

    nuc_sig = h_c + d_c
    nuc_sm = ndimage.gaussian_filter(nuc_sig, sigma=1.1)
    d_sm = ndimage.gaussian_filter(d_c, sigma=0.9)

    if n_valid >= 500:
        cap_val = float(np.percentile(nuc_sm[valid], 65.0))
        bg_est = ndimage.gaussian_filter(np.minimum(nuc_sm, cap_val), sigma=25.0)
        nuc_enh = np.maximum(nuc_sm - bg_est, 0.0)

        fg = valid & (
            ((nuc_sm >= 0.22) & (nuc_enh >= 0.10))
            | ((d_sm >= 0.22) & (d_sm >= 0.50 * h_c))
        )
        fg = morphology.closing(fg, morphology.disk(1))
        fg = morphology.remove_small_holes(fg, max_size=220)
        fg = morphology.opening(fg, morphology.disk(1))
        min_px = int(round(MIN_NUC_AREA_KI67_UM2 / PX_AREA_UM2))
        fg = morphology.remove_small_objects(fg, max_size=max(1, min_px - 1))

        if int(np.sum(fg)) > 0:
            edt = ndimage.distance_transform_edt(fg)
            edt_s = ndimage.gaussian_filter(edt, sigma=1.6)
            coords = feature.peak_local_max(
                edt_s, min_distance=10, threshold_abs=2.6, labels=fg.astype(np.uint8)
            )
            markers = np.zeros(fg.shape, dtype=np.int32)
            for m_idx, (rr, cc) in enumerate(coords, start=1):
                markers[rr, cc] = m_idx
            if len(coords) > 0:
                ws_labels = segmentation.watershed(-edt_s, markers, mask=fg)
            else:
                ws_labels = measure.label(fg, connectivity=2)
        else:
            ws_labels = np.zeros(fg.shape, dtype=np.int32)
    else:
        ws_labels = np.zeros((TILE_SIZE_PX, TILE_SIZE_PX), dtype=np.int32)

    clean_labels = np.zeros_like(ws_labels, dtype=np.int32)
    pos020_labels = np.zeros_like(ws_labels, dtype=np.int32)
    pos030_labels = np.zeros_like(ws_labels, dtype=np.int32)
    nuc_areas_um2: List[float] = []
    nuc_dab_p75s: List[float] = []
    nuc_dab_means: List[float] = []
    nuc_dh_ratios: List[float] = []

    next_id = 1
    for prop in measure.regionprops(ws_labels):
        area_um2 = float(prop.area) * PX_AREA_UM2
        if area_um2 < MIN_NUC_AREA_KI67_UM2 or area_um2 > MAX_NUC_AREA_KI67_UM2:
            continue
        if float(prop.solidity) < 0.55 or float(prop.eccentricity) >= 0.95:
            continue
        sl = prop.slice
        loc_m = prop.image
        if float(np.mean(nuc_sig[sl][loc_m])) < 0.22:
            continue

        d_vals = d_c[sl][loc_m]
        h_vals = h_c[sl][loc_m]
        dm = float(np.mean(d_vals))
        hm = float(np.mean(h_vals))
        d75 = float(np.percentile(d_vals, 75.0))
        d90 = float(np.percentile(d_vals, 90.0))

        # Reject broad pale/brownish tissue-fold edge smudges lacking strong compact nuclear core
        if area_um2 > 90.0 and hm < 0.16 and d90 < 0.60:
            continue

        dh_ratio = dm / max(hm, 0.05)

        clean_labels[sl][loc_m] = next_id
        if dh_ratio >= KI67_MIN_DH_RATIO:
            if d75 >= 0.20:
                pos020_labels[sl][loc_m] = next_id
            if d75 >= 0.30:
                pos030_labels[sl][loc_m] = next_id

        nuc_areas_um2.append(area_um2)
        nuc_dab_p75s.append(d75)
        nuc_dab_means.append(dm)
        nuc_dh_ratios.append(dh_ratio)
        next_id += 1

    n_nuc = len(nuc_areas_um2)
    d75_arr = np.array(nuc_dab_p75s, dtype=np.float64)
    dmean_arr = np.array(nuc_dab_means, dtype=np.float64)
    dh_arr = np.array(nuc_dh_ratios, dtype=np.float64)
    areas_arr = np.array(nuc_areas_um2, dtype=np.float64)

    metrics: Dict[str, float] = {
        "valid_frac_20x": valid_frac,
        "lumen_frac_20x": float(np.mean(lumen)),
        "valid_area_mm2_20x": valid_area_mm2,
        "hem_mean_20x": float(np.mean(h_c[valid])) if n_valid > 0 else float("nan"),
        "dab_mean_20x": float(np.mean(d_c[valid])) if n_valid > 0 else float("nan"),
        "ki67_n_nuclei_total": int(n_nuc),
        "ki67_total_nuclei_per_mm2": float(n_nuc) / valid_area_mm2 if valid_area_mm2 > 1e-6 else float("nan"),
        "ki67_median_nuc_area_um2": float(np.median(areas_arr)) if n_nuc >= 3 else float("nan"),
        "ki67_viable_tile_flag": bool(n_nuc >= 20),
    }
    for thr in KI67_DAB_THRESHOLDS:
        tag = f"{int(round(thr * 100)):03d}"
        if n_nuc > 0:
            n_pos = int(np.sum((d75_arr >= thr) & (dh_arr >= KI67_MIN_DH_RATIO)))
            n_pos_mean = int(np.sum((dmean_arr >= thr) & (dh_arr >= KI67_MIN_DH_RATIO)))
            n_pos_raw = int(np.sum(d75_arr >= thr))
            li = 100.0 * float(n_pos) / float(n_nuc)
            li_mean = 100.0 * float(n_pos_mean) / float(n_nuc)
            li_raw = 100.0 * float(n_pos_raw) / float(n_nuc)
        else:
            n_pos = n_pos_mean = n_pos_raw = 0
            li = li_mean = li_raw = float("nan")
        metrics[f"ki67_n_pos_{tag}"] = n_pos
        metrics[f"ki67_li_pct_{tag}"] = li
        metrics[f"ki67_pos_per_mm2_{tag}"] = float(n_pos) / valid_area_mm2 if valid_area_mm2 > 1e-6 else float("nan")
        metrics[f"ki67_n_pos_{tag}_mean_od"] = n_pos_mean
        metrics[f"ki67_li_pct_{tag}_mean_od"] = li_mean
        metrics[f"ki67_n_pos_{tag}_raw"] = n_pos_raw
        metrics[f"ki67_li_pct_{tag}_raw"] = li_raw

    maps = {
        "rgb": rgb,
        "dab": d_c,
        "hem": h_c,
        "clean_labels": clean_labels,
        "pos020_labels": pos020_labels,
        "pos030_labels": pos030_labels,
    }
    return metrics, maps


# ---------------------------------------------------------------------------
# 2. 20x H&E Nuclear Morphometry (Empirical Macenko H&E Deconvolution)
# ---------------------------------------------------------------------------
def analyze_he_tile_20x(
    rgb: np.ndarray,
    i0_p95: np.ndarray,
    m_he_inv: np.ndarray,
    quant03,
) -> Tuple[Dict[str, float], Dict[str, object]]:
    """Empirical Macenko H&E deconvolution + watershed nuclear morphometry on a 20x H&E tile."""
    od_cal, valid, lumen, dark_art = compute_20x_valid_mask(rgb, i0_p95, quant03, preserve_dark_dab=False)
    n_valid = int(np.sum(valid))
    valid_frac = float(n_valid) / float(TILE_SIZE_PX * TILE_SIZE_PX)
    valid_area_mm2 = float(n_valid) * PX_AREA_UM2 / 1e6

    h_raw, e_raw, r_raw = quant03.deconvolve_od(od_cal, m_he_inv)
    h_c = np.maximum(h_raw, 0.0)
    e_c = np.maximum(e_raw, 0.0)

    h_sm = ndimage.gaussian_filter(h_c, sigma=1.1)

    if n_valid >= 500:
        cap_h = float(np.percentile(h_sm[valid], 65.0))
        h_bg = ndimage.gaussian_filter(np.minimum(h_sm, cap_h), sigma=28.0)
        h_enh = np.maximum(h_sm - h_bg, 0.0)

        fg = valid & (h_sm >= 0.22) & (h_enh >= 0.14)
        fg = morphology.closing(fg, morphology.disk(1))
        fg = morphology.remove_small_holes(fg, max_size=260)
        fg = morphology.opening(fg, morphology.disk(2))
        min_px = int(round(MIN_NUC_AREA_HE_UM2 / PX_AREA_UM2))
        fg = morphology.remove_small_objects(fg, max_size=max(1, min_px - 1))

        if int(np.sum(fg)) > 0:
            edt = ndimage.distance_transform_edt(fg)
            edt_s = ndimage.gaussian_filter(edt, sigma=2.0)
            coords = feature.peak_local_max(
                edt_s, min_distance=11, threshold_abs=3.0, labels=fg.astype(np.uint8)
            )
            markers = np.zeros(fg.shape, dtype=np.int32)
            for m_idx, (rr, cc) in enumerate(coords, start=1):
                markers[rr, cc] = m_idx
            if len(coords) > 0:
                ws_labels = segmentation.watershed(-edt_s, markers, mask=fg)
            else:
                ws_labels = measure.label(fg, connectivity=2)
        else:
            ws_labels = np.zeros(fg.shape, dtype=np.int32)
    else:
        ws_labels = np.zeros((TILE_SIZE_PX, TILE_SIZE_PX), dtype=np.int32)

    clean_labels = np.zeros_like(ws_labels, dtype=np.int32)
    nuc_areas_um2: List[float] = []
    next_id = 1
    for prop in measure.regionprops(ws_labels):
        area_um2 = float(prop.area) * PX_AREA_UM2
        if area_um2 < MIN_NUC_AREA_HE_UM2 or area_um2 > MAX_NUC_AREA_HE_UM2:
            continue
        if float(prop.solidity) < 0.65 or float(prop.eccentricity) >= 0.95:
            continue
        sl = prop.slice
        loc_m = prop.image
        if float(np.mean(h_c[sl][loc_m])) < 0.22:
            continue
        clean_labels[sl][loc_m] = next_id
        nuc_areas_um2.append(area_um2)
        next_id += 1

    nuc_mask = clean_labels > 0
    cyto_mask = valid & (~nuc_mask) & (e_c >= 0.12)
    n_nuc_px = int(np.sum(nuc_mask))
    n_cyto_px = int(np.sum(cyto_mask))
    nc_ratio = float(n_nuc_px) / float(n_cyto_px) if n_cyto_px >= 200 else float("nan")

    areas_arr = np.array(nuc_areas_um2, dtype=np.float64)
    hep_arr = areas_arr[areas_arr >= HEP_NUC_MIN_AREA_UM2]
    n_nuc = len(areas_arr)
    n_hep = len(hep_arr)

    if n_nuc >= 5:
        a_med = float(np.median(areas_arr))
        a_mean = float(np.mean(areas_arr))
        a_p75 = float(np.percentile(areas_arr, 75.0))
        a_p25 = float(np.percentile(areas_arr, 25.0))
        a_p90 = float(np.percentile(areas_arr, 90.0))
        a_iqr = a_p75 - a_p25
        a_cv = float(np.std(areas_arr, ddof=1) / a_mean) if a_mean > 1e-6 else float("nan")
        pct_k90_all = float(100.0 * np.mean(areas_arr >= KARYOMEGALY_THR1_UM2))
        pct_k120_all = float(100.0 * np.mean(areas_arr >= KARYOMEGALY_THR2_UM2))
    else:
        a_med = a_mean = a_p90 = a_iqr = a_cv = pct_k90_all = pct_k120_all = float("nan")

    if n_hep >= 5:
        h_med = float(np.median(hep_arr))
        h_p90 = float(np.percentile(hep_arr, 90.0))
        h_iqr = float(np.percentile(hep_arr, 75.0) - np.percentile(hep_arr, 25.0))
        pct_k90_hep = float(100.0 * np.mean(hep_arr >= KARYOMEGALY_THR1_UM2))
        pct_k120_hep = float(100.0 * np.mean(hep_arr >= KARYOMEGALY_THR2_UM2))
    else:
        h_med = h_p90 = h_iqr = pct_k90_hep = pct_k120_hep = float("nan")

    metrics: Dict[str, float] = {
        "valid_frac_20x": valid_frac,
        "lumen_frac_20x": float(np.mean(lumen)),
        "valid_area_mm2_20x": valid_area_mm2,
        "hem_mean_20x": float(np.mean(h_c[valid])) if n_valid > 0 else float("nan"),
        "eosin_mean_20x": float(np.mean(e_c[valid])) if n_valid > 0 else float("nan"),
        "he_n_nuclei_total": int(n_nuc),
        "he_n_hep_nuclei": int(n_hep),
        "he_nuclei_per_mm2": float(n_nuc) / valid_area_mm2 if valid_area_mm2 > 1e-6 else float("nan"),
        "he_nuclei_per_mm2_tile": float(n_nuc) / TILE_AREA_MM2,
        "he_nuc_area_median_um2": a_med,
        "he_nuc_area_mean_um2": a_mean,
        "he_nuc_area_p90_um2": a_p90,
        "he_nuc_area_iqr_um2": a_iqr,
        "he_nuc_area_cv": a_cv,
        "he_hep_nuc_area_median_um2": h_med,
        "he_hep_nuc_area_p90_um2": h_p90,
        "he_hep_nuc_area_iqr_um2": h_iqr,
        "he_pct_karyomegalic_ge90_all": pct_k90_all,
        "he_pct_karyomegalic_ge120_all": pct_k120_all,
        "he_pct_karyomegalic_ge90_hep": pct_k90_hep,
        "he_pct_karyomegalic_ge120_hep": pct_k120_hep,
        "he_nc_area_ratio": nc_ratio,
        "he_nuc_area_frac_pct": 100.0 * float(n_nuc_px) / float(n_valid) if n_valid > 0 else float("nan"),
        "he_viable_tile_flag": bool(n_nuc >= 15),
    }
    maps = {
        "rgb": rgb,
        "hem": h_c,
        "eosin": e_c,
        "clean_labels": clean_labels,
        "areas_um2": areas_arr,
    }
    return metrics, maps


# ---------------------------------------------------------------------------
# 3. 20x Keratin19 (CK19) Cellular Verification
# ---------------------------------------------------------------------------
def analyze_ck19_tile_20x(
    rgb: np.ndarray,
    i0_p95: np.ndarray,
    quant03,
) -> Tuple[Dict[str, float], Dict[str, object]]:
    """Quantify raw vs authentic brown cytoplasmic CK19+ at 20x resolution."""
    od_cal, valid, lumen, dark_art = compute_20x_valid_mask(rgb, i0_p95, quant03, preserve_dark_dab=False)
    n_valid = int(np.sum(valid))
    valid_frac = float(n_valid) / float(TILE_SIZE_PX * TILE_SIZE_PX)
    valid_area_mm2 = float(n_valid) * PX_AREA_UM2 / 1e6

    h_raw, d_raw, r_raw = quant03.deconvolve_od(od_cal, quant03.M_RUIFROK_HDAB_INV)
    h_c = np.maximum(h_raw, 0.0)
    d_c = np.maximum(d_raw, 0.0)
    brownness = od_cal[..., 2] - od_cal[..., 0]

    assert n_valid >= 200, f"CK19 20x tile has too few valid px ({n_valid})"
    dv = d_c[valid]
    hv = h_c[valid]
    brv = brownness[valid]

    out: Dict[str, float] = {
        "valid_frac_20x": valid_frac,
        "lumen_frac_20x": float(np.mean(lumen)),
        "valid_area_mm2_20x": valid_area_mm2,
        "hem_mean_20x": float(np.mean(hv)),
        "dab_mean_20x": float(np.mean(dv)),
        "dab_p95_20x": float(np.percentile(dv, 95.0)),
        "rgb_brownness_p95_20x": float(np.percentile(brv, 95.0)),
    }

    for thr in [0.20, 0.30, 0.45]:
        tag = f"{int(round(thr * 100)):03d}"
        raw_pos = dv >= thr
        auth_pos = (
            raw_pos
            & (brv >= quant03.CK19_BROWNFILT_MIN_BROWNNESS)
            & (dv >= quant03.CK19_BROWNFILT_MIN_D_OVER_H * hv)
        )
        out[f"ck19_20x_pct_raw_{tag}"] = float(100.0 * np.mean(raw_pos))
        out[f"ck19_20x_pct_auth_{tag}"] = float(100.0 * np.mean(auth_pos))

    raw030_map = valid & (d_c >= 0.30)
    auth030_map = (
        raw030_map
        & (brownness >= quant03.CK19_BROWNFILT_MIN_BROWNNESS)
        & (d_c >= quant03.CK19_BROWNFILT_MIN_D_OVER_H * h_c)
    )
    min_cluster_px = int(round(15.0 / PX_AREA_UM2))
    n_cc, _, cc_stats, _ = cv2.connectedComponentsWithStats(auth030_map.astype(np.uint8), connectivity=8)
    cluster_areas_um2 = [
        float(cc_stats[i, cv2.CC_STAT_AREA]) * PX_AREA_UM2
        for i in range(1, n_cc)
        if int(cc_stats[i, cv2.CC_STAT_AREA]) >= min_cluster_px
    ]
    out["ck19_20x_n_auth_clusters_ge15um2"] = int(len(cluster_areas_um2))
    out["ck19_20x_largest_cluster_um2"] = max(cluster_areas_um2) if cluster_areas_um2 else 0.0
    out["ck19_20x_auth_area_um2"] = float(np.sum(auth030_map)) * PX_AREA_UM2

    n_raw = int(np.sum(raw030_map))
    n_auth = int(np.sum(auth030_map))
    out["ck19_20x_auth_over_raw_frac"] = float(n_auth) / float(n_raw) if n_raw >= 50 else float("nan")
    nuc_high_h = valid & (h_c >= max(0.35, float(np.percentile(hv, 90.0))))
    out["ck19_20x_auth_mean_dab"] = float(np.mean(d_c[auth030_map])) if n_auth >= 20 else float("nan")
    out["ck19_20x_auth_mean_brownness"] = float(np.mean(brownness[auth030_map])) if n_auth >= 20 else float("nan")
    out["ck19_20x_raw_only_mean_hem"] = (
        float(np.mean(h_c[raw030_map & (~auth030_map)]))
        if int(np.sum(raw030_map & (~auth030_map))) >= 20 else float("nan")
    )
    out["ck19_20x_nuc_high_h_dab"] = float(np.mean(d_c[nuc_high_h])) if int(np.sum(nuc_high_h)) >= 50 else float("nan")

    maps = {
        "rgb": rgb,
        "dab": d_c,
        "hem": h_c,
        "raw030": raw030_map,
        "auth030": auth030_map,
    }
    return out, maps


# ---------------------------------------------------------------------------
# 20x QC Montage Renderers (Visually Inspected via read_file!)
# ---------------------------------------------------------------------------
def render_qc_20x_ki67(examples: List[Tuple[str, Dict[str, object], Dict[str, float]]], out_path: Path) -> None:
    n = len(examples)
    fig, axes = plt.subplots(n, 4, figsize=(16.5, 3.5 * n), dpi=150)
    if n == 1:
        axes = axes[None, :]
    fig.suptitle(
        "20x Ki67 Calibrated Nuclear Segmentation QC (Green=Ki67-, Orange=Mod Ki67+ [0.20-0.30], Red=Strong Ki67+ [>=0.30], D/H>=0.45)",
        fontsize=12.0,
        fontweight="bold",
        y=0.995,
    )
    for i, (label, maps, m) in enumerate(examples):
        rgb = maps["rgb"]
        dab = maps["dab"]
        cl = maps["clean_labels"]
        p20 = maps["pos020_labels"]
        p30 = maps["pos030_labels"]

        ov = rgb.copy()
        neg_mask = (cl > 0) & (p20 == 0)
        mod_mask = (p20 > 0) & (p30 == 0)
        str_mask = p30 > 0
        b_all = segmentation.find_boundaries(cl, mode="inner")
        ov[b_all & neg_mask] = np.array([20, 215, 65], dtype=np.uint8)
        ov[b_all & mod_mask] = np.array([255, 165, 10], dtype=np.uint8)
        ov[b_all & str_mask] = np.array([255, 25, 25], dtype=np.uint8)

        focus = str_mask if np.any(str_mask) else (mod_mask if np.any(mod_mask) else None)
        if focus is not None:
            ys, xs = np.where(focus)
            cy, cx = int(np.median(ys)), int(np.median(xs))
        else:
            cy, cx = TILE_SIZE_PX // 2, TILE_SIZE_PX // 2
        y0 = max(0, min(TILE_SIZE_PX - 256, cy - 128))
        x0 = max(0, min(TILE_SIZE_PX - 256, cx - 128))

        axes[i, 0].imshow(rgb)
        axes[i, 0].set_title(f"{label}\nOriginal 20x RGB", fontsize=8.5)
        axes[i, 0].axis("off")

        axes[i, 1].imshow(dab, cmap="magma", vmin=0.0, vmax=0.80)
        axes[i, 1].set_title(f"Ruifrok DAB OD (0-0.8)\nTile DAB mean={m['dab_mean_20x']:.3f}", fontsize=8.5)
        axes[i, 1].axis("off")

        axes[i, 2].imshow(ov)
        axes[i, 2].set_title(
            f"Nuclei={m['ki67_n_nuclei_total']} ({m['ki67_total_nuclei_per_mm2']:.0f}/mm2)\n"
            f"Ki67+ (>=0.20): {m['ki67_n_pos_020']} ({m['ki67_li_pct_020']:.1f}%) | >=0.30: {m['ki67_n_pos_030']} ({m['ki67_li_pct_030']:.1f}%)",
            fontsize=8.1,
        )
        axes[i, 2].axis("off")

        axes[i, 3].imshow(ov[y0 : y0 + 256, x0 : x0 + 256])
        axes[i, 3].set_title("2x Zoom (69x69 um): Green=-, Orange=0.20+, Red=0.30+", fontsize=8.4)
        axes[i, 3].axis("off")

    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def render_qc_20x_he(examples: List[Tuple[str, Dict[str, object], Dict[str, float]]], out_path: Path) -> None:
    n = len(examples)
    fig, axes = plt.subplots(n, 4, figsize=(16.5, 3.6 * n), dpi=150)
    if n == 1:
        axes = axes[None, :]
    fig.suptitle(
        "20x H&E Empirical Macenko Deconvolution & Nuclear Morphometry QC (Cyan=<28um2, Green=28-90um2, Magenta>=90um2)",
        fontsize=12.2,
        fontweight="bold",
        y=0.995,
    )
    for i, (label, maps, m) in enumerate(examples):
        rgb = maps["rgb"]
        hem = maps["hem"]
        cl = maps["clean_labels"]
        areas = maps["areas_um2"]

        ov = rgb.copy()
        for prop in measure.regionprops(cl):
            a_um2 = float(prop.area) * PX_AREA_UM2
            sl = prop.slice
            loc_b = segmentation.find_boundaries(prop.image, mode="inner")
            if a_um2 >= KARYOMEGALY_THR1_UM2:
                col = np.array([235, 25, 225], dtype=np.uint8)
            elif a_um2 >= HEP_NUC_MIN_AREA_UM2:
                col = np.array([25, 215, 65], dtype=np.uint8)
            else:
                col = np.array([0, 210, 255], dtype=np.uint8)
            ov[sl][loc_b] = col

        axes[i, 0].imshow(rgb)
        axes[i, 0].set_title(
            f"{label}\nLumen/Vac={100*m['lumen_frac_20x']:.1f}% | N:C={m['he_nc_area_ratio']:.3f}",
            fontsize=8.6,
        )
        axes[i, 0].axis("off")

        axes[i, 1].imshow(hem, cmap="Blues", vmin=0.0, vmax=0.80)
        axes[i, 1].set_title(
            f"Calibrated Macenko Hematoxylin OD\nH={m['hem_mean_20x']:.3f}, E={m['eosin_mean_20x']:.3f}",
            fontsize=8.6,
        )
        axes[i, 1].axis("off")

        axes[i, 2].imshow(ov)
        axes[i, 2].set_title(
            f"Nuclei={m['he_n_nuclei_total']} ({m['he_nuclei_per_mm2']:.0f}/mm2) | Hep={m['he_n_hep_nuclei']}\n"
            f"All Med={m['he_nuc_area_median_um2']:.1f}, P90={m['he_nuc_area_p90_um2']:.1f} | Hep Med={m['he_hep_nuc_area_median_um2']:.1f} um2",
            fontsize=8.2,
        )
        axes[i, 2].axis("off")

        ax_h = axes[i, 3]
        if len(areas) > 0:
            ax_h.hist(areas, bins=np.linspace(0, 220, 29), color="#3B7EA1", alpha=0.82, edgecolor="white")
            ax_h.axvline(m["he_nuc_area_median_um2"], color="black", linestyle="-", linewidth=1.3, label=f"All Med={m['he_nuc_area_median_um2']:.1f}")
            ax_h.axvline(m["he_hep_nuc_area_median_um2"], color="#2CA02C", linestyle="-.", linewidth=1.3, label=f"Hep Med={m['he_hep_nuc_area_median_um2']:.1f}")
            ax_h.axvline(m["he_nuc_area_p90_um2"], color="#D62728", linestyle="--", linewidth=1.3, label=f"P90={m['he_nuc_area_p90_um2']:.1f}")
            ax_h.legend(fontsize=7.3, loc="upper right")
        ax_h.set_xlabel("Nuclear Area (um2)", fontsize=8)
        ax_h.set_ylabel("Count", fontsize=8)
        ax_h.set_title(f"Karyo >=90um2: {m['he_pct_karyomegalic_ge90_hep']:.1f}% of hep nuclei", fontsize=8.5)
        ax_h.grid(True, alpha=0.25)

    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def render_qc_20x_ck19(examples: List[Tuple[str, Dict[str, object], Dict[str, float]]], out_path: Path) -> None:
    n = len(examples)
    fig, axes = plt.subplots(n, 4, figsize=(16.5, 3.6 * n), dpi=150)
    if n == 1:
        axes = axes[None, :]
    fig.suptitle(
        "20x Keratin19 (CK19) Cellular Verification QC (Green=Authentic Brown CK19+, Red=Rejected Basophilic/Mineral False Positive)",
        fontsize=12.4,
        fontweight="bold",
        y=0.995,
    )
    for i, (label, maps, m) in enumerate(examples):
        rgb = maps["rgb"]
        dab = maps["dab"]
        raw030 = maps["raw030"]
        auth030 = maps["auth030"]
        rej030 = raw030 & (~auth030)

        ov = rgb.copy().astype(np.float64)
        ov[rej030] = 0.25 * ov[rej030] + 0.75 * np.array([240, 30, 30])
        ov[auth030] = 0.25 * ov[auth030] + 0.75 * np.array([20, 225, 60])
        ov_u8 = np.clip(ov, 0, 255).astype(np.uint8)

        axes[i, 0].imshow(rgb)
        axes[i, 0].set_title(f"{label}\nOriginal 20x RGB", fontsize=8.6)
        axes[i, 0].axis("off")

        axes[i, 1].imshow(dab, cmap="magma", vmin=0.0, vmax=0.80)
        axes[i, 1].set_title(
            f"Ruifrok DAB OD (0-0.8)\nMean={m['dab_mean_20x']:.3f}, P95={m['dab_p95_20x']:.3f}",
            fontsize=8.6,
        )
        axes[i, 1].axis("off")

        axes[i, 2].imshow(ov_u8)
        axes[i, 2].set_title(
            f"Green=Auth CK19+(>=0.30): {m['ck19_20x_pct_auth_030']:.2f}%\n"
            f"Red=Rej Raw: Raw={m['ck19_20x_pct_raw_030']:.2f}% | Clusters={m['ck19_20x_n_auth_clusters_ge15um2']}",
            fontsize=8.4,
        )
        axes[i, 2].axis("off")

        target = auth030 if np.any(auth030) else (rej030 if np.any(rej030) else None)
        if target is not None:
            ys, xs = np.where(target)
            cy, cx = int(np.median(ys)), int(np.median(xs))
        else:
            cy, cx = TILE_SIZE_PX // 2, TILE_SIZE_PX // 2
        y0 = max(0, min(TILE_SIZE_PX - 256, cy - 128))
        x0 = max(0, min(TILE_SIZE_PX - 256, cx - 128))
        axes[i, 3].imshow(rgb[y0 : y0 + 256, x0 : x0 + 256])
        axes[i, 3].set_title(
            f"2x Zoom Original RGB (69x69 um)\nLargest Auth Cluster={m['ck19_20x_largest_cluster_um2']:.0f} um2",
            fontsize=8.6,
        )
        axes[i, 3].axis("off")

    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Block-to-Mouse Wide Aggregation (All 15 Mice, Area-Weighted & Unweighted)
# ---------------------------------------------------------------------------
def build_mouse_aggregation(slide_df: pd.DataFrame) -> pd.DataFrame:
    """Aggregate all 95 slides across 5 stains to 1 row per mouse (all 15 mice),
    computing BOTH interior-area-weighted (_aw) and unweighted (_uw) block means.
    """
    mice = sorted(slide_df["mouse_id"].unique().tolist(), key=lambda x: int(x))
    assert len(mice) == 15, f"Expected 15 mice in CPC35143, got {len(mice)}: {mice}"

    stain_metrics_map: Dict[str, Tuple[str, List[str]]] = {
        "H&E": (
            "he",
            [
                "interior_area_e200_mm2",
                "he_20x_nuclei_per_mm2",
                "he_20x_nuc_area_median_um2",
                "he_20x_nuc_area_mean_um2",
                "he_20x_nuc_area_p90_um2",
                "he_20x_nuc_area_iqr_um2",
                "he_20x_nuc_area_cv",
                "he_20x_hep_nuc_area_median_um2",
                "he_20x_hep_nuc_area_p90_um2",
                "he_20x_pct_karyomegalic_ge90_hep",
                "he_20x_pct_karyomegalic_ge120_hep",
                "he_20x_nc_area_ratio",
                "he_20x_lumen_frac",
                "he_ov_hem_mean",
                "he_ov_eosin_mean",
            ],
        ),
        "Arginase1": (
            "arg1",
            [
                "interior_area_e200_mm2",
                "dab_od_mean",
                "dab_od_median",
                "arg1_viable_dab_mean_ge015",
                "arg1_viable_dab_median_ge015",
                "arg1_viable_dab_mean_ge020",
                "arg1_pct_pos_015",
                "arg1_pct_pos_025",
                "arg1_pct_neg_lt010",
                "arg1_pct_neg_lt015",
                "arg1_neg_largest_cc_mm2",
                "arg1_neg_to_pos_hem_ratio",
                "macenko_arg1_viable_dab_mean_ge015",
            ],
        ),
        "GS": (
            "gs",
            [
                "interior_area_e200_mm2",
                "dab_od_mean",
                "dab_od_median",
                "dab_od_p90",
                "dab_od_p95",
                "gs_pct_pos_025",
                "gs_pct_pos_035",
                "gs_pct_pos_050",
                "gs_pos_region_mean_dab_035",
                "gs_spatial_gini",
                "gs_pixel_kurtosis",
                "gs_tile250_dab_p90_minus_p10",
                "gs_tile250_dab_iqr",
                "gs_tile250_dab_gini",
                "gs_ring_cc_per_mm2_035",
                "gs_largest_patch_mm2_035",
                "macenko_gs_pct_pos_035",
            ],
        ),
        "Keratin19": (
            "ck19",
            [
                "interior_area_e200_mm2",
                "ck19_pct_pos_020",
                "ck19_pct_pos_030",
                "ck19_pct_pos_045",
                "ck19_pct_pos_020_brownfilt",
                "ck19_pct_pos_030_brownfilt",
                "ck19_pct_pos_045_brownfilt",
                "ck19_pct_pos_030_e0",
                "ck19_pct_pos_030_brownfilt_e0",
                "ck19_integrated_dab_030_per_mm2",
                "ck19_integrated_dab_030_brownfilt_per_mm2",
                "ck19_cc_per_mm2_030",
                "ck19_cc_per_mm2_030_brownfilt",
                "ck19_largest_patch_mm2_030",
                "ck19_largest_patch_mm2_030_brownfilt",
                "macenko_ck19_pct_pos_030_brownfilt",
                "ck19_20x_hotspot_pct_raw_030",
                "ck19_20x_hotspot_pct_auth_030",
                "ck19_20x_parenchyma_pct_raw_030",
                "ck19_20x_parenchyma_pct_auth_030",
                "ck19_20x_all_pct_auth_030",
                "ck19_20x_hotspot_largest_cluster_um2",
                "ck19_20x_parenchyma_largest_cluster_um2",
            ],
        ),
        "Ki67": (
            "ki67",
            [
                "interior_area_e200_mm2",
                "ki67_ov_pct_pos_025",
                "ki67_ov_pct_pos_035",
                "ki67_20x_li_pct_020",
                "ki67_20x_li_pct_030",
                "ki67_20x_li_pct_040",
                "ki67_20x_li_pct_030_raw",
                "ki67_20x_li_tile_mean_020",
                "ki67_20x_li_tile_mean_030",
                "ki67_20x_li_hotspot_q75_020",
                "ki67_20x_li_hotspot_q75_030",
                "ki67_20x_pos_nuclei_per_mm2_020",
                "ki67_20x_pos_nuclei_per_mm2_030",
                "ki67_20x_total_nuclei_per_mm2",
                "ki67_20x_median_nuc_area_um2",
            ],
        ),
    }

    def _agg_series(vals: pd.Series, weights: pd.Series) -> Tuple[float, float]:
        ok = vals.notna() & weights.notna() & (weights > 0)
        if int(ok.sum()) == 0:
            return float("nan"), float("nan")
        v = vals[ok].astype(float).to_numpy()
        w = weights[ok].astype(float).to_numpy()
        return float(np.average(v, weights=w)), float(np.mean(v))

    mouse_rows: List[Dict[str, object]] = []
    for mid in mice:
        gm = slide_df[slide_df["mouse_id"] == mid]
        he_sub = gm[gm["stain"] == "H&E"].sort_values("block_id")
        first = he_sub.iloc[0]
        blocks = sorted(he_sub["block_id"].unique().tolist())

        he_w = he_sub["interior_area_e200_mm2"]
        carc_aw, carc_uw = _agg_series(he_sub["pathologist_pct_carcinoma"], he_w)
        ad_aw, ad_uw = _agg_series(he_sub["pathologist_pct_adenoma"], he_w)
        norm_aw, norm_uw = _agg_series(he_sub["pathologist_pct_normal"], he_w)
        adap_aw, adap_uw = _agg_series(he_sub["pathologist_pct_adaptive"], he_w)

        mrec: Dict[str, object] = {
            "mouse_id": mid,
            "genotype": first["genotype"],
            "genotype_paper": first["genotype_paper"],
            "genotype_group": first["genotype_group"],
            "dko_tumor_escaper": bool(first["dko_tumor_escaper"]),
            "blocks_list": ";".join(blocks),
            "n_blocks_total": int(len(blocks)),
            "has_multi_blocks": bool(len(blocks) > 1),
            "pathologist_any_carcinoma": bool(he_sub["pathologist_has_carcinoma"].any()),
            "pathologist_any_necrosis": bool(he_sub["pathologist_has_necrosis"].any()),
            "steatosis_flag": bool(he_sub["steatosis_flag"].any()),
            "pathologist_pct_carcinoma_aw": carc_aw,
            "pathologist_pct_carcinoma_uw": carc_uw,
            "pathologist_pct_carc_plus_ad_aw": carc_aw + ad_aw if (not math.isnan(carc_aw) and not math.isnan(ad_aw)) else float("nan"),
            "pathologist_pct_carc_plus_ad_uw": carc_uw + ad_uw if (not math.isnan(carc_uw) and not math.isnan(ad_uw)) else float("nan"),
            "pathologist_pct_normal_aw": norm_aw,
            "pathologist_pct_normal_uw": norm_uw,
            "pathologist_pct_adaptive_aw": adap_aw,
            "afp": first["afp"],
            "alt": first["alt"],
            "afp_edit": first["afp_edit"],
        }

        for stain, (prefix, cols) in stain_metrics_map.items():
            sub = gm[gm["stain"] == stain]
            mrec[f"n_blocks_{prefix}"] = int(len(sub))
            trays = sorted(sub["tray"].dropna().astype(str).unique().tolist())
            mrec[f"tray_{prefix}"] = ";".join(trays) if trays else ""
            w = sub["interior_area_e200_mm2"]
            for col in cols:
                base_name = col if col.startswith(f"{prefix}_") else f"{prefix}_{col}"
                if len(sub) == 0 or col not in sub.columns:
                    mrec[f"{base_name}_aw"] = float("nan")
                    mrec[f"{base_name}_uw"] = float("nan")
                else:
                    aw, uw = _agg_series(sub[col], w)
                    mrec[f"{base_name}_aw"] = aw
                    mrec[f"{base_name}_uw"] = uw

        mouse_rows.append(mrec)

    mouse_df = pd.DataFrame(mouse_rows)
    assert len(mouse_df) == 15
    assert int(mouse_df["dko_tumor_escaper"].sum()) == 1
    assert str(mouse_df[mouse_df["dko_tumor_escaper"]].iloc[0]["mouse_id"]) == "726"
    return mouse_df


# ---------------------------------------------------------------------------
# Main Pipeline
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    quant03 = load_quant03()

    assert OVERVIEW_SLIDE_CSV.exists(), f"Run 03 first: missing {OVERVIEW_SLIDE_CSV}"
    df_ov = pd.read_csv(OVERVIEW_SLIDE_CSV, dtype={"slide_id": str, "block_id": str, "mouse_id": str})
    ov_idx = pd.read_csv(OVERVIEWS_INDEX_CSV, dtype={"slide_id": str})
    assert len(df_ov) == 95 and len(ov_idx) == 95

    df = df_ov.merge(ov_idx[["slide_id", "overview_path"]], on="slide_id", how="inner", validate="one_to_one")
    assert len(df) == 95

    target_stains = ["Ki67", "H&E", "Keratin19"]
    df_20x = df[df["stain"].isin(target_stains)].copy().reset_index(drop=True)
    assert len(df_20x) == 58

    print("=== Step 1: Planning Stratified Interior 20x Tiles Across 58 Slides (580 Tiles) ===")
    slide_tile_plans: Dict[str, List[Dict[str, object]]] = {}
    fetch_jobs: List[Tuple[str, int, int, Path]] = []

    for idx, row in df_20x.iterrows():
        sid = str(row["slide_id"])
        stain = str(row["stain"])
        block_id = str(row["block_id"])
        mpp_ov = float(row["mpp_overview_um"])
        l0_w = int(row["width_px"])
        l0_h = int(row["height_px"])
        i0_p95 = np.array([float(row["I0_R"]), float(row["I0_G"]), float(row["I0_B"])], dtype=np.float64)

        with Image.open(row["overview_path"]) as im:
            rgb_ov = np.asarray(im.convert("RGB"), dtype=np.uint8)
        seg = quant03.segment_slide_overview(rgb_ov, mpp_ov)
        od_ov = quant03.rgb_to_od(rgb_ov, i0_p95)

        n_need = N_TILES_KI67 if stain == "Ki67" else (N_TILES_HE if stain == "H&E" else N_TILES_CK19)
        cands, bw, bh, min_vfrac = build_interior_candidates(
            valid_tissue=seg["valid_tissue"],
            dist_um=seg["dist_um"],
            mpp_ov=mpp_ov,
            l0_w=l0_w,
            l0_h=l0_h,
            erosion_um=float(quant03.PRIMARY_EROSION_UM),
            min_needed=n_need,
        )

        interior = seg["valid_tissue"] & (seg["dist_um"] >= quant03.PRIMARY_EROSION_UM)
        if stain == "H&E":
            h_ov, _, _ = quant03.deconvolve_od(od_ov, quant03.M_RUIFROK_HE_INV)
            h_ov = np.maximum(h_ov, 0.0)
            for c in cands:
                x, y = c["x_ov"], c["y_ov"]
                m_sub = interior[y : y + bh, x : x + bw]
                c["ov_patch_hem_mean"] = float(np.mean(h_ov[y : y + bh, x : x + bw][m_sub]))
                c["ov_patch_dab_p90"] = float("nan")
            chosen = select_quantile_stratified_tiles(
                cands, "ov_patch_hem_mean", N_TILES_HE, mpp_ov, rng, tile_role="stratified_interior"
            )
            sdir = "HE"
        elif stain == "Ki67":
            h_ov, d_ov, _ = quant03.deconvolve_od(od_ov, quant03.M_RUIFROK_HDAB_INV)
            h_ov = np.maximum(h_ov, 0.0)
            d_ov = np.maximum(d_ov, 0.0)
            for c in cands:
                x, y = c["x_ov"], c["y_ov"]
                m_sub = interior[y : y + bh, x : x + bw]
                d_sub = d_ov[y : y + bh, x : x + bw][m_sub]
                c["ov_patch_dab_p90"] = float(np.percentile(d_sub, 90.0))
                c["ov_patch_dab_mean"] = float(np.mean(d_sub))
                c["ov_patch_hem_mean"] = float(np.mean(h_ov[y : y + bh, x : x + bw][m_sub]))
            chosen = select_quantile_stratified_tiles(
                cands, "ov_patch_dab_p90", N_TILES_KI67, mpp_ov, rng, tile_role="stratified_interior"
            )
            sdir = "Ki67"
        else:  # Keratin19
            h_ov, d_ov, _ = quant03.deconvolve_od(od_ov, quant03.M_RUIFROK_HDAB_INV)
            h_ov = np.maximum(h_ov, 0.0)
            d_ov = np.maximum(d_ov, 0.0)
            br_ov = od_ov[..., 2] - od_ov[..., 0]
            raw_pos_ov = d_ov >= 0.25
            bf_pos_ov = (
                raw_pos_ov
                & (br_ov >= quant03.CK19_BROWNFILT_MIN_BROWNNESS)
                & (d_ov >= quant03.CK19_BROWNFILT_MIN_D_OVER_H * h_ov)
            )
            for c in cands:
                x, y = c["x_ov"], c["y_ov"]
                m_sub = interior[y : y + bh, x : x + bw]
                d_sub = d_ov[y : y + bh, x : x + bw][m_sub]
                c["ov_patch_dab_p95"] = float(np.percentile(d_sub, 95.0))
                c["ov_patch_dab_mean"] = float(np.mean(d_sub))
                c["ov_patch_hem_mean"] = float(np.mean(h_ov[y : y + bh, x : x + bw][m_sub]))
                c["ov_ck19_raw_frac"] = float(np.mean(raw_pos_ov[y : y + bh, x : x + bw][m_sub]))
                c["ov_ck19_bf_frac"] = float(np.mean(bf_pos_ov[y : y + bh, x : x + bw][m_sub]))
            chosen = select_ck19_tiles(cands, mpp_ov, rng)
            sdir = "Keratin19"

        for t in chosen:
            t["min_valid_frac_used"] = min_vfrac
            t_idx = int(t["stratum_idx"])
            cp = TILES_CACHE_DIR / sdir / f"{block_id}_{sid}_t{t_idx:02d}.png"
            t["cache_path"] = cp
            fetch_jobs.append((sid, int(t["x0_l0"]), int(t["y0_l0"]), cp))

        slide_tile_plans[sid] = chosen

    expected_tiles = 19 * N_TILES_KI67 + 20 * N_TILES_HE + 19 * N_TILES_CK19
    assert len(fetch_jobs) == expected_tiles == 580, f"Expected 580 tiles, planned {len(fetch_jobs)}"
    n_cached = sum(1 for (_, _, _, p) in fetch_jobs if p.exists())
    print(f"[plan] 580 tiles planned ({n_cached} cached, {expected_tiles - n_cached} new to fetch)")

    t_fetch = time.time()
    tile_images = fetch_tiles_batch(fetch_jobs)
    assert len(tile_images) == 580
    print(f"[fetch] all 580 20x tiles loaded/verified in {time.time() - t_fetch:.1f}s")

    # -----------------------------------------------------------------------
    # Step 1.5: Fit Empirical Macenko H&E Stain Vectors on all 200 20x H&E tiles
    # -----------------------------------------------------------------------
    print("\n=== Step 1.5: Calibrating Empirical Macenko H&E Stain Matrix (200 20x Tiles) ===")
    he_imgs_for_fit: List[Tuple[np.ndarray, np.ndarray]] = []
    for _, row in df_20x[df_20x["stain"] == "H&E"].iterrows():
        i0_p95 = np.array([float(row["I0_R"]), float(row["I0_G"]), float(row["I0_B"])], dtype=np.float64)
        for t in slide_tile_plans[str(row["slide_id"])]:
            he_imgs_for_fit.append((tile_images[t["cache_path"]], i0_p95))
    mac_he = fit_macenko_he_20x(he_imgs_for_fit, quant03, alpha_pct=0.1)
    print(
        f"  Macenko H&E (20x): 2D_var={100*mac_he['explained_2d_energy']:.2f}%, "
        f"angle(H,E)={mac_he['angle_between_H_and_E_deg']:.2f}deg, "
        f"H={np.round(mac_he['H'], 4)}, E={np.round(mac_he['E'], 4)}"
    )
    if STAIN_VECTORS_JSON.exists():
        with open(STAIN_VECTORS_JSON, "r") as f:
            sv_doc = json.load(f)
    else:
        sv_doc = {}
    sv_doc["macenko_he_20x"] = {k: v for k, v in mac_he.items() if k not in ("M", "M_inv")}
    with open(STAIN_VECTORS_JSON, "w") as f:
        json.dump(sv_doc, f, indent=2)

    # -----------------------------------------------------------------------
    # Step 2: Run 20x Cellular Quantification & Collect QC Montages
    # -----------------------------------------------------------------------
    print("\n=== Step 2: 20x Cellular Quantification (Ki67 Nuclei, Macenko H&E Morphometry, CK19 Verification) ===")
    tile_rows: List[Dict[str, object]] = []
    slide_20x_rows: List[Dict[str, object]] = []

    ki67_qc_blocks = [
        ("645", "WT control (quiescent)"),
        ("656", "dKO non-tumor (quiescent)"),
        ("720", "Tsc1^LKO HCC"),
        ("737B", "Tsc1^LKO solid HCC (double-stained Ki67+)"),
        ("659D", "Tsc1^LKO solid HCC (mitotic figures)"),
        ("726A", "dKO escaper HCC (brisk Ki67+)"),
        ("726C", "dKO escaper HCC (double-stained Ki67+)"),
    ]
    he_qc_blocks = [
        ("645", "WT clean control"),
        ("660", "WT 60% microvesicular steatosis"),
        ("656", "dKO non-tumor (preserved mature hep)"),
        ("658", "dKO non-tumor (karyomegaly)"),
        ("720", "Tsc1^LKO HCC (hypercellular)"),
        ("726A", "dKO escaper HCC (small-cell HCC)"),
    ]
    ck19_qc_specs = [
        ("645", "WT normal portal bile duct", "hotspot"),
        ("656", "dKO normal portal bile duct", "hotspot"),
        ("659B", "Tsc1^LKO mineralized necrosis (raw #1)", "rawtop"),
        ("720", "Tsc1^LKO HCC intratumoral core", "paren_med"),
        ("726A", "dKO escaper peritumoral compressed rim", "hotspot"),
        ("726A", "dKO escaper HCC intratumoral core", "paren_med"),
    ]

    ki67_qc_store: Dict[str, Tuple[str, Dict[str, object], Dict[str, float]]] = {}
    he_qc_store: Dict[str, Tuple[str, Dict[str, object], Dict[str, float]]] = {}
    ck19_qc_store: Dict[Tuple[str, str], Tuple[str, Dict[str, object], Dict[str, float]]] = {}

    for idx, row in df_20x.iterrows():
        sid = str(row["slide_id"])
        stain = str(row["stain"])
        block_id = str(row["block_id"])
        i0_p95 = np.array([float(row["I0_R"]), float(row["I0_G"]), float(row["I0_B"])], dtype=np.float64)
        plan = slide_tile_plans[sid]

        slide_tiles_m: List[Dict[str, float]] = []
        slide_tiles_maps: List[Tuple[Dict[str, object], Dict[str, object], Dict[str, float]]] = []

        for t in plan:
            rgb_20x = tile_images[t["cache_path"]]
            if stain == "Ki67":
                m20, maps20 = analyze_ki67_tile_20x(rgb_20x, i0_p95, quant03)
            elif stain == "H&E":
                m20, maps20 = analyze_he_tile_20x(rgb_20x, i0_p95, mac_he["M_inv"], quant03)
            else:
                m20, maps20 = analyze_ck19_tile_20x(rgb_20x, i0_p95, quant03)

            trec: Dict[str, object] = {
                "slide_id": sid,
                "block_id": block_id,
                "mouse_id": str(row["mouse_id"]),
                "genotype_group": row["genotype_group"],
                "dko_tumor_escaper": bool(row["dko_tumor_escaper"]),
                "stain": stain,
                "tray": row["tray"],
                "tile_idx": int(t["stratum_idx"]),
                "tile_role": t["tile_role"],
                "x0_l0": int(t["x0_l0"]),
                "y0_l0": int(t["y0_l0"]),
                "dist_um_center": float(t["dist_um_center"]),
                "ov_valid_frac": float(t["ov_valid_frac"]),
                "min_valid_frac_used": float(t["min_valid_frac_used"]),
                "ov_patch_hem_mean": float(t.get("ov_patch_hem_mean", float("nan"))),
                "ov_patch_dab_mean": float(t.get("ov_patch_dab_mean", float("nan"))),
                "ov_patch_dab_p90": float(t.get("ov_patch_dab_p90", float("nan"))),
            }
            trec.update(m20)
            tile_rows.append(trec)
            m20_with_role = dict(m20)
            m20_with_role["tile_role"] = t["tile_role"]
            slide_tiles_m.append(m20_with_role)
            slide_tiles_maps.append((t, maps20, m20))

        srec: Dict[str, object] = {"slide_id": sid}
        tdf_s = pd.DataFrame(slide_tiles_m)

        if stain == "Ki67":
            assert len(tdf_s) == N_TILES_KI67
            tot_nuc = int(tdf_s["ki67_n_nuclei_total"].sum())
            tot_area = float(tdf_s["valid_area_mm2_20x"].sum())
            srec["ki67_20x_n_tiles"] = int(len(tdf_s))
            srec["ki67_20x_n_viable_tiles"] = int(tdf_s["ki67_viable_tile_flag"].sum())
            srec["ki67_20x_n_nuclei_total"] = tot_nuc
            srec["ki67_20x_total_nuclei_per_mm2"] = float(tot_nuc) / tot_area if tot_area > 1e-6 else float("nan")
            srec["ki67_20x_median_nuc_area_um2"] = float(tdf_s["ki67_median_nuc_area_um2"].median())

            for thr in KI67_DAB_THRESHOLDS:
                tag = f"{int(round(thr * 100)):03d}"
                tot_pos = int(tdf_s[f"ki67_n_pos_{tag}"].sum())
                tot_pos_mean = int(tdf_s[f"ki67_n_pos_{tag}_mean_od"].sum())
                tot_pos_raw = int(tdf_s[f"ki67_n_pos_{tag}_raw"].sum())
                srec[f"ki67_20x_n_pos_{tag}"] = tot_pos
                srec[f"ki67_20x_li_pct_{tag}"] = 100.0 * float(tot_pos) / float(tot_nuc) if tot_nuc > 0 else float("nan")
                srec[f"ki67_20x_li_pct_{tag}_mean_od"] = 100.0 * float(tot_pos_mean) / float(tot_nuc) if tot_nuc > 0 else float("nan")
                srec[f"ki67_20x_li_pct_{tag}_raw"] = 100.0 * float(tot_pos_raw) / float(tot_nuc) if tot_nuc > 0 else float("nan")
                srec[f"ki67_20x_pos_nuclei_per_mm2_{tag}"] = float(tot_pos) / tot_area if tot_area > 1e-6 else float("nan")

            viab_t = tdf_s[tdf_s["ki67_n_nuclei_total"] >= 20]
            srec["ki67_20x_li_tile_mean_020"] = float(viab_t["ki67_li_pct_020"].mean()) if len(viab_t) > 0 else float("nan")
            srec["ki67_20x_li_tile_mean_030"] = float(viab_t["ki67_li_pct_030"].mean()) if len(viab_t) > 0 else float("nan")

            for tag in ["020", "030"]:
                hs_pool = tdf_s[tdf_s["ki67_n_nuclei_total"] >= 25].sort_values(f"ki67_li_pct_{tag}", ascending=False)
                if len(hs_pool) < 3:
                    hs_pool = viab_t.sort_values(f"ki67_li_pct_{tag}", ascending=False)
                top_q = hs_pool.head(3)
                srec[f"ki67_20x_li_hotspot_q75_{tag}"] = float(top_q[f"ki67_li_pct_{tag}"].mean()) if len(top_q) > 0 else float("nan")

            for b_pick, role_lbl in ki67_qc_blocks:
                if block_id == b_pick:
                    cand_vis = [x for x in slide_tiles_maps if x[2]["ki67_n_nuclei_total"] >= 25]
                    if not cand_vis:
                        cand_vis = slide_tiles_maps
                    cand_vis.sort(key=lambda x: (x[2]["ki67_n_pos_020"], x[2]["ki67_n_pos_030"], x[2]["ki67_li_pct_020"]), reverse=True)
                    t_c, maps_c, m_c = cand_vis[0]
                    ki67_qc_store[b_pick] = (f"{block_id} (t{t_c['stratum_idx']}) — {role_lbl}", maps_c, m_c)

        elif stain == "H&E":
            all_areas_slide = np.concatenate([x[1]["areas_um2"] for x in slide_tiles_maps if len(x[1]["areas_um2"]) > 0])
            hep_areas_slide = all_areas_slide[all_areas_slide >= HEP_NUC_MIN_AREA_UM2]
            tot_nuc = int(len(all_areas_slide))
            tot_area = float(tdf_s["valid_area_mm2_20x"].sum())

            srec["he_20x_n_tiles"] = int(len(tdf_s))
            srec["he_20x_n_nuclei_total"] = tot_nuc
            srec["he_20x_n_hep_nuclei"] = int(len(hep_areas_slide))
            srec["he_20x_nuclei_per_mm2"] = float(tot_nuc) / tot_area if tot_area > 1e-6 else float("nan")
            srec["he_20x_nuclei_per_mm2_tile"] = float(tdf_s["he_nuclei_per_mm2_tile"].mean())
            srec["he_20x_nuc_area_median_um2"] = float(np.median(all_areas_slide))
            srec["he_20x_nuc_area_mean_um2"] = float(np.mean(all_areas_slide))
            srec["he_20x_nuc_area_p90_um2"] = float(np.percentile(all_areas_slide, 90.0))
            srec["he_20x_nuc_area_iqr_um2"] = float(np.percentile(all_areas_slide, 75.0) - np.percentile(all_areas_slide, 25.0))
            srec["he_20x_nuc_area_cv"] = float(np.std(all_areas_slide, ddof=1) / np.mean(all_areas_slide))
            srec["he_20x_hep_nuc_area_median_um2"] = float(np.median(hep_areas_slide)) if len(hep_areas_slide) >= 10 else float("nan")
            srec["he_20x_hep_nuc_area_p90_um2"] = float(np.percentile(hep_areas_slide, 90.0)) if len(hep_areas_slide) >= 10 else float("nan")
            srec["he_20x_hep_nuc_area_iqr_um2"] = (
                float(np.percentile(hep_areas_slide, 75.0) - np.percentile(hep_areas_slide, 25.0))
                if len(hep_areas_slide) >= 10 else float("nan")
            )
            srec["he_20x_pct_karyomegalic_ge90_all"] = float(100.0 * np.mean(all_areas_slide >= KARYOMEGALY_THR1_UM2))
            srec["he_20x_pct_karyomegalic_ge120_all"] = float(100.0 * np.mean(all_areas_slide >= KARYOMEGALY_THR2_UM2))
            srec["he_20x_pct_karyomegalic_ge90_hep"] = (
                float(100.0 * np.mean(hep_areas_slide >= KARYOMEGALY_THR1_UM2)) if len(hep_areas_slide) >= 10 else float("nan")
            )
            srec["he_20x_pct_karyomegalic_ge120_hep"] = (
                float(100.0 * np.mean(hep_areas_slide >= KARYOMEGALY_THR2_UM2)) if len(hep_areas_slide) >= 10 else float("nan")
            )
            srec["he_20x_nc_area_ratio"] = float(tdf_s["he_nc_area_ratio"].mean())
            srec["he_20x_nuc_area_frac_pct"] = float(tdf_s["he_nuc_area_frac_pct"].mean())
            srec["he_20x_lumen_frac"] = float(tdf_s["lumen_frac_20x"].mean())
            srec["he_20x_hem_mean"] = float(tdf_s["hem_mean_20x"].mean())
            srec["he_20x_eosin_mean"] = float(tdf_s["eosin_mean_20x"].mean())

            for b_pick, role_lbl in he_qc_blocks:
                if block_id == b_pick:
                    target_s = 7 if row["pathologist_has_carcinoma"] else 5
                    pick = [x for x in slide_tiles_maps if int(x[0]["stratum_idx"]) == target_s][0]
                    he_qc_store[b_pick] = (f"{block_id} (t{pick[0]['stratum_idx']}) — {role_lbl}", pick[1], pick[2])

        else:  # Keratin19
            hs_df = tdf_s[tdf_s["tile_role"].str.startswith("hotspot_")]
            pa_df = tdf_s[tdf_s["tile_role"] == "interior_parenchyma"]
            assert len(hs_df) == N_TILES_CK19_HOTSPOT and len(pa_df) == N_TILES_CK19_PARENCHYMA

            srec["ck19_20x_n_tiles"] = int(len(tdf_s))
            srec["ck19_20x_all_pct_raw_030"] = float(tdf_s["ck19_20x_pct_raw_030"].mean())
            srec["ck19_20x_all_pct_auth_030"] = float(tdf_s["ck19_20x_pct_auth_030"].mean())
            srec["ck19_20x_hotspot_pct_raw_030"] = float(hs_df["ck19_20x_pct_raw_030"].mean())
            srec["ck19_20x_hotspot_pct_auth_020"] = float(hs_df["ck19_20x_pct_auth_020"].mean())
            srec["ck19_20x_hotspot_pct_auth_030"] = float(hs_df["ck19_20x_pct_auth_030"].mean())
            srec["ck19_20x_hotspot_pct_auth_045"] = float(hs_df["ck19_20x_pct_auth_045"].mean())
            srec["ck19_20x_hotspot_max_pct_auth_030"] = float(hs_df["ck19_20x_pct_auth_030"].max())
            srec["ck19_20x_hotspot_n_clusters_total"] = int(hs_df["ck19_20x_n_auth_clusters_ge15um2"].sum())
            srec["ck19_20x_hotspot_largest_cluster_um2"] = float(hs_df["ck19_20x_largest_cluster_um2"].max())

            srec["ck19_20x_parenchyma_pct_raw_030"] = float(pa_df["ck19_20x_pct_raw_030"].mean())
            srec["ck19_20x_parenchyma_pct_auth_020"] = float(pa_df["ck19_20x_pct_auth_020"].mean())
            srec["ck19_20x_parenchyma_pct_auth_030"] = float(pa_df["ck19_20x_pct_auth_030"].mean())
            srec["ck19_20x_parenchyma_pct_auth_045"] = float(pa_df["ck19_20x_pct_auth_045"].mean())
            srec["ck19_20x_parenchyma_max_pct_auth_030"] = float(pa_df["ck19_20x_pct_auth_030"].max())
            srec["ck19_20x_parenchyma_n_clusters_total"] = int(pa_df["ck19_20x_n_auth_clusters_ge15um2"].sum())
            srec["ck19_20x_parenchyma_largest_cluster_um2"] = float(pa_df["ck19_20x_largest_cluster_um2"].max())

            for b_pick, role_lbl, mode in ck19_qc_specs:
                if block_id == b_pick:
                    if mode == "hotspot":
                        cands_v = [x for x in slide_tiles_maps if x[0]["tile_role"].startswith("hotspot_")]
                        cands_v.sort(key=lambda x: x[2]["ck19_20x_pct_auth_030"], reverse=True)
                        t_c, maps_c, m_c = cands_v[0]
                    elif mode == "rawtop":
                        cands_v = [x for x in slide_tiles_maps if x[0]["tile_role"] == "hotspot_ck19_rawtop"]
                        if not cands_v:
                            cands_v = sorted(slide_tiles_maps, key=lambda x: x[2]["ck19_20x_pct_raw_030"], reverse=True)
                        t_c, maps_c, m_c = cands_v[0]
                    else:
                        cands_v = [x for x in slide_tiles_maps if x[0]["tile_role"] == "interior_parenchyma"]
                        cands_v.sort(key=lambda x: x[2]["hem_mean_20x"])
                        t_c, maps_c, m_c = cands_v[len(cands_v) // 2]
                    ck19_qc_store[(b_pick, mode)] = (f"{block_id} ({t_c['tile_role']}) — {role_lbl}", maps_c, m_c)

        slide_20x_rows.append(srec)

    tiles_df = pd.DataFrame(tile_rows)
    slide_20x_df = pd.DataFrame(slide_20x_rows)
    assert len(tiles_df) == 580, f"Expected 580 tile rows, got {len(tiles_df)}"
    assert len(slide_20x_df) == 58

    final_slide_df = df_ov.merge(slide_20x_df, on="slide_id", how="left", validate="one_to_one")
    assert len(final_slide_df) == 95
    assert final_slide_df[final_slide_df["stain"] == "Ki67"]["ki67_20x_li_pct_030"].notna().all()
    assert final_slide_df[final_slide_df["stain"] == "H&E"]["he_20x_nuc_area_median_um2"].notna().all()
    assert final_slide_df[final_slide_df["stain"] == "Keratin19"]["ck19_20x_hotspot_pct_auth_030"].notna().all()

    mouse_df = build_mouse_aggregation(final_slide_df)

    tiles_df.to_csv(OUT_TILES_CSV, index=False)
    final_slide_df.to_csv(OUT_QUANT_SLIDE_CSV, index=False)
    mouse_df.to_csv(OUT_QUANT_MOUSE_CSV, index=False)
    print(f"[saved] {OUT_TILES_CSV} ({len(tiles_df)} rows, {len(tiles_df.columns)} cols)")
    print(f"[saved] {OUT_QUANT_SLIDE_CSV} ({len(final_slide_df)} rows, {len(final_slide_df.columns)} cols)")
    print(f"[saved] {OUT_QUANT_MOUSE_CSV} ({len(mouse_df)} rows, {len(mouse_df.columns)} cols)")

    ki67_list = [ki67_qc_store[b] for b, _ in ki67_qc_blocks if b in ki67_qc_store]
    he_list = [he_qc_store[b] for b, _ in he_qc_blocks if b in he_qc_store]
    ck19_list = [ck19_qc_store[(b, m)] for b, _, m in ck19_qc_specs if (b, m) in ck19_qc_store]
    assert len(ki67_list) == 7 and len(he_list) == 6 and len(ck19_list) == 6

    render_qc_20x_ki67(ki67_list, QC_MASKS_DIR / "qc_20x_ki67_nuclei.png")
    render_qc_20x_he(he_list, QC_MASKS_DIR / "qc_20x_he_morphometry.png")
    render_qc_20x_ck19(ck19_list, QC_MASKS_DIR / "qc_20x_ck19_validation.png")
    print(f"[saved] 20x QC montages in {QC_MASKS_DIR}")

    k_sub = final_slide_df[final_slide_df["stain"] == "Ki67"]
    rho_k20, p_k20 = stats.spearmanr(k_sub["ki67_ov_pct_pos_025"], k_sub["ki67_20x_li_pct_020"])
    rho_k30, p_k30 = stats.spearmanr(k_sub["ki67_ov_pct_pos_025"], k_sub["ki67_20x_li_pct_030"])
    ck_sub = final_slide_df[final_slide_df["stain"] == "Keratin19"]
    rho_ck, p_ck = stats.spearmanr(ck_sub["ck19_pct_pos_030_brownfilt"], ck_sub["ck19_20x_hotspot_pct_auth_030"])
    summary_20x = {
        "n_tiles_total": int(len(tiles_df)),
        "n_tiles_by_stain": tiles_df["stain"].value_counts().to_dict(),
        "n_tiles_by_role": {
            f"{k[0]}::{k[1]}": int(v) for k, v in tiles_df.groupby(["stain", "tile_role"]).size().items()
        },
        "ki67_ov_vs_20x_li020_spearman_rho": float(rho_k20),
        "ki67_ov_vs_20x_li020_spearman_p": float(p_k20),
        "ki67_ov_vs_20x_li030_spearman_rho": float(rho_k30),
        "ki67_ov_vs_20x_li030_spearman_p": float(p_k30),
        "ck19_ov_bf_vs_20x_hotspot_spearman_rho": float(rho_ck),
        "ck19_ov_bf_vs_20x_hotspot_spearman_p": float(p_ck),
        "elapsed_sec": float(time.time() - t0),
    }
    with open(OUT_20X_SUMMARY_JSON, "w") as f:
        json.dump(summary_20x, f, indent=2)

    print("\n=== 20x Ki67 NUCLEAR LABELING INDEX (19 Slides, 228 Unbiased Stratified Interior Tiles) ===")
    kcols = [
        "block_id", "genotype_group", "pathologist_pct_carcinoma",
        "ki67_20x_n_nuclei_total", "ki67_20x_li_pct_020", "ki67_20x_li_pct_030",
        "ki67_20x_li_pct_040", "ki67_20x_li_hotspot_q75_020", "ki67_20x_li_hotspot_q75_030",
        "ki67_20x_pos_nuclei_per_mm2_020", "ki67_20x_pos_nuclei_per_mm2_030",
    ]
    print(k_sub[kcols].sort_values(["genotype_group", "block_id"]).to_string(index=False))

    print("\n=== MOUSE-LEVEL SUMMARY (15 MICE, Area-Weighted Primary) ===")
    mcols = [
        "mouse_id", "genotype_group", "n_blocks_total", "pathologist_pct_carcinoma_aw",
        "ki67_20x_li_pct_020_aw", "ki67_20x_li_pct_030_aw", "ki67_20x_li_hotspot_q75_020_aw",
        "ck19_pct_pos_030_brownfilt_aw", "ck19_20x_parenchyma_pct_auth_030_aw",
        "gs_pct_pos_035_aw", "gs_spatial_gini_aw",
        "arg1_viable_dab_mean_ge015_aw", "arg1_pct_neg_lt010_aw",
        "he_20x_hep_nuc_area_median_um2_aw", "he_20x_nuclei_per_mm2_aw",
    ]
    print(mouse_df[mcols].sort_values(["genotype_group", "mouse_id"]).to_string(index=False))
    print(f"\n[done] 04_highres_ki67_ck19_he_20x.py finished in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
