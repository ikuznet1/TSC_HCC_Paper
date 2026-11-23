#!/usr/bin/env python3
"""
04_highres_tile_validation.py

Full-resolution (20x, 0.27 um/px) tile validation of overview-based H-DAB pS6
quantification across CPC59402 slides via MacScope's snapshot API.

Runs on all 39 slides (38 verified vv061 slides in primary validation stats + Slide33/W34
logged with exclude_flag=True for full provenance):
  - 8 spatially & intensity-stratified 512x512 interior tiles per slide (312 tiles total)
  - 20x glass background white-point (I0) verification on 12+ stratified slides
  - Sequential HTTP requests (concurrency = 1) to stay polite to the remote slide server
  - Identical Ruifrok & Johnston (2001) H-DAB deconvolution + lumen/dust masking
  - Agreement checks (Spearman rho, Pearson r, Bland-Altman bias & 95% LoA) at both
    matched-patch level and whole-slide level (for whole-interior AND viable >=0.15 DAB)
  - Within-tile vs between-tile variance decomposition (ICC)
  - Cellular cytoplasmic vs nuclear localization QC (ribosomal pS6 specificity)
  - Diagnostic 20x deconvolution montage PNG (including 4435 necrotic/viable & 4433)

Follows .living/conventions/robust-analysis/analysis-conventions.md.
"""

from __future__ import annotations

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
from scipy import stats

warnings.filterwarnings("error", category=RuntimeWarning)

SEED = 42
MACSCOPE_URL = os.environ.get("MACSCOPE_BASE", "http://127.0.0.1:8767")
TILE_SIZE_PX = 512
N_TILES_PER_SLIDE = 8
MIN_TILE_SEP_UM = 300.0

BASE_DIR = Path(os.environ.get("FIG5_ROOT", str(Path(__file__).resolve().parents[2])))
SCRIPTS_DIR = BASE_DIR / "scripts"
TILES_CACHE_DIR = BASE_DIR / "outputs" / "tiles_20x"
OUT_TILES_CSV = BASE_DIR / "outputs" / "ps6_highres_tiles.csv"
OUT_PER_SLIDE_20X_CSV = BASE_DIR / "outputs" / "ps6_highres_per_slide.csv"
OUT_SUMMARY_JSON = BASE_DIR / "outputs" / "ps6_highres_validation_summary.json"
OUT_MONTAGE_PNG = BASE_DIR / "figures" / "qc_masks" / "highres_20x_deconv_qc.png"
QUANT_PER_SLIDE_CSV = BASE_DIR / "outputs" / "ps6_quant_per_slide.csv"


def load_quant_module():
    mod_path = SCRIPTS_DIR / "03_quantify_ps6_dab.py"
    assert mod_path.exists(), f"Missing {mod_path}"
    spec = importlib.util.spec_from_file_location("quant03", str(mod_path))
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def fetch_snapshot_png(
    session: requests.Session,
    slide_id: str,
    x: int,
    y: int,
    w: int,
    h: int,
    max_dim: int,
    cache_path: Path | None = None,
) -> np.ndarray:
    """Fetch clean unannotated PNG snapshot from MacScope with caching & strict checks."""
    if cache_path is not None and cache_path.exists():
        with Image.open(cache_path) as im:
            arr = np.asarray(im.convert("RGB"), dtype=np.uint8)
        if arr.shape == (max_dim, max_dim, 3):
            return arr

    url = f"{MACSCOPE_URL}/api/slides/{slide_id}/snapshot"
    payload = {
        "x": int(x),
        "y": int(y),
        "w": int(w),
        "h": int(h),
        "max_dim": int(max_dim),
        "format": "png",
        "burn_scale_bar": False,
        "burn_annotations": False,
    }
    last_err = None
    for attempt in range(3):
        try:
            resp = session.post(url, json=payload, timeout=45)
            if resp.status_code == 200 and len(resp.content) > 500:
                with Image.open(io.BytesIO(resp.content)) as im:
                    arr = np.asarray(im.convert("RGB"), dtype=np.uint8)
                assert arr.shape == (max_dim, max_dim, 3), (
                    f"Slide {slide_id} tile ({x},{y}): expected {(max_dim, max_dim, 3)}, got {arr.shape}"
                )
                if cache_path is not None:
                    cache_path.parent.mkdir(parents=True, exist_ok=True)
                    cache_path.write_bytes(resp.content)
                return arr
            last_err = RuntimeError(
                f"HTTP {resp.status_code} ({len(resp.content)} bytes) for {url} payload={payload}"
            )
        except requests.RequestException as e:
            last_err = e
        time.sleep(0.5 * (attempt + 1))

    raise RuntimeError(f"Failed to fetch 20x snapshot after 3 attempts: {last_err}")


def select_stratified_interior_tiles(
    dab_ov: np.ndarray,
    hem_ov: np.ndarray,
    valid_tissue: np.ndarray,
    dist_um: np.ndarray,
    mpp_ov: float,
    l0_w: int,
    l0_h: int,
    n_tiles: int,
    erosion_um: float,
    rng: np.random.Generator,
) -> Tuple[List[Dict[str, object]], float]:
    """Select n_tiles non-overlapping interior 512x512 level-0 tiles stratified across
    overview DAB OD quantiles and spatially separated across the section.
    """
    oh, ow = dab_ov.shape
    box_w = max(4, int(round(TILE_SIZE_PX * ow / float(l0_w))))
    box_h = max(4, int(round(TILE_SIZE_PX * oh / float(l0_h))))
    interior = valid_tissue & (dist_um >= erosion_um)

    step_x = max(3, box_w // 2)
    step_y = max(3, box_h // 2)

    candidates_all: List[Dict[str, object]] = []
    for y_ov in range(0, oh - box_h + 1, step_y):
        for x_ov in range(0, ow - box_w + 1, step_x):
            m_sub = interior[y_ov : y_ov + box_h, x_ov : x_ov + box_w]
            vfrac = float(np.mean(m_sub))
            if vfrac < 0.30:
                continue
            d_sub = dab_ov[y_ov : y_ov + box_h, x_ov : x_ov + box_w][m_sub]
            h_sub = hem_ov[y_ov : y_ov + box_h, x_ov : x_ov + box_w][m_sub]
            cx_ov = x_ov + 0.5 * box_w
            cy_ov = y_ov + 0.5 * box_h
            pos15 = d_sub >= 0.15
            candidates_all.append({
                "x_ov": x_ov,
                "y_ov": y_ov,
                "box_w": box_w,
                "box_h": box_h,
                "cx_ov": cx_ov,
                "cy_ov": cy_ov,
                "ov_valid_frac": vfrac,
                "ov_patch_dab_mean": float(np.mean(d_sub)),
                "ov_patch_dab_median": float(np.median(d_sub)),
                "ov_patch_viable_dab_mean_ge015": float(np.mean(d_sub[pos15])) if int(np.sum(pos15)) >= 5 else float("nan"),
                "ov_patch_hem_mean": float(np.mean(h_sub)),
                "ov_patch_pct_pos_od015": float(100.0 * np.mean(pos15)),
                "ov_patch_hscore_std": float(
                    100.0 * (
                        1.0 * np.mean((d_sub >= 0.10) & (d_sub < 0.25))
                        + 2.0 * np.mean((d_sub >= 0.25) & (d_sub < 0.45))
                        + 3.0 * np.mean(d_sub >= 0.45)
                    )
                ),
            })

    # Prefer >= 0.85 valid interior fraction; explicitly log any step-down for cystic/cleared slides like 4433
    used_min_frac = 0.85
    cands = [c for c in candidates_all if c["ov_valid_frac"] >= 0.85]
    for fallback_frac in [0.70, 0.50, 0.30]:
        if len(cands) >= n_tiles * 2:
            break
        used_min_frac = fallback_frac
        cands = [c for c in candidates_all if c["ov_valid_frac"] >= fallback_frac]
    assert len(cands) >= n_tiles, f"Only {len(cands)} candidate interior tiles found (needed {n_tiles})"

    cands.sort(key=lambda c: c["ov_patch_dab_mean"])
    min_sep_px = MIN_TILE_SEP_UM / mpp_ov
    strata = np.array_split(np.arange(len(cands)), n_tiles)

    chosen: List[Dict[str, object]] = []
    for s_idx, idxs in enumerate(strata):
        best_c = None
        best_dist = -1.0
        shuffled = idxs.copy()
        rng.shuffle(shuffled)
        for ci in shuffled:
            cand = cands[int(ci)]
            if not chosen:
                best_c = cand
                break
            min_d = min(
                math.hypot(cand["cx_ov"] - ch["cx_ov"], cand["cy_ov"] - ch["cy_ov"])
                for ch in chosen
            )
            if min_d >= min_sep_px:
                best_c = cand
                break
            if min_d > best_dist:
                best_dist = min_d
                best_c = cand
        assert best_c is not None
        x0_l0 = int(round(best_c["cx_ov"] * (float(l0_w) / float(ow)) - TILE_SIZE_PX / 2.0))
        y0_l0 = int(round(best_c["cy_ov"] * (float(l0_h) / float(oh)) - TILE_SIZE_PX / 2.0))
        x0_l0 = max(0, min(l0_w - TILE_SIZE_PX, x0_l0))
        y0_l0 = max(0, min(l0_h - TILE_SIZE_PX, y0_l0))
        rec = dict(best_c)
        rec["stratum_idx"] = int(s_idx)
        rec["x0_l0"] = int(x0_l0)
        rec["y0_l0"] = int(y0_l0)
        chosen.append(rec)

    assert len(chosen) == n_tiles
    return chosen, used_min_frac


def select_glass_tile_coords(outer_glass: np.ndarray, l0_w: int, l0_h: int) -> Tuple[int, int] | None:
    oh, ow = outer_glass.shape
    box_w = max(4, int(round(TILE_SIZE_PX * ow / float(l0_w))))
    box_h = max(4, int(round(TILE_SIZE_PX * oh / float(l0_h))))
    dist_g = cv2.distanceTransform(outer_glass.astype(np.uint8), cv2.DIST_L2, 5)
    y_ov, x_ov = np.unravel_index(int(np.argmax(dist_g)), dist_g.shape)
    if float(dist_g[y_ov, x_ov]) < max(box_w, box_h) * 0.6:
        return None
    x0_l0 = int(round(x_ov * (float(l0_w) / float(ow)) - TILE_SIZE_PX / 2.0))
    y0_l0 = int(round(y_ov * (float(l0_h) / float(oh)) - TILE_SIZE_PX / 2.0))
    x0_l0 = max(0, min(l0_w - TILE_SIZE_PX, x0_l0))
    y0_l0 = max(0, min(l0_h - TILE_SIZE_PX, y0_l0))
    return x0_l0, y0_l0


def quantify_20x_tile(
    rgb: np.ndarray,
    i0_p95: np.ndarray,
    quant03,
) -> Tuple[Dict[str, float], Dict[str, np.ndarray]]:
    """Run identical Ruifrok-Johnston H-DAB deconvolution + lumen/dust masking +
    cytoplasmic vs nuclear localization QC on a 512x512 20x RGB tile.
    """
    assert rgb.shape == (TILE_SIZE_PX, TILE_SIZE_PX, 3) and rgb.dtype == np.uint8
    rgb_f = rgb.astype(np.float64)
    lum = 0.299 * rgb_f[..., 0] + 0.587 * rgb_f[..., 1] + 0.114 * rgb_f[..., 2]
    chroma = np.max(rgb_f, axis=2) - np.min(rgb_f, axis=2)

    od_adapt = quant03.rgb_to_od(rgb, i0_p95)
    od_norm = np.linalg.norm(od_adapt, axis=2)

    # Identical lumen & black artifact exclusion criteria as 03_quantify_ps6_dab.py
    lumen = (od_norm < quant03.VALID_OD_NORM_MIN) & (chroma < quant03.LUMEN_MAX_CHROMA)
    dark_art = (
        ((lum < quant03.BLACK_ARTIFACT_MAX_LUM) & (chroma < quant03.BLACK_ARTIFACT_MAX_CHROMA))
        | ((rgb[..., 0] < 12) & (rgb[..., 1] < 12) & (rgb[..., 2] < 12))
    )
    valid = (~lumen) & (~dark_art)
    n_valid = int(np.sum(valid))
    valid_frac = float(n_valid) / float(TILE_SIZE_PX * TILE_SIZE_PX)
    assert n_valid >= 500, f"20x tile has too few valid tissue pixels ({n_valid})"

    h_raw, d_raw, r_raw = quant03.deconvolve_od(od_adapt, quant03.M_RUIFROK_INV)
    h_c = np.maximum(h_raw, 0.0)
    d_c = np.maximum(d_raw, 0.0)

    od_fix = quant03.rgb_to_od(rgb, np.array([255.0, 255.0, 255.0], dtype=np.float64))
    _, d_fix_raw, _ = quant03.deconvolve_od(od_fix, quant03.M_RUIFROK_INV)
    d_fix_c = np.maximum(d_fix_raw, 0.0)

    dv = d_c[valid]
    hv = h_c[valid]
    rv = r_raw[valid]
    dfv = d_fix_c[valid]

    p10, p25, p50, p75, p90 = [float(v) for v in np.percentile(dv, [10, 25, 50, 75, 90])]
    d_mean = float(np.mean(dv))
    d_std = float(np.std(dv))
    d_var = float(np.var(dv))
    h_mean = float(np.mean(hv))
    h_med = float(np.median(hv))

    pos15 = dv >= 0.15
    viable_mean_ge015 = float(np.mean(dv[pos15])) if int(np.sum(pos15)) >= 50 else float("nan")

    # Cytoplasmic vs nuclear localization QC
    h_p85 = float(np.percentile(hv, 85.0))
    h_p60 = float(np.percentile(hv, 60.0))
    nuc_thresh = max(0.30, h_p85)
    nuc_mask = valid & (h_c >= nuc_thresh)
    if int(np.sum(nuc_mask)) < 200:
        nuc_mask = valid & (h_c >= h_p85)
    cyto_mask = valid & (h_c <= h_p60)

    dab_cyto_mean = float(np.mean(d_c[cyto_mask]))
    dab_cyto_median = float(np.median(d_c[cyto_mask]))
    dab_nuc_mean = float(np.mean(d_c[nuc_mask]))
    dab_nuc_median = float(np.median(d_c[nuc_mask]))

    if d_std > 1e-8 and float(np.std(hv)) > 1e-8:
        corr_h_d = float(np.corrcoef(hv, dv)[0, 1])
    else:
        corr_h_d = float("nan")

    metrics = {
        "n_valid_px_20x": n_valid,
        "valid_frac_20x": valid_frac,
        "lumen_frac_20x": float(np.mean(lumen)),
        "dark_art_frac_20x": float(np.mean(dark_art)),
        "dab_mean_20x": d_mean,
        "dab_std_20x": d_std,
        "dab_var_20x": d_var,
        "dab_median_20x": p50,
        "dab_iqr_20x": p75 - p25,
        "dab_p10_20x": p10,
        "dab_p90_20x": p90,
        "viable_dab_mean_ge015_20x": viable_mean_ge015,
        "dab_mean_20x_unclipped": float(np.mean(d_raw[valid])),
        "dab_mean_20x_fixedI0": float(np.mean(dfv)),
        "hem_mean_20x": h_mean,
        "hem_median_20x": h_med,
        "dab_hem_ratio_20x": d_mean / h_mean if h_mean > 1e-6 else float("nan"),
        "res_abs_mean_20x": float(np.mean(np.abs(rv))),
        "pct_pos_od010_20x": float(100.0 * np.mean(dv >= 0.10)),
        "pct_pos_od015_20x": float(100.0 * np.mean(pos15)),
        "pct_pos_od020_20x": float(100.0 * np.mean(dv >= 0.20)),
        "pct_pos_od025_20x": float(100.0 * np.mean(dv >= 0.25)),
        "pct_pos_od030_20x": float(100.0 * np.mean(dv >= 0.30)),
        "hscore_std_20x": float(
            100.0 * (
                1.0 * np.mean((dv >= 0.10) & (dv < 0.25))
                + 2.0 * np.mean((dv >= 0.25) & (dv < 0.45))
                + 3.0 * np.mean(dv >= 0.45)
            )
        ),
        "dab_cyto_mean_20x": dab_cyto_mean,
        "dab_cyto_median_20x": dab_cyto_median,
        "dab_nuc_mean_20x": dab_nuc_mean,
        "dab_nuc_median_20x": dab_nuc_median,
        "cyto_minus_nuc_dab_20x": dab_cyto_mean - dab_nuc_mean,
        "cyto_to_nuc_dab_ratio_20x": dab_cyto_mean / dab_nuc_mean if dab_nuc_mean > 1e-6 else float("nan"),
        "corr_hem_dab_20x": corr_h_d,
    }
    maps = {
        "rgb": rgb,
        "dab": d_c,
        "hem": h_c,
        "valid": valid,
        "nuc_mask": nuc_mask,
        "cyto_mask": cyto_mask,
    }
    return metrics, maps


def agreement_stats(x_ov: np.ndarray, y_20x: np.ndarray) -> Dict[str, float]:
    """Compute Spearman rho, Pearson r, MAE, RMSE, and Bland-Altman bias & 95% LoA."""
    x = np.asarray(x_ov, dtype=np.float64)
    y = np.asarray(y_20x, dtype=np.float64)
    ok = (~np.isnan(x)) & (~np.isnan(y))
    x, y = x[ok], y[ok]
    assert len(x) >= 5, f"Too few finite paired observations ({len(x)})"
    diff = y - x
    bias = float(np.mean(diff))
    sd_diff = float(np.std(diff, ddof=1))
    rho, rho_p = stats.spearmanr(x, y)
    r, r_p = stats.pearsonr(x, y)
    return {
        "n": int(len(x)),
        "spearman_rho": float(rho),
        "spearman_p": float(rho_p),
        "pearson_r": float(r),
        "pearson_p": float(r_p),
        "bland_altman_bias_20x_minus_ov": bias,
        "bland_altman_sd_diff": sd_diff,
        "bland_altman_loa_low": bias - 1.96 * sd_diff,
        "bland_altman_loa_high": bias + 1.96 * sd_diff,
        "mae": float(np.mean(np.abs(diff))),
        "rmse": float(np.sqrt(np.mean(diff ** 2))),
    }


def render_20x_deconv_montage(
    examples: List[Tuple[str, Dict[str, np.ndarray], Dict[str, float]]],
    out_path: Path,
) -> None:
    n = len(examples)
    fig, axes = plt.subplots(n, 4, figsize=(15.5, 3.5 * n), dpi=150)
    if n == 1:
        axes = axes[None, :]
    fig.suptitle(
        "Full-Resolution (20x, 512x512 px = 138x138 um) H-DAB Deconvolution & Cellular Localization QC",
        fontsize=13,
        fontweight="bold",
        y=0.995,
    )

    for i, (label, maps, m) in enumerate(examples):
        rgb = maps["rgb"]
        hem = np.ma.masked_where(~maps["valid"], maps["hem"])
        dab = np.ma.masked_where(~maps["valid"], maps["dab"])

        comp = np.full((TILE_SIZE_PX, TILE_SIZE_PX, 3), 235, dtype=np.uint8)
        comp[maps["valid"]] = np.array([185, 195, 205], dtype=np.uint8)
        comp[maps["cyto_mask"] & (maps["dab"] >= 0.15)] = np.array([225, 130, 40], dtype=np.uint8)
        comp[maps["nuc_mask"]] = np.array([45, 95, 210], dtype=np.uint8)

        axes[i, 0].imshow(rgb)
        axes[i, 0].set_title(f"{label}\nOriginal 20x RGB (valid={100*m['valid_frac_20x']:.0f}%)", fontsize=9)
        axes[i, 0].axis("off")

        axes[i, 1].imshow(hem, cmap="Blues", vmin=0.0, vmax=0.80)
        axes[i, 1].set_title(f"Hematoxylin OD\nmean={m['hem_mean_20x']:.3f}", fontsize=9)
        axes[i, 1].axis("off")

        axes[i, 2].imshow(dab, cmap="magma", vmin=0.0, vmax=0.80)
        axes[i, 2].set_title(
            f"Ruifrok DAB OD (20x vs Ov patch)\n20x={m['dab_mean_20x']:.3f} vs Ov={m['ov_patch_dab_mean']:.3f}",
            fontsize=9,
        )
        axes[i, 2].axis("off")

        axes[i, 3].imshow(comp)
        axes[i, 3].set_title(
            f"Orange=DAB+ Cyto, Blue=Nuclei\nCyto={m['dab_cyto_mean_20x']:.3f}, Nuc={m['dab_nuc_mean_20x']:.3f}, r(H,D)={m['corr_hem_dab_20x']:+.2f}",
            fontsize=9,
        )
        axes[i, 3].axis("off")

    plt.tight_layout(rect=[0, 0, 1, 0.985])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    quant03 = load_quant_module()

    df_in = quant03.load_inputs()
    assert QUANT_PER_SLIDE_CSV.exists(), f"Run 03_quantify_ps6_dab.py first: missing {QUANT_PER_SLIDE_CSV}"
    df_q = pd.read_csv(QUANT_PER_SLIDE_CSV, dtype={"slide_id": str, "sample_id": str})
    assert len(df_q) == 39

    df = df_in.merge(
        df_q[[
            "slide_id", "I0_R", "I0_G", "I0_B", "mpp_overview_um",
            "dab_od_mean", "dab_od_median", "viable_dab_mean_ge015",
            "pct_pos_od015", "hscore_std", "hem_od_mean", "res_od_abs_mean",
            "tile_dab_p90_minus_p10",
        ]],
        on="slide_id",
        how="inner",
    )
    assert len(df) == 39

    v38 = df[~df["exclude_flag"]].copy()

    # Select 12 stratified slides from the 38 verified cohort for 20x glass white-point QC
    glass_check_sids = set()
    for (_, _), g in v38.groupby(["treatment", "stain_date"]):
        g_s = g.sort_values("dab_od_median")
        picks = g_s.iloc[[0, len(g_s) // 2, -1] if len(g_s) >= 3 else list(range(len(g_s)))]
        glass_check_sids.update(picks["slide_id"].astype(str).tolist())

    # Select 6 representative verified slides for the 20x deconvolution QC montage (incl. 4435 & 4433)
    montage_targets: Dict[str, Tuple[str, int]] = {}
    for sid_pick, lbl, stratum in [
        (str(v38[v38["sample_id"] == "4435"].iloc[0]["slide_id"]), "4435 necrotic/pale stratum", 1),
        (str(v38[v38["sample_id"] == "4435"].iloc[0]["slide_id"]), "4435 viable HCC stratum", 6),
    ]:
        montage_targets[f"{sid_pick}_{stratum}"] = (lbl, stratum)
    s4433 = str(v38[v38["sample_id"] == "4433"].iloc[0]["slide_id"])
    montage_targets[f"{s4433}_4"] = ("4433 cleared/pale tumor", 4)
    for trt in ["cre", "cre+caRagC"]:
        sub = v38[(v38["treatment"] == trt) & (~v38["sample_id"].isin(["4435", "4433"]))].sort_values("dab_od_median")
        if len(sub) >= 2:
            montage_targets[f"{sub.iloc[0]['slide_id']}_4"] = (f"{trt} low-pS6", 4)
            montage_targets[f"{sub.iloc[-1]['slide_id']}_4"] = (f"{trt} high-pS6", 4)

    session = requests.Session()
    tile_rows: List[Dict[str, object]] = []
    glass_qc_rows: List[Dict[str, object]] = []
    montage_examples: List[Tuple[str, Dict[str, np.ndarray], Dict[str, float]]] = []

    t_start = time.time()
    print(f"=== 20x Full-Resolution Validation: 39 slides x {N_TILES_PER_SLIDE} interior tiles = {39 * N_TILES_PER_SLIDE} tiles ===")

    for idx, row in df.iterrows():
        sid = str(row["slide_id"])
        png_path = Path(row["resolved_png_path"])
        with Image.open(png_path) as im:
            rgb_ov = np.asarray(im.convert("RGB"), dtype=np.uint8)

        mpp_ov = float(row["mpp_overview_um"])
        l0_w = int(row["width_px"])
        l0_h = int(row["height_px"])
        i0_p95 = np.array([float(row["I0_R"]), float(row["I0_G"]), float(row["I0_B"])], dtype=np.float64)

        seg = quant03.segment_slide_overview(rgb_ov, mpp_ov)
        od_ov = quant03.rgb_to_od(rgb_ov, i0_p95)
        h_ov_raw, d_ov_raw, _ = quant03.deconvolve_od(od_ov, quant03.M_RUIFROK_INV)
        h_ov = np.maximum(h_ov_raw, 0.0)
        d_ov = np.maximum(d_ov_raw, 0.0)

        chosen_tiles, used_min_frac = select_stratified_interior_tiles(
            dab_ov=d_ov,
            hem_ov=h_ov,
            valid_tissue=seg["valid_tissue"],
            dist_um=seg["dist_um"],
            mpp_ov=mpp_ov,
            l0_w=l0_w,
            l0_h=l0_h,
            n_tiles=N_TILES_PER_SLIDE,
            erosion_um=float(quant03.PRIMARY_EROSION_UM),
            rng=rng,
        )

        if sid in glass_check_sids:
            g_xy = select_glass_tile_coords(seg["outer_glass"], l0_w, l0_h)
            if g_xy is not None:
                g_cache = TILES_CACHE_DIR / f"{row['slide_num']}_{row['sample_id']}_{sid}_glass20x.png"
                g_rgb = fetch_snapshot_png(session, sid, g_xy[0], g_xy[1], TILE_SIZE_PX, TILE_SIZE_PX, TILE_SIZE_PX, g_cache)
                g_p95 = np.percentile(g_rgb.reshape(-1, 3).astype(np.float64), 95.0, axis=0)
                glass_qc_rows.append({
                    "slide_id": sid,
                    "slide_num": row["slide_num"],
                    "sample_id": row["sample_id"],
                    "ov_I0_R": float(i0_p95[0]),
                    "ov_I0_G": float(i0_p95[1]),
                    "ov_I0_B": float(i0_p95[2]),
                    "tile20x_I0_R": float(g_p95[0]),
                    "tile20x_I0_G": float(g_p95[1]),
                    "tile20x_I0_B": float(g_p95[2]),
                    "max_abs_diff_I0": float(np.max(np.abs(g_p95 - i0_p95))),
                })

        slide_dab_20x: List[float] = []
        for t in chosen_tiles:
            s_idx = int(t["stratum_idx"])
            cache_p = TILES_CACHE_DIR / f"{row['slide_num']}_{row['sample_id']}_{sid}_t{s_idx}.png"
            rgb_20x = fetch_snapshot_png(
                session=session,
                slide_id=sid,
                x=int(t["x0_l0"]),
                y=int(t["y0_l0"]),
                w=TILE_SIZE_PX,
                h=TILE_SIZE_PX,
                max_dim=TILE_SIZE_PX,
                cache_path=cache_p,
            )
            m20, maps20 = quantify_20x_tile(rgb_20x, i0_p95, quant03)
            slide_dab_20x.append(m20["dab_mean_20x"])

            rec: Dict[str, object] = {
                "slide_id": sid,
                "slide_num": row["slide_num"],
                "sample_id": row["sample_id"],
                "treatment": row["treatment"],
                "exclude_flag": bool(row["exclude_flag"]),
                "tumor": row["tumor"],
                "stain_date": row["stain_date"],
                "tray": row["tray"],
                "tile_idx": s_idx,
                "x0_l0": int(t["x0_l0"]),
                "y0_l0": int(t["y0_l0"]),
                "tile_w_l0": TILE_SIZE_PX,
                "tile_h_l0": TILE_SIZE_PX,
                "min_valid_frac_used": used_min_frac,
                "ov_valid_frac": float(t["ov_valid_frac"]),
                "ov_patch_dab_mean": float(t["ov_patch_dab_mean"]),
                "ov_patch_dab_median": float(t["ov_patch_dab_median"]),
                "ov_patch_viable_dab_mean_ge015": float(t["ov_patch_viable_dab_mean_ge015"]),
                "ov_patch_hem_mean": float(t["ov_patch_hem_mean"]),
                "ov_patch_pct_pos_od015": float(t["ov_patch_pct_pos_od015"]),
                "ov_patch_hscore_std": float(t["ov_patch_hscore_std"]),
                "ov_slide_dab_mean": float(row["dab_od_mean"]),
                "ov_slide_dab_median": float(row["dab_od_median"]),
                "ov_slide_viable_dab_mean_ge015": float(row["viable_dab_mean_ge015"]),
                "ov_slide_pct_pos_od015": float(row["pct_pos_od015"]),
                "ov_slide_hscore_std": float(row["hscore_std"]),
            }
            rec.update(m20)
            tile_rows.append(rec)

            mkey = f"{sid}_{s_idx}"
            if mkey in montage_targets:
                lbl = f"{row['slide_num']} ({row['sample_id']}) — {montage_targets[mkey][0]}"
                m_vis = dict(m20)
                m_vis["ov_patch_dab_mean"] = float(t["ov_patch_dab_mean"])
                montage_examples.append((lbl, maps20, m_vis))

        elapsed = time.time() - t_start
        print(
            f"  [{idx+1:02d}/39] {row['slide_num']:<11s} ({row['sample_id']:>4s}): "
            f"20x mean DAB={np.mean(slide_dab_20x):.3f} vs Ov slide={row['dab_od_mean']:.3f} "
            f"(min_vfrac={used_min_frac:.2f}, elapsed={elapsed:.1f}s)"
        )

    tiles_df = pd.DataFrame(tile_rows)
    assert len(tiles_df) == 39 * N_TILES_PER_SLIDE

    per_slide_20x_rows: List[Dict[str, object]] = []
    for sid, g in tiles_df.groupby("slide_id", sort=False):
        assert len(g) == N_TILES_PER_SLIDE
        var_within = float(g["dab_var_20x"].mean())
        var_between = float(g["dab_mean_20x"].var(ddof=1))
        icc_between = var_between / (var_between + var_within) if (var_between + var_within) > 1e-12 else float("nan")
        first = g.iloc[0]
        viab_vals = g["viable_dab_mean_ge015_20x"].dropna()
        per_slide_20x_rows.append({
            "slide_id": sid,
            "slide_num": first["slide_num"],
            "sample_id": first["sample_id"],
            "treatment": first["treatment"],
            "exclude_flag": bool(first["exclude_flag"]),
            "tumor": first["tumor"],
            "stain_date": first["stain_date"],
            "tray": first["tray"],
            "n_tiles_20x": int(len(g)),
            "ov_slide_dab_mean": float(first["ov_slide_dab_mean"]),
            "ov_slide_dab_median": float(first["ov_slide_dab_median"]),
            "ov_slide_viable_dab_mean_ge015": float(first["ov_slide_viable_dab_mean_ge015"]),
            "ov_slide_pct_pos_od015": float(first["ov_slide_pct_pos_od015"]),
            "ov_slide_hscore_std": float(first["ov_slide_hscore_std"]),
            "ov_matched_patches_dab_mean": float(g["ov_patch_dab_mean"].mean()),
            "tile20x_dab_mean": float(g["dab_mean_20x"].mean()),
            "tile20x_dab_mean_sd_between": float(g["dab_mean_20x"].std(ddof=1)),
            "tile20x_dab_median_of_medians": float(g["dab_median_20x"].median()),
            "tile20x_viable_dab_mean_ge015": float(viab_vals.mean()) if len(viab_vals) > 0 else float("nan"),
            "tile20x_dab_mean_fixedI0": float(g["dab_mean_20x_fixedI0"].mean()),
            "tile20x_hem_mean": float(g["hem_mean_20x"].mean()),
            "tile20x_res_abs_mean": float(g["res_abs_mean_20x"].mean()),
            "tile20x_pct_pos_od015": float(g["pct_pos_od015_20x"].mean()),
            "tile20x_hscore_std": float(g["hscore_std_20x"].mean()),
            "tile20x_valid_frac_mean": float(g["valid_frac_20x"].mean()),
            "var_within_tile_20x": var_within,
            "var_between_tiles_20x": var_between,
            "icc_between_tile_frac": icc_between,
            "tile20x_dab_cyto_mean": float(g["dab_cyto_mean_20x"].mean()),
            "tile20x_dab_nuc_mean": float(g["dab_nuc_mean_20x"].mean()),
            "tile20x_cyto_minus_nuc_dab": float(g["cyto_minus_nuc_dab_20x"].mean()),
            "tile20x_corr_hem_dab_mean": float(g["corr_hem_dab_20x"].mean()),
        })

    per_slide_20x_df = pd.DataFrame(per_slide_20x_rows)
    assert len(per_slide_20x_df) == 39

    # Primary agreement statistics strictly on the 38 verified vv061 slides
    t38 = tiles_df[~tiles_df["exclude_flag"]]
    s38 = per_slide_20x_df[~per_slide_20x_df["exclude_flag"]]
    assert len(s38) == 38 and len(t38) == 38 * N_TILES_PER_SLIDE

    summary = {
        "n_slides_primary_verified": 38,
        "n_slides_total_cached": 39,
        "excluded_slides": ["Slide33/W34"],
        "n_tiles_per_slide": N_TILES_PER_SLIDE,
        "n_tiles_primary_verified": int(len(t38)),
        "tile_size_px": TILE_SIZE_PX,
        "patch_level_agreement_38slides": {
            "dab_mean": agreement_stats(t38["ov_patch_dab_mean"], t38["dab_mean_20x"]),
            "dab_median": agreement_stats(t38["ov_patch_dab_median"], t38["dab_median_20x"]),
            "viable_dab_mean_ge015": agreement_stats(t38["ov_patch_viable_dab_mean_ge015"], t38["viable_dab_mean_ge015_20x"]),
            "pct_pos_od015": agreement_stats(t38["ov_patch_pct_pos_od015"], t38["pct_pos_od015_20x"]),
            "hscore_std": agreement_stats(t38["ov_patch_hscore_std"], t38["hscore_std_20x"]),
        },
        "slide_level_agreement_vs_whole_overview_38slides": {
            "dab_mean": agreement_stats(s38["ov_slide_dab_mean"], s38["tile20x_dab_mean"]),
            "dab_median": agreement_stats(s38["ov_slide_dab_median"], s38["tile20x_dab_median_of_medians"]),
            "viable_dab_mean_ge015": agreement_stats(s38["ov_slide_viable_dab_mean_ge015"], s38["tile20x_viable_dab_mean_ge015"]),
            "pct_pos_od015": agreement_stats(s38["ov_slide_pct_pos_od015"], s38["tile20x_pct_pos_od015"]),
            "hscore_std": agreement_stats(s38["ov_slide_hscore_std"], s38["tile20x_hscore_std"]),
        },
        "slide_level_agreement_vs_matched_patches_38slides": {
            "dab_mean": agreement_stats(s38["ov_matched_patches_dab_mean"], s38["tile20x_dab_mean"]),
        },
        "cellular_localization_qc_38slides": {
            "mean_dab_cyto_20x": float(t38["dab_cyto_mean_20x"].mean()),
            "mean_dab_nuc_20x": float(t38["dab_nuc_mean_20x"].mean()),
            "mean_cyto_minus_nuc_20x": float(t38["cyto_minus_nuc_dab_20x"].mean()),
            "frac_tiles_cyto_gt_nuc": float(np.mean(t38["dab_cyto_mean_20x"] > t38["dab_nuc_mean_20x"])),
            "mean_corr_hem_dab_20x": float(t38["corr_hem_dab_20x"].mean()),
            "median_corr_hem_dab_20x": float(t38["corr_hem_dab_20x"].median()),
        },
        "variance_decomposition_38slides": {
            "median_var_within_tile": float(s38["var_within_tile_20x"].median()),
            "median_var_between_tiles": float(s38["var_between_tiles_20x"].median()),
            "median_icc_between_tile_frac": float(s38["icc_between_tile_frac"].median()),
            "iqr_icc_between_tile_frac": float(
                s38["icc_between_tile_frac"].quantile(0.75) - s38["icc_between_tile_frac"].quantile(0.25)
            ),
        },
        "glass_whitepoint_20x_vs_overview": {
            "n_slides_checked": int(len(glass_qc_rows)),
            "max_abs_diff_RGB": float(max(r["max_abs_diff_I0"] for r in glass_qc_rows)) if glass_qc_rows else float("nan"),
            "mean_abs_diff_RGB": float(np.mean([r["max_abs_diff_I0"] for r in glass_qc_rows])) if glass_qc_rows else float("nan"),
            "records": glass_qc_rows,
        },
    }

    OUT_TILES_CSV.parent.mkdir(parents=True, exist_ok=True)
    tiles_df.to_csv(OUT_TILES_CSV, index=False)
    per_slide_20x_df.to_csv(OUT_PER_SLIDE_20X_CSV, index=False)
    with open(OUT_SUMMARY_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    if montage_examples:
        render_20x_deconv_montage(montage_examples, OUT_MONTAGE_PNG)
        print(f"[saved] {OUT_MONTAGE_PNG} ({len(montage_examples)} 20x tiles)")

    print(f"[saved] {OUT_TILES_CSV} ({len(tiles_df)} rows)")
    print(f"[saved] {OUT_PER_SLIDE_20X_CSV} ({len(per_slide_20x_df)} rows)")
    print(f"[saved] {OUT_SUMMARY_JSON}")

    print("\n=== 20x VALIDATION SUMMARY (38 Verified vv061 Slides) ===")
    for k, v in summary["slide_level_agreement_vs_whole_overview_38slides"].items():
        print(
            f"  Slide-level {k:<22s}: Spearman rho={v['spearman_rho']:.4f}, "
            f"Pearson r={v['pearson_r']:.4f}, BA bias={v['bland_altman_bias_20x_minus_ov']:+.4f} "
            f"[{v['bland_altman_loa_low']:+.4f}, {v['bland_altman_loa_high']:+.4f}]"
        )
    pl = summary["patch_level_agreement_38slides"]["dab_mean"]
    print(
        f"  Patch-level dab_mean              : Spearman rho={pl['spearman_rho']:.4f}, "
        f"Pearson r={pl['pearson_r']:.4f}, BA bias={pl['bland_altman_bias_20x_minus_ov']:+.4f} "
        f"[{pl['bland_altman_loa_low']:+.4f}, {pl['bland_altman_loa_high']:+.4f}]"
    )
    cl = summary["cellular_localization_qc_38slides"]
    print(
        f"  Cellular QC (20x)                 : Cyto DAB={cl['mean_dab_cyto_20x']:.3f} vs Nuc DAB={cl['mean_dab_nuc_20x']:.3f} "
        f"(Cyto>Nuc in {100*cl['frac_tiles_cyto_gt_nuc']:.1f}% tiles; mean r(H,D)={cl['mean_corr_hem_dab_20x']:+.3f})"
    )


if __name__ == "__main__":
    main()
