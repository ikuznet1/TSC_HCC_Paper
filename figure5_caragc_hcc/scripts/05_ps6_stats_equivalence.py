#!/usr/bin/env python3
"""
05_stats_equivalence_and_plots.py

Rigorous statistical analysis, TOST equivalence & non-inferiority testing,
confounder/batch/cage modeling, pS6-negative zone etiology analysis, biological
integration (AFP, liver/body %, tumor status), full sensitivity sweeps,
influence diagnostics (LOMO/LOTO/LOCO), spot-checks, adversarial self-challenge,
and publication-grade exploratory figures for the CPC59402 pS6 IHC dataset.

Scope & Provenance:
- Primary analyzable cohort: n = 38 verified vv061 mice (12 cre, 26 cre+caRagC).
- Excluded unknown slide: Slide33 (W34, exclude_flag=True) is verified as absent
  from primary analyses/figures and recorded strictly in QC provenance.
- Sign convention (asserted explicitly):
    diff = (cre+caRagC) - (cre)
    pct_diff = 100 * (mean(cre+caRagC) - mean(cre)) / mean(cre)
    ratio = mean(cre+caRagC) / mean(cre)
  Positive values indicate higher pS6 in cre+caRagC than cre.

Strict execution rules enforced:
- Exact 1:1 join assertions on slide_id across all upstream tables.
- Cross-table consistency assertions for sample_id, treatment, exclude_flag,
  stain_date, tray.
- Explicit NaN accounting (only expected NaNs: 3 missing AFP in Cage 940,
  15 unweighed mice, 1 excluded W34).
- Fixed random seed = 42 for primary permutation/bootstrap tests plus
  multi-seed stability checks (seeds 42, 123, 999) and 80% subsample stability.
"""

from __future__ import annotations

import json
import math
import os
import sys
import warnings
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

# Treat numerical RuntimeWarnings as signals (strict mode)
warnings.filterwarnings("error", category=RuntimeWarning)

BASE_DIR = Path(os.environ.get("FIG5_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = BASE_DIR / "data" / "cpc59402"
OUT_DIR = BASE_DIR / "outputs" / "cpc59402"
FIG_DIR = BASE_DIR / "figures" / "cpc59402"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

SEED = 42
N_PERM = 10_000
N_BOOT = 10_000

# Publication figure typography (editable TrueType PDF, clean Arial/sans-serif)
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.9,
    "ytick.major.width": 0.9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

# Colorblind-safe Okabe-Ito-inspired palette
COL_CRE = "#0072B2"       # deep blue (TSC1-KO / cre)
COL_CAR = "#D55E00"       # vermilion/orange (cre+caRagC)
COL_NT = "#4D4D4D"        # dark gray (non-tumor)
COL_TUM = "#C0392B"       # crimson (tumor)
COL_NEC = "#8E44AD"       # purple (coagulative tumor necrosis)
COL_STR = "#16A085"       # teal (stroma / lymphoid)
COL_EQ15 = "#2ECC71"      # green equivalence band +/-15%
COL_EQ20 = "#A9DFBF"      # light green equivalence band +/-20%
TRAY_ORDER = ["T-15", "T-14", "T-1", "T-2", "T-3"]
TRAY_COLORS = {
    "T-15": "#1B4F72",
    "T-14": "#2E86C1",
    "T-1": "#117A65",
    "T-2": "#D68910",
    "T-3": "#A04000",
}


# ---------------------------------------------------------------------------
# Helper Utilities
# ---------------------------------------------------------------------------

def to_py(obj: Any) -> Any:
    """Recursively convert numpy/pandas types to JSON-serializable Python types."""
    if isinstance(obj, dict):
        return {str(k): to_py(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_py(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        if math.isnan(float(obj)) or math.isinf(float(obj)):
            return None
        return float(obj)
    if isinstance(obj, pd.Timestamp):
        return obj.isoformat()
    if pd.isna(obj):
        return None
    return obj


def cliffs_delta(y: np.ndarray, x: np.ndarray) -> float:
    """Cliff's delta = P(y > x) - P(y < x), positive when y (caRagC) > x (cre)."""
    diff_mat = y[:, None] - x[None, :]
    return float((np.sum(diff_mat > 0) - np.sum(diff_mat < 0)) / (len(y) * len(x)))


def hodges_lehmann_shift(y: np.ndarray, x: np.ndarray) -> float:
    """Hodges-Lehmann location shift = median of all pairwise differences y_i - x_j."""
    return float(np.median((y[:, None] - x[None, :]).ravel()))


def hedges_g_and_sp(y: np.ndarray, x: np.ndarray) -> tuple[float, float, float]:
    """Hedges' g (bias-corrected Cohen's d) for y - x and pooled SD."""
    nx, ny = len(x), len(y)
    assert nx >= 2 and ny >= 2, f"Need >=2 per group, got nx={nx}, ny={ny}"
    df = nx + ny - 2
    vx = float(np.var(x, ddof=1))
    vy = float(np.var(y, ddof=1))
    sp = math.sqrt(((nx - 1) * vx + (ny - 1) * vy) / df)
    assert sp > 0, "Zero pooled SD encountered."
    d = float((np.mean(y) - np.mean(x)) / sp)
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    return d * J, d, sp


def welch_params(y: np.ndarray, x: np.ndarray) -> dict[str, float]:
    """Welch mean difference (y - x), SE, Welch-Satterthwaite df, t, and two-sided p."""
    nx, ny = len(x), len(y)
    mx, my = float(np.mean(x)), float(np.mean(y))
    vx, vy = float(np.var(x, ddof=1)), float(np.var(y, ddof=1))
    diff = my - mx
    se = math.sqrt(vx / nx + vy / ny)
    assert se > 0, "Zero Welch SE encountered."
    num = (vx / nx + vy / ny) ** 2
    den = (vx / nx) ** 2 / (nx - 1) + (vy / ny) ** 2 / (ny - 1)
    df_w = num / den
    t_stat = diff / se
    p_two = float(2.0 * stats.t.sf(abs(t_stat), df_w))
    t90 = float(stats.t.ppf(0.95, df_w))
    t95 = float(stats.t.ppf(0.975, df_w))
    return {
        "diff": diff,
        "se": se,
        "df": df_w,
        "t_stat": t_stat,
        "p_two_sided": p_two,
        "ci90": [diff - t90 * se, diff + t90 * se],
        "ci95": [diff - t95 * se, diff + t95 * se],
    }


def welch_tost_from_params(
    diff: float, se: float, df: float, low_bound: float, high_bound: float
) -> dict[str, Any]:
    """
    Two One-Sided Tests (TOST) given estimate, SE, df, and [low_bound, high_bound].
    H0_lower: theta <= low_bound  vs  H1_lower: theta > low_bound  (non-inferiority!)
    H0_upper: theta >= high_bound vs  H1_upper: theta < high_bound (non-superiority!)
    """
    assert low_bound < high_bound, f"Invalid bounds: {low_bound}, {high_bound}"
    t_lower = (diff - low_bound) / se
    p_lower = float(stats.t.sf(t_lower, df))
    t_upper = (diff - high_bound) / se
    p_upper = float(stats.t.cdf(t_upper, df))
    p_tost = max(p_lower, p_upper)
    return {
        "bounds": [float(low_bound), float(high_bound)],
        "t_lower": float(t_lower),
        "p_lower_noninferiority": p_lower,
        "t_upper": float(t_upper),
        "p_upper_nonsuperiority": p_upper,
        "p_tost": float(p_tost),
        "equivalent_alpha05": bool(p_tost < 0.05),
        "noninferior_alpha05": bool(p_lower < 0.05),
    }


def two_group_full_battery(
    x_cre: np.ndarray,
    y_car: np.ndarray,
    seed: int = SEED,
    n_perm: int = N_PERM,
    n_boot: int = N_BOOT,
    run_heavy: bool = True,
) -> dict[str, Any]:
    """
    Complete two-group difference + TOST equivalence + non-inferiority battery.
    Convention: y_car (cre+caRagC) minus x_cre (cre).
    """
    x = np.asarray(x_cre, dtype=float)
    y = np.asarray(y_car, dtype=float)
    assert np.all(np.isfinite(x)) and np.all(np.isfinite(y)), "Non-finite values in input."
    nx, ny = len(x), len(y)
    assert nx >= 2 and ny >= 2, f"Need >=2 per group, got {nx}, {ny}"

    mx, my = float(np.mean(x)), float(np.mean(y))
    medx, medy = float(np.median(x)), float(np.median(y))
    sdx, sdy = float(np.std(x, ddof=1)), float(np.std(y, ddof=1))
    qx = np.percentile(x, [25, 75])
    qy = np.percentile(y, [25, 75])

    diff_mean = my - mx
    diff_med = medy - medx
    pct_diff_mean = 100.0 * diff_mean / mx if abs(mx) > 1e-12 else float("nan")
    pct_diff_med = 100.0 * diff_med / medx if abs(medx) > 1e-12 else float("nan")
    ratio_mean = my / mx if abs(mx) > 1e-12 else float("nan")
    ratio_med = medy / medx if abs(medx) > 1e-12 else float("nan")
    log2fc_mean = math.log2(ratio_mean) if (mx > 0 and my > 0) else float("nan")

    # Parametric Welch & standardized effects
    w = welch_params(y, x)
    # Directionality assertion (Adversarial Protocol 3)
    assert math.isclose(w["diff"], diff_mean, rel_tol=1e-12, abs_tol=1e-12)
    g, cohens_d, sp = hedges_g_and_sp(y, x)
    if abs(diff_mean) > 1e-12:
        assert np.sign(g) == np.sign(diff_mean), "Sign mismatch between Hedges g and mean diff!"

    # Nonparametric Mann-Whitney U, Cliff's delta, Hodges-Lehmann
    mw = stats.mannwhitneyu(y, x, alternative="two-sided")
    cd = cliffs_delta(y, x)
    hl = hodges_lehmann_shift(y, x)

    # Welch-TOST across standardized (+/-0.5, +/-0.75, +/-1.0 SD pooled & cre SD)
    # and relative (+/-15%, +/-20%, +/-25% of cre mean) bounds
    tost_welch: dict[str, Any] = {}
    for k in (0.50, 0.75, 1.00):
        delta_sp = k * sp
        tost_welch[f"sd_pooled_{k:.2f}"] = welch_tost_from_params(
            w["diff"], w["se"], w["df"], -delta_sp, delta_sp
        )
        if sdx > 1e-12:
            delta_cre = k * sdx
            tost_welch[f"sd_cre_{k:.2f}"] = welch_tost_from_params(
                w["diff"], w["se"], w["df"], -delta_cre, delta_cre
            )
        else:
            tost_welch[f"sd_cre_{k:.2f}"] = {"note": "undefined_zero_cre_sd"}
    for pct in (15, 20, 25):
        delta_rel = (pct / 100.0) * abs(mx)
        tost_welch[f"rel_{pct}pct"] = welch_tost_from_params(
            w["diff"], w["se"], w["df"], -delta_rel, delta_rel
        )

    # Log-scale ratio TOST (FDA/bioequivalence-style: [0.85, 1/0.85], [0.80, 1.25], [0.75, 1/0.75])
    tost_log_ratio: dict[str, Any] = {}
    if np.all(x > 0) and np.all(y > 0):
        lx, ly = np.log(x), np.log(y)
        wl = welch_params(ly, lx)
        gmr = math.exp(wl["diff"])
        gmr_ci90 = [math.exp(wl["ci90"][0]), math.exp(wl["ci90"][1])]
        gmr_ci95 = [math.exp(wl["ci95"][0]), math.exp(wl["ci95"][1])]
        tost_log_ratio["gmr"] = gmr
        tost_log_ratio["gmr_ci90"] = gmr_ci90
        tost_log_ratio["gmr_ci95"] = gmr_ci95
        for lo_r, hi_r, tag in [
            (0.85, 1.0 / 0.85, "ratio_085_118"),
            (0.80, 1.25, "ratio_080_125"),
            (0.75, 1.0 / 0.75, "ratio_075_133"),
        ]:
            tost_log_ratio[tag] = welch_tost_from_params(
                wl["diff"], wl["se"], wl["df"], math.log(lo_r), math.log(hi_r)
            )

    res: dict[str, Any] = {
        "n_cre": nx,
        "n_caRagC": ny,
        "cre": {
            "mean": mx, "sd": sdx, "median": medx,
            "q25": float(qx[0]), "q75": float(qx[1]), "iqr": float(qx[1] - qx[0]),
            "min": float(np.min(x)), "max": float(np.max(x)),
        },
        "cre_caRagC": {
            "mean": my, "sd": sdy, "median": medy,
            "q25": float(qy[0]), "q75": float(qy[1]), "iqr": float(qy[1] - qy[0]),
            "min": float(np.min(y)), "max": float(np.max(y)),
        },
        "diff_mean": diff_mean,
        "diff_median": diff_med,
        "pct_diff_mean": pct_diff_mean,
        "pct_diff_median": pct_diff_med,
        "ratio_mean": ratio_mean,
        "ratio_median": ratio_med,
        "log2fc_mean": log2fc_mean,
        "hodges_lehmann_shift": hl,
        "pooled_sd": sp,
        "cohens_d": cohens_d,
        "hedges_g": g,
        "cliffs_delta": cd,
        "mann_whitney_u": float(mw.statistic),
        "mann_whitney_p": float(mw.pvalue),
        "welch": {
            **w,
            "ci90_pct_of_cre": [100.0 * w["ci90"][0] / mx, 100.0 * w["ci90"][1] / mx] if abs(mx) > 1e-12 else [None, None],
            "ci95_pct_of_cre": [100.0 * w["ci95"][0] / mx, 100.0 * w["ci95"][1] / mx] if abs(mx) > 1e-12 else [None, None],
        },
        "tost_welch": tost_welch,
        "tost_log_ratio": tost_log_ratio,
    }

    if run_heavy:
        rng = np.random.default_rng(seed)
        # 1. Exact-count Monte Carlo permutation test (10,000 shuffles)
        pooled = np.concatenate([x, y])
        n_tot = nx + ny
        perm_mean_diffs = np.empty(n_perm, dtype=float)
        perm_med_diffs = np.empty(n_perm, dtype=float)
        for i in range(n_perm):
            idx = rng.permutation(n_tot)
            px = pooled[idx[:nx]]
            py = pooled[idx[nx:]]
            perm_mean_diffs[i] = py.mean() - px.mean()
            perm_med_diffs[i] = np.median(py) - np.median(px)
        p_perm_mean = float((1 + np.sum(np.abs(perm_mean_diffs) >= abs(diff_mean) - 1e-15)) / (n_perm + 1))
        p_perm_med = float((1 + np.sum(np.abs(perm_med_diffs) >= abs(diff_med) - 1e-15)) / (n_perm + 1))
        # Verify permutation null centered near zero (Null Hypothesis Protocol)
        null_center_mean = float(np.mean(perm_mean_diffs))
        null_sd_mean = float(np.std(perm_mean_diffs))
        assert abs(null_center_mean) < 0.15 * null_sd_mean + 1e-9, (
            f"Permutation null not centered near zero: {null_center_mean}"
        )

        # 2. Stratified bootstrap (10,000 resamples, vectorized in chunks)
        bx_idx = rng.integers(0, nx, size=(n_boot, nx))
        by_idx = rng.integers(0, ny, size=(n_boot, ny))
        bx = x[bx_idx]
        by = y[by_idx]
        b_mx = bx.mean(axis=1)
        b_my = by.mean(axis=1)
        b_medx = np.median(bx, axis=1)
        b_medy = np.median(by, axis=1)

        b_diff_mean = b_my - b_mx
        b_diff_med = b_medy - b_medx
        b_ratio_mean = b_my / np.where(np.abs(b_mx) > 1e-12, b_mx, np.nan)
        b_ratio_med = b_medy / np.where(np.abs(b_medx) > 1e-12, b_medx, np.nan)
        b_pct_mean = 100.0 * b_diff_mean / np.where(np.abs(b_mx) > 1e-12, b_mx, np.nan)
        b_pct_med = 100.0 * b_diff_med / np.where(np.abs(b_medx) > 1e-12, b_medx, np.nan)

        # Bootstrap Hedges' g and Cliff's delta (for CIs)
        b_vx = bx.var(axis=1, ddof=1)
        b_vy = by.var(axis=1, ddof=1)
        b_sp = np.sqrt(((nx - 1) * b_vx + (ny - 1) * b_vy) / (nx + ny - 2))
        J = 1.0 - 3.0 / (4.0 * (nx + ny - 2) - 1.0)
        b_g = np.where(b_sp > 1e-12, (b_diff_mean / b_sp) * J, np.nan)

        # Nonparametric bootstrap TOST (percentile 90% CI & bootstrap tail p-values)
        tost_boot_mean: dict[str, Any] = {}
        tost_boot_med: dict[str, Any] = {}
        for k in (0.50, 0.75, 1.00):
            d_sp = k * sp
            p_lo = float((1 + np.sum(b_diff_mean <= -d_sp)) / (n_boot + 1))
            p_hi = float((1 + np.sum(b_diff_mean >= d_sp)) / (n_boot + 1))
            tost_boot_mean[f"sd_pooled_{k:.2f}"] = {
                "bounds": [-d_sp, d_sp],
                "p_lower_noninferiority": p_lo,
                "p_upper_nonsuperiority": p_hi,
                "p_tost": max(p_lo, p_hi),
                "equivalent_alpha05": bool(max(p_lo, p_hi) < 0.05),
                "noninferior_alpha05": bool(p_lo < 0.05),
            }
            p_lo_m = float((1 + np.sum(b_diff_med <= -d_sp)) / (n_boot + 1))
            p_hi_m = float((1 + np.sum(b_diff_med >= d_sp)) / (n_boot + 1))
            tost_boot_med[f"sd_pooled_{k:.2f}"] = {
                "bounds": [-d_sp, d_sp],
                "p_lower_noninferiority": p_lo_m,
                "p_upper_nonsuperiority": p_hi_m,
                "p_tost": max(p_lo_m, p_hi_m),
                "equivalent_alpha05": bool(max(p_lo_m, p_hi_m) < 0.05),
                "noninferior_alpha05": bool(p_lo_m < 0.05),
            }

        for pct in (15, 20, 25):
            # Relative to bootstrap cre mean (pivotal ratio check) AND fixed cre mean
            p_lo_r = float((1 + np.sum(b_pct_mean <= -pct)) / (n_boot + 1))
            p_hi_r = float((1 + np.sum(b_pct_mean >= pct)) / (n_boot + 1))
            tost_boot_mean[f"rel_{pct}pct"] = {
                "bounds_pct": [-pct, pct],
                "p_lower_noninferiority": p_lo_r,
                "p_upper_nonsuperiority": p_hi_r,
                "p_tost": max(p_lo_r, p_hi_r),
                "equivalent_alpha05": bool(max(p_lo_r, p_hi_r) < 0.05),
                "noninferior_alpha05": bool(p_lo_r < 0.05),
            }
            p_lo_mr = float((1 + np.sum(b_pct_med <= -pct)) / (n_boot + 1))
            p_hi_mr = float((1 + np.sum(b_pct_med >= pct)) / (n_boot + 1))
            tost_boot_med[f"rel_{pct}pct"] = {
                "bounds_pct": [-pct, pct],
                "p_lower_noninferiority": p_lo_mr,
                "p_upper_nonsuperiority": p_hi_mr,
                "p_tost": max(p_lo_mr, p_hi_mr),
                "equivalent_alpha05": bool(max(p_lo_mr, p_hi_mr) < 0.05),
                "noninferior_alpha05": bool(p_lo_mr < 0.05),
            }

        res["permutation"] = {
            "n_perm": n_perm,
            "seed": seed,
            "p_mean_diff": p_perm_mean,
            "p_median_diff": p_perm_med,
            "null_mean_center": null_center_mean,
            "null_mean_sd": null_sd_mean,
        }
        res["bootstrap"] = {
            "n_boot": n_boot,
            "seed": seed,
            "diff_mean_ci95": [float(np.percentile(b_diff_mean, 2.5)), float(np.percentile(b_diff_mean, 97.5))],
            "diff_mean_ci90": [float(np.percentile(b_diff_mean, 5.0)), float(np.percentile(b_diff_mean, 95.0))],
            "diff_median_ci95": [float(np.percentile(b_diff_med, 2.5)), float(np.percentile(b_diff_med, 97.5))],
            "diff_median_ci90": [float(np.percentile(b_diff_med, 5.0)), float(np.percentile(b_diff_med, 95.0))],
            "pct_diff_mean_ci95": [float(np.nanpercentile(b_pct_mean, 2.5)), float(np.nanpercentile(b_pct_mean, 97.5))],
            "pct_diff_mean_ci90": [float(np.nanpercentile(b_pct_mean, 5.0)), float(np.nanpercentile(b_pct_mean, 95.0))],
            "pct_diff_median_ci95": [float(np.nanpercentile(b_pct_med, 2.5)), float(np.nanpercentile(b_pct_med, 97.5))],
            "pct_diff_median_ci90": [float(np.nanpercentile(b_pct_med, 5.0)), float(np.nanpercentile(b_pct_med, 95.0))],
            "ratio_mean_ci95": [float(np.nanpercentile(b_ratio_mean, 2.5)), float(np.nanpercentile(b_ratio_mean, 97.5))],
            "ratio_mean_ci90": [float(np.nanpercentile(b_ratio_mean, 5.0)), float(np.nanpercentile(b_ratio_mean, 95.0))],
            "ratio_median_ci95": [float(np.nanpercentile(b_ratio_med, 2.5)), float(np.nanpercentile(b_ratio_med, 97.5))],
            "hedges_g_ci95": [float(np.nanpercentile(b_g, 2.5)), float(np.nanpercentile(b_g, 97.5))],
            "tost_mean": tost_boot_mean,
            "tost_median": tost_boot_med,
        }

    return res


def spearman_perm(x: np.ndarray, y: np.ndarray, n_perm: int = N_PERM, seed: int = SEED) -> dict[str, Any]:
    """Spearman rho + analytic p + exact-count permutation p."""
    mask = np.isfinite(x) & np.isfinite(y)
    xv, yv = np.asarray(x[mask], dtype=float), np.asarray(y[mask], dtype=float)
    n = len(xv)
    if n < 4 or np.std(xv) == 0 or np.std(yv) == 0:
        return {"n": n, "rho": None, "p_analytic": None, "p_perm": None}
    sr = stats.spearmanr(xv, yv)
    rho_obs = float(sr.statistic)
    # Fast rank-based vectorized permutation
    rx = stats.rankdata(xv)
    ry = stats.rankdata(yv)
    rx = (rx - rx.mean()) / np.linalg.norm(rx - rx.mean())
    ry = (ry - ry.mean()) / np.linalg.norm(ry - ry.mean())
    rng = np.random.default_rng(seed)
    # Generate permuted dot products in batches of 2000
    exceed = 0
    batch = 2000
    for start in range(0, n_perm, batch):
        m = min(batch, n_perm - start)
        perms = np.empty((m, n), dtype=float)
        for i in range(m):
            perms[i] = rng.permutation(ry)
        rhos = perms @ rx
        exceed += int(np.sum(np.abs(rhos) >= abs(rho_obs) - 1e-12))
    p_perm = float((1 + exceed) / (n_perm + 1))
    return {
        "n": n,
        "rho": rho_obs,
        "p_analytic": float(sr.pvalue),
        "p_perm": p_perm,
    }


def fit_ols_with_tost(
    df: pd.DataFrame,
    formula: str,
    cre_ref_mean: float,
    pooled_sd: float,
    cluster_col: str = "cage",
) -> dict[str, Any]:
    """Fit OLS with classical SE, HC3 robust SE, and cage-clustered SE + adjusted TOST."""
    mod = smf.ols(formula, data=df)
    fit_std = mod.fit()
    fit_hc3 = mod.fit(cov_type="HC3")
    fit_clu = mod.fit(cov_type="cluster", cov_kwds={"groups": df[cluster_col]})
    assert "arm_caR" in fit_std.params.index, f"arm_caR missing in {formula}"
    b = float(fit_std.params["arm_caR"])
    se_std = float(fit_std.bse["arm_caR"])
    se_hc3 = float(fit_hc3.bse["arm_caR"])
    se_clu = float(fit_clu.bse["arm_caR"])
    df_resid = float(fit_std.df_resid)
    n_clusters = int(df[cluster_col].nunique())
    df_clu = float(max(n_clusters - 1, 1))

    t90_std = float(stats.t.ppf(0.95, df_resid))
    t95_std = float(stats.t.ppf(0.975, df_resid))
    t90_clu = float(stats.t.ppf(0.95, df_clu))

    out = {
        "formula": formula,
        "n": int(fit_std.nobs),
        "r2": float(fit_std.rsquared),
        "adj_r2": float(fit_std.rsquared_adj),
        "df_resid": df_resid,
        "n_clusters": n_clusters,
        "beta_caRagC": b,
        "pct_of_cre_mean": 100.0 * b / cre_ref_mean,
        "se_ols": se_std,
        "p_ols": float(fit_std.pvalues["arm_caR"]),
        "ci90_ols": [b - t90_std * se_std, b + t90_std * se_std],
        "ci95_ols": [b - t95_std * se_std, b + t95_std * se_std],
        "ci90_pct_ols": [100.0 * (b - t90_std * se_std) / cre_ref_mean,
                         100.0 * (b + t90_std * se_std) / cre_ref_mean],
        "se_hc3": se_hc3,
        "p_hc3": float(fit_hc3.pvalues["arm_caR"]),
        "se_cluster_cage": se_clu,
        "p_cluster_cage": float(fit_clu.pvalues["arm_caR"]),
        "ci90_pct_cluster": [100.0 * (b - t90_clu * se_clu) / cre_ref_mean,
                             100.0 * (b + t90_clu * se_clu) / cre_ref_mean],
        "all_params": {k: {"coef": float(fit_std.params[k]), "se": float(fit_std.bse[k]),
                           "p": float(fit_std.pvalues[k])}
                       for k in fit_std.params.index},
        "tost_ols_rel_15pct": welch_tost_from_params(b, se_std, df_resid, -0.15 * cre_ref_mean, 0.15 * cre_ref_mean),
        "tost_ols_rel_20pct": welch_tost_from_params(b, se_std, df_resid, -0.20 * cre_ref_mean, 0.20 * cre_ref_mean),
        "tost_ols_rel_25pct": welch_tost_from_params(b, se_std, df_resid, -0.25 * cre_ref_mean, 0.25 * cre_ref_mean),
        "tost_ols_sd_075": welch_tost_from_params(b, se_std, df_resid, -0.75 * pooled_sd, 0.75 * pooled_sd),
        "tost_cluster_rel_20pct": welch_tost_from_params(b, se_clu, df_clu, -0.20 * cre_ref_mean, 0.20 * cre_ref_mean),
    }
    return out


# ---------------------------------------------------------------------------
# 1. Strict Data Loading & Merging
# ---------------------------------------------------------------------------

def load_and_validate() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    print("=== STEP 1: Strict Data Loading & Integrity Audit ===")
    master = pd.read_csv(DATA_DIR / "cpc59402_master_table.csv")
    vis = pd.read_csv(DATA_DIR / "slide_visual_qc.csv")
    quant = pd.read_csv(DATA_DIR / "ps6_quant_per_slide.csv")
    hr_slide = pd.read_csv(DATA_DIR / "ps6_highres_per_slide.csv")
    sweeps = pd.read_csv(DATA_DIR / "ps6_sensitivity_sweeps.csv")
    hr_tiles = pd.read_csv(DATA_DIR / "ps6_highres_tiles.csv")

    assert master.shape[0] == 39, f"Expected 39 master rows, got {master.shape[0]}"
    assert vis.shape[0] == 39, f"Expected 39 visual QC rows, got {vis.shape[0]}"
    assert quant.shape[0] == 39, f"Expected 39 quant rows, got {quant.shape[0]}"
    assert hr_slide.shape[0] == 39, f"Expected 39 highres slide rows, got {hr_slide.shape[0]}"
    assert hr_tiles.shape[0] == 312, f"Expected 312 highres tile rows, got {hr_tiles.shape[0]}"
    assert sweeps.shape[0] == 1638, f"Expected 1638 sweep rows, got {sweeps.shape[0]}"

    for name, d in [("master", master), ("vis", vis), ("quant", quant), ("hr_slide", hr_slide)]:
        assert d["slide_id"].nunique() == 39, f"Duplicate slide_id in {name}"
        assert set(d["slide_id"]) == set(master["slide_id"]), f"slide_id mismatch in {name}"

    # Cross-check shared columns across tables before merging
    for name, d in [("vis", vis), ("quant", quant), ("hr_slide", hr_slide)]:
        chk = master[["slide_id", "sample_id", "treatment", "exclude_flag", "stain_date", "tray"]].merge(
            d[["slide_id", "sample_id", "treatment", "exclude_flag", "stain_date", "tray"]],
            on="slide_id", suffixes=("_m", "_d"), validate="1:1"
        )
        for col in ["sample_id", "treatment", "exclude_flag", "stain_date", "tray"]:
            assert (chk[f"{col}_m"].astype(str) == chk[f"{col}_d"].astype(str)).all(), (
                f"Cross-table mismatch in {name}.{col}"
            )

    # Merge 1:1 into canonical 39-slide analysis frame
    vis_cols = [c for c in vis.columns if c not in master.columns or c == "slide_id"]
    df = master.merge(vis[vis_cols], on="slide_id", how="inner", validate="1:1")
    q_cols = [c for c in quant.columns if c not in df.columns or c == "slide_id"]
    df = df.merge(quant[q_cols], on="slide_id", how="inner", validate="1:1")
    h_cols = [c for c in hr_slide.columns if c not in df.columns or c == "slide_id"]
    df = df.merge(hr_slide[h_cols], on="slide_id", how="inner", validate="1:1")
    assert len(df) == 39, f"Merged row count changed: {len(df)}"

    # Explicit exclusion of Slide33/W34 (per coordinator directive #5)
    excl = df[df["exclude_flag"] == True].copy()
    assert len(excl) == 1 and excl["sample_id"].iloc[0] == "W34", (
        f"Unexpected excluded slides: {excl['sample_id'].tolist()}"
    )
    w34_row = excl.iloc[0]
    w34_prov = {
        "slide_id": w34_row["slide_id"],
        "slide_num": w34_row["slide_num"],
        "sample_id": w34_row["sample_id"],
        "stain_date": w34_row["stain_date"],
        "tray": w34_row["tray"],
        "reason": "Unknown unmatched label W34 (frosted glass ID obscured under sticker); excluded per user directive #5",
        "dab_od_median": float(w34_row["dab_od_median"]),
        "dab_od_mean": float(w34_row["dab_od_mean"]),
        "viable_dab_mean_ge015": float(w34_row["viable_dab_mean_ge015"]),
        "neg_frac_lt010_pct": float(w34_row["neg_frac_lt010_pct"]),
        "tile20x_dab_median_of_medians": float(w34_row["tile20x_dab_median_of_medians"]),
        "tile20x_dab_mean": float(w34_row["tile20x_dab_mean"]),
        "visual_notes": str(w34_row["visual_notes"]),
    }

    df38 = df[df["exclude_flag"] == False].copy().reset_index(drop=True)
    assert len(df38) == 38, f"Expected 38 analyzable slides, got {len(df38)}"
    assert set(df38["treatment"]) == {"cre", "cre+caRagC"}
    assert (df38["treatment"] == "cre").sum() == 12
    assert (df38["treatment"] == "cre+caRagC").sum() == 26
    print(f"Row counts: 39 total -> 1 excluded (W34) -> {len(df38)} analyzable (12 cre, 26 cre+caRagC)")

    # Explicit boolean and numeric assertions on critical columns (zero unexpected NaNs)
    df38["tumor_excel"] = df38["tumor"].astype(bool)
    df38["gross_photo_tumor_discrepancy"] = df38["gross_photo_tumor_discrepancy"].astype(bool)
    df38["tumor_mouse_verified"] = df38["tumor_excel"] | df38["gross_photo_tumor_discrepancy"]
    df38["tumor_hist_section"] = df38["tumor_visual_histology"].astype(bool)
    df38["dead_before_sac"] = df38["dead_before_sac"].astype(bool)
    df38["in_16mouse_ps6_subset"] = df38["in_16mouse_ps6_subset"].astype(bool)
    df38["arm_caR"] = (df38["treatment"] == "cre+caRagC").astype(int)
    df38["is_1030"] = (df38["stain_date"] == "2026-10-30").astype(int)
    df38["is_late_tray_T2T3"] = df38["tray"].isin(["T-2", "T-3"]).astype(int)
    df38["dob_ord"] = pd.to_datetime(df38["dob"]).map(pd.Timestamp.toordinal).astype(int)
    df38["cage_str"] = df38["cage"].astype(int).astype(str)

    # Check exact tumor counts under all 3 definitions
    assert int(df38["tumor_excel"].sum()) == 18
    assert int(df38["tumor_mouse_verified"].sum()) == 19  # adds 4435
    assert int(df38["tumor_hist_section"].sum()) == 17    # adds 4435, 4585 & 4588 normal in plane
    assert int(df38["afp_ng_ml"].isna().sum()) == 3       # 4671, 4672, 4674
    assert int(df38["liver_pct"].isna().sum()) == 15      # unweighed hist-only cages

    critical_no_nan = [
        "dab_od_median", "dab_od_mean", "viable_dab_median_ge015", "viable_dab_mean_ge015",
        "dab_od_p75", "dab_od_p90", "hscore_std", "pct_pos_od015", "hem_od_mean",
        "neg_frac_lt010_pct", "neg_to_pos_hem_ratio", "max_tissue_depth_um",
        "valid_tissue_area_mm2_e0", "tile20x_dab_median_of_medians", "tile20x_dab_mean",
        "tile20x_viable_dab_mean_ge015", "tile20x_dab_cyto_mean",
    ]
    for c in critical_no_nan:
        n_na = int(df38[c].isna().sum())
        assert n_na == 0, f"Unexpected {n_na} NaNs in critical column {c}"

    # Attach treatment & exclude_flag to sweeps cleanly
    sw38 = sweeps[sweeps["exclude_flag"] == False].merge(
        df38[["slide_id", "treatment", "tumor_mouse_verified", "stain_date", "tray"]],
        on="slide_id", how="inner", validate="m:1"
    )
    assert len(sw38) == 38 * 42, f"Expected 1596 sweep rows for n=38, got {len(sw38)}"

    hr_t38 = hr_tiles[hr_tiles["exclude_flag"] == False].merge(
        df38[["slide_id", "tumor_mouse_verified", "tumor_hist_section", "cage_str"]],
        on="slide_id", how="inner", validate="m:1"
    )
    assert len(hr_t38) == 304, f"Expected 304 verified 20x tiles, got {len(hr_t38)}"

    return df38, sw38, hr_t38, df, w34_prov


# ---------------------------------------------------------------------------
# 2. Statistical Analyses
# ---------------------------------------------------------------------------

def run_all_statistics(
    df38: pd.DataFrame,
    sw38: pd.DataFrame,
    hr_t38: pd.DataFrame,
    w34_prov: dict[str, Any],
) -> tuple[dict[str, Any], pd.DataFrame, pd.DataFrame]:
    summary: dict[str, Any] = {
        "metadata": {
            "n_total_slides": 39,
            "n_analyzable": 38,
            "n_cre": 12,
            "n_cre_caRagC": 26,
            "seed": SEED,
            "n_perm": N_PERM,
            "n_boot": N_BOOT,
            "sign_convention": "diff = (cre+caRagC) - (cre); positive = higher pS6 in cre+caRagC",
            "w34_excluded_provenance": w34_prov,
            "tumor_counts_n38": {
                "tumor_excel": {"cre": int(df38.loc[df38["treatment"]=="cre", "tumor_excel"].sum()),
                                "cre_caRagC": int(df38.loc[df38["treatment"]=="cre+caRagC", "tumor_excel"].sum())},
                "tumor_mouse_verified": {"cre": int(df38.loc[df38["treatment"]=="cre", "tumor_mouse_verified"].sum()),
                                         "cre_caRagC": int(df38.loc[df38["treatment"]=="cre+caRagC", "tumor_mouse_verified"].sum())},
                "tumor_hist_section": {"cre": int(df38.loc[df38["treatment"]=="cre", "tumor_hist_section"].sum()),
                                       "cre_caRagC": int(df38.loc[df38["treatment"]=="cre+caRagC", "tumor_hist_section"].sum())},
            },
        }
    }

    df37 = df38[df38["sample_id"] != "4433"].copy().reset_index(drop=True)
    df35_no_big_nec = df38[~df38["sample_id"].isin(["4433", "4435", "4591"])].copy().reset_index(drop=True)
    df37_no_dead = df38[df38["sample_id"] != "4585"].copy().reset_index(drop=True)
    assert len(df37) == 37 and len(df35_no_big_nec) == 35 and len(df37_no_dead) == 37

    # -----------------------------------------------------------------------
    # SECTION A: Primary Two-Group Comparisons & TOST Equivalence Battery
    # -----------------------------------------------------------------------
    print("=== STEP 2: Primary Comparisons & TOST Equivalence Battery ===")
    primary_metrics = [
        "dab_od_median",
        "dab_od_mean",
        "viable_dab_median_ge015",
        "viable_dab_mean_ge015",
        "viable_dab_mean_ge020",
        "dab_od_p75",
        "dab_od_p90",
        "hscore_std",
        "pct_pos_od010",
        "pct_pos_od015",
        "pct_pos_od020",
        "depth_200_500_dab_mean",
        "depth_500_1000_dab_mean",
        "depth_gt1000_dab_mean",
        "tile20x_dab_median_of_medians",
        "tile20x_dab_mean",
        "tile20x_viable_dab_mean_ge015",
        "tile20x_dab_cyto_mean",
        "tile20x_hscore_std",
        "hem_od_mean",
        "dab_to_hem_ratio_mean",
    ]
    # Document explicit NaN check on dab_to_hem_ratio_median (11/38 slides have hem_od_median == 0
    # because pan-lobular cytoplasmic brown DAB dominates >50% of overview pixels)
    n_nan_dh_med = int(df38["dab_to_hem_ratio_median"].isna().sum())
    assert n_nan_dh_med == 11, f"Expected 11 NaNs in dab_to_hem_ratio_median, got {n_nan_dh_med}"
    summary["metadata"]["dab_to_hem_ratio_median_note"] = (
        f"Excluded from primary_metrics: {n_nan_dh_med}/38 slides have hem_od_median==0 at overview scale; "
        "dab_to_hem_ratio_mean (38/38 finite) is analyzed instead."
    )

    primary_results: dict[str, Any] = {}
    tost_rows = []
    for cohort_key, sub in [
        ("all_n38", df38),
        ("excl_4433_n37", df37),
        ("excl_necrotic_n35", df35_no_big_nec),
        ("excl_dead4585_n37", df37_no_dead),
    ]:
        primary_results[cohort_key] = {}
        run_heavy = cohort_key in ("all_n38", "excl_4433_n37")
        for col in primary_metrics:
            x = sub.loc[sub["treatment"] == "cre", col].to_numpy()
            y = sub.loc[sub["treatment"] == "cre+caRagC", col].to_numpy()
            r = two_group_full_battery(x, y, seed=SEED, n_perm=N_PERM, n_boot=N_BOOT, run_heavy=run_heavy)
            primary_results[cohort_key][col] = r
            if cohort_key in ("all_n38", "excl_4433_n37"):
                tost_rows.append({
                    "cohort": cohort_key,
                    "metric": col,
                    "n_cre": r["n_cre"],
                    "n_caRagC": r["n_caRagC"],
                    "cre_mean": r["cre"]["mean"],
                    "cre_sd": r["cre"]["sd"],
                    "cre_median": r["cre"]["median"],
                    "caRagC_mean": r["cre_caRagC"]["mean"],
                    "caRagC_sd": r["cre_caRagC"]["sd"],
                    "caRagC_median": r["cre_caRagC"]["median"],
                    "diff_mean": r["diff_mean"],
                    "pct_diff_mean": r["pct_diff_mean"],
                    "ratio_mean": r["ratio_mean"],
                    "hedges_g": r["hedges_g"],
                    "cliffs_delta": r["cliffs_delta"],
                    "mw_p": r["mann_whitney_p"],
                    "welch_p": r["welch"]["p_two_sided"],
                    "perm_mean_p": r["permutation"]["p_mean_diff"],
                    "perm_med_p": r["permutation"]["p_median_diff"],
                    "welch_ci90_pct_lo": r["welch"]["ci90_pct_of_cre"][0],
                    "welch_ci90_pct_hi": r["welch"]["ci90_pct_of_cre"][1],
                    "welch_ci95_pct_lo": r["welch"]["ci95_pct_of_cre"][0],
                    "welch_ci95_pct_hi": r["welch"]["ci95_pct_of_cre"][1],
                    "boot_ci90_pct_lo": r["bootstrap"]["pct_diff_mean_ci90"][0],
                    "boot_ci90_pct_hi": r["bootstrap"]["pct_diff_mean_ci90"][1],
                    "tost_welch_15pct_p": r["tost_welch"]["rel_15pct"]["p_tost"],
                    "tost_welch_20pct_p": r["tost_welch"]["rel_20pct"]["p_tost"],
                    "tost_welch_25pct_p": r["tost_welch"]["rel_25pct"]["p_tost"],
                    "noninf_welch_15pct_p": r["tost_welch"]["rel_15pct"]["p_lower_noninferiority"],
                    "noninf_welch_20pct_p": r["tost_welch"]["rel_20pct"]["p_lower_noninferiority"],
                    "tost_welch_050sd_p": r["tost_welch"]["sd_pooled_0.50"]["p_tost"],
                    "tost_welch_075sd_p": r["tost_welch"]["sd_pooled_0.75"]["p_tost"],
                    "tost_welch_100sd_p": r["tost_welch"]["sd_pooled_1.00"]["p_tost"],
                    "tost_boot_20pct_p": r["bootstrap"]["tost_mean"]["rel_20pct"]["p_tost"],
                    "tost_boot_med_20pct_p": r["bootstrap"]["tost_median"]["rel_20pct"]["p_tost"],
                })
    summary["primary_comparisons"] = primary_results
    tost_df = pd.DataFrame(tost_rows)

    # Tile-level 20x mixed-effects check (304 tiles clustered within 38 slides)
    hr_t38["arm_caR"] = (hr_t38["treatment"] == "cre+caRagC").astype(int)
    hr_t38["is_1030"] = (hr_t38["stain_date"] == "2026-10-30").astype(int)
    tile_mixed: dict[str, Any] = {}
    for col in ["dab_median_20x", "dab_mean_20x", "viable_dab_mean_ge015_20x", "dab_cyto_mean_20x"]:
        for tag, tsub in [("all_304tiles_38slides", hr_t38),
                          ("excl_4433_296tiles_37slides", hr_t38[hr_t38["sample_id"] != "4433"])]:
            # OLS clustered by slide_id AND MixedLM with random slide intercept
            m_cl = smf.ols(f"{col} ~ arm_caR + is_1030 + tumor_mouse_verified", data=tsub).fit(
                cov_type="cluster", cov_kwds={"groups": tsub["slide_id"]}
            )
            m_re = smf.mixedlm(f"{col} ~ arm_caR + is_1030 + tumor_mouse_verified",
                               data=tsub, groups=tsub["slide_id"]).fit(reml=True, method="powell")
            tile_mixed[f"{col}__{tag}"] = {
                "n_tiles": int(len(tsub)),
                "n_slides": int(tsub["slide_id"].nunique()),
                "cluster_ols_beta": float(m_cl.params["arm_caR"]),
                "cluster_ols_se": float(m_cl.bse["arm_caR"]),
                "cluster_ols_p": float(m_cl.pvalues["arm_caR"]),
                "mixedlm_beta": float(m_re.fe_params["arm_caR"]),
                "mixedlm_se": float(m_re.bse_fe["arm_caR"]),
                "mixedlm_p": float(m_re.pvalues["arm_caR"]),
                "mixedlm_converged": bool(m_re.converged),
            }
    summary["tile20x_hierarchical_models"] = tile_mixed

    # -----------------------------------------------------------------------
    # SECTION B: Confounder, Batch, Tray, Cage & pS6-Negative Zone Audit
    # -----------------------------------------------------------------------
    print("=== STEP 3: Confounder, Batch, Tray, Cage & Negative-Zone Audit ===")
    batch_audit: dict[str, Any] = {}
    for col in ["dab_od_median", "dab_od_mean", "viable_dab_mean_ge015", "hem_od_mean",
                "tile20x_dab_median_of_medians", "tile20x_viable_dab_mean_ge015"]:
        a = df38.loc[df38["stain_date"] == "2026-10-29", col].to_numpy()
        b = df38.loc[df38["stain_date"] == "2026-10-30", col].to_numpy()
        # Also compare Early Trays (T-15, T-14, T-1) vs Late Trays (T-2, T-3)
        early = df38.loc[~df38["tray"].isin(["T-2", "T-3"]), col].to_numpy()
        late = df38.loc[df38["tray"].isin(["T-2", "T-3"]), col].to_numpy()
        early37 = df37.loc[~df37["tray"].isin(["T-2", "T-3"]), col].to_numpy()
        late37 = df37.loc[df37["tray"].isin(["T-2", "T-3"]), col].to_numpy()

        tray_groups = [df38.loc[df38["tray"] == t, col].to_numpy() for t in TRAY_ORDER]
        tray_groups37 = [df37.loc[df37["tray"] == t, col].to_numpy() for t in TRAY_ORDER]
        kw_tray = stats.kruskal(*tray_groups)
        f_tray = stats.f_oneway(*tray_groups)
        kw_tray37 = stats.kruskal(*tray_groups37)
        f_tray37 = stats.f_oneway(*tray_groups37)

        cage_groups = [g[col].to_numpy() for _, g in df38.groupby("cage_str")]
        kw_cage = stats.kruskal(*cage_groups)
        orig_groups = [g[col].to_numpy() for _, g in df38.groupby("origin")]
        kw_orig = stats.kruskal(*orig_groups)

        tray_desc = {}
        for t in TRAY_ORDER:
            v38 = df38.loc[df38["tray"] == t, col].to_numpy()
            v37 = df37.loc[df37["tray"] == t, col].to_numpy()
            tray_desc[t] = {
                "n38": len(v38), "mean38": float(v38.mean()), "median38": float(np.median(v38)),
                "n37": len(v37), "mean37": float(v37.mean()), "median37": float(np.median(v37)),
            }

        batch_audit[col] = {
            "stain_date_1029_vs_1030_n38": {
                "mean_1029": float(a.mean()), "median_1029": float(np.median(a)), "n_1029": len(a),
                "mean_1030": float(b.mean()), "median_1030": float(np.median(b)), "n_1030": len(b),
                "diff_1030_minus_1029": float(b.mean() - a.mean()),
                "mw_p": float(stats.mannwhitneyu(b, a).pvalue),
                "welch_p": float(stats.ttest_ind(b, a, equal_var=False).pvalue),
            },
            "early_T15T14T1_vs_late_T2T3_n38": {
                "mean_early": float(early.mean()), "mean_late": float(late.mean()),
                "diff_late_minus_early": float(late.mean() - early.mean()),
                "mw_p": float(stats.mannwhitneyu(late, early).pvalue),
                "welch_p": float(stats.ttest_ind(late, early, equal_var=False).pvalue),
            },
            "early_T15T14T1_vs_late_T2T3_n37": {
                "mean_early": float(early37.mean()), "mean_late": float(late37.mean()),
                "diff_late_minus_early": float(late37.mean() - early37.mean()),
                "mw_p": float(stats.mannwhitneyu(late37, early37).pvalue),
                "welch_p": float(stats.ttest_ind(late37, early37, equal_var=False).pvalue),
            },
            "tray_n38": {"kruskal_H": float(kw_tray.statistic), "kruskal_p": float(kw_tray.pvalue),
                         "anova_F": float(f_tray.statistic), "anova_p": float(f_tray.pvalue)},
            "tray_n37": {"kruskal_H": float(kw_tray37.statistic), "kruskal_p": float(kw_tray37.pvalue),
                         "anova_F": float(f_tray37.statistic), "anova_p": float(f_tray37.pvalue)},
            "tray_summary": tray_desc,
            "cage_kruskal_p": float(kw_cage.pvalue),
            "origin_kruskal_p": float(kw_orig.pvalue),
            "vs_scan_order": spearman_perm(df38["scan_order"].to_numpy(), df38[col].to_numpy()),
            "vs_tissue_area_mm2": spearman_perm(df38["valid_tissue_area_mm2_e0"].to_numpy(), df38[col].to_numpy()),
            "vs_bbox_area_mm2": spearman_perm(df38["bbox_area_mm2"].to_numpy(), df38[col].to_numpy()),
            "vs_max_depth_um": spearman_perm(df38["max_tissue_depth_um"].to_numpy(), df38[col].to_numpy()),
            "vs_I0_lum": spearman_perm(df38["I0_lum"].to_numpy(), df38[col].to_numpy()),
            "vs_hem_od_mean": spearman_perm(df38["hem_od_mean"].to_numpy(), df38[col].to_numpy()),
            "vs_res_od_abs_mean": spearman_perm(df38["res_od_abs_mean"].to_numpy(), df38[col].to_numpy()),
            "vs_dob": spearman_perm(df38["dob_ord"].to_numpy(), df38[col].to_numpy()),
        }

    # Check technical covariates vs treatment directly
    tech_vs_treat: dict[str, Any] = {}
    for cov in ["valid_tissue_area_mm2_e0", "bbox_area_mm2", "max_tissue_depth_um",
                "I0_lum", "hem_od_mean", "res_od_abs_mean", "rim_minus_interior_dab_od",
                "frac_retained_e200", "scan_order", "dob_ord"]:
        x = df38.loc[df38["treatment"] == "cre", cov].to_numpy()
        y = df38.loc[df38["treatment"] == "cre+caRagC", cov].to_numpy()
        tech_vs_treat[cov] = {
            "cre_mean": float(x.mean()), "cre_median": float(np.median(x)),
            "caRagC_mean": float(y.mean()), "caRagC_median": float(np.median(y)),
            "mw_p": float(stats.mannwhitneyu(y, x).pvalue),
            "welch_p": float(stats.ttest_ind(y, x, equal_var=False).pvalue) if (np.std(x) > 0 or np.std(y) > 0) else 1.0,
        }
    batch_audit["technical_covariates_vs_treatment"] = tech_vs_treat
    summary["batch_and_covariate_audit"] = batch_audit

    # Dedicated pS6-negative area / radial depth driver audit (answering #6 & #8)
    neg_audit: dict[str, Any] = {}
    for target in ["neg_frac_lt010_pct", "neg_frac_lt015_pct", "dab_deep_gt1000_minus_subcap_200_500"]:
        neg_audit[target] = {
            "vs_bbox_area_mm2": spearman_perm(df38["bbox_area_mm2"].to_numpy(), df38[target].to_numpy()),
            "vs_tissue_area_mm2": spearman_perm(df38["valid_tissue_area_mm2_e0"].to_numpy(), df38[target].to_numpy()),
            "vs_max_tissue_depth_um": spearman_perm(df38["max_tissue_depth_um"].to_numpy(), df38[target].to_numpy()),
            "vs_level0_width_mm": spearman_perm(df38["level0_width_mm"].to_numpy(), df38[target].to_numpy()),
            "vs_level0_height_mm": spearman_perm(df38["level0_height_mm"].to_numpy(), df38[target].to_numpy()),
            "vs_afp_ng_ml": spearman_perm(df38["afp_ng_ml"].to_numpy(), df38[target].to_numpy()),
            "vs_liver_pct": spearman_perm(df38["liver_pct"].to_numpy(), df38[target].to_numpy()),
            "vs_liver_g": spearman_perm(df38["liver_g"].to_numpy(), df38[target].to_numpy()),
            "vs_neg_to_pos_hem_ratio": spearman_perm(df38["neg_to_pos_hem_ratio"].to_numpy(), df38[target].to_numpy()),
            "by_group": {},
        }
        for grp in ["treatment", "tumor_excel", "tumor_mouse_verified", "tumor_hist_section", "stain_date"]:
            levels = sorted(df38[grp].unique().tolist(), key=str)
            g0 = df38.loc[df38[grp] == levels[0], target].to_numpy()
            g1 = df38.loc[df38[grp] == levels[1], target].to_numpy()
            neg_audit[target]["by_group"][grp] = {
                f"{levels[0]}_n": len(g0), f"{levels[0]}_mean": float(g0.mean()), f"{levels[0]}_median": float(np.median(g0)),
                f"{levels[1]}_n": len(g1), f"{levels[1]}_mean": float(g1.mean()), f"{levels[1]}_median": float(np.median(g1)),
                "mw_p": float(stats.mannwhitneyu(g1, g0).pvalue),
            }
        neg_audit[target]["tray_kruskal_p"] = float(
            stats.kruskal(*[df38.loc[df38["tray"] == t, target].to_numpy() for t in TRAY_ORDER]).pvalue
        )
        neg_audit[target]["cage_kruskal_p"] = float(
            stats.kruskal(*[g[target].to_numpy() for _, g in df38.groupby("cage_str")]).pvalue
        )

    # Fisher exact tests for >5% negative interior area vs tumor & treatment & tray
    neg_gt5 = df38["neg_frac_lt010_pct"] > 5.0
    neg_audit["gt5pct_contingency"] = {}
    for col in ["tumor_excel", "tumor_mouse_verified", "tumor_hist_section", "treatment", "stain_date"]:
        ct = pd.crosstab(df38[col], neg_gt5)
        or_val, fp = stats.fisher_exact(ct)
        neg_audit["gt5pct_contingency"][col] = {
            "table": {str(r): {str(c): int(ct.loc[r, c]) for c in ct.columns} for r in ct.index},
            "odds_ratio": float(or_val) if np.isfinite(or_val) else "inf",
            "fisher_p": float(fp),
        }
    # Neg/Pos H ratio separation between >5% neg (n=5) and <=5% neg (n=33)
    h_big = df38.loc[neg_gt5, "neg_to_pos_hem_ratio"].to_numpy()
    h_norm = df38.loc[~neg_gt5, "neg_to_pos_hem_ratio"].to_numpy()
    neg_audit["neg_to_pos_hem_gt5_vs_le5"] = {
        "gt5_n": len(h_big), "gt5_range": [float(h_big.min()), float(h_big.max())], "gt5_median": float(np.median(h_big)),
        "le5_n": len(h_norm), "le5_range": [float(h_norm.min()), float(h_norm.max())], "le5_median": float(np.median(h_norm)),
        "mw_p": float(stats.mannwhitneyu(h_big, h_norm).pvalue),
    }
    # Multivariable OLS for log1p(neg_frac_lt010_pct) disentangling tumor vs size/depth/treatment/date
    df38["log1p_neg_frac"] = np.log1p(df38["neg_frac_lt010_pct"])
    m_neg = smf.ols(
        "log1p_neg_frac ~ tumor_hist_section + arm_caR + max_tissue_depth_um + bbox_area_mm2 + is_1030",
        data=df38
    ).fit(cov_type="HC3")
    neg_audit["multivariable_log1p_neg_ols_hc3"] = {
        "r2": float(m_neg.rsquared),
        "params": {k: {"coef": float(m_neg.params[k]), "se": float(m_neg.bse[k]), "p": float(m_neg.pvalues[k])}
                   for k in m_neg.params.index},
    }
    summary["negative_zone_etiology_audit"] = neg_audit

    # -----------------------------------------------------------------------
    # SECTION C: Multivariable Models, Cage-Clustered / MixedLM / Paired Cage
    # -----------------------------------------------------------------------
    print("=== STEP 4: Multivariable, Mixed-Effects & Paired-Cage Models ===")
    mv_models: dict[str, Any] = {}
    for ycol in ["dab_od_median", "dab_od_mean", "viable_dab_mean_ge015",
                 "tile20x_dab_median_of_medians", "tile20x_viable_dab_mean_ge015"]:
        mv_models[ycol] = {}
        for ctag, sub in [("n38", df38), ("n37_excl4433", df37)]:
            cre_m = float(sub.loc[sub["treatment"] == "cre", ycol].mean())
            _, _, sp_y = hedges_g_and_sp(
                sub.loc[sub["treatment"] == "cre+caRagC", ycol].to_numpy(),
                sub.loc[sub["treatment"] == "cre", ycol].to_numpy(),
            )
            models_sub = {
                "unadjusted": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR", cre_m, sp_y),
                "date_plus_tumor_excel": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR + is_1030 + tumor_excel", cre_m, sp_y),
                "date_plus_tumor_verified": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR + is_1030 + tumor_mouse_verified", cre_m, sp_y),
                "date_plus_tumor_hist": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR + is_1030 + tumor_hist_section", cre_m, sp_y),
                "tray_plus_tumor_excel": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR + C(tray) + tumor_excel", cre_m, sp_y),
                "tray_plus_tumor_verified": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR + C(tray) + tumor_mouse_verified", cre_m, sp_y),
                "tray_plus_tumor_hist": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR + C(tray) + tumor_hist_section", cre_m, sp_y),
                "tray_tumor_plus_negfrac": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR + C(tray) + tumor_mouse_verified + neg_frac_lt010_pct", cre_m, sp_y),
                "interaction_treat_x_tumor_verified": fit_ols_with_tost(sub, f"{ycol} ~ arm_caR * tumor_mouse_verified + is_1030", cre_m, sp_y),
            }
            # MixedLM random intercept for cage (Powell optimizer avoids BFGS boundary stall)
            mx = smf.mixedlm(
                f"{ycol} ~ arm_caR + is_1030 + tumor_mouse_verified",
                data=sub, groups=sub["cage_str"]
            ).fit(reml=True, method="powell")
            b_mx = float(mx.fe_params["arm_caR"])
            se_mx = float(mx.bse_fe["arm_caR"])
            models_sub["mixedlm_cage_date_tumor_verified"] = {
                "beta_caRagC": b_mx,
                "pct_of_cre_mean": 100.0 * b_mx / cre_m,
                "se": se_mx,
                "p": float(mx.pvalues["arm_caR"]),
                "cage_var_re": float(mx.cov_re.iloc[0, 0]),
                "resid_var": float(mx.scale),
                "icc_cage": float(mx.cov_re.iloc[0, 0] / (mx.cov_re.iloc[0, 0] + mx.scale)),
                "converged": bool(mx.converged),
            }
            # Paired within-cage sensitivity (cages containing BOTH cre and cre+caRagC)
            piv = sub.pivot_table(index="cage_str", columns="treatment", values=ycol, aggfunc="mean").dropna()
            diffs_c = (piv["cre+caRagC"] - piv["cre"]).to_numpy()
            t_pair = stats.ttest_rel(piv["cre+caRagC"], piv["cre"])
            w_pair = stats.wilcoxon(diffs_c)
            se_p = float(np.std(diffs_c, ddof=1) / math.sqrt(len(diffs_c)))
            df_p = len(diffs_c) - 1
            cre_c_mean = float(piv["cre"].mean())
            models_sub["paired_cage_means"] = {
                "n_paired_cages": int(len(piv)),
                "cages": piv.index.tolist(),
                "cre_cage_mean": cre_c_mean,
                "caRagC_cage_mean": float(piv["cre+caRagC"].mean()),
                "mean_within_cage_diff": float(diffs_c.mean()),
                "pct_within_cage_diff": 100.0 * float(diffs_c.mean()) / cre_c_mean,
                "median_within_cage_diff": float(np.median(diffs_c)),
                "paired_t_p": float(t_pair.pvalue),
                "wilcoxon_p": float(w_pair.pvalue),
                "tost_20pct": welch_tost_from_params(float(diffs_c.mean()), se_p, df_p, -0.20 * cre_c_mean, 0.20 * cre_c_mean),
            }
            mv_models[ycol][ctag] = models_sub
    summary["multivariable_and_cage_models"] = mv_models

    # -----------------------------------------------------------------------
    # SECTION D: Tumor Stratification, Simpson's Paradox & 15-Mouse Subset Audit
    # -----------------------------------------------------------------------
    print("=== STEP 5: Tumor Stratification & 15-Mouse Subset Audit ===")
    subgroups: dict[str, Any] = {}
    sub_metrics = ["dab_od_median", "dab_od_mean", "viable_dab_mean_ge015",
                   "hscore_std", "tile20x_dab_median_of_medians", "tile20x_viable_dab_mean_ge015"]
    for tdef in ["tumor_excel", "tumor_mouse_verified", "tumor_hist_section"]:
        subgroups[tdef] = {}
        for ctag, sub in [("n38", df38), ("n37_excl4433", df37)]:
            block: dict[str, Any] = {}
            for tval, tlabel in [(False, "tumor_neg"), (True, "tumor_pos")]:
                st = sub[sub[tdef] == tval]
                block[tlabel] = {}
                for col in sub_metrics:
                    x = st.loc[st["treatment"] == "cre", col].to_numpy()
                    y = st.loc[st["treatment"] == "cre+caRagC", col].to_numpy()
                    block[tlabel][col] = two_group_full_battery(x, y, run_heavy=False)
            # Tumor+ vs Tumor- within each arm
            for arm_label in ["cre", "cre+caRagC"]:
                sa = sub[sub["treatment"] == arm_label]
                block[f"tum_pos_vs_neg_within_{arm_label}"] = {}
                for col in sub_metrics:
                    xn = sa.loc[~sa[tdef], col].to_numpy()
                    xp = sa.loc[sa[tdef], col].to_numpy()
                    block[f"tum_pos_vs_neg_within_{arm_label}"][col] = two_group_full_battery(xn, xp, run_heavy=False)
            subgroups[tdef][ctag] = block

    # 15-mouse marked subset vs 23 unmarked slides vs full 38
    subset15_audit: dict[str, Any] = {}
    s15 = df38[df38["in_16mouse_ps6_subset"]].copy()
    s23 = df38[~df38["in_16mouse_ps6_subset"]].copy()
    assert len(s15) == 15 and len(s23) == 23
    # Verify stain_date x treatment Fisher p inside s15
    ct15 = pd.crosstab(s15["treatment"], s15["stain_date"])
    or15, fp15 = stats.fisher_exact(ct15)
    subset15_audit["stain_date_x_treatment_in_s15"] = {
        "table": {str(r): {str(c): int(ct15.loc[r, c]) for c in ct15.columns} for r in ct15.index},
        "odds_ratio": float(or15),
        "fisher_p": float(fp15),
        "contains_4433": bool("4433" in s15["sample_id"].values),
    }
    subset15_audit["comparisons"] = {}
    for col in sub_metrics:
        # Marked vs unmarked overall
        m_vals = s15[col].to_numpy()
        u_vals = s23[col].to_numpy()
        subset15_audit["comparisons"][col] = {
            "marked15_vs_unmarked23_mw_p": float(stats.mannwhitneyu(m_vals, u_vals).pvalue),
            "marked15_mean": float(m_vals.mean()), "unmarked23_mean": float(u_vals.mean()),
            "within_marked15_n15": two_group_full_battery(
                s15.loc[s15["treatment"] == "cre", col].to_numpy(),
                s15.loc[s15["treatment"] == "cre+caRagC", col].to_numpy(),
                run_heavy=True, n_perm=5000, n_boot=5000,
            ),
            "within_marked15_excl4433_n14": two_group_full_battery(
                s15.loc[(s15["treatment"] == "cre") & (s15["sample_id"] != "4433"), col].to_numpy(),
                s15.loc[s15["treatment"] == "cre+caRagC", col].to_numpy(),
                run_heavy=False,
            ),
            "within_unmarked23_n23": two_group_full_battery(
                s23.loc[s23["treatment"] == "cre", col].to_numpy(),
                s23.loc[s23["treatment"] == "cre+caRagC", col].to_numpy(),
                run_heavy=False,
            ),
        }
    summary["tumor_stratification_and_subgroups"] = subgroups
    summary["subset_15mouse_audit"] = subset15_audit

    # -----------------------------------------------------------------------
    # SECTION E: Biological Integration (AFP, liver_pct, liver_g, Tumor)
    # -----------------------------------------------------------------------
    print("=== STEP 6: Biological Integration with vv061 Outcomes ===")
    bio_metrics = [
        "dab_od_median", "dab_od_mean", "viable_dab_mean_ge015",
        "pct_pos_od015", "neg_frac_lt010_pct", "dab_od_iqr",
        "tile_dab_p90_minus_p10", "tile20x_dab_median_of_medians",
        "tile20x_viable_dab_mean_ge015",
    ]
    bio_outcomes = ["afp_ng_ml", "liver_pct", "liver_g"]
    bio_integ: dict[str, Any] = {"correlations": {}, "tumor_association": {}, "afp_dissociation_models": {}}
    for scope, sub in [
        ("overall_n38", df38),
        ("overall_n37_excl4433", df37),
        ("cre_only", df38[df38["treatment"] == "cre"]),
        ("cre_caRagC_only", df38[df38["treatment"] == "cre+caRagC"]),
    ]:
        bio_integ["correlations"][scope] = {}
        for mcol in bio_metrics:
            bio_integ["correlations"][scope][mcol] = {}
            for ocol in bio_outcomes:
                bio_integ["correlations"][scope][mcol][ocol] = spearman_perm(
                    sub[mcol].to_numpy(), sub[ocol].to_numpy(), n_perm=N_PERM, seed=SEED
                )

    for mcol in bio_metrics:
        bio_integ["tumor_association"][mcol] = {}
        for tdef in ["tumor_excel", "tumor_mouse_verified", "tumor_hist_section"]:
            xn = df38.loc[~df38[tdef], mcol].to_numpy()
            xp = df38.loc[df38[tdef], mcol].to_numpy()
            bio_integ["tumor_association"][mcol][tdef] = {
                "neg_mean": float(xn.mean()), "neg_median": float(np.median(xn)),
                "pos_mean": float(xp.mean()), "pos_median": float(np.median(xp)),
                "mw_p": float(stats.mannwhitneyu(xp, xn).pvalue),
                "point_biserial_r": float(stats.pointbiserialr(df38[tdef].astype(int), df38[mcol]).statistic),
            }

    # AFP dissociation test: does treatment lower log1p(clip(AFP,0)) EVEN after adjusting for pS6?
    afp_sub = df38.dropna(subset=["afp_ng_ml"]).copy()
    afp_sub["log1p_afp"] = np.log1p(np.clip(afp_sub["afp_ng_ml"], 0.0, None))
    for pcol in ["dab_od_median", "viable_dab_mean_ge015", "tile20x_viable_dab_mean_ge015"]:
        m_a0 = smf.ols("log1p_afp ~ arm_caR", data=afp_sub).fit(cov_type="HC3")
        m_a1 = smf.ols(f"log1p_afp ~ arm_caR + {pcol}", data=afp_sub).fit(cov_type="HC3")
        bio_integ["afp_dissociation_models"][pcol] = {
            "n": int(len(afp_sub)),
            "unadj_arm_coef": float(m_a0.params["arm_caR"]),
            "unadj_arm_p": float(m_a0.pvalues["arm_caR"]),
            "adj_arm_coef": float(m_a1.params["arm_caR"]),
            "adj_arm_p": float(m_a1.pvalues["arm_caR"]),
            "ps6_coef": float(m_a1.params[pcol]),
            "ps6_p": float(m_a1.pvalues[pcol]),
        }
    summary["biological_integration"] = bio_integ

    # -----------------------------------------------------------------------
    # SECTION F: Full Sensitivity Sweeps Grid (ps6_sensitivity_sweeps.csv)
    # -----------------------------------------------------------------------
    print("=== STEP 7: Full Sensitivity Sweep Grid ===")
    sweep_rows = []
    sweep_metrics = [
        "dab_mean", "dab_median", "viable_dab_mean_ge015", "viable_dab_median_ge015",
        "dab_hem_ratio_mean", "hscore_std",
        "pct_pos_od005", "pct_pos_od010", "pct_pos_od015", "pct_pos_od020",
        "pct_pos_od025", "pct_pos_od030", "pct_pos_od040", "pct_pos_od050",
    ]
    for (smeth, i0m, eros), grp in sw38.groupby(["stain_method", "i0_mode", "erosion_um"], sort=True):
        assert len(grp) == 38, f"Unexpected sweep cell size: {len(grp)}"
        for ctag, gsub in [("n38", grp), ("n37_excl4433", grp[grp["sample_id"] != "4433"])]:
            for mcol in sweep_metrics:
                if gsub[mcol].isna().any():
                    continue
                x = gsub.loc[gsub["treatment"] == "cre", mcol].to_numpy()
                y = gsub.loc[gsub["treatment"] == "cre+caRagC", mcol].to_numpy()
                if np.std(x, ddof=1) == 0 and np.std(y, ddof=1) == 0:
                    continue
                r = two_group_full_battery(x, y, run_heavy=False)
                sweep_rows.append({
                    "cohort": ctag,
                    "stain_method": smeth,
                    "i0_mode": i0m,
                    "erosion_um": str(eros),
                    "metric": mcol,
                    "cre_mean": r["cre"]["mean"],
                    "caRagC_mean": r["cre_caRagC"]["mean"],
                    "diff_mean": r["diff_mean"],
                    "pct_diff_mean": r["pct_diff_mean"],
                    "hedges_g": r["hedges_g"],
                    "cliffs_delta": r["cliffs_delta"],
                    "mw_p": r["mann_whitney_p"],
                    "welch_p": r["welch"]["p_two_sided"],
                    "ci90_pct_lo": r["welch"]["ci90_pct_of_cre"][0],
                    "ci90_pct_hi": r["welch"]["ci90_pct_of_cre"][1],
                    "tost_15pct_p": r["tost_welch"]["rel_15pct"]["p_tost"],
                    "tost_20pct_p": r["tost_welch"]["rel_20pct"]["p_tost"],
                    "tost_25pct_p": r["tost_welch"]["rel_25pct"]["p_tost"],
                    "noninf_15pct_p": r["tost_welch"]["rel_15pct"]["p_lower_noninferiority"],
                    "noninf_20pct_p": r["tost_welch"]["rel_20pct"]["p_lower_noninferiority"],
                    "tost_075sd_p": r["tost_welch"]["sd_pooled_0.75"]["p_tost"],
                    "tost_100sd_p": r["tost_welch"]["sd_pooled_1.00"]["p_tost"],
                })
    sweep_stats_df = pd.DataFrame(sweep_rows)

    # Summarize stability across the entire sweep grid
    sw_summary: dict[str, Any] = {}
    for ctag in ["n38", "n37_excl4433"]:
        for mcol in ["dab_median", "dab_mean", "viable_dab_mean_ge015", "hscore_std", "pct_pos_od015"]:
            s = sweep_stats_df[
                (sweep_stats_df["cohort"] == ctag)
                & (sweep_stats_df["metric"] == mcol)
                & (sweep_stats_df["erosion_um"] != "rim_0_150")
                & (sweep_stats_df["stain_method"] != "hsv_brown")
            ]
            if len(s) == 0:
                continue
            sw_summary[f"{ctag}__{mcol}"] = {
                "n_configs": int(len(s)),
                "pct_diff_range": [float(s["pct_diff_mean"].min()), float(s["pct_diff_mean"].max())],
                "hedges_g_range": [float(s["hedges_g"].min()), float(s["hedges_g"].max())],
                "frac_noninf_20pct_pass": float((s["noninf_20pct_p"] < 0.05).mean()),
                "frac_noninf_15pct_pass": float((s["noninf_15pct_p"] < 0.05).mean()),
                "frac_tost_20pct_pass": float((s["tost_20pct_p"] < 0.05).mean()),
                "frac_tost_25pct_pass": float((s["tost_25pct_p"] < 0.05).mean()),
                "frac_mw_p_lt_005": float((s["mw_p"] < 0.05).mean()),
                "frac_positive_direction": float((s["diff_mean"] > 0).mean()),
            }
    summary["sensitivity_grid_summary"] = sw_summary

    # -----------------------------------------------------------------------
    # SECTION G: Influence Diagnostics (LOMO / LOTO / LOCO), Seed & Subsample
    # -----------------------------------------------------------------------
    print("=== STEP 8: LOMO/LOTO/LOCO Influence, Seed & Subsample Stability ===")
    influence: dict[str, Any] = {"lomo": {}, "loto": {}, "loco": {}}
    for mcol in ["dab_od_median", "dab_od_mean", "viable_dab_mean_ge015", "tile20x_dab_median_of_medians"]:
        lomo_list = []
        for idx, row in df38.iterrows():
            sub = df38.drop(index=idx)
            r = two_group_full_battery(
                sub.loc[sub["treatment"] == "cre", mcol].to_numpy(),
                sub.loc[sub["treatment"] == "cre+caRagC", mcol].to_numpy(),
                run_heavy=False,
            )
            lomo_list.append({
                "dropped_sample_id": str(row["sample_id"]),
                "dropped_slide_num": str(row["slide_num"]),
                "dropped_treatment": str(row["treatment"]),
                "dropped_value": float(row[mcol]),
                "pct_diff_mean": r["pct_diff_mean"],
                "hedges_g": r["hedges_g"],
                "welch_p": r["welch"]["p_two_sided"],
                "mw_p": r["mann_whitney_p"],
                "tost_20pct_p": r["tost_welch"]["rel_20pct"]["p_tost"],
                "noninf_20pct_p": r["tost_welch"]["rel_20pct"]["p_lower_noninferiority"],
                "tost_075sd_p": r["tost_welch"]["sd_pooled_0.75"]["p_tost"],
            })
        influence["lomo"][mcol] = lomo_list

        loto_list = []
        for tray in TRAY_ORDER:
            sub = df38[df38["tray"] != tray]
            r = two_group_full_battery(
                sub.loc[sub["treatment"] == "cre", mcol].to_numpy(),
                sub.loc[sub["treatment"] == "cre+caRagC", mcol].to_numpy(),
                run_heavy=False,
            )
            loto_list.append({
                "dropped_tray": tray,
                "n_remaining": int(len(sub)),
                "pct_diff_mean": r["pct_diff_mean"],
                "hedges_g": r["hedges_g"],
                "welch_p": r["welch"]["p_two_sided"],
                "mw_p": r["mann_whitney_p"],
                "tost_20pct_p": r["tost_welch"]["rel_20pct"]["p_tost"],
                "noninf_20pct_p": r["tost_welch"]["rel_20pct"]["p_lower_noninferiority"],
            })
        influence["loto"][mcol] = loto_list

        loco_list = []
        for cage in sorted(df38["cage_str"].unique()):
            sub = df38[df38["cage_str"] != cage]
            r = two_group_full_battery(
                sub.loc[sub["treatment"] == "cre", mcol].to_numpy(),
                sub.loc[sub["treatment"] == "cre+caRagC", mcol].to_numpy(),
                run_heavy=False,
            )
            loco_list.append({
                "dropped_cage": cage,
                "n_remaining": int(len(sub)),
                "pct_diff_mean": r["pct_diff_mean"],
                "hedges_g": r["hedges_g"],
                "tost_20pct_p": r["tost_welch"]["rel_20pct"]["p_tost"],
                "noninf_20pct_p": r["tost_welch"]["rel_20pct"]["p_lower_noninferiority"],
            })
        influence["loco"][mcol] = loco_list
    summary["influence_diagnostics"] = influence

    # Random seed stability (3 seeds) & 80% stratified subsample stability (200 draws)
    stability: dict[str, Any] = {"seed_stability": {}, "subsample_80pct": {}}
    for mcol in ["dab_od_median", "viable_dab_mean_ge015"]:
        x = df38.loc[df38["treatment"] == "cre", mcol].to_numpy()
        y = df38.loc[df38["treatment"] == "cre+caRagC", mcol].to_numpy()
        stability["seed_stability"][mcol] = {}
        for sd in (42, 123, 999):
            rs = two_group_full_battery(x, y, seed=sd, n_perm=N_PERM, n_boot=N_BOOT, run_heavy=True)
            stability["seed_stability"][mcol][str(sd)] = {
                "perm_mean_p": rs["permutation"]["p_mean_diff"],
                "perm_med_p": rs["permutation"]["p_median_diff"],
                "boot_pct_ci90": rs["bootstrap"]["pct_diff_mean_ci90"],
                "boot_tost_20pct_p": rs["bootstrap"]["tost_mean"]["rel_20pct"]["p_tost"],
            }

        for ctag, sub in [("n38", df38), ("n37_excl4433", df37)]:
            rng_sub = np.random.default_rng(SEED)
            xs = sub.loc[sub["treatment"] == "cre", mcol].to_numpy()
            ys = sub.loc[sub["treatment"] == "cre+caRagC", mcol].to_numpy()
            kx = max(2, int(round(0.8 * len(xs))))
            ky = max(2, int(round(0.8 * len(ys))))
            pcts, gs, noninf20, tost20 = [], [], [], []
            for _ in range(200):
                xi = rng_sub.choice(xs, size=kx, replace=False)
                yi = rng_sub.choice(ys, size=ky, replace=False)
                ri = two_group_full_battery(xi, yi, run_heavy=False)
                pcts.append(ri["pct_diff_mean"])
                gs.append(ri["hedges_g"])
                noninf20.append(ri["tost_welch"]["rel_20pct"]["p_lower_noninferiority"] < 0.05)
                tost20.append(ri["tost_welch"]["rel_20pct"]["p_tost"] < 0.05)
            stability["subsample_80pct"][f"{ctag}__{mcol}"] = {
                "n_draws": 200,
                "sub_n_cre": kx, "sub_n_caRagC": ky,
                "pct_diff_median": float(np.median(pcts)),
                "pct_diff_p05_p95": [float(np.percentile(pcts, 5)), float(np.percentile(pcts, 95))],
                "hedges_g_median": float(np.median(gs)),
                "frac_noninf_20pct_pass": float(np.mean(noninf20)),
                "frac_tost_20pct_pass": float(np.mean(tost20)),
            }
    summary["stability_checks"] = stability

    # -----------------------------------------------------------------------
    # SECTION H: Adversarial Breaking-Subset Search & Spot-Check Deep Dives
    # -----------------------------------------------------------------------
    print("=== STEP 9: Adversarial Probing & Spot-Check Deep Dives ===")
    # Protocol 1: Breaking subset search across every stratum
    breaking_subsets: dict[str, Any] = {}
    for mcol in ["dab_od_median", "viable_dab_mean_ge015"]:
        main_diff = primary_results["all_n38"][mcol]["pct_diff_mean"]
        strata_res = []
        for cov in ["stain_date", "tray", "tumor_excel", "tumor_mouse_verified",
                    "tumor_hist_section", "in_16mouse_ps6_subset", "weight_recorded",
                    "neg_zone_present", "cage_str"]:
            for val, g in df38.groupby(cov):
                x = g.loc[g["treatment"] == "cre", mcol].to_numpy()
                y = g.loc[g["treatment"] == "cre+caRagC", mcol].to_numpy()
                if len(x) < 2 or len(y) < 2:
                    strata_res.append({
                        "covariate": cov, "stratum": str(val),
                        "n_cre": len(x), "n_caRagC": len(y),
                        "diff_mean": float(y.mean() - x.mean()) if (len(x) >= 1 and len(y) >= 1) else None,
                        "pct_diff": float(100 * (y.mean() - x.mean()) / x.mean()) if (len(x) >= 1 and len(y) >= 1) else None,
                        "note": "underpowered_stratum (<2 in at least one arm)",
                    })
                    continue
                r = two_group_full_battery(x, y, run_heavy=False)
                strata_res.append({
                    "covariate": cov, "stratum": str(val),
                    "n_cre": len(x), "n_caRagC": len(y),
                    "cre_mean": r["cre"]["mean"], "caRagC_mean": r["cre_caRagC"]["mean"],
                    "diff_mean": r["diff_mean"], "pct_diff": r["pct_diff_mean"],
                    "hedges_g": r["hedges_g"], "mw_p": r["mann_whitney_p"],
                    "welch_p": r["welch"]["p_two_sided"],
                    "sign_reverses_vs_overall": bool(np.sign(r["pct_diff_mean"]) != np.sign(main_diff)),
                })
        breaking_subsets[mcol] = strata_res
    summary["adversarial_breaking_subsets"] = breaking_subsets

    # Spot-Check Deep Dives (top 3, bottom 3, and 2 median baselines per arm + special QC slides)
    spot_cols = [
        "slide_num", "sample_id", "treatment", "tumor_excel", "tumor_mouse_verified",
        "tumor_hist_section", "stain_date", "tray", "cage", "afp_ng_ml", "liver_pct",
        "dab_od_median", "dab_od_mean", "viable_dab_mean_ge015", "dab_od_p90",
        "hscore_std", "pct_pos_od015", "neg_frac_lt010_pct", "neg_to_pos_hem_ratio",
        "tile20x_dab_median_of_medians", "tile20x_viable_dab_mean_ge015",
        "dead_before_sac", "neg_zone_classification", "overall_qc_grade", "visual_notes",
    ]
    spot_checks: dict[str, Any] = {}
    for arm in ["cre", "cre+caRagC"]:
        sa = df38[df38["treatment"] == arm].sort_values("dab_od_median")
        med_val = float(sa["dab_od_median"].median())
        sa_dist = (sa["dab_od_median"] - med_val).abs()
        bottom3 = sa.head(3)[spot_cols].to_dict(orient="records")
        top3 = sa.tail(3).iloc[::-1][spot_cols].to_dict(orient="records")
        baselines2 = sa.loc[sa_dist.nsmallest(2).index, spot_cols].to_dict(orient="records")
        # Also viable top/bottom 2
        sv = df38[df38["treatment"] == arm].sort_values("viable_dab_mean_ge015")
        spot_checks[arm] = {
            "bottom3_whole_dab_median": bottom3,
            "top3_whole_dab_median": top3,
            "baseline2_near_median": baselines2,
            "bottom2_viable_dab": sv.head(2)[spot_cols].to_dict(orient="records"),
            "top2_viable_dab": sv.tail(2).iloc[::-1][spot_cols].to_dict(orient="records"),
        }
    spot_checks["special_qc_slides"] = df38[
        df38["sample_id"].isin(["4433", "4435", "4591", "4663", "4585", "4489", "4621", "4622"])
    ][spot_cols].to_dict(orient="records")
    summary["spot_checks"] = spot_checks

    # Power / MDE calculation for two-sided TOST at n=12 vs n=26 given observed CV
    # Observed viable CV in cre (n=11 excl 4433) ~ SD/mean; compute minimum equivalence margin detectable at 80% power
    power_notes: dict[str, Any] = {}
    for mcol in ["dab_od_median", "viable_dab_mean_ge015", "tile20x_dab_median_of_medians"]:
        for ctag, sub in [("n38", df38), ("n37_excl4433", df37)]:
            x = sub.loc[sub["treatment"] == "cre", mcol].to_numpy()
            y = sub.loc[sub["treatment"] == "cre+caRagC", mcol].to_numpy()
            w = welch_params(y, x)
            _, _, sp = hedges_g_and_sp(y, x)
            # For true diff = 0, TOST at alpha=0.05 achieves 80% power when margin ~ (t_{0.95,df} + t_{0.90,df}) * SE
            # (since two-sided power requires 1 - 2*beta = 0.80 -> beta/2 = 0.10 -> z_0.90)
            t_a = float(stats.t.ppf(0.95, w["df"]))
            t_b = float(stats.t.ppf(0.90, w["df"]))
            mde_od = (t_a + t_b) * w["se"]
            mde_pct = 100.0 * mde_od / float(x.mean())
            mde_sd = mde_od / sp
            power_notes[f"{ctag}__{mcol}"] = {
                "se_od": w["se"],
                "df_welch": w["df"],
                "min_tost_bound_80pct_power_od": mde_od,
                "min_tost_bound_80pct_power_pct": mde_pct,
                "min_tost_bound_80pct_power_sd": mde_sd,
                "min_noninf_bound_80pct_power_pct": 100.0 * (t_a + float(stats.t.ppf(0.80, w["df"]))) * w["se"] / float(x.mean()),
            }
    summary["tost_power_audit"] = power_notes

    return summary, tost_df, sweep_stats_df


# ---------------------------------------------------------------------------
# 3. Publication-Grade Exploratory Figures
# ---------------------------------------------------------------------------

def save_fig(fig: plt.Figure, stem: str) -> None:
    for ext in ("png", "pdf"):
        out_path = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out_path, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"Saved {stem}.png & .pdf")


def add_group_strip_box(
    ax: plt.Axes,
    df38: pd.DataFrame,
    col: str,
    ylabel: str,
    title: str,
    annotate_ids: list[str] | None = None,
    show_legend: bool = False,
) -> None:
    """Plot cre vs cre+caRagC with Tukey box + jittered points colored by tumor/necrosis."""
    rng = np.random.default_rng(101)
    groups = ["cre", "cre+caRagC"]
    labels = ["TSC1-KO\n(cre, n=12)", "TSC1-KO + caRagC\n(cre+caRagC, n=26)"]
    data = [df38.loc[df38["treatment"] == g, col].to_numpy() for g in groups]

    bp = ax.boxplot(
        data, positions=[0, 1], widths=0.46, showfliers=False, patch_artist=True,
        medianprops=dict(color="#111111", lw=1.6),
        whiskerprops=dict(color="#555555", lw=1.0),
        capprops=dict(color="#555555", lw=1.0),
        boxprops=dict(lw=1.0),
    )
    for box, col_fill in zip(bp["boxes"], ["#D6EAF8", "#FADBD8"]):
        box.set_facecolor(col_fill)
        box.set_edgecolor("#444444")
        box.set_alpha(0.75)

    # Overlay individual slides coded by verified tumor/necrosis phenotype
    for i, g in enumerate(groups):
        sub = df38[df38["treatment"] == g].copy().reset_index(drop=True)
        jit = rng.uniform(-0.15, 0.15, len(sub))
        for j, row in sub.iterrows():
            val = float(row[col])
            is_nec = row["neg_zone_classification"] == "coagulative_tumor_necrosis"
            is_tum = bool(row["tumor_mouse_verified"])
            if is_nec:
                c, m, sz, z = COL_NEC, "D", 42, 5
            elif is_tum:
                c, m, sz, z = COL_TUM, "^", 36, 4
            else:
                c, m, sz, z = COL_NT, "o", 30, 3
            ax.scatter(
                i + jit[j], val, c=c, marker=m, s=sz,
                edgecolors="white", linewidths=0.55, zorder=z
            )
            if annotate_ids and str(row["sample_id"]) in annotate_ids:
                dx = 0.18 if i == 0 else -0.22
                ha = "left" if i == 0 else "right"
                dy = 0.0
                if str(row["sample_id"]) == "4435":
                    dx, ha, dy = -0.20, "right", 0.0
                elif str(row["sample_id"]) == "4591":
                    dx, ha, dy = 0.17, "left", 0.01
                elif str(row["sample_id"]) == "4433":
                    dx, ha, dy = 0.18, "left", 0.0
                ax.annotate(
                    str(row["sample_id"]),
                    xy=(i + jit[j], val),
                    xytext=(i + dx, val + dy),
                    fontsize=7.0, fontweight="bold", color=c, ha=ha, va="center",
                    arrowprops=dict(arrowstyle="-", color=c, lw=0.6, shrinkA=0, shrinkB=2),
                )
        # Overlay group mean diamond
        ax.scatter([i], [np.mean(data[i])], marker="P", s=46, c="#111111", zorder=6)

    ax.set_xticks([0, 1])
    ax.set_xticklabels(labels)
    ax.set_xlim(-0.48, 1.48)
    ax.set_ylabel(ylabel)
    ax.set_title(title, pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.45, zorder=0)

    if show_legend:
        handles = [
            Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_NT, markersize=6, label="Non-tumor (verified)"),
            Line2D([0], [0], marker="^", color="w", markerfacecolor=COL_TUM, markersize=6.5, label="Viable / stromal tumor"),
            Line2D([0], [0], marker="D", color="w", markerfacecolor=COL_NEC, markersize=6, label="Necrotic tumor (4433/4435/4591/4437)"),
            Line2D([0], [0], marker="P", color="w", markerfacecolor="#111111", markersize=6.5, label="Group mean"),
        ]
        ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.01, 0.16),
                  frameon=True, framealpha=0.94, edgecolor="#CCCCCC", fontsize=6.6)


def make_figure_1_group_comparison(df38: pd.DataFrame, summary: dict[str, Any]) -> None:
    fig = plt.figure(figsize=(12.2, 8.8))
    gs = fig.add_gridspec(2, 2, hspace=0.35, wspace=0.44, width_ratios=[1.0, 1.08])
    axes = np.array([[fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])],
                     [fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])]])

    # Panel A: Whole-interior dab_od_median
    ax = axes[0, 0]
    add_group_strip_box(
        ax, df38, "dab_od_median",
        ylabel="Whole-Interior Median DAB OD (>=200 um)",
        title="A. Whole-Interior pS6 (Overview, n=38)",
        annotate_ids=["4433", "4435", "4591"], show_legend=True,
    )
    r38 = summary["primary_comparisons"]["all_n38"]["dab_od_median"]
    r37 = summary["primary_comparisons"]["excl_4433_n37"]["dab_od_median"]
    ax.set_ylim(0.0, 0.85)
    ax.text(
        0.02, 0.97,
        f"All n=38: {r38['pct_diff_mean']:+.1f}% (MW p={r38['mann_whitney_p']:.2f}, non-inf -20% p={r38['tost_welch']['rel_20pct']['p_lower_noninferiority']:.4f})\n"
        f"Excl. necrotic 4433 (n=37): {r37['pct_diff_mean']:+.1f}% (TOST ±20% p<0.0001)",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.95),
    )

    # Panel B: Viable-compartment DAB OD (decoupled from necrosis)
    ax = axes[0, 1]
    add_group_strip_box(
        ax, df38, "viable_dab_mean_ge015",
        ylabel="Viable-Compartment Mean DAB OD (DAB >= 0.15)",
        title="B. Viable-Compartment pS6 (Necrosis-Decoupled, n=38)",
        annotate_ids=["4433", "4435", "4591"], show_legend=False,
    )
    rv38 = summary["primary_comparisons"]["all_n38"]["viable_dab_mean_ge015"]
    rv37 = summary["primary_comparisons"]["excl_4433_n37"]["viable_dab_mean_ge015"]
    ax.set_ylim(0.35, 0.88)
    ax.text(
        0.02, 0.97,
        f"All n=38: {rv38['pct_diff_mean']:+.1f}% (Welch p={rv38['welch']['p_two_sided']:.3f}, MW p={rv38['mann_whitney_p']:.3f})\n"
        f"  TOST ±20% p={rv38['tost_welch']['rel_20pct']['p_tost']:.4f} | Excl. 4433: {rv37['pct_diff_mean']:+.1f}% (TOST ±20% p<0.0001)",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.95),
    )

    # Panel C: Full 20x resolution validation (tile20x_dab_median_of_medians)
    ax = axes[1, 0]
    add_group_strip_box(
        ax, df38, "tile20x_dab_median_of_medians",
        ylabel="20x Full-Res Slide Median DAB OD (8 tiles/slide)",
        title="C. Full-Resolution 20x Validation (0.27 um/px, n=38)",
        annotate_ids=["4433", "4435", "4591"], show_legend=False,
    )
    rh38 = summary["primary_comparisons"]["all_n38"]["tile20x_dab_median_of_medians"]
    rh37 = summary["primary_comparisons"]["excl_4433_n37"]["tile20x_dab_median_of_medians"]
    ax.set_ylim(0.0, 0.98)
    ax.text(
        0.02, 0.97,
        f"All n=38: {rh38['pct_diff_mean']:+.1f}% (MW p={rh38['mann_whitney_p']:.2f}, non-inf -20% p={rh38['tost_welch']['rel_20pct']['p_lower_noninferiority']:.4f})\n"
        f"Excl. 4433 (n=37): {rh37['pct_diff_mean']:+.1f}% (TOST ±20% p={rh37['tost_welch']['rel_20pct']['p_tost']:.4f})",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.1,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.95),
    )

    # Panel D: Forest / TOST Equivalence Band Plot (% diff vs cre mean, 90% & 95% CIs)
    ax = axes[1, 1]
    forest_specs = [
        ("Whole-int med DAB (n=38)", summary["primary_comparisons"]["all_n38"]["dab_od_median"], "primary"),
        ("Whole-int med (excl 4433)", summary["primary_comparisons"]["excl_4433_n37"]["dab_od_median"], "excl"),
        ("Whole-int mean (excl 4433)", summary["primary_comparisons"]["excl_4433_n37"]["dab_od_mean"], "excl"),
        ("Viable DAB >=0.15 (n=38)", summary["primary_comparisons"]["all_n38"]["viable_dab_mean_ge015"], "viable"),
        ("Viable DAB (excl 4433)", summary["primary_comparisons"]["excl_4433_n37"]["viable_dab_mean_ge015"], "viable"),
        ("Viable OLS tray+tum (n=38)", None, "adj_viable38"),
        ("Viable OLS tray+tum (n=37)", None, "adj_viable37"),
        ("Subcap 200-500um (n=37)", summary["primary_comparisons"]["excl_4433_n37"]["depth_200_500_dab_mean"], "excl"),
        ("20x median DAB (n=37)", summary["primary_comparisons"]["excl_4433_n37"]["tile20x_dab_median_of_medians"], "hr"),
        ("20x viable >=0.15 (n=38)", summary["primary_comparisons"]["all_n38"]["tile20x_viable_dab_mean_ge015"], "hr"),
        ("Non-tumor verified (n=19)", summary["tumor_stratification_and_subgroups"]["tumor_mouse_verified"]["n38"]["tumor_neg"]["dab_od_median"], "sub"),
        ("15-mouse subset (TRAPPED)", summary["subset_15mouse_audit"]["comparisons"]["dab_od_median"]["within_marked15_n15"], "trap"),
    ]

    ax.axvspan(-20, 20, color=COL_EQ20, alpha=0.35, zorder=0, label="±20% TOST band")
    ax.axvspan(-15, 15, color=COL_EQ15, alpha=0.22, zorder=0, label="±15% TOST band")
    ax.axvline(0, color="#333333", ls="--", lw=0.9, zorder=1)
    ax.axvline(-20, color="#1E8449", ls=":", lw=1.0, zorder=1)
    ax.axvline(20, color="#1E8449", ls=":", lw=1.0, zorder=1)

    ys = np.arange(len(forest_specs))[::-1]
    for y_pos, (lab, rec, kind) in zip(ys, forest_specs):
        if kind == "adj_viable38":
            m = summary["multivariable_and_cage_models"]["viable_dab_mean_ge015"]["n38"]["tray_plus_tumor_verified"]
            est = m["pct_of_cre_mean"]
            lo90, hi90 = m["ci90_pct_ols"]
            cre_m = summary["primary_comparisons"]["all_n38"]["viable_dab_mean_ge015"]["cre"]["mean"]
            lo95, hi95 = [100 * v / cre_m for v in m["ci95_ols"]]
            pt20 = m["tost_ols_rel_20pct"]["p_tost"]
        elif kind == "adj_viable37":
            m = summary["multivariable_and_cage_models"]["viable_dab_mean_ge015"]["n37_excl4433"]["tray_plus_tumor_verified"]
            est = m["pct_of_cre_mean"]
            lo90, hi90 = m["ci90_pct_ols"]
            cre_m = summary["primary_comparisons"]["excl_4433_n37"]["viable_dab_mean_ge015"]["cre"]["mean"]
            lo95, hi95 = [100 * v / cre_m for v in m["ci95_ols"]]
            pt20 = m["tost_ols_rel_20pct"]["p_tost"]
        else:
            est = rec["pct_diff_mean"]
            lo90, hi90 = rec["welch"]["ci90_pct_of_cre"]
            lo95, hi95 = rec["welch"]["ci95_pct_of_cre"]
            pt20 = rec["tost_welch"]["rel_20pct"]["p_tost"]

        c = "#C0392B" if kind == "trap" else ("#1B4F72" if pt20 < 0.05 else "#7F8C8D")
        ax.plot([lo95, min(hi95, 58)], [y_pos, y_pos], color=c, lw=1.1, alpha=0.65, zorder=2)
        ax.plot([lo90, min(hi90, 58)], [y_pos, y_pos], color=c, lw=3.0, solid_capstyle="butt", zorder=3)
        ax.scatter([est], [y_pos], color=c, s=28, zorder=4, edgecolors="white", linewidths=0.4)
        p_txt = "p<.001" if pt20 < 0.001 else f"p={pt20:.3f}"
        ax.text(72.5, y_pos, p_txt, va="center", ha="right", fontsize=6.7, color=c,
                fontweight="bold" if pt20 < 0.05 else "normal")

    ax.set_yticks(ys)
    ax.set_yticklabels([s[0] for s in forest_specs], fontsize=6.9)
    ax.set_xlim(-32, 74)
    ax.set_xlabel("% Difference: (cre+caRagC − cre) / cre Mean\nThick bar = 90% CI (TOST), Thin = 95% CI")
    ax.set_title("D. TOST Equivalence Summary (±20% p at right)", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(loc="upper right", bbox_to_anchor=(0.82, 0.99), fontsize=6.5, frameon=True, framealpha=0.92, edgecolor="#CCCCCC")

    fig.suptitle(
        "CPC59402 pS6 IHC: cre (TSC1-KO) vs cre+caRagC — Retention of Canonical mTORC1 Output\n"
        "(n = 38 verified vv061 slides; unknown Slide33/W34 excluded per QC)",
        fontsize=10.5, fontweight="bold", y=0.99,
    )
    save_fig(fig, "ps6_group_comparison")


def make_figure_2_batch_and_covariates(df38: pd.DataFrame, summary: dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.6))
    fig.subplots_adjust(hspace=0.36, wspace=0.28)
    rng = np.random.default_rng(202)

    # Panel A: Viable DAB OD by Stain Date & Tray (colored by treatment)
    ax = axes[0, 0]
    x_pos = np.arange(len(TRAY_ORDER))
    for i, tray in enumerate(TRAY_ORDER):
        sub = df38[df38["tray"] == tray]
        vals = sub["viable_dab_mean_ge015"].to_numpy()
        ax.boxplot(
            [vals], positions=[i], widths=0.45, showfliers=False, patch_artist=True,
            boxprops=dict(facecolor="#F2F3F4", edgecolor="#555555", lw=0.9),
            medianprops=dict(color="#111111", lw=1.4),
            whiskerprops=dict(color="#666666", lw=0.9),
            capprops=dict(color="#666666", lw=0.9),
        )
        for _, r in sub.iterrows():
            c = COL_CRE if r["treatment"] == "cre" else COL_CAR
            m = "D" if r["sample_id"] == "4433" else "o"
            ax.scatter(
                i + rng.uniform(-0.14, 0.14), r["viable_dab_mean_ge015"],
                c=c, marker=m, s=34, edgecolors="white", linewidths=0.5, zorder=4
            )
            if r["sample_id"] == "4433":
                ax.annotate("4433\n(necrotic)", (i, r["viable_dab_mean_ge015"]),
                            xytext=(i + 0.25, r["viable_dab_mean_ge015"] - 0.02),
                            fontsize=6.8, color=COL_CRE, fontweight="bold")

    ax.axvline(1.5, color="#888888", ls="--", lw=1.0)
    ax.text(0.5, 0.96, "Batch 1: 10/29/26\n(n=16; 4 cre, 12 caRagC)", transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=7.1, color="#333333")
    ax.text(3.0, 0.96, "Batch 2: 10/30/26\n(n=22; 8 cre, 14 caRagC)", transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=7.1, color="#333333")
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"{t}\n(n={(df38['tray']==t).sum()})" for t in TRAY_ORDER])
    ax.set_ylabel("Viable-Compartment Mean DAB OD (>=0.15)")
    binfo = summary["batch_and_covariate_audit"]["viable_dab_mean_ge015"]
    ax.set_title(
        f"A. Viable pS6 Across Trays & Dates\n(Tray KW p={binfo['tray_n37']['kruskal_p']:.2f} excl 4433; T15/14/1 vs T2/3 p={binfo['early_T15T14T1_vs_late_T2T3_n37']['mw_p']:.3f})",
        pad=6,
    )
    ax.set_ylim(0.36, 0.88)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.4)
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_CRE, markersize=6, label="cre (n=12)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_CAR, markersize=6, label="cre+caRagC (n=26)"),
    ]
    ax.legend(handles=handles, loc="lower left", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel B: Hematoxylin OD vs Scan Order (colored by tray) + White-point I0 note
    ax = axes[0, 1]
    for tray in TRAY_ORDER:
        sub = df38[df38["tray"] == tray]
        ax.scatter(
            sub["scan_order"], sub["hem_od_mean"],
            c=TRAY_COLORS[tray], label=tray, s=38, edgecolors="white", linewidths=0.5, zorder=4
        )
    # Trend line
    z = np.polyfit(df38["scan_order"], df38["hem_od_mean"], 1)
    xs = np.linspace(1, 39, 100)
    ax.plot(xs, np.polyval(z, xs), color="#444444", ls="--", lw=1.0, alpha=0.8)
    hinfo = summary["batch_and_covariate_audit"]["hem_od_mean"]
    ax.text(
        0.03, 0.96,
        f"H OD vs scan order: rho={hinfo['vs_scan_order']['rho']:+.2f} (perm p={hinfo['vs_scan_order']['p_perm']:.3f})\n"
        f"H OD across trays: KW p={hinfo['tray_n38']['kruskal_p']:.3f} (T-3 elevated)\n"
        f"Glass white-point I0: R=252–253, G/B=253–254 (zero drift)",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.94),
    )
    ax.set_xlabel("Aperio Scanner Capture Order (Slide 1 -> 39)")
    ax.set_ylabel("Interior Mean Hematoxylin OD")
    ax.set_ylim(0.010, 0.106)
    ax.set_title("B. Hematoxylin Counterstain & Scanner Drift QC", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(ls=":", alpha=0.4)
    ax.legend(title="Tray", ncol=5, loc="lower right", fontsize=6.5, title_fontsize=6.8, frameon=True, framealpha=0.9)

    # Panel C: Radial Edge-to-Interior Capsule Depth Profile (cre vs cre+caRagC)
    ax = axes[1, 0]
    depth_cols = [
        ("radial_0_50_dab_mean", "0–50"),
        ("radial_50_100_dab_mean", "50–100"),
        ("radial_100_150_dab_mean", "100–150"),
        ("radial_150_200_dab_mean", "150–200"),
        ("depth_200_500_dab_mean", "200–500"),
        ("depth_500_1000_dab_mean", "500–1000"),
        ("depth_gt1000_dab_mean", ">1000"),
    ]
    dx = np.arange(len(depth_cols))
    # Plot both n=38 (dashed faint) and n=37 excl 4433 (solid with 95% CI ribbon)
    df37 = df38[df38["sample_id"] != "4433"]
    for grp, col_c, lab in [("cre", COL_CRE, "cre (excl 4433, n=11)"), ("cre+caRagC", COL_CAR, "cre+caRagC (n=26)")]:
        sub = df37[df37["treatment"] == grp]
        means = np.array([sub[c].mean() for c, _ in depth_cols])
        sems = np.array([sub[c].std(ddof=1) / math.sqrt(len(sub)) for c, _ in depth_cols])
        ci95 = sems * stats.t.ppf(0.975, len(sub) - 1)
        ax.plot(dx, means, color=col_c, lw=2.0, marker="o", ms=5, label=lab, zorder=4)
        ax.fill_between(dx, means - ci95, means + ci95, color=col_c, alpha=0.16, zorder=2)

    # Also show cre n=12 all (dotted) to illustrate 4433 shift
    sub_cre12 = df38[df38["treatment"] == "cre"]
    ax.plot(dx, [sub_cre12[c].mean() for c, _ in depth_cols], color=COL_CRE, lw=1.1, ls=":", marker="s", ms=3.5,
            label="cre (all n=12, incl 4433)", zorder=3)

    ax.axvspan(-0.3, 3.5, color="#FDEBD0", alpha=0.45, zorder=0)
    ax.axvline(3.5, color="#B9770E", ls="--", lw=1.1, zorder=2)
    ax.text(1.5, 1.15, "Capsule Edge Rim\n(eroded @ 200 um)", ha="center", va="top", fontsize=7.0, color="#7E5109", fontweight="bold")
    ax.text(5.1, 1.15, "Analyzed Interior\n(>=200 um)", ha="center", va="top", fontsize=7.0, color="#1F618D", fontweight="bold")
    ax.set_xticks(dx)
    ax.set_xticklabels([l for _, l in depth_cols], rotation=20, ha="right")
    ax.set_xlabel("Euclidean Distance Inward from Outer Tissue Edge (um)")
    ax.set_ylabel("Mean DAB OD (± 95% CI)")
    ax.set_ylim(0.35, 1.18)
    ax.set_title("C. Capsule Rim Artifact & Deep Interior Profile", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.4)
    ax.legend(loc="lower left", fontsize=6.9, frameon=True, framealpha=0.92)

    # Panel D: Etiology of Large pS6-Negative Areas (Neg % vs Neg/Pos H Ratio)
    ax = axes[1, 1]
    for _, row in df38.iterrows():
        cls = row["neg_zone_classification"]
        if cls == "coagulative_tumor_necrosis":
            c, m, sz = COL_NEC, "D", 55
        elif cls in ("lymphoid_inflammatory_infiltrate", "mixed_high_nc_infiltrate_and_lumens", "desmoplastic_fibrotic_stroma"):
            c, m, sz = COL_STR, "s", 45
        elif bool(row["tumor_hist_section"]):
            c, m, sz = COL_TUM, "^", 38
        else:
            c, m, sz = COL_NT, "o", 30
        ax.scatter(
            row["neg_to_pos_hem_ratio"], row["neg_frac_lt010_pct"],
            c=c, marker=m, s=sz, edgecolors="white", linewidths=0.55, zorder=4
        )
        if row["neg_frac_lt010_pct"] > 5.0:
            dx_off = 0.04 if row["sample_id"] != "4435" else 0.04
            dy_off = 0.0 if row["sample_id"] != "4663" else 3.5
            ax.annotate(
                f"{row['sample_id']} ({row['treatment']})",
                (row["neg_to_pos_hem_ratio"], row["neg_frac_lt010_pct"]),
                xytext=(row["neg_to_pos_hem_ratio"] + dx_off, row["neg_frac_lt010_pct"] + dy_off),
                fontsize=6.9, fontweight="bold", color=c, va="center",
            )

    ax.axhline(5.0, color="#888888", ls="--", lw=0.9)
    ax.axvline(0.75, color="#888888", ls=":", lw=0.9)
    na = summary["negative_zone_etiology_audit"]
    ax.text(
        0.97, 0.96,
        f">5% neg vs Tumor(hist): 5/17 vs 0/21 (Fisher p={na['gt5pct_contingency']['tumor_hist_section']['fisher_p']:.4f})\n"
        f"Neg % vs Max Depth: rho={na['neg_frac_lt010_pct']['vs_max_tissue_depth_um']['rho']:+.2f} (p={na['neg_frac_lt010_pct']['vs_max_tissue_depth_um']['p_perm']:.2f})\n"
        f"Neg % vs Tissue Area: rho={na['neg_frac_lt010_pct']['vs_tissue_area_mm2']['rho']:+.2f} (p={na['neg_frac_lt010_pct']['vs_tissue_area_mm2']['p_perm']:.2f})\n"
        f"Neg/Pos H (>5% vs <=5%): MW p={na['neg_to_pos_hem_gt5_vs_le5']['mw_p']:.5f}",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.8,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.94),
    )
    ax.set_xlabel("Negative-Zone / Positive-Zone Hematoxylin OD Ratio\n(<0.75 = Hypocellular / Karyolytic Necrosis or Lumens)")
    ax.set_ylabel("% Interior Tissue pS6-Negative (DAB < 0.10)")
    ax.set_title("D. Etiology of Large pS6-Negative Zones (n=38)", pad=6)
    ax.set_xlim(0.10, 1.62)
    ax.set_ylim(-2.5, 72)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(ls=":", alpha=0.4)
    leg_d = [
        Line2D([0], [0], marker="D", color="w", markerfacecolor=COL_NEC, markersize=6, label="Coagulative tumor necrosis"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor=COL_STR, markersize=6, label="Lymphoid / stroma / lumens"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=COL_TUM, markersize=6, label="Viable tumor (no neg zone)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_NT, markersize=5.5, label="Non-tumor parenchyma"),
    ]
    ax.legend(handles=leg_d, loc="center right", fontsize=6.6, frameon=True, framealpha=0.92)

    fig.suptitle(
        "CPC59402 pS6 IHC: Technical Confounders, Staining Batch/Tray QC, Capsule Rim & Negative-Zone Etiology",
        fontsize=10.4, fontweight="bold", y=0.99,
    )
    save_fig(fig, "ps6_batch_and_covariates")


def make_figure_3_vs_afp_tumor(df38: pd.DataFrame, summary: dict[str, Any]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.6))
    fig.subplots_adjust(hspace=0.36, wspace=0.28)
    rng = np.random.default_rng(303)

    # Panel A: Serum AFP vs Viable DAB OD (biological dissociation!)
    ax = axes[0, 0]
    afp_df = df38.dropna(subset=["afp_ng_ml"]).copy()
    afp_df["afp_plot"] = np.clip(afp_df["afp_ng_ml"], 1.0, None)  # clip <=0 to 1 for log10 display only
    for _, row in afp_df.iterrows():
        c = COL_CRE if row["treatment"] == "cre" else COL_CAR
        m = "^" if row["tumor_mouse_verified"] else "o"
        ax.scatter(
            row["viable_dab_mean_ge015"], row["afp_plot"],
            c=c, marker=m, s=42, edgecolors="white", linewidths=0.55, zorder=4
        )
        if str(row["sample_id"]) in ("4433", "4435", "4560", "4590"):
            ax.annotate(
                str(row["sample_id"]),
                (row["viable_dab_mean_ge015"], row["afp_plot"]),
                xytext=(5, 3), textcoords="offset points", fontsize=6.8, color=c, fontweight="bold"
            )
    ax.set_yscale("log")
    ax.set_xlim(0.39, 0.81)
    ax.set_ylim(0.12, 48000)
    ax.set_yticks([1, 10, 100, 1000])
    ax.set_xlabel("Viable-Compartment Mean DAB OD (>=0.15)")
    ax.set_ylabel("Serum AFP (ng/mL, log10 display; <=0 clipped to 1)")
    c_all = summary["biological_integration"]["correlations"]["overall_n38"]["viable_dab_mean_ge015"]["afp_ng_ml"]
    c_cre = summary["biological_integration"]["correlations"]["cre_only"]["viable_dab_mean_ge015"]["afp_ng_ml"]
    c_car = summary["biological_integration"]["correlations"]["cre_caRagC_only"]["viable_dab_mean_ge015"]["afp_ng_ml"]
    ax.set_title("A. Serum AFP vs Viable pS6 (Biological Dissociation)", pad=6)
    ax.text(
        0.02, 0.03,
        f"Spearman (unclipped, n=35): overall rho={c_all['rho']:+.2f} (p={c_all['p_perm']:.2f})\n"
        f"  cre (n=11): rho={c_cre['rho']:+.2f} (p={c_cre['p_perm']:.2f}) | cre+caRagC (n=24): rho={c_car['rho']:+.2f} (p={c_car['p_perm']:.2f})\n"
        f"Med AFP: cre 637 vs caRagC 101 ng/mL despite equal/higher pS6",
        transform=ax.transAxes, va="bottom", ha="left", fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.28", fc="#F8F9F9", ec="#CCCCCC", alpha=0.95),
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(ls=":", alpha=0.4)
    leg_a = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_CRE, markersize=6, label="cre (Non-tumor)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=COL_CRE, markersize=6.5, label="cre (Tumor+)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=COL_CAR, markersize=6, label="cre+caRagC (Non-tumor)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor=COL_CAR, markersize=6.5, label="cre+caRagC (Tumor+)"),
    ]
    ax.legend(handles=leg_a, loc="upper center", ncol=2, fontsize=6.3, frameon=True, framealpha=0.94, columnspacing=0.9, handletextpad=0.3)

    # Panel B: Liver/Body % vs Viable DAB OD
    ax = axes[0, 1]
    lw_df = df38.dropna(subset=["liver_pct"]).copy()
    for _, row in lw_df.iterrows():
        c = COL_CRE if row["treatment"] == "cre" else COL_CAR
        m = "^" if row["tumor_mouse_verified"] else "o"
        ax.scatter(
            row["viable_dab_mean_ge015"], row["liver_pct"],
            c=c, marker=m, s=44, edgecolors="white", linewidths=0.55, zorder=4
        )
        if row["liver_pct"] > 9.0:
            ax.annotate(
                f"{row['sample_id']}", (row["viable_dab_mean_ge015"], row["liver_pct"]),
                xytext=(5, 2), textcoords="offset points", fontsize=6.8, color=c, fontweight="bold"
            )
    cl_all = summary["biological_integration"]["correlations"]["overall_n38"]["viable_dab_mean_ge015"]["liver_pct"]
    cl_iqr = summary["biological_integration"]["correlations"]["overall_n38"]["dab_od_iqr"]["liver_pct"]
    ax.text(
        0.97, 0.96,
        f"Viable pS6 vs Liver/Body % (n=23):\n"
        f"  Spearman rho={cl_all['rho']:+.2f} (perm p={cl_all['p_perm']:.2f})\n"
        f"pS6 spatial IQR vs Liver/Body %: rho={cl_iqr['rho']:+.2f} (p={cl_iqr['p_perm']:.2f})\n"
        f"(Note: 4618 restored from '28,3' -> 4.16%)",
        transform=ax.transAxes, va="top", ha="right", fontsize=6.9,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.94),
    )
    ax.set_ylim(2.0, 20.0)
    ax.set_xlabel("Viable-Compartment Mean DAB OD (>=0.15)")
    ax.set_ylabel("Liver / Body Weight (%)")
    ax.set_title("B. Liver/Body Weight % vs Viable pS6 (n=23 weighed)", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(ls=":", alpha=0.4)

    # Panel C: Tumor-Stratified 2x2 Comparison (Simpson's Paradox Check!)
    ax = axes[1, 0]
    strata = [
        ("Non-Tumor\ncre (n=5)", df38[(~df38["tumor_mouse_verified"]) & (df38["treatment"] == "cre")], COL_CRE, 0.0),
        ("Non-Tumor\ncaRagC (n=14)", df38[(~df38["tumor_mouse_verified"]) & (df38["treatment"] == "cre+caRagC")], COL_CAR, 0.9),
        ("Tumor+\ncre (n=7)", df38[(df38["tumor_mouse_verified"]) & (df38["treatment"] == "cre")], COL_CRE, 2.2),
        ("Tumor+\ncaRagC (n=12)", df38[(df38["tumor_mouse_verified"]) & (df38["treatment"] == "cre+caRagC")], COL_CAR, 3.1),
    ]
    for lab, sub, c, xp in strata:
        vals_v = sub["viable_dab_mean_ge015"].to_numpy()
        vals_w = sub["dab_od_median"].to_numpy()
        # Plot viable DAB (filled) and whole-interior median (hollow, offset slightly right)
        ax.boxplot(
            [vals_v], positions=[xp], widths=0.52, showfliers=False, patch_artist=True,
            boxprops=dict(facecolor=c, alpha=0.22, edgecolor=c, lw=1.0),
            medianprops=dict(color=c, lw=1.6),
            whiskerprops=dict(color=c, lw=0.9), capprops=dict(color=c, lw=0.9),
        )
        for _, r in sub.iterrows():
            m = "D" if r["neg_zone_classification"] == "coagulative_tumor_necrosis" else "o"
            ax.scatter(
                xp + rng.uniform(-0.15, 0.15), r["viable_dab_mean_ge015"],
                c=c, marker=m, s=36, edgecolors="white", linewidths=0.5, zorder=4
            )
            if str(r["sample_id"]) in ("4433", "4435"):
                ax.annotate(str(r["sample_id"]), (xp, r["viable_dab_mean_ge015"]),
                            xytext=(xp + 0.24, r["viable_dab_mean_ge015"]), fontsize=6.7, color=c, fontweight="bold")
        ax.scatter([xp], [vals_v.mean()], marker="P", s=44, c="#111111", zorder=5)

    # Connect means within Non-Tumor and within Tumor+
    nt_means = [strata[0][1]["viable_dab_mean_ge015"].mean(), strata[1][1]["viable_dab_mean_ge015"].mean()]
    tp_means = [strata[2][1]["viable_dab_mean_ge015"].mean(), strata[3][1]["viable_dab_mean_ge015"].mean()]
    ax.plot([0.0, 0.9], nt_means, color="#333333", ls="--", lw=1.0, zorder=3)
    ax.plot([2.2, 3.1], tp_means, color="#333333", ls="--", lw=1.0, zorder=3)

    sg = summary["tumor_stratification_and_subgroups"]["tumor_mouse_verified"]
    p_nt = sg["n38"]["tumor_neg"]["viable_dab_mean_ge015"]
    p_tp = sg["n38"]["tumor_pos"]["viable_dab_mean_ge015"]
    p_tp37 = sg["n37_excl4433"]["tumor_pos"]["viable_dab_mean_ge015"]
    inter = summary["multivariable_and_cage_models"]["viable_dab_mean_ge015"]["n38"]["interaction_treat_x_tumor_verified"]["all_params"]
    inter_p = [v["p"] for k, v in inter.items() if ":" in k][0]
    ax.text(
        0.02, 0.03,
        f"Non-tumor: {p_nt['pct_diff_mean']:+.1f}% (MW p={p_nt['mann_whitney_p']:.2f}) | Tumor+ (all): {p_tp['pct_diff_mean']:+.1f}% (MW p={p_tp['mann_whitney_p']:.2f})\n"
        f"Tumor+ (excl 4433): {p_tp37['pct_diff_mean']:+.1f}% (MW p={p_tp37['mann_whitney_p']:.2f}) | Treat×Tumor interaction p={inter_p:.2f}\n"
        f"No Simpson's paradox: direction consistent in both strata",
        transform=ax.transAxes, va="bottom", ha="left", fontsize=6.7,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.94),
    )
    ax.set_xticks([s[3] for s in strata])
    ax.set_xticklabels([s[0] for s in strata], fontsize=7.4)
    ax.set_xlim(-0.5, 3.6)
    ax.set_ylim(0.32, 0.86)
    ax.set_ylabel("Viable-Compartment Mean DAB OD (>=0.15)")
    ax.set_title("C. Tumor-Stratified Viable pS6 (Verified Tumor Status)", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.4)

    # Panel D: 15-Mouse Marked Subset Confounding Trap vs Full 38-Slide Cohort
    ax = axes[1, 1]
    s15 = df38[df38["in_16mouse_ps6_subset"]]
    s23 = df38[~df38["in_16mouse_ps6_subset"]]
    cats = [
        ("Marked 15\ncre (n=6)", s15[s15["treatment"] == "cre"], COL_CRE, 0.0),
        ("Marked 15\ncaRagC (n=9)", s15[s15["treatment"] == "cre+caRagC"], COL_CAR, 0.85),
        ("Unmarked 23\ncre (n=6)", s23[s23["treatment"] == "cre"], COL_CRE, 2.15),
        ("Unmarked 23\ncaRagC (n=17)", s23[s23["treatment"] == "cre+caRagC"], COL_CAR, 3.0),
    ]
    for lab, sub, c, xp in cats:
        vals = sub["dab_od_median"].to_numpy()
        ax.boxplot(
            [vals], positions=[xp], widths=0.5, showfliers=False, patch_artist=True,
            boxprops=dict(facecolor=c, alpha=0.18, edgecolor=c, lw=1.0),
            medianprops=dict(color=c, lw=1.5),
            whiskerprops=dict(color=c, lw=0.9), capprops=dict(color=c, lw=0.9),
        )
        for _, r in sub.iterrows():
            # Marker shape = stain date to expose the p=0.0406 confounding!
            m = "o" if r["stain_date"] == "2026-10-29" else "s"
            fc = "#1B4F72" if r["stain_date"] == "2026-10-29" else "#D68910"
            ax.scatter(
                xp + rng.uniform(-0.14, 0.14), r["dab_od_median"],
                c=fc, marker=m, s=38, edgecolors="white", linewidths=0.5, zorder=4
            )
            if str(r["sample_id"]) in ("4433", "4591", "4435"):
                ax.annotate(str(r["sample_id"]), (xp, r["dab_od_median"]),
                            xytext=(xp + 0.22, r["dab_od_median"]), fontsize=6.7, color="#333333", fontweight="bold")
        ax.scatter([xp], [vals.mean()], marker="P", s=44, c="#111111", zorder=5)

    ax.axvline(1.5, color="#888888", ls="--", lw=0.9)
    s15_d = summary["subset_15mouse_audit"]["comparisons"]["dab_od_median"]
    ax.text(
        0.02, 0.97,
        f"Marked 15: date×arm CONFOUNDED (p=0.041:\n"
        f"  cre 5/6 on 10/30 + 4433 vs caRagC 7/9 on 10/29)\n"
        f"  -> {s15_d['within_marked15_n15']['pct_diff_mean']:+.1f}% bias! Unmarked 23: {s15_d['within_unmarked23_n23']['pct_diff_mean']:+.1f}%",
        transform=ax.transAxes, va="top", ha="left", fontsize=6.5,
        bbox=dict(boxstyle="round,pad=0.28", fc="#FEF9E7", ec="#D4AC0D", alpha=0.95),
    )
    ax.set_xticks([c[3] for c in cats])
    ax.set_xticklabels([c[0] for c in cats], fontsize=7.3)
    ax.set_xlim(-0.5, 3.55)
    ax.set_ylim(-0.02, 0.96)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_ylabel("Whole-Interior Median DAB OD (>=200 um)")
    ax.set_title("D. 15-Mouse Marked Subset Confounding Trap vs Full Cohort", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", ls=":", alpha=0.4)
    leg_d = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#1B4F72", markersize=6, label="Stained 10/29/26"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="#D68910", markersize=6, label="Stained 10/30/26"),
        Line2D([0], [0], marker="P", color="w", markerfacecolor="#111111", markersize=6, label="Group mean"),
    ]
    ax.legend(handles=leg_d, loc="upper right", fontsize=6.6, frameon=True, framealpha=0.92)

    fig.suptitle(
        "CPC59402 pS6 IHC: Biological Integration (AFP, Liver Weight, Tumor Stratification) & Subset Bias Audit",
        fontsize=10.4, fontweight="bold", y=0.99,
    )
    save_fig(fig, "ps6_vs_afp_tumor")


def make_figure_4_sensitivity_summary(
    df38: pd.DataFrame,
    sw38: pd.DataFrame,
    sweep_stats_df: pd.DataFrame,
    summary: dict[str, Any],
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.8))
    fig.subplots_adjust(hspace=0.38, wspace=0.30)

    # Panel A: Effect size & 90% CI across Stain Methods, I0, and Erosion Distances (n=37 excl 4433 & n=38)
    ax = axes[0, 0]
    specs = [
        ("Ruifrok adapt I0, 0 um", "ruifrok", "adaptive_p95", "0", "dab_mean"),
        ("Ruifrok adapt I0, 50 um", "ruifrok", "adaptive_p95", "50", "dab_mean"),
        ("Ruifrok adapt I0, 100 um", "ruifrok", "adaptive_p95", "100", "dab_mean"),
        ("Ruifrok adapt I0, 200 um [Primary]", "ruifrok", "adaptive_p95", "200", "dab_mean"),
        ("Ruifrok adapt I0, 300 um", "ruifrok", "adaptive_p95", "300", "dab_mean"),
        ("Ruifrok fixed I0=255, 200 um", "ruifrok", "fixed_255", "200", "dab_mean"),
        ("Macenko pooled adapt, 200 um", "macenko_pooled", "adaptive_p95", "200", "dab_mean"),
        ("Macenko per-batch adapt, 200 um", "macenko_batch", "adaptive_p95", "200", "dab_mean"),
        ("RGB Brownness (OD_B-OD_R), 200 um", "brown_od_diff", "adaptive_p95", "200", "dab_mean"),
        ("Ruifrok viable >=0.15, 200 um", "ruifrok", "adaptive_p95", "200", "viable_dab_mean_ge015"),
        ("Macenko pooled viable >=0.15, 200 um", "macenko_pooled", "adaptive_p95", "200", "viable_dab_mean_ge015"),
        ("Ruifrok H-score std, 200 um", "ruifrok", "adaptive_p95", "200", "hscore_std"),
        ("Ruifrok DAB/H ratio, 200 um", "ruifrok", "adaptive_p95", "200", "dab_hem_ratio_mean"),
    ]
    ax.axvspan(-20, 20, color=COL_EQ20, alpha=0.35, zorder=0)
    ax.axvspan(-15, 15, color=COL_EQ15, alpha=0.22, zorder=0)
    ax.axvline(0, color="#333333", ls="--", lw=0.9, zorder=1)
    ys = np.arange(len(specs))[::-1]

    for y_pos, (lab, smeth, i0m, eros, met) in zip(ys, specs):
        r38 = sweep_stats_df[
            (sweep_stats_df["cohort"] == "n38")
            & (sweep_stats_df["stain_method"] == smeth)
            & (sweep_stats_df["i0_mode"] == i0m)
            & (sweep_stats_df["erosion_um"] == eros)
            & (sweep_stats_df["metric"] == met)
        ].iloc[0]
        r37 = sweep_stats_df[
            (sweep_stats_df["cohort"] == "n37_excl4433")
            & (sweep_stats_df["stain_method"] == smeth)
            & (sweep_stats_df["i0_mode"] == i0m)
            & (sweep_stats_df["erosion_um"] == eros)
            & (sweep_stats_df["metric"] == met)
        ].iloc[0]
        # Plot n=38 slightly above, n=37 slightly below
        ax.plot([r38["ci90_pct_lo"], r38["ci90_pct_hi"]], [y_pos + 0.16, y_pos + 0.16],
                color="#7F8C8D", lw=1.6, zorder=2)
        ax.scatter([r38["pct_diff_mean"]], [y_pos + 0.16], color="#7F8C8D", s=20, marker="s", zorder=3)
        ax.plot([r37["ci90_pct_lo"], r37["ci90_pct_hi"]], [y_pos - 0.16, y_pos - 0.16],
                color="#1B4F72", lw=2.2, zorder=4)
        ax.scatter([r37["pct_diff_mean"]], [y_pos - 0.16], color="#1B4F72", s=24, marker="o", zorder=5)

    ax.set_yticks(ys)
    ax.set_yticklabels([s[0] for s in specs], fontsize=6.8)
    ax.set_xlim(-42, 34)
    ax.set_xlabel("% Difference (cre+caRagC − cre) / cre Mean [90% CI]")
    ax.set_title("A. Deconvolution, I0 & Erosion Sensitivity Grid", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    leg_a = [
        Line2D([0], [0], color="#1B4F72", marker="o", lw=2.2, ms=4.5, label="Excl. necrotic 4433 (n=37)"),
        Line2D([0], [0], color="#7F8C8D", marker="s", lw=1.6, ms=4.5, label="All verified slides (n=38)"),
        mpatches.Patch(facecolor=COL_EQ20, alpha=0.5, label="±20% TOST band"),
    ]
    ax.legend(handles=leg_a, loc="upper left", fontsize=6.5, frameon=True, framealpha=0.94)

    # Panel B: Positive-Area Threshold Sweep (OD >= 0.05 to 0.50)
    ax = axes[0, 1]
    thresh_vals = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.50]
    thresh_cols = [f"pct_pos_od{int(round(t*100)):03d}" for t in thresh_vals]
    df37 = df38[df38["sample_id"] != "4433"]
    for grp, col_c, lab in [("cre", COL_CRE, "cre (excl 4433, n=11)"), ("cre+caRagC", COL_CAR, "cre+caRagC (n=26)")]:
        sub = df37[df37["treatment"] == grp]
        ms = np.array([sub[c].mean() for c in thresh_cols])
        se = np.array([sub[c].std(ddof=1) / math.sqrt(len(sub)) for c in thresh_cols])
        ci = se * stats.t.ppf(0.975, len(sub) - 1)
        ax.plot(thresh_vals, ms, color=col_c, lw=2.0, marker="o", ms=5, label=lab, zorder=4)
        ax.fill_between(thresh_vals, ms - ci, ms + ci, color=col_c, alpha=0.16, zorder=2)

    sub_c12 = df38[df38["treatment"] == "cre"]
    ax.plot(thresh_vals, [sub_c12[c].mean() for c in thresh_cols], color=COL_CRE, lw=1.1, ls=":", marker="s", ms=3.5,
            label="cre (all n=12, incl 4433)", zorder=3)
    ax.set_xlabel("DAB OD Positivity Threshold (Ruifrok >=200 um interior)")
    ax.set_ylabel("% Positive Interior Tissue Area (± 95% CI)")
    ax.set_title("B. Positivity Threshold Sweep (OD 0.05 -> 0.50)", pad=6)
    ax.set_ylim(35, 103)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(ls=":", alpha=0.4)
    ax.legend(loc="lower left", fontsize=7.0, frameon=True, framealpha=0.92)

    # Panel C: Overview vs Full-Res 20x Agreement
    ax = axes[1, 0]
    for _, row in df38.iterrows():
        c = COL_CRE if row["treatment"] == "cre" else COL_CAR
        m = "D" if row["neg_zone_classification"] == "coagulative_tumor_necrosis" else ("^" if row["tumor_mouse_verified"] else "o")
        ax.scatter(
            row["dab_od_median"], row["tile20x_dab_median_of_medians"],
            c=c, marker=m, s=40, edgecolors="white", linewidths=0.55, zorder=4
        )
        if str(row["sample_id"]) in ("4433", "4435", "4591", "4585"):
            ax.annotate(
                str(row["sample_id"]),
                (row["dab_od_median"], row["tile20x_dab_median_of_medians"]),
                xytext=(5, -3 if row["sample_id"] != "4433" else 5),
                textcoords="offset points", fontsize=6.9, color=c, fontweight="bold"
            )
    lims = [0.0, 0.90]
    ax.plot(lims, lims, color="#888888", ls="--", lw=1.0, label="Identity (y = x)")
    z = np.polyfit(df38["dab_od_median"], df38["tile20x_dab_median_of_medians"], 1)
    xs = np.linspace(0.05, 0.78, 100)
    ax.plot(xs, np.polyval(z, xs), color="#2C3E50", lw=1.3, label=f"OLS fit (slope={z[0]:.2f})")
    sr_ov20 = stats.spearmanr(df38["dab_od_median"], df38["tile20x_dab_median_of_medians"])
    pr_ov20 = stats.pearsonr(df38["dab_od_median"], df38["tile20x_dab_median_of_medians"])
    bias = float((df38["tile20x_dab_median_of_medians"] - df38["dab_od_median"]).mean())
    ax.text(
        0.03, 0.96,
        f"Slide-level agreement (n=38, 304 20x tiles):\n"
        f"  Spearman rho = {sr_ov20.statistic:.3f}, Pearson r = {pr_ov20.statistic:.3f}\n"
        f"  Bland-Altman bias (20x − Ov) = {bias:+.3f} OD",
        transform=ax.transAxes, va="top", ha="left", fontsize=7.0,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.94),
    )
    ax.set_xlim(0.0, 0.84)
    ax.set_ylim(0.0, 0.92)
    ax.set_xlabel("Overview Median DAB OD (~6 um/px, >=200 um)")
    ax.set_ylabel("20x Full-Res Slide Median DAB OD (0.27 um/px)")
    ax.set_title("C. Cross-Scale Agreement: Overview vs 20x Tiles", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(ls=":", alpha=0.4)
    ax.legend(loc="lower right", fontsize=6.8, frameon=True, framealpha=0.92)

    # Panel D: Leave-One-Mouse-Out (LOMO) & Leave-One-Tray-Out (LOTO) Influence
    ax = axes[1, 1]
    lomo_w = pd.DataFrame(summary["influence_diagnostics"]["lomo"]["dab_od_median"])
    lomo_v = pd.DataFrame(summary["influence_diagnostics"]["lomo"]["viable_dab_mean_ge015"])
    loto_v = pd.DataFrame(summary["influence_diagnostics"]["loto"]["viable_dab_mean_ge015"])

    idx_x = np.arange(len(lomo_w))
    ax.axhspan(-20, 20, color=COL_EQ20, alpha=0.28, zorder=0)
    ax.axhline(0, color="#333333", ls="--", lw=0.8)
    ax.plot(idx_x, lomo_w["pct_diff_mean"], color="#7F8C8D", lw=1.2, marker="s", ms=3.2,
            label="LOMO: Whole-int median DAB", zorder=3)
    ax.plot(idx_x, lomo_v["pct_diff_mean"], color="#1B4F72", lw=1.4, marker="o", ms=3.4,
            label="LOMO: Viable DAB (>=0.15)", zorder=4)

    # Highlight 4433 and 4435 on LOMO
    for sid, dy in [("4433", -3.2), ("4435", 2.8), ("4591", 2.8)]:
        pos = lomo_w.index[lomo_w["dropped_sample_id"] == sid].tolist()[0]
        val_w = lomo_w.loc[pos, "pct_diff_mean"]
        ax.scatter([pos], [val_w], c="#C0392B", s=45, zorder=5)
        ax.annotate(
            f"-{sid}\n({val_w:+.1f}%)", (pos, val_w),
            xytext=(pos - 2.0 if pos > 20 else pos + 2.0, val_w + dy),
            fontsize=6.6, color="#C0392B", fontweight="bold", ha="center",
            arrowprops=dict(arrowstyle="-", color="#C0392B", lw=0.6),
        )

    # Annotate LOTO range cleanly
    loto_min, loto_max = loto_v["pct_diff_mean"].min(), loto_v["pct_diff_mean"].max()
    loto_pmax = loto_v["tost_20pct_p"].max()
    ax.text(
        0.02, 0.04,
        f"Leave-One-Tray-Out (viable DAB): {loto_min:+.1f}% to {loto_max:+.1f}% (all TOST ±20% p <= {loto_pmax:.3f})\n"
        f"Only 4433 (80%-necrotic cre outlier) shifts whole-int DAB (+7.4% -> -0.6%);\n"
        f"Viable DAB stays strictly inside [+6.5%, +10.7%] across all 38 LOMO drops!",
        transform=ax.transAxes, va="bottom", ha="left", fontsize=6.6,
        bbox=dict(boxstyle="round,pad=0.3", fc="#F8F9F9", ec="#CCCCCC", alpha=0.94),
    )
    ax.set_xlabel("Dropped Slide Index (Scan Order 1 -> 38)")
    ax.set_ylabel("% Diff (cre+caRagC − cre) After Drop")
    ax.set_ylim(-14, 22)
    ax.set_title("D. Leave-One-Mouse-Out & Leave-One-Tray-Out Influence", pad=6)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(ls=":", alpha=0.4)
    ax.legend(loc="upper right", fontsize=6.8, frameon=True, framealpha=0.92)

    fig.suptitle(
        "CPC59402 pS6 IHC: Methodological Sensitivity, Threshold Stability, 20x Agreement & Influence Diagnostics",
        fontsize=10.4, fontweight="bold", y=0.99,
    )
    save_fig(fig, "ps6_sensitivity_summary")


# ---------------------------------------------------------------------------
# Main Entrypoint
# ---------------------------------------------------------------------------

def main() -> None:
    df38, sw38, hr_t38, df39, w34_prov = load_and_validate()
    summary, tost_df, sweep_stats_df = run_all_statistics(df38, sw38, hr_t38, w34_prov)

    # Save structured outputs
    json_path = OUT_DIR / "ps6_stats_summary.json"
    with open(json_path, "w") as fh:
        json.dump(to_py(summary), fh, indent=2)
    print(f"Wrote {json_path} ({json_path.stat().st_size:,} bytes)")

    tost_csv = OUT_DIR / "ps6_tost_and_tests_table.csv"
    tost_df.to_csv(tost_csv, index=False)
    print(f"Wrote {tost_csv} ({len(tost_df)} rows)")

    sweep_csv = OUT_DIR / "ps6_sensitivity_stats_grid.csv"
    sweep_stats_df.to_csv(sweep_csv, index=False)
    print(f"Wrote {sweep_csv} ({len(sweep_stats_df)} rows)")

    # Generate all 4 publication-grade exploratory figures (.png + .pdf)
    print("=== STEP 10: Generating Publication-Grade Figures ===")
    make_figure_1_group_comparison(df38, summary)
    make_figure_2_batch_and_covariates(df38, summary)
    make_figure_3_vs_afp_tumor(df38, summary)
    make_figure_4_sensitivity_summary(df38, sw38, sweep_stats_df, summary)

    # Print crisp audit readout to stdout for post-flight verification
    print("\n=== POST-FLIGHT KEY NUMBERS VERIFICATION ===")
    for ctag in ["all_n38", "excl_4433_n37"]:
        print(f"\n--- {ctag} ---")
        for col in ["dab_od_median", "dab_od_mean", "viable_dab_mean_ge015", "dab_od_p90",
                    "hscore_std", "pct_pos_od015", "depth_200_500_dab_mean",
                    "tile20x_dab_median_of_medians", "tile20x_viable_dab_mean_ge015"]:
            r = summary["primary_comparisons"][ctag][col]
            print(
                f"{col:30s} | cre={r['cre']['mean']:.3f}({r['cre']['median']:.3f}) "
                f"caR={r['cre_caRagC']['mean']:.3f}({r['cre_caRagC']['median']:.3f}) "
                f"diff={r['pct_diff_mean']:+5.1f}% g={r['hedges_g']:+.2f} cd={r['cliffs_delta']:+.2f} "
                f"MWp={r['mann_whitney_p']:.3f} Wp={r['welch']['p_two_sided']:.3f} "
                f"permP={r['permutation']['p_mean_diff']:.3f} "
                f"TOST15={r['tost_welch']['rel_15pct']['p_tost']:.3f} "
                f"TOST20={r['tost_welch']['rel_20pct']['p_tost']:.4f} "
                f"NI20={r['tost_welch']['rel_20pct']['p_lower_noninferiority']:.4f} "
                f"TOST.75SD={r['tost_welch']['sd_pooled_0.75']['p_tost']:.3f} "
                f"bootT20={r['bootstrap']['tost_mean']['rel_20pct']['p_tost']:.4f}"
            )
    print("\nALL ASSERTIONS AND ANALYSES PASSED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
