#!/usr/bin/env python3
"""
05_vv011_stats_and_plots.py
===========================
Strict mouse-level statistical inference, Zhang et al. (JCI 2026) CK19 head-to-head
evaluation, pathologist (CPC17100/CPC19000) concordance & full vv011 cohort audit,
adversarial sensitivity / leave-one-mouse-out / tray-confounding checks, and
publication-grade figures for the CPC35142 (vv011) 5-stain IHC + H&E reanalysis.

Conventions: .living/conventions/robust-analysis/analysis-conventions.md
- Strict execution: explicit assertions on row counts, IDs, zero excluded slides.
- Mouse = unit of analysis (zero block-level pseudoreplication); explicit sensitivity
  for dKO_all vs dKO_nontumor, area-weighted (_aw) vs unweighted (_uw) block means,
  block-level cluster-robust OLS & MixedLM (1|mouse), and tile-level MixedLM.
- Exact non-parametric tests + exact combinatorial & 10,000-permutation nulls
  (fixed seed = 20260401) + Cliff's delta + Hedges' g.
"""

from __future__ import annotations

import itertools
import json
import math
import warnings
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.gridspec as gridspec
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf

# ---------------------------------------------------------------------------
# Paths, Constants, Palette
# ---------------------------------------------------------------------------
BASE_DIR = Path(os.environ.get("FIGS3_ROOT", Path(__file__).resolve().parent.parent))
REPO_ROOT = Path(os.environ.get("TSC_PAPER_ROOT", BASE_DIR.parent))
DATA_DIR = BASE_DIR / "data"
OUT_DIR = BASE_DIR / "outputs"
FIG_DIR = BASE_DIR / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

SEED = 20260401
N_PERMS = 10_000

# Publication colorblind-safe Okabe-Ito / Nature-inspired palette
PAL = {
    "WT": "#2B6CB0",               # Steel blue
    "Tsc1_LKO": "#C53030",         # Crimson red
    "dKO_nontumor": "#2F855A",     # Forest green
    "dKO_escaper_HCC": "#D69E2E",  # Amber gold
    "TFE3 KO": "#805AD5",          # Muted purple
    "gray_dark": "#2D3748",
    "gray_mid": "#718096",
    "gray_light": "#EDF2F7",
    "necrosis": "#6B46C1",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.0,
    "axes.titlesize": 10.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.85,
    "ytick.major.width": 0.85,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
})


# ---------------------------------------------------------------------------
# Statistical Primitives (Exact + 10,000-Perm + Effect Sizes + Mixed Models)
# ---------------------------------------------------------------------------
def cliffs_delta(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x, y = x[~np.isnan(x)], y[~np.isnan(y)]
    assert len(x) > 0 and len(y) > 0
    diff = x[:, None] - y[None, :]
    return float((np.sum(diff > 0) - np.sum(diff < 0)) / (len(x) * len(y)))


def cliffs_magnitude(d: float) -> str:
    ad = abs(d)
    if ad < 0.147:
        return "negligible"
    if ad < 0.33:
        return "small"
    if ad < 0.474:
        return "medium"
    return "large"


def hedges_g(x: np.ndarray, y: np.ndarray) -> float:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x, y = x[~np.isnan(x)], y[~np.isnan(y)]
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return float("nan")
    s1 = float(np.var(x, ddof=1))
    s2 = float(np.var(y, ddof=1))
    df = n1 + n2 - 2
    sp = math.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / df)
    if sp == 0.0:
        return 0.0
    d = (float(np.mean(x)) - float(np.mean(y))) / sp
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    return float(d * J)


def exact_and_mc_perm_two_group(
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    n_perms: int = N_PERMS,
) -> dict:
    """Two-sided permutation test of difference in means & medians:
    computes EXACT exhaustive randomization p when C(n, n1) <= 20,000,
    AND 10,000-perm Monte Carlo p with (1 + k)/(1 + B) Phipson-Smyth bound."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x, y = x[~np.isnan(x)], y[~np.isnan(y)]
    n1, n2 = len(x), len(y)
    n = n1 + n2
    pooled = np.concatenate([x, y])
    obs_mean = abs(float(np.mean(x) - np.mean(y)))
    obs_med = abs(float(np.median(x) - np.median(y)))

    # Exact exhaustive enumeration if feasible
    n_comb = math.comb(n, n1)
    exact_mean_p = None
    exact_med_p = None
    if n_comb <= 20_000:
        ge_mean = 0
        ge_med = 0
        total_sum = float(np.sum(pooled))
        idx_all = set(range(n))
        for comb in itertools.combinations(range(n), n1):
            c_idx = list(comb)
            o_idx = list(idx_all - set(comb))
            s1 = float(np.sum(pooled[c_idx]))
            m1 = s1 / n1
            m2 = (total_sum - s1) / n2
            if abs(m1 - m2) >= obs_mean - 1e-12:
                ge_mean += 1
            med_diff = abs(float(np.median(pooled[c_idx]) - np.median(pooled[o_idx])))
            if med_diff >= obs_med - 1e-12:
                ge_med += 1
        exact_mean_p = ge_mean / n_comb
        exact_med_p = ge_med / n_comb

    # 10,000 Monte Carlo permutations (fixed RNG)
    # Vectorized permutation draw
    perms = np.argsort(rng.random((n_perms, n)), axis=1)
    g1 = pooled[perms[:, :n1]]
    g2 = pooled[perms[:, n1:]]
    diff_means = np.abs(g1.mean(axis=1) - g2.mean(axis=1))
    diff_meds = np.abs(np.median(g1, axis=1) - np.median(g2, axis=1))
    mc_mean_p = float((1 + np.sum(diff_means >= obs_mean - 1e-12)) / (1 + n_perms))
    mc_med_p = float((1 + np.sum(diff_meds >= obs_med - 1e-12)) / (1 + n_perms))

    # Mann-Whitney U (exact when no ties, auto otherwise)
    has_ties = len(np.unique(pooled)) < n
    mw_method = "asymptotic" if has_ties else "exact"
    mw = stats.mannwhitneyu(x, y, alternative="two-sided", method=mw_method)

    # Minimum attainable exact two-sided p for (n1, n2) without ties
    min_exact_p = min(1.0, 2.0 / n_comb)

    return {
        "n_a": int(n1),
        "n_b": int(n2),
        "mean_a": float(np.mean(x)),
        "mean_b": float(np.mean(y)),
        "median_a": float(np.median(x)),
        "median_b": float(np.median(y)),
        "diff_mean": float(np.mean(x) - np.mean(y)),
        "diff_median": float(np.median(x) - np.median(y)),
        "mwu_u": float(mw.statistic),
        "mwu_p": float(mw.pvalue),
        "mwu_method": mw_method,
        "perm_exact_mean_p": float(exact_mean_p) if exact_mean_p is not None else None,
        "perm_exact_median_p": float(exact_med_p) if exact_med_p is not None else None,
        "perm_10k_mean_p": mc_mean_p,
        "perm_10k_median_p": mc_med_p,
        "min_attainable_exact_p": float(min_exact_p),
        "cliffs_delta": cliffs_delta(x, y),
        "cliffs_magnitude": cliffs_magnitude(cliffs_delta(x, y)),
        "hedges_g": hedges_g(x, y),
    }


def kruskal_with_perm(
    groups: list[np.ndarray],
    rng: np.random.Generator,
    n_perms: int = N_PERMS,
) -> dict:
    clean = [np.asarray(g, dtype=float)[~np.isnan(g)] for g in groups]
    sizes = [len(g) for g in clean]
    pooled = np.concatenate(clean)
    if np.all(pooled == pooled[0]):
        return {"H": 0.0, "kw_asymp_p": 1.0, "kw_perm_10k_p": 1.0, "sizes": sizes}
    kw = stats.kruskal(*clean)
    obs_H = float(kw.statistic)

    # Fast rank-based KW permutation (identical tie correction constant across perms!)
    ranks = stats.rankdata(pooled)
    n_tot = len(pooled)
    # Tie correction
    _, counts = np.unique(pooled, return_counts=True)
    tie_corr = 1.0 - np.sum(counts**3 - counts) / (n_tot**3 - n_tot) if n_tot > 1 else 1.0
    if tie_corr <= 0:
        return {"H": 0.0, "kw_asymp_p": 1.0, "kw_perm_10k_p": 1.0, "sizes": sizes}

    perms = np.argsort(rng.random((n_perms, n_tot)), axis=1)
    perm_ranks = ranks[perms]
    c0 = 0
    ss = np.zeros(n_perms, dtype=float)
    for sz in sizes:
        rsum = perm_ranks[:, c0:c0 + sz].sum(axis=1)
        ss += (rsum ** 2) / sz
        c0 += sz
    H_perm = ((12.0 / (n_tot * (n_tot + 1.0))) * ss - 3.0 * (n_tot + 1.0)) / tie_corr
    perm_p = float((1 + np.sum(H_perm >= obs_H - 1e-12)) / (1 + n_perms))
    return {
        "H": obs_H,
        "kw_asymp_p": float(kw.pvalue),
        "kw_perm_10k_p": perm_p,
        "sizes": sizes,
    }


def spearman_with_perm(
    x: np.ndarray,
    y: np.ndarray,
    rng: np.random.Generator,
    n_perms: int = N_PERMS,
) -> dict:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = ~(np.isnan(x) | np.isnan(y))
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 3 or np.std(x) == 0 or np.std(y) == 0:
        return {"n": int(n), "rho": float("nan"), "asymp_p": float("nan"), "perm_10k_p": float("nan")}
    res = stats.spearmanr(x, y)
    rho = float(res.statistic)
    rx = stats.rankdata(x)
    ry = stats.rankdata(y)
    rx_c = rx - rx.mean()
    ry_c = ry - ry.mean()
    denom = float(np.sqrt(np.sum(rx_c**2) * np.sum(ry_c**2)))
    perms = np.argsort(rng.random((n_perms, n)), axis=1)
    ry_perm = ry_c[perms]
    rhos_perm = (ry_perm @ rx_c) / denom
    perm_p = float((1 + np.sum(np.abs(rhos_perm) >= abs(rho) - 1e-12)) / (1 + n_perms))
    return {
        "n": int(n),
        "rho": rho,
        "asymp_p": float(res.pvalue),
        "perm_10k_p": perm_p,
    }


def crawford_howell_single_case(val: float, ref: np.ndarray) -> dict:
    """Crawford & Howell (1998) modified t-test comparing single case (escaper 726)
    against a small reference sample (e.g. Tsc1^LKO n=4 or dKO non-tumor n=4/5)."""
    ref = np.asarray(ref, dtype=float)
    ref = ref[~np.isnan(ref)]
    n = len(ref)
    mean_r = float(np.mean(ref))
    sd_r = float(np.std(ref, ddof=1))
    if sd_r == 0.0:
        z = 0.0 if val == mean_r else float(np.sign(val - mean_r) * np.inf)
        p = 1.0 if val == mean_r else 0.0
        t_val = z
    else:
        z = (val - mean_r) / sd_r
        t_val = (val - mean_r) / (sd_r * math.sqrt((n + 1.0) / n))
        p = float(2.0 * stats.t.sf(abs(t_val), df=n - 1))
    return {
        "case_val": float(val),
        "ref_n": int(n),
        "ref_mean": mean_r,
        "ref_median": float(np.median(ref)),
        "ref_sd": sd_r,
        "ref_min": float(np.min(ref)),
        "ref_max": float(np.max(ref)),
        "within_ref_range": bool(np.min(ref) <= val <= np.max(ref)),
        "z_score": float(z),
        "crawford_howell_t": float(t_val),
        "crawford_howell_p": float(p),
    }


def wilson_ci(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z**2 / n
    center = (p + z**2 / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt(p * (1.0 - p) / n + z**2 / (4.0 * n**2))
    return (max(0.0, 100.0 * (center - half)), min(100.0, 100.0 * (center + half)))


def fit_block_cluster_and_mixedlm(
    df_blocks: pd.DataFrame,
    metric: str,
    groups_keep: list[str],
    ref_group: str = "Tsc1_LKO",
) -> dict:
    """Block-level inference comparing:
    (a) Cluster-robust OLS (clustered on mouse_id, HC/CR1),
    (b) MixedLM with random intercept (1 | mouse_id) + ICC,
    (c) Naive block-level MWU (explicitly flagged as pseudoreplicated for contrast)."""
    sub = df_blocks[df_blocks["genotype_group"].isin(groups_keep)].dropna(subset=[metric]).copy()
    sub["mouse_str"] = sub["mouse_id"].astype(str)
    n_blocks = int(len(sub))
    n_mice = int(sub["mouse_str"].nunique())

    # Design matrix with ref_group as reference
    other_groups = [g for g in groups_keep if g != ref_group]
    X_dict = {"Intercept": np.ones(n_blocks, dtype=float)}
    for g in other_groups:
        X_dict[f"is_{g}"] = (sub["genotype_group"] == g).astype(float).values
    X = pd.DataFrame(X_dict, index=sub.index)
    y = sub[metric].astype(float).values

    # (a) Cluster-robust OLS
    ols = sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": sub["mouse_str"].values})
    cr_out = {}
    for g in other_groups:
        col = f"is_{g}"
        cr_out[f"{g}_vs_{ref_group}"] = {
            "beta": float(ols.params[col]),
            "se_cluster": float(ols.bse[col]),
            "z_cluster": float(ols.tvalues[col]),
            "p_cluster": float(ols.pvalues[col]),
        }

    # (b) MixedLM (1 | mouse_id)
    mlm_out = {"converged": False, "icc": None, "contrasts": {}}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            md = sm.MixedLM(y, X, groups=sub["mouse_str"].values)
            mdf = md.fit(reml=True, method="lbfgs")
            v_re = float(mdf.cov_re.iloc[0, 0])
            v_res = float(mdf.scale)
            icc = v_re / (v_re + v_res) if (v_re + v_res) > 0 else 0.0
            mlm_out["converged"] = bool(mdf.converged)
            mlm_out["var_mouse"] = v_re
            mlm_out["var_resid"] = v_res
            mlm_out["icc"] = float(icc)
            for g in other_groups:
                col = f"is_{g}"
                mlm_out["contrasts"][f"{g}_vs_{ref_group}"] = {
                    "beta": float(mdf.fe_params[col]),
                    "se": float(mdf.bse_fe[col]),
                    "z": float(mdf.tvalues[col]),
                    "p": float(mdf.pvalues[col]),
                }
    except Exception as e:
        mlm_out["error"] = str(e)

    # (c) Naive block-level MWU (pseudoreplicated reference)
    naive_mwu = {}
    y_ref = sub.loc[sub["genotype_group"] == ref_group, metric].values
    for g in other_groups:
        yg = sub.loc[sub["genotype_group"] == g, metric].values
        has_ties = len(np.unique(np.concatenate([y_ref, yg]))) < (len(y_ref) + len(yg))
        mw = stats.mannwhitneyu(y_ref, yg, alternative="two-sided", method="asymptotic" if has_ties else "exact")
        naive_mwu[f"{ref_group}_vs_{g}_naive_block_p"] = float(mw.pvalue)

    return {
        "n_blocks": n_blocks,
        "n_mice": n_mice,
        "cluster_robust_ols": cr_out,
        "mixedlm": mlm_out,
        "naive_block_mwu_pseudorep": naive_mwu,
    }


def fmt_p(p: float | None) -> str:
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "NA"
    if p < 1e-4:
        return f"{p:.1e}"
    if p < 0.001:
        return f"{p:.4f}"
    if p < 0.01:
        return f"{p:.3f}"
    return f"{p:.3f}"


# ---------------------------------------------------------------------------
# Main Analysis Pipeline
# ---------------------------------------------------------------------------
def run_all_statistics() -> tuple[dict, pd.DataFrame, dict]:
    print("[1/5] Loading and strictly validating all upstream CSV/JSON deliverables...")
    rng = np.random.default_rng(SEED)

    master = pd.read_csv(DATA_DIR / "cpc35142_master_table.csv")
    pm = pd.read_csv(DATA_DIR / "cpc35142_quant_per_mouse.csv")
    ps = pd.read_csv(DATA_DIR / "cpc35142_quant_per_slide.csv")
    pathm = pd.read_csv(DATA_DIR / "vv011_pathologist_mouse_summary.csv")
    tiles = pd.read_csv(DATA_DIR / "cpc35142_20x_tiles.csv")
    sens = pd.read_csv(DATA_DIR / "cpc35142_sensitivity.csv")
    vqc = pd.read_csv(DATA_DIR / "cpc35142_visual_qc.csv")
    audit_json = json.loads((DATA_DIR / "vv011_audit_summary.json").read_text())

    # Strict assertions (Robust Analysis Conventions)
    assert len(master) == 96, f"Expected 96 master rows, got {len(master)}"
    assert int(master["exclude_flag"].sum()) == 1, "Expected exactly 1 excluded slide (557)"
    assert len(ps) == 95, f"Expected 95 active quant slides, got {len(ps)}"
    assert len(pm) == 15, f"Expected 15 unique CPC35142 mice, got {len(pm)}"
    assert len(pathm) == 66, f"Expected 66 vv011_Key mice, got {len(pathm)}"
    assert int(pathm["in_cpc19000"].sum()) == 55, "Expected 55 mice in CPC19000"
    assert len(tiles) == 580, f"Expected 580 20x tiles, got {len(tiles)}"
    assert len(sens) == 900, f"Expected 900 sensitivity rows, got {len(sens)}"
    assert len(vqc) == 95, f"Expected 95 visual QC rows, got {len(vqc)}"
    assert "557" not in set(ps["mouse_id"].astype(str)), "Excluded slide 557 leaked into ps!"
    assert "557" not in set(pm["mouse_id"].astype(str)), "Excluded slide 557 leaked into pm!"
    assert set(pm["genotype_group"]) == {"WT", "Tsc1_LKO", "dKO_nontumor", "dKO_escaper_HCC"}
    assert int((pm["genotype_group"] == "WT").sum()) == 5
    assert int((pm["genotype_group"] == "Tsc1_LKO").sum()) == 4
    assert int((pm["genotype_group"] == "dKO_nontumor").sum()) == 5
    assert int((pm["genotype_group"] == "dKO_escaper_HCC").sum()) == 1
    assert str(pm.loc[pm["genotype_group"] == "dKO_escaper_HCC", "mouse_id"].iloc[0]) == "726"

    # Join pathologist_has_necrosis & pathologist_pct_adaptive from master onto ps (1:1 on slide_id)
    m_active = master[~master["exclude_flag"]].copy()
    extra_cols = ["slide_id", "pathologist_pct_adaptive", "pathologist_pct_dysplastic",
                  "pathologist_pct_misc", "pathologist_has_necrosis", "pathologist_has_karyocytomegaly"]
    extra_cols = [c for c in extra_cols if c not in ps.columns or c == "slide_id"]
    ps = ps.merge(m_active[extra_cols], on="slide_id", how="left", validate="1:1")
    assert len(ps) == 95

    # -----------------------------------------------------------------------
    # SECTION 1: Strict Mouse-Level Multi-Stain Statistics + 4-way Sensitivity
    # -----------------------------------------------------------------------
    print("[2/5] Running strict mouse-level statistics (exact + 10,000 perms + MixedLM + Cluster-OLS)...")

    # Define canonical endpoints across all 5 stain modalities
    # Tuple: (stain, base_metric_in_ps, label, unit, is_primary)
    ENDPOINTS = [
        # Ki67 (20x nuclear LI)
        ("Ki67", "ki67_20x_li_pct_030", "Ki67 20x Nuclear LI (>=0.30, strong)", "% nuclei", True),
        ("Ki67", "ki67_20x_li_pct_020", "Ki67 20x Nuclear LI (>=0.20, sensitive)", "% nuclei", True),
        ("Ki67", "ki67_20x_li_pct_040", "Ki67 20x Nuclear LI (>=0.40, very strong)", "% nuclei", False),
        ("Ki67", "ki67_20x_li_hotspot_q75_030", "Ki67 20x Hotspot Q75 LI (>=0.30)", "% nuclei", False),
        ("Ki67", "ki67_20x_li_hotspot_q75_020", "Ki67 20x Hotspot Q75 LI (>=0.20)", "% nuclei", True),
        ("Ki67", "ki67_20x_pos_nuclei_per_mm2_030", "Ki67 20x Positive Nuclei Density (>=0.30)", "nuclei/mm²", False),
        ("Ki67", "ki67_20x_pos_nuclei_per_mm2_020", "Ki67 20x Positive Nuclei Density (>=0.20)", "nuclei/mm²", False),
        # Keratin19 (Zhang et al. JCI 2026 test)
        ("Keratin19", "ck19_pct_pos_030_brownfilt", "CK19+ Interior Area (brown-filtered >=0.30)", "% area", True),
        ("Keratin19", "ck19_pct_pos_030", "CK19+ Interior Area (raw DAB >=0.30)", "% area", False),
        ("Keratin19", "ck19_pct_pos_020_brownfilt", "CK19+ Interior Area (brown-filtered >=0.20)", "% area", False),
        ("Keratin19", "ck19_pct_pos_045_brownfilt", "CK19+ Interior Area (brown-filtered >=0.45)", "% area", False),
        ("Keratin19", "ck19_cc_per_mm2_030_brownfilt", "CK19+ Authentic Duct/Focus Density", "foci/mm²", True),
        ("Keratin19", "ck19_20x_parenchyma_pct_auth_030", "CK19 20x Interior Parenchyma/Tumor Core", "% area", True),
        ("Keratin19", "ck19_20x_hotspot_pct_auth_030", "CK19 20x Top-4 Hotspot Tiles (portal/rim)", "% area", False),
        # Glutamine Synthetase (GS zonation)
        ("GS", "gs_pct_pos_035", "GS+ Interior Area (>=0.35)", "% area", True),
        ("GS", "gs_pct_pos_025", "GS+ Interior Area (>=0.25)", "% area", False),
        ("GS", "gs_pct_pos_050", "GS+ Interior Area (>=0.50)", "% area", False),
        ("GS", "gs_spatial_gini", "GS Spatial Gini (zonation concentration)", "Gini (0-1)", True),
        ("GS", "gs_tile250_dab_p90_minus_p10", "GS 250-µm Tile P90-P10 Contrast", "OD units", True),
        ("GS", "gs_pixel_kurtosis", "GS Pixel Kurtosis (non-monotonic diagnostic)", "kurtosis", False),
        ("GS", "gs_ring_cc_per_mm2_035", "GS Pericentral Ring Density", "rings/mm²", False),
        # Arginase-1 (hepatocyte lineage + necrotic drop-out)
        ("Arginase1", "arg1_viable_dab_mean_ge015", "Arginase-1 Viable-Compartment DAB OD (>=0.15)", "OD units", True),
        ("Arginase1", "arg1_pct_pos_015", "Arginase-1+ Interior Area (>=0.15)", "% area", True),
        ("Arginase1", "arg1_pct_neg_lt010", "Arginase-1-Negative Drop-Out (<0.10, necrosis)", "% area", True),
        ("Arginase1", "arg1_neg_largest_cc_mm2", "Arginase-1 Largest Contiguous Negative Patch", "mm²", False),
        # H&E 20x Nuclear Morphometry
        ("H&E", "he_20x_hep_nuc_area_median_um2", "H&E 20x Hepatocyte (>=28 µm²) Median Nuclear Area", "µm²", True),
        ("H&E", "he_20x_nuc_area_median_um2", "H&E 20x All-Nuclei Median Area", "µm²", True),
        ("H&E", "he_20x_hep_nuc_area_p90_um2", "H&E 20x Hepatocyte P90 Nuclear Area", "µm²", False),
        ("H&E", "he_20x_pct_karyomegalic_ge90_hep", "H&E 20x Karyomegalic Hepatocytes (>=90 µm²)", "% hep nuclei", True),
        ("H&E", "he_20x_nuclei_per_mm2", "H&E 20x Whole-Section Nuclear Density", "nuclei/mm²", True),
        ("H&E", "he_20x_nc_area_ratio", "H&E 20x Nuclear-to-Cytoplasmic Area Ratio", "ratio", False),
    ]

    mouse_stats_rows = []
    mouse_stats_dict = {}

    for stain, base_col, label, unit, is_primary in ENDPOINTS:
        col_aw = f"{base_col}_aw"
        col_uw = f"{base_col}_uw"
        assert col_aw in pm.columns and col_uw in pm.columns, f"Missing {col_aw}/{col_uw} in pm"
        assert base_col in ps.columns, f"Missing {base_col} in ps"

        entry = {
            "stain": stain,
            "metric": base_col,
            "label": label,
            "unit": unit,
            "is_primary": is_primary,
            "aggregations": {},
        }

        for agg_tag, col_name in [("aw", col_aw), ("uw", col_uw)]:
            wt = pm.loc[pm["genotype_group"] == "WT", col_name].dropna().values
            tsc = pm.loc[pm["genotype_group"] == "Tsc1_LKO", col_name].dropna().values
            dko_nt = pm.loc[pm["genotype_group"] == "dKO_nontumor", col_name].dropna().values
            dko_all = pm.loc[pm["genotype_group"].isin(["dKO_nontumor", "dKO_escaper_HCC"]), col_name].dropna().values
            esc726 = float(pm.loc[pm["genotype_group"] == "dKO_escaper_HCC", col_name].dropna().iloc[0])
            tumor_all = pm.loc[pm["genotype_group"].isin(["Tsc1_LKO", "dKO_escaper_HCC"]), col_name].dropna().values
            nontumor_all = pm.loc[pm["genotype_group"].isin(["WT", "dKO_nontumor"]), col_name].dropna().values

            kw_nt = kruskal_with_perm([wt, tsc, dko_nt], rng)
            kw_all = kruskal_with_perm([wt, tsc, dko_all], rng)

            pw = {
                "Tsc1LKO_vs_WT": exact_and_mc_perm_two_group(tsc, wt, rng),
                "Tsc1LKO_vs_dKO_nontumor": exact_and_mc_perm_two_group(tsc, dko_nt, rng),
                "Tsc1LKO_vs_dKO_all": exact_and_mc_perm_two_group(tsc, dko_all, rng),
                "dKO_nontumor_vs_WT": exact_and_mc_perm_two_group(dko_nt, wt, rng),
                "dKO_all_vs_WT": exact_and_mc_perm_two_group(dko_all, wt, rng),
                "Tumor_vs_NonTumor": exact_and_mc_perm_two_group(tumor_all, nontumor_all, rng),
            }

            esc_cmp = {
                "vs_Tsc1LKO": crawford_howell_single_case(esc726, tsc),
                "vs_dKO_nontumor": crawford_howell_single_case(esc726, dko_nt),
                "vs_WT": crawford_howell_single_case(esc726, wt),
            }

            entry["aggregations"][agg_tag] = {
                "summary": {
                    "WT": {"n": int(len(wt)), "median": float(np.median(wt)), "mean": float(np.mean(wt)), "sd": float(np.std(wt, ddof=1)), "min": float(np.min(wt)), "max": float(np.max(wt)), "iqr": float(np.percentile(wt, 75) - np.percentile(wt, 25))},
                    "Tsc1_LKO": {"n": int(len(tsc)), "median": float(np.median(tsc)), "mean": float(np.mean(tsc)), "sd": float(np.std(tsc, ddof=1)), "min": float(np.min(tsc)), "max": float(np.max(tsc)), "iqr": float(np.percentile(tsc, 75) - np.percentile(tsc, 25))},
                    "dKO_nontumor": {"n": int(len(dko_nt)), "median": float(np.median(dko_nt)), "mean": float(np.mean(dko_nt)), "sd": float(np.std(dko_nt, ddof=1)), "min": float(np.min(dko_nt)), "max": float(np.max(dko_nt)), "iqr": float(np.percentile(dko_nt, 75) - np.percentile(dko_nt, 25))},
                    "dKO_all": {"n": int(len(dko_all)), "median": float(np.median(dko_all)), "mean": float(np.mean(dko_all)), "sd": float(np.std(dko_all, ddof=1)), "min": float(np.min(dko_all)), "max": float(np.max(dko_all)), "iqr": float(np.percentile(dko_all, 75) - np.percentile(dko_all, 25))},
                    "dKO_escaper_726": esc726,
                },
                "kruskal_dKO_nontumor": kw_nt,
                "kruskal_dKO_all": kw_all,
                "pairwise": pw,
                "escaper_726": esc_cmp,
            }

            # Flatten into CSV table (one row per metric x aggregation)
            mouse_stats_rows.append({
                "stain": stain,
                "metric": base_col,
                "label": label,
                "unit": unit,
                "is_primary": is_primary,
                "aggregation": agg_tag,
                "n_WT": len(wt), "med_WT": np.median(wt), "mean_WT": np.mean(wt), "min_WT": np.min(wt), "max_WT": np.max(wt),
                "n_Tsc1LKO": len(tsc), "med_Tsc1LKO": np.median(tsc), "mean_Tsc1LKO": np.mean(tsc), "min_Tsc1LKO": np.min(tsc), "max_Tsc1LKO": np.max(tsc),
                "n_dKO_nt": len(dko_nt), "med_dKO_nt": np.median(dko_nt), "mean_dKO_nt": np.mean(dko_nt), "min_dKO_nt": np.min(dko_nt), "max_dKO_nt": np.max(dko_nt),
                "n_dKO_all": len(dko_all), "med_dKO_all": np.median(dko_all), "mean_dKO_all": np.mean(dko_all),
                "val_escaper_726": esc726,
                "kw_nt_H": kw_nt["H"], "kw_nt_p": kw_nt["kw_asymp_p"], "kw_nt_perm10k_p": kw_nt["kw_perm_10k_p"],
                "kw_all_H": kw_all["H"], "kw_all_p": kw_all["kw_asymp_p"], "kw_all_perm10k_p": kw_all["kw_perm_10k_p"],
                "TSCvWT_mwu_p": pw["Tsc1LKO_vs_WT"]["mwu_p"],
                "TSCvWT_exact_perm_mean_p": pw["Tsc1LKO_vs_WT"]["perm_exact_mean_p"],
                "TSCvWT_perm10k_mean_p": pw["Tsc1LKO_vs_WT"]["perm_10k_mean_p"],
                "TSCvWT_cliffs_delta": pw["Tsc1LKO_vs_WT"]["cliffs_delta"],
                "TSCvWT_hedges_g": pw["Tsc1LKO_vs_WT"]["hedges_g"],
                "TSCvdKOnt_mwu_p": pw["Tsc1LKO_vs_dKO_nontumor"]["mwu_p"],
                "TSCvdKOnt_exact_perm_mean_p": pw["Tsc1LKO_vs_dKO_nontumor"]["perm_exact_mean_p"],
                "TSCvdKOnt_perm10k_mean_p": pw["Tsc1LKO_vs_dKO_nontumor"]["perm_10k_mean_p"],
                "TSCvdKOnt_cliffs_delta": pw["Tsc1LKO_vs_dKO_nontumor"]["cliffs_delta"],
                "TSCvdKOnt_hedges_g": pw["Tsc1LKO_vs_dKO_nontumor"]["hedges_g"],
                "TSCvdKOall_mwu_p": pw["Tsc1LKO_vs_dKO_all"]["mwu_p"],
                "TSCvdKOall_perm10k_mean_p": pw["Tsc1LKO_vs_dKO_all"]["perm_10k_mean_p"],
                "TSCvdKOall_cliffs_delta": pw["Tsc1LKO_vs_dKO_all"]["cliffs_delta"],
                "dKOntvWT_mwu_p": pw["dKO_nontumor_vs_WT"]["mwu_p"],
                "dKOntvWT_exact_perm_mean_p": pw["dKO_nontumor_vs_WT"]["perm_exact_mean_p"],
                "dKOntvWT_cliffs_delta": pw["dKO_nontumor_vs_WT"]["cliffs_delta"],
                "dKOntvWT_hedges_g": pw["dKO_nontumor_vs_WT"]["hedges_g"],
                "Tumor_vs_NonTumor_mwu_p": pw["Tumor_vs_NonTumor"]["mwu_p"],
                "Tumor_vs_NonTumor_exact_perm_p": pw["Tumor_vs_NonTumor"]["perm_exact_mean_p"],
                "Tumor_vs_NonTumor_cliffs_delta": pw["Tumor_vs_NonTumor"]["cliffs_delta"],
                "esc726_vs_Tsc1LKO_z": esc_cmp["vs_Tsc1LKO"]["z_score"],
                "esc726_vs_Tsc1LKO_CH_p": esc_cmp["vs_Tsc1LKO"]["crawford_howell_p"],
                "esc726_vs_dKOnt_z": esc_cmp["vs_dKO_nontumor"]["z_score"],
                "esc726_vs_dKOnt_CH_p": esc_cmp["vs_dKO_nontumor"]["crawford_howell_p"],
            })

        # Block-level cluster-robust OLS + MixedLM (1 | mouse_id)
        ps_st = ps[ps["stain"] == stain].copy()
        entry["block_models_dKO_nontumor"] = fit_block_cluster_and_mixedlm(
            ps_st, base_col, ["WT", "Tsc1_LKO", "dKO_nontumor"], ref_group="Tsc1_LKO"
        )
        ps_st_all = ps_st.copy()
        ps_st_all["genotype_group"] = ps_st_all["genotype_group"].replace({"dKO_escaper_HCC": "dKO_all", "dKO_nontumor": "dKO_all"})
        entry["block_models_dKO_all"] = fit_block_cluster_and_mixedlm(
            ps_st_all, base_col, ["WT", "Tsc1_LKO", "dKO_all"], ref_group="Tsc1_LKO"
        )
        mouse_stats_dict[base_col] = entry

    mouse_stats_df = pd.DataFrame(mouse_stats_rows)
    assert len(mouse_stats_df) == len(ENDPOINTS) * 2

    # -----------------------------------------------------------------------
    # SECTION 1B: Special Biological Sensitivities & Escaper 726 Multivariate Distance
    # -----------------------------------------------------------------------
    special_sens = {}

    # 1) H&E excluding steatotic WT 660
    he_excl_660 = {}
    for col in ["he_20x_hep_nuc_area_median_um2_aw", "he_20x_nuc_area_median_um2_aw",
                "he_20x_hep_nuc_area_p90_um2_aw", "he_20x_pct_karyomegalic_ge90_hep_aw",
                "he_20x_nuclei_per_mm2_aw"]:
        wt_no660 = pm.loc[(pm["genotype_group"] == "WT") & (pm["mouse_id"] != 660), col].dropna().values
        dko_nt = pm.loc[pm["genotype_group"] == "dKO_nontumor", col].dropna().values
        tsc = pm.loc[pm["genotype_group"] == "Tsc1_LKO", col].dropna().values
        he_excl_660[col] = {
            "dKO_nontumor_vs_WT_no660": exact_and_mc_perm_two_group(dko_nt, wt_no660, rng),
            "Tsc1LKO_vs_WT_no660": exact_and_mc_perm_two_group(tsc, wt_no660, rng),
        }
    special_sens["he_excluding_steatotic_WT_660"] = he_excl_660

    # 2) Ki67 excluding reactive dKO 652 and steatotic WT 660
    ki67_sens = {}
    for col in ["ki67_20x_li_pct_030_aw", "ki67_20x_li_pct_020_aw", "ki67_20x_li_hotspot_q75_020_aw"]:
        wt_no660 = pm.loc[(pm["genotype_group"] == "WT") & (pm["mouse_id"] != 660), col].dropna().values
        dko_no652 = pm.loc[(pm["genotype_group"] == "dKO_nontumor") & (pm["mouse_id"] != 652), col].dropna().values
        tsc = pm.loc[pm["genotype_group"] == "Tsc1_LKO", col].dropna().values
        ki67_sens[col] = {
            "Tsc1LKO_vs_WT_no660": exact_and_mc_perm_two_group(tsc, wt_no660, rng),
            "Tsc1LKO_vs_dKO_no652": exact_and_mc_perm_two_group(tsc, dko_no652, rng),
        }
    special_sens["ki67_excluding_660_and_652"] = ki67_sens

    # 3) Arginase-1 excluding necrotic 659B (recompute mouse 659 from 659A+659D)
    arg_ps = ps[ps["stain"] == "Arginase1"].copy()
    arg_no659B = arg_ps[arg_ps["block_id"] != "659B"].groupby(["mouse_id", "genotype_group"], as_index=False).agg(
        arg1_viable_dab_mean_ge015=("arg1_viable_dab_mean_ge015", "mean"),
        arg1_pct_pos_015=("arg1_pct_pos_015", "mean"),
        arg1_pct_neg_lt010=("arg1_pct_neg_lt010", "mean"),
    )
    special_sens["arg1_excluding_necrotic_659B"] = {}
    for col in ["arg1_viable_dab_mean_ge015", "arg1_pct_pos_015", "arg1_pct_neg_lt010"]:
        wt = arg_no659B.loc[arg_no659B["genotype_group"] == "WT", col].values
        dko = arg_no659B.loc[arg_no659B["genotype_group"] == "dKO_nontumor", col].values
        tsc = arg_no659B.loc[arg_no659B["genotype_group"] == "Tsc1_LKO", col].values
        special_sens["arg1_excluding_necrotic_659B"][col] = {
            "Tsc1LKO_vs_WT": exact_and_mc_perm_two_group(tsc, wt, rng),
            "Tsc1LKO_vs_dKO_nontumor": exact_and_mc_perm_two_group(tsc, dko, rng),
        }

    # 4) Tile-level MixedLM (1 | mouse_id) for 20x Ki67, H&E, CK19
    tile_mlm = {}
    for st_name, tile_filter, col in [
        ("Ki67", None, "ki67_li_pct_030"),
        ("Ki67", None, "ki67_li_pct_020"),
        ("H&E", None, "he_hep_nuc_area_median_um2"),
        ("H&E", None, "he_nuclei_per_mm2"),
        ("Keratin19", "interior_parenchyma", "ck19_20x_pct_auth_030"),
        ("Keratin19", "hotspot_prefix", "ck19_20x_pct_auth_030"),
    ]:
        t_sub = tiles[tiles["stain"] == st_name].copy()
        if tile_filter == "hotspot_prefix":
            t_sub = t_sub[t_sub["tile_role"].str.startswith("hotspot")].copy()
        elif tile_filter is not None:
            t_sub = t_sub[t_sub["tile_role"] == tile_filter].copy()
        assert len(t_sub) > 0, f"Empty tile subset for {st_name} / {tile_filter}"
        key_name = f"{st_name}__{tile_filter or 'all'}__{col}"
        tile_mlm[key_name] = fit_block_cluster_and_mixedlm(
            t_sub, col, ["WT", "Tsc1_LKO", "dKO_nontumor"], ref_group="Tsc1_LKO"
        )
    special_sens["tile_level_mixedlm"] = tile_mlm

    # 5) Escaper 726 multivariate 5-stain phenotypic distance & burden-matched block comparison
    feat_cols = [
        "ki67_20x_li_pct_020_aw",
        "gs_pct_pos_035_aw",
        "gs_spatial_gini_aw",
        "arg1_viable_dab_mean_ge015_aw",
        "ck19_pct_pos_030_brownfilt_aw",
        "he_20x_hep_nuc_area_median_um2_aw",
    ]
    pm_comp = pm.dropna(subset=feat_cols).copy()  # 13 mice with all 5 stains (excl. 644 missing Arg1, 653 H&E-only)
    Z = (pm_comp[feat_cols] - pm_comp[feat_cols].mean()) / pm_comp[feat_cols].std(ddof=1)
    Z["genotype_group"] = pm_comp["genotype_group"].values
    Z["mouse_id"] = pm_comp["mouse_id"].values
    v726_z = Z.loc[Z["mouse_id"] == 726, feat_cols].iloc[0].values
    esc_dist = {}
    for g in ["WT", "dKO_nontumor", "Tsc1_LKO"]:
        cg = Z.loc[Z["genotype_group"] == g, feat_cols].mean().values
        esc_dist[f"L2_dist_726_to_{g}_centroid"] = float(np.linalg.norm(v726_z - cg))
        dists_each = np.linalg.norm(Z.loc[Z["genotype_group"] == g, feat_cols].values - v726_z, axis=1)
        esc_dist[f"mean_pairwise_L2_726_to_{g}"] = float(np.mean(dists_each))

    # Tumor-burden-matched block comparison: 726A/C (70-90% HCC) vs high-HCC Tsc1^LKO blocks (>=65% HCC: 659B, 659D, 723B, 737B)
    high_hcc_cmp = {}
    for st, col in [
        ("Ki67", "ki67_20x_li_pct_030"),
        ("Ki67", "ki67_20x_li_pct_020"),
        ("GS", "gs_pct_pos_035"),
        ("GS", "gs_spatial_gini"),
        ("Arginase1", "arg1_viable_dab_mean_ge015"),
        ("Arginase1", "arg1_pct_pos_015"),
        ("Keratin19", "ck19_pct_pos_030_brownfilt"),
        ("H&E", "he_20x_hep_nuc_area_median_um2"),
        ("H&E", "he_20x_nuclei_per_mm2"),
    ]:
        s_st = ps[ps["stain"] == st]
        b726 = s_st[s_st["mouse_id"] == 726][col].values
        b_hi = s_st[(s_st["genotype_group"] == "Tsc1_LKO") & (s_st["pathologist_pct_carcinoma"] >= 65)][col].values
        b_all = s_st[s_st["genotype_group"] == "Tsc1_LKO"][col].values
        high_hcc_cmp[col] = {
            "726A_726C_vals": [float(v) for v in b726],
            "726_mean": float(np.mean(b726)),
            "Tsc1LKO_highHCC_ge65_blocks_mean": float(np.mean(b_hi)),
            "Tsc1LKO_highHCC_ge65_blocks_range": [float(np.min(b_hi)), float(np.max(b_hi))],
            "Tsc1LKO_all8_blocks_mean": float(np.mean(b_all)),
            "Tsc1LKO_all8_blocks_range": [float(np.min(b_all)), float(np.max(b_all))],
        }
    special_sens["escaper_726_phenocopy"] = {
        "multivariate_z_distances_5stain": esc_dist,
        "burden_matched_blocks_vs_Tsc1LKO": high_hcc_cmp,
    }

    # -----------------------------------------------------------------------
    # SECTION 2: Zhang et al. (JCI 2026) Head-to-Head Quantitative Comparison
    # -----------------------------------------------------------------------
    print("[3/5] Computing Zhang et al. (JCI 2026) comparison, pathologist concordance & full vv011 audit...")
    zhang_tests = {
        "ck19_mixed_hcc_cca_mice_Tsc1LKO_0of4_vs_Zhang_14of14": {
            "adult_aav_cre": {"k": 0, "n": 4, "pct": 0.0, "wilson_ci95": list(wilson_ci(0, 4))},
            "zhang_neonatal_alb_cre": {"k": 14, "n": 14, "pct": 100.0, "wilson_ci95": list(wilson_ci(14, 14))},
            "fisher_two_sided_p": float(stats.fisher_exact([[0, 4], [14, 0]])[1]),
        },
        "ck19_mixed_hcc_cca_mice_incl726_0of5_vs_Zhang_14of14": {
            "adult_aav_cre_incl726": {"k": 0, "n": 5, "pct": 0.0, "wilson_ci95": list(wilson_ci(0, 5))},
            "zhang_neonatal_alb_cre": {"k": 14, "n": 14, "pct": 100.0, "wilson_ci95": list(wilson_ci(14, 14))},
            "fisher_two_sided_p": float(stats.fisher_exact([[0, 5], [14, 0]])[1]),
        },
        "ck19_mixed_hcc_cca_blocks_0of8_vs_Zhang_14of14": {
            "adult_aav_cre_blocks": {"k": 0, "n": 8, "pct": 0.0, "wilson_ci95": list(wilson_ci(0, 8))},
            "zhang_neonatal_alb_cre": {"k": 14, "n": 14, "pct": 100.0, "wilson_ci95": list(wilson_ci(14, 14))},
            "fisher_two_sided_p": float(stats.fisher_exact([[0, 8], [14, 0]])[1]),
        },
        "dko_overall_tumor_incidence_Tsc1Tfe3_2of14_vs_Zhang_Tsc1Tfeb_16of18": {
            "our_Tsc1_Tfe3_dKO": {"k": 2, "n": 14, "pct": round(100.0 * 2 / 14, 2), "wilson_ci95": list(wilson_ci(2, 14))},
            "zhang_Tsc1_Tfeb_dKO": {"k": 16, "n": 18, "pct": round(100.0 * 16 / 18, 2), "wilson_ci95": list(wilson_ci(16, 18))},
            "fisher_two_sided_p": float(stats.fisher_exact([[2, 12], [16, 2]])[1]),
        },
        "artifact_659B_mineralization": {
            "overview_raw_030_pct": float(ps.loc[(ps["stain"] == "Keratin19") & (ps["block_id"] == "659B"), "ck19_pct_pos_030"].iloc[0]),
            "overview_brownfilt_030_pct": float(ps.loc[(ps["stain"] == "Keratin19") & (ps["block_id"] == "659B"), "ck19_pct_pos_030_brownfilt"].iloc[0]),
            "tile_20x_top_hotspot_raw_pct": float(tiles.loc[(tiles["stain"] == "Keratin19") & (tiles["block_id"] == "659B"), "ck19_20x_pct_raw_030"].max()),
            "tile_20x_top_hotspot_auth_pct": float(tiles.loc[(tiles["stain"] == "Keratin19") & (tiles["block_id"] == "659B"), "ck19_20x_pct_auth_030"].max()),
        },
        "artifact_726A_peritumoral_rim_vs_core": {
            "tile_20x_max_rim_hotspot_auth_pct": float(tiles.loc[(tiles["stain"] == "Keratin19") & (tiles["block_id"] == "726A") & (tiles["tile_role"].str.startswith("hotspot")), "ck19_20x_pct_auth_030"].max()),
            "tile_20x_median_interior_core_auth_pct": float(tiles.loc[(tiles["stain"] == "Keratin19") & (tiles["block_id"] == "726A") & (tiles["tile_role"] == "interior_parenchyma"), "ck19_20x_pct_auth_030"].median()),
        },
    }

    # -----------------------------------------------------------------------
    # SECTION 3: Pathologist Concordance (CPC17100/CPC19000) & Full vv011 Cohort
    # -----------------------------------------------------------------------
    concordance = {"block_all": {}, "block_tumor_only": {}, "mouse_level": {}, "necrosis_vs_arg1": {}}
    CONC_PAIRS = [
        ("Ki67", "ki67_20x_li_pct_030"),
        ("Ki67", "ki67_20x_li_pct_020"),
        ("Ki67", "ki67_20x_li_hotspot_q75_020"),
        ("Keratin19", "ck19_pct_pos_030_brownfilt"),
        ("Keratin19", "ck19_cc_per_mm2_030_brownfilt"),
        ("Keratin19", "ck19_20x_parenchyma_pct_auth_030"),
        ("GS", "gs_pct_pos_035"),
        ("GS", "gs_spatial_gini"),
        ("GS", "gs_tile250_dab_p90_minus_p10"),
        ("GS", "gs_pixel_kurtosis"),
        ("Arginase1", "arg1_viable_dab_mean_ge015"),
        ("Arginase1", "arg1_pct_pos_015"),
        ("Arginase1", "arg1_pct_neg_lt010"),
        ("H&E", "he_20x_hep_nuc_area_median_um2"),
        ("H&E", "he_20x_nuc_area_median_um2"),
        ("H&E", "he_20x_pct_karyomegalic_ge90_hep"),
        ("H&E", "he_20x_nuclei_per_mm2"),
    ]
    for st, col in CONC_PAIRS:
        sub = ps[ps["stain"] == st].copy()
        sub["path_carc_plus_ad"] = sub["pathologist_pct_carcinoma"] + sub["pathologist_pct_adenoma"]
        sub_t = sub[sub["pathologist_pct_carcinoma"] > 0]
        concordance["block_all"][col] = {
            "vs_pct_carcinoma": spearman_with_perm(sub["pathologist_pct_carcinoma"].values, sub[col].values, rng),
            "vs_pct_carc_plus_ad": spearman_with_perm(sub["path_carc_plus_ad"].values, sub[col].values, rng),
            "vs_pct_adaptive": spearman_with_perm(sub["pathologist_pct_adaptive"].values, sub[col].values, rng),
        }
        concordance["block_tumor_only"][col] = {
            "vs_pct_carcinoma": spearman_with_perm(sub_t["pathologist_pct_carcinoma"].values, sub_t[col].values, rng),
            "vs_pct_carc_plus_ad": spearman_with_perm(sub_t["path_carc_plus_ad"].values, sub_t[col].values, rng),
        }
        col_aw = f"{col}_aw"
        concordance["mouse_level"][col] = {
            "vs_pct_carcinoma_aw": spearman_with_perm(pm["pathologist_pct_carcinoma_aw"].values, pm[col_aw].values, rng),
            "vs_pct_carc_plus_ad_aw": spearman_with_perm(pm["pathologist_pct_carc_plus_ad_aw"].values, pm[col_aw].values, rng),
            "vs_pct_adaptive_aw": spearman_with_perm(pm["pathologist_pct_adaptive_aw"].values, pm[col_aw].values, rng),
        }

    # Pathologist necrosis flag vs Arg1 drop-out
    arg_sub = ps[ps["stain"] == "Arginase1"].copy()
    nec_y = arg_sub.loc[arg_sub["pathologist_has_necrosis"] == True, "arg1_pct_neg_lt010"].values
    nec_n = arg_sub.loc[arg_sub["pathologist_has_necrosis"] == False, "arg1_pct_neg_lt010"].values
    concordance["necrosis_vs_arg1"]["arg1_pct_neg_lt010_by_path_necrosis"] = exact_and_mc_perm_two_group(nec_y, nec_n, rng)
    cc_y = arg_sub.loc[arg_sub["pathologist_has_necrosis"] == True, "arg1_neg_largest_cc_mm2"].values
    cc_n = arg_sub.loc[arg_sub["pathologist_has_necrosis"] == False, "arg1_neg_largest_cc_mm2"].values
    concordance["necrosis_vs_arg1"]["arg1_neg_largest_cc_mm2_by_path_necrosis"] = exact_and_mc_perm_two_group(cc_y, cc_n, rng)

    # Full vv011 cohort (n=55 CPC19000 + n=51 ELISA) re-verification
    hist55 = pathm[pathm["in_cpc19000"] == True].copy()
    for bcol in ["has_carcinoma", "has_adenoma", "has_hemangiosarcoma", "has_dysplastic",
                 "has_hcc_or_adenoma", "has_any_neoplasia", "in_cpc35142"]:
        assert hist55[bcol].notna().all(), f"Unexpected NaN in {bcol} for CPC19000 mice"
        hist55[bcol] = hist55[bcol].astype(bool)
    hist55["mean_pct_hcc_plus_ad"] = hist55["mean_pct_carcinoma"] + hist55["mean_pct_adenoma"]

    # Highest lesion category per mouse (mutually exclusive)
    def classify_lesion(r) -> str:
        if r["has_carcinoma"]:
            return "HCC (Carcinoma)"
        if r["has_adenoma"]:
            return "Adenoma only"
        if r["has_hemangiosarcoma"]:
            return "Hemangiosarcoma"
        if r["has_dysplastic"]:
            return "Dysplastic foci (FCA)"
        if r["mean_pct_adaptive"] > 1.0:
            return "Adaptive / Reactive"
        return "Normal"

    hist55["highest_lesion"] = hist55.apply(classify_lesion, axis=1)

    geno4 = ["WT", "TFE3 KO", "TSC KO", "DKO"]
    full_vv011 = {
        "n_mice_key": int(len(pathm)),
        "n_mice_cpc19000": int(len(hist55)),
        "highest_lesion_counts": pd.crosstab(hist55["genotype_key"], hist55["highest_lesion"]).to_dict(),
        "tumor_burden_stats": {},
        "elisa_concordance": {},
        "selection_bias": {},
    }

    for burden_col in ["mean_pct_carcinoma", "mean_pct_hcc_plus_ad"]:
        grps = [hist55.loc[hist55["genotype_key"] == g, burden_col].values for g in geno4]
        kw_b = kruskal_with_perm(grps, rng)
        tsc_v = hist55.loc[hist55["genotype_key"] == "TSC KO", burden_col].values
        dko_v = hist55.loc[hist55["genotype_key"] == "DKO", burden_col].values
        wt_v = hist55.loc[hist55["genotype_key"] == "WT", burden_col].values
        tfe3_v = hist55.loc[hist55["genotype_key"] == "TFE3 KO", burden_col].values
        full_vv011["tumor_burden_stats"][burden_col] = {
            "kruskal_4group": kw_b,
            "TSC_vs_WT": exact_and_mc_perm_two_group(tsc_v, wt_v, rng),
            "TSC_vs_DKO": exact_and_mc_perm_two_group(tsc_v, dko_v, rng),
            "TSC_vs_TFE3": exact_and_mc_perm_two_group(tsc_v, tfe3_v, rng),
            "DKO_vs_WT": exact_and_mc_perm_two_group(dko_v, wt_v, rng),
            "by_genotype": {
                g: {
                    "n": int(len(hist55[hist55["genotype_key"] == g])),
                    "mean": float(hist55.loc[hist55["genotype_key"] == g, burden_col].mean()),
                    "median": float(hist55.loc[hist55["genotype_key"] == g, burden_col].median()),
                    "max": float(hist55.loc[hist55["genotype_key"] == g, burden_col].max()),
                } for g in geno4
            },
        }

    # ELISA (AFP/ALT) concordance with pathology (n=49 overlap wayne, n=34 overlap edit)
    he_w = hist55.dropna(subset=["afp_wayne_ng_ml"]).copy()
    he_e = hist55.dropna(subset=["afp_edit_ng_ml"]).copy()
    full_vv011["elisa_concordance"] = {
        "n_overlap_wayne_cpc19000": int(len(he_w)),
        "afp_wayne_vs_pct_carcinoma": spearman_with_perm(he_w["afp_wayne_ng_ml"].values, he_w["mean_pct_carcinoma"].values, rng),
        "afp_wayne_vs_pct_hcc_plus_ad": spearman_with_perm(he_w["afp_wayne_ng_ml"].values, he_w["mean_pct_hcc_plus_ad"].values, rng),
        "alt_wayne_vs_pct_carcinoma": spearman_with_perm(he_w["alt_fig4b_ng_ml"].values, he_w["mean_pct_carcinoma"].values, rng),
        "alt_wayne_vs_pct_hcc_plus_ad": spearman_with_perm(he_w["alt_fig4b_ng_ml"].values, he_w["mean_pct_hcc_plus_ad"].values, rng),
        "afp_wayne_hcc_or_ad_vs_none": exact_and_mc_perm_two_group(
            he_w.loc[he_w["has_hcc_or_adenoma"] == True, "afp_wayne_ng_ml"].values,
            he_w.loc[he_w["has_hcc_or_adenoma"] == False, "afp_wayne_ng_ml"].values,
            rng,
        ),
        "n_overlap_edit_cpc19000": int(len(he_e)),
        "afp_edit_vs_pct_carcinoma": spearman_with_perm(he_e["afp_edit_ng_ml"].values, he_e["mean_pct_carcinoma"].values, rng),
        "discordant_647": {
            "mouse_id": "647",
            "genotype": "TSC KO",
            "afp_wayne_ng_ml": float(hist55.loc[hist55["mouse_id"] == "647", "afp_wayne_ng_ml"].iloc[0]),
            "mean_pct_carcinoma": float(hist55.loc[hist55["mouse_id"] == "647", "mean_pct_carcinoma"].iloc[0]),
            "mean_pct_adaptive": float(hist55.loc[hist55["mouse_id"] == "647", "mean_pct_adaptive"].iloc[0]),
            "mean_pct_dysplastic": float(hist55.loc[hist55["mouse_id"] == "647", "mean_pct_dysplastic"].iloc[0]),
        },
        "dko_escapers_elisa": {
            "726_in_wayne": bool(pd.notna(hist55.loc[hist55["mouse_id"] == "726", "afp_wayne_ng_ml"].iloc[0])),
            "726_afp_edit": float(hist55.loc[hist55["mouse_id"] == "726", "afp_edit_ng_ml"].iloc[0]),
            "738_afp_wayne": float(hist55.loc[hist55["mouse_id"] == "738", "afp_wayne_ng_ml"].iloc[0]),
            "738_alt_fig4b": float(hist55.loc[hist55["mouse_id"] == "738", "alt_fig4b_ng_ml"].iloc[0]),
            "dko_nontumor_max_afp_wayne": float(hist55.loc[(hist55["genotype_key"] == "DKO") & (~hist55["has_carcinoma"]), "afp_wayne_ng_ml"].max()),
            "wt_max_afp_wayne": float(hist55.loc[hist55["genotype_key"] == "WT", "afp_wayne_ng_ml"].max()),
            "wt_max_alt_fig4b": float(hist55.loc[hist55["genotype_key"] == "WT", "alt_fig4b_ng_ml"].max()),
        },
    }

    # Selection bias in CPC35142 vs full vv011
    tsc_all = hist55[hist55["genotype_key"] == "TSC KO"]
    tsc_sel = tsc_all[tsc_all["in_cpc35142"]]
    tsc_uns = tsc_all[~tsc_all["in_cpc35142"]]
    full_vv011["selection_bias"] = {
        "TSC_KO_selected_n": int(len(tsc_sel)),
        "TSC_KO_unselected_n": int(len(tsc_uns)),
        "TSC_KO_selected_carcinoma_k": int(tsc_sel["has_carcinoma"].sum()),
        "TSC_KO_unselected_carcinoma_k": int(tsc_uns["has_carcinoma"].sum()),
        "TSC_KO_carcinoma_enrichment_fisher_p": float(stats.fisher_exact([
            [int(tsc_sel["has_carcinoma"].sum()), int((~tsc_sel["has_carcinoma"]).sum())],
            [int(tsc_uns["has_carcinoma"].sum()), int((~tsc_uns["has_carcinoma"]).sum())],
        ])[1]),
        "TSC_KO_pct_carcinoma_selected_vs_unselected": exact_and_mc_perm_two_group(
            tsc_sel["mean_pct_carcinoma"].values, tsc_uns["mean_pct_carcinoma"].values, rng
        ),
        "TFE3_KO_selected_n": int((hist55["genotype_key"] == "TFE3 KO").astype(int).mul(hist55["in_cpc35142"].astype(int)).sum()),
        "incidence_reverification_from_audit": {
            "exact_55mice": audit_json["vv011_cohort_and_incidence"]["incidence_exact_55mice"],
            "excl_hemangiosarcoma_752_753": audit_json["vv011_cohort_and_incidence"]["incidence_excl_hemangiosarcoma_752_753"],
            "741_reassigned_to_WT": audit_json["vv011_cohort_and_incidence"]["incidence_741_reassigned_to_WT"],
            "figure4R_bug_54mice": audit_json["vv011_cohort_and_incidence"]["incidence_figure4R_reproduction_54mice"],
        },
    }

    # -----------------------------------------------------------------------
    # SECTION 4: Adversarial Self-Challenge (Sensitivity Sweep, LOMO, Tray Audit)
    # -----------------------------------------------------------------------
    print("[4/5] Running adversarial sensitivity sweep, LOMO influence audit, and tray-confounding checks...")

    # 4A) Method x Erosion mouse-level sensitivity sweep from cpc35142_sensitivity.csv
    sens_sweep = {}
    SENS_TARGETS = [
        ("Keratin19", "ck19_pct_pos_030_brownfilt"),
        ("Keratin19", "ck19_pct_pos_030"),
        ("GS", "gs_pct_pos_035"),
        ("GS", "gs_spatial_gini"),
        ("Arginase1", "arg1_viable_dab_mean_ge015"),
        ("Arginase1", "arg1_pct_pos_015"),
        ("Arginase1", "arg1_pct_neg_lt010"),
        ("Ki67", "ki67_ov_pct_pos_025"),
    ]
    for st, col in SENS_TARGETS:
        s_st = sens[sens["stain"] == st]
        rows_s = []
        for (meth, ero), grp in s_st.groupby(["method", "erosion_um"]):
            # Area-weighted mouse aggregation
            m_agg = grp.groupby(["mouse_id", "genotype_group"]).apply(
                lambda d: float(np.average(d[col], weights=d["area_mm2"])),
                include_groups=False,
            ).reset_index(name="val")
            wt = m_agg.loc[m_agg["genotype_group"] == "WT", "val"].values
            tsc = m_agg.loc[m_agg["genotype_group"] == "Tsc1_LKO", "val"].values
            dko = m_agg.loc[m_agg["genotype_group"] == "dKO_nontumor", "val"].values
            v726 = float(m_agg.loc[m_agg["genotype_group"] == "dKO_escaper_HCC", "val"].iloc[0])
            p_wt = float(stats.mannwhitneyu(tsc, wt, alternative="two-sided").pvalue)
            p_dko = float(stats.mannwhitneyu(tsc, dko, alternative="two-sided").pvalue)
            rows_s.append({
                "method": meth,
                "erosion_um": int(ero),
                "med_WT": float(np.median(wt)),
                "med_Tsc1LKO": float(np.median(tsc)),
                "med_dKO_nt": float(np.median(dko)),
                "val_726": v726,
                "TSCvWT_cliffs_delta": cliffs_delta(tsc, wt),
                "TSCvWT_mwu_p": p_wt,
                "TSCvdKOnt_cliffs_delta": cliffs_delta(tsc, dko),
                "TSCvdKOnt_mwu_p": p_dko,
            })
        sens_sweep[f"{st}__{col}"] = rows_s

    # 4B) Leave-One-Mouse-Out (LOMO) Influence Audit
    lomo = {}
    LOMO_METRICS = [
        ("gs_spatial_gini_aw", "GS Spatial Gini"),
        ("gs_pct_pos_035_aw", "GS+ Area >=0.35"),
        ("ki67_20x_li_pct_030_aw", "Ki67 20x LI >=0.30"),
        ("ki67_20x_li_pct_020_aw", "Ki67 20x LI >=0.20"),
        ("ck19_pct_pos_030_brownfilt_aw", "CK19+ Area (brownfilt)"),
        ("ck19_20x_parenchyma_pct_auth_030_aw", "CK19 20x Parenchyma/Tumor"),
        ("arg1_viable_dab_mean_ge015_aw", "Arg1 Viable DAB OD"),
        ("arg1_pct_pos_015_aw", "Arg1+ Area >=0.15"),
        ("he_20x_hep_nuc_area_median_um2_aw", "H&E Hepatocyte Median Nuclear Area"),
        ("he_20x_nuclei_per_mm2_aw", "H&E Nuclear Density"),
    ]
    for col, lbl in LOMO_METRICS:
        base_wt = pm.loc[pm["genotype_group"] == "WT", col].dropna().values
        base_tsc = pm.loc[pm["genotype_group"] == "Tsc1_LKO", col].dropna().values
        base_dko = pm.loc[pm["genotype_group"] == "dKO_nontumor", col].dropna().values
        base_p_wt = float(stats.mannwhitneyu(base_tsc, base_wt, alternative="two-sided").pvalue)
        base_p_dko = float(stats.mannwhitneyu(base_tsc, base_dko, alternative="two-sided").pvalue)
        base_d_wt = cliffs_delta(base_tsc, base_wt)
        base_d_dko = cliffs_delta(base_tsc, base_dko)

        drops = []
        for mid in pm["mouse_id"].unique():
            sub = pm[pm["mouse_id"] != mid]
            wt = sub.loc[sub["genotype_group"] == "WT", col].dropna().values
            tsc = sub.loc[sub["genotype_group"] == "Tsc1_LKO", col].dropna().values
            dko = sub.loc[sub["genotype_group"] == "dKO_nontumor", col].dropna().values
            p_wt = float(stats.mannwhitneyu(tsc, wt, alternative="two-sided").pvalue)
            p_dko = float(stats.mannwhitneyu(tsc, dko, alternative="two-sided").pvalue)
            d_wt = cliffs_delta(tsc, wt)
            d_dko = cliffs_delta(tsc, dko)
            rho_carc = float(stats.spearmanr(sub["pathologist_pct_carcinoma_aw"], sub[col], nan_policy="omit").statistic)
            drops.append({
                "dropped_mouse": str(mid),
                "dropped_group": str(pm.loc[pm["mouse_id"] == mid, "genotype_group"].iloc[0]),
                "TSCvWT_p": p_wt, "TSCvWT_delta": d_wt,
                "TSCvdKOnt_p": p_dko, "TSCvdKOnt_delta": d_dko,
                "mouse_rho_carc": rho_carc,
            })
        lomo[col] = {
            "label": lbl,
            "full_TSCvWT_p": base_p_wt, "full_TSCvWT_delta": base_d_wt,
            "full_TSCvdKOnt_p": base_p_dko, "full_TSCvdKOnt_delta": base_d_dko,
            "TSCvWT_p_range": [min(d["TSCvWT_p"] for d in drops), max(d["TSCvWT_p"] for d in drops)],
            "TSCvWT_delta_range": [min(d["TSCvWT_delta"] for d in drops), max(d["TSCvWT_delta"] for d in drops)],
            "TSCvdKOnt_p_range": [min(d["TSCvdKOnt_p"] for d in drops), max(d["TSCvdKOnt_p"] for d in drops)],
            "TSCvdKOnt_delta_range": [min(d["TSCvdKOnt_delta"] for d in drops), max(d["TSCvdKOnt_delta"] for d in drops)],
            "mouse_rho_carc_range": [min(d["mouse_rho_carc"] for d in drops), max(d["mouse_rho_carc"] for d in drops)],
            "most_influential_TSCvWT": max(drops, key=lambda d: abs(d["TSCvWT_delta"] - base_d_wt)),
            "most_influential_TSCvdKOnt": max(drops, key=lambda d: abs(d["TSCvdKOnt_delta"] - base_d_dko)),
            "per_mouse_drops": drops,
        }

    # 4C) Tray-Confounding & Counterstain (Hematoxylin OD) Batch Drift Audit
    tray_audit = {}
    for st in ["Arginase1", "GS", "Keratin19", "Ki67"]:
        s_st = ps[ps["stain"] == st]
        trays = sorted(s_st["tray"].unique())
        assert len(trays) == 2
        ta, tb = trays[0], trays[1]
        ha = s_st.loc[s_st["tray"] == ta, "hem_od_mean"].dropna().values
        hb = s_st.loc[s_st["tray"] == tb, "hem_od_mean"].dropna().values
        # Also check within-Tray-A (WT vs dKO non-tumor) Hematoxylin OD
        h_wt = s_st.loc[s_st["genotype_group"] == "WT", "hem_od_mean"].dropna().values
        h_dko = s_st.loc[s_st["genotype_group"] == "dKO_nontumor", "hem_od_mean"].dropna().values
        tray_audit[st] = {
            "tray_A_nontumor": ta,
            "tray_B_tumor": tb,
            "fisher_tray_x_tumor_p": audit_json["slides_reconciliation"]["tray_tumor_confounding"][st]["fisher_exact_p"],
            "hem_od_mean_trayA_vs_trayB": exact_and_mc_perm_two_group(hb, ha, rng),
            "hem_od_mean_WT_vs_dKO_within_trayA": exact_and_mc_perm_two_group(h_dko, h_wt, rng),
        }

    summary = {
        "metadata": {
            "seed": SEED,
            "n_permutations": N_PERMS,
            "n_active_slides": 95,
            "n_excluded_slides": 1,
            "n_cpc35142_blocks": 20,
            "n_cpc35142_mice": 15,
            "n_vv011_key_mice": 66,
            "n_vv011_cpc19000_mice": 55,
            "mouse_group_counts_he": {"WT": 5, "Tsc1_LKO": 4, "dKO_nontumor": 5, "dKO_escaper_HCC": 1},
            "mouse_group_counts_ihc": {"WT": 5, "WT_arg1": 4, "Tsc1_LKO": 4, "dKO_nontumor": 4, "dKO_escaper_HCC": 1},
        },
        "mouse_level_multistain": mouse_stats_dict,
        "special_sensitivities": special_sens,
        "zhang_jci2026_comparison": zhang_tests,
        "pathologist_concordance": concordance,
        "full_vv011_cohort": full_vv011,
        "adversarial_sensitivity_sweep": sens_sweep,
        "leave_one_mouse_out": lomo,
        "tray_confounding_audit": tray_audit,
        "suppfig3_integrity_summary": audit_json["manuscript_figure_integrity"]["supplementary_figure_3"],
    }

    # Save CSV + JSON deliverables
    csv_out = OUT_DIR / "vv011_mouse_stats_table.csv"
    json_out = OUT_DIR / "vv011_stats_summary.json"
    mouse_stats_df.to_csv(csv_out, index=False)
    json_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    assert csv_out.exists() and json_out.exists()
    print(f"  Saved {csv_out} ({mouse_stats_df.shape}) and {json_out}")

    data_bundle = {
        "pm": pm, "ps": ps, "pathm": pathm, "hist55": hist55,
        "tiles": tiles, "sens": sens, "vqc": vqc, "audit_json": audit_json,
    }
    return summary, mouse_stats_df, data_bundle


# ---------------------------------------------------------------------------
# Plotting Helpers
# ---------------------------------------------------------------------------
def add_sig_bracket(ax, x1, x2, y, h, text, fontsize=7.6, color="#1A202C"):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=0.9, c=color, clip_on=False)
    ax.text((x1 + x2) / 2.0, y + h, text, ha="center", va="bottom",
            fontsize=fontsize, color=color, fontweight="medium")


def plot_mouse_and_block_panel(
    ax,
    pm: pd.DataFrame,
    ps: pd.DataFrame,
    stain: str,
    base_col: str,
    ylabel: str,
    title: str,
    stats_entry: dict,
    annotate_blocks: dict[str, tuple[str, tuple[float, float]]] | None = None,
    ylim: tuple[float, float] | None = None,
    show_brackets: bool = True,
):
    """Draw box/median + mouse-level filled markers (unit of inference) +
    faint connected hollow block-level markers (showing within-mouse spread)."""
    groups = ["WT", "Tsc1_LKO", "dKO_nontumor", "dKO_escaper_HCC"]
    x_pos = [0, 1, 2, 3]
    col_aw = f"{base_col}_aw"
    ps_st = ps[ps["stain"] == stain].copy()

    rng_j = np.random.default_rng(101)

    # Boxplots for n >= 4 groups only (WT, Tsc1_LKO, dKO_nontumor)
    for idx, g in enumerate(groups[:3]):
        vals = pm.loc[pm["genotype_group"] == g, col_aw].dropna().values
        bp = ax.boxplot(
            vals,
            positions=[x_pos[idx]],
            widths=0.46,
            patch_artist=True,
            showfliers=False,
            medianprops=dict(color="#1A202C", linewidth=1.6),
            boxprops=dict(facecolor=PAL[g], alpha=0.22, edgecolor=PAL[g], linewidth=1.1),
            whiskerprops=dict(color=PAL[g], linewidth=1.0),
            capprops=dict(color=PAL[g], linewidth=1.0),
            zorder=2,
        )

    # Individual mice + connected block points
    for idx, g in enumerate(groups):
        m_sub = pm[pm["genotype_group"] == g].dropna(subset=[col_aw]).sort_values("mouse_id")
        n_m = len(m_sub)
        offsets = np.linspace(-0.14, 0.14, n_m) if n_m > 1 else np.array([0.0])
        for (_, mr), dx in zip(m_sub.iterrows(), offsets):
            xm = x_pos[idx] + dx
            ym = float(mr[col_aw])
            mid = mr["mouse_id"]

            # Block-level points for multi-block mice
            b_sub = ps_st[ps_st["mouse_id"] == mid].dropna(subset=[base_col])
            if len(b_sub) > 1:
                b_ys = b_sub[base_col].values
                ax.plot([xm, xm], [min(b_ys), max(b_ys)], color=PAL[g], alpha=0.45, lw=1.0, zorder=3)
                for _, br in b_sub.iterrows():
                    bx = xm + float(rng_j.uniform(-0.045, 0.045))
                    by = float(br[base_col])
                    ax.scatter(
                        bx, by, s=22, facecolors="white", edgecolors=PAL[g],
                        linewidths=1.0, alpha=0.92, zorder=4,
                    )
                    if annotate_blocks and br["block_id"] in annotate_blocks:
                        lbl_txt, (ox, oy) = annotate_blocks[br["block_id"]]
                        ax.annotate(
                            lbl_txt, xy=(bx, by), xytext=(ox, oy),
                            textcoords="offset points", fontsize=6.8, color="#2D3748",
                            arrowprops=dict(arrowstyle="-", color="#718096", lw=0.6),
                            zorder=7,
                        )
            elif annotate_blocks and len(b_sub) == 1 and b_sub["block_id"].iloc[0] in annotate_blocks:
                lbl_txt, (ox, oy) = annotate_blocks[b_sub["block_id"].iloc[0]]
                ax.annotate(
                    lbl_txt, xy=(xm, ym), xytext=(ox, oy),
                    textcoords="offset points", fontsize=6.8, color="#2D3748",
                    arrowprops=dict(arrowstyle="-", color="#718096", lw=0.6),
                    zorder=7,
                )

            # Mouse-level marker (filled diamond for escaper 726, circle for others)
            mk = "D" if g == "dKO_escaper_HCC" else "o"
            ms = 56 if g == "dKO_escaper_HCC" else 48
            ax.scatter(
                xm, ym, s=ms, marker=mk, facecolors=PAL[g], edgecolors="#1A202C",
                linewidths=0.9, zorder=5,
            )

    # X labels with exact mouse (and block) n
    n_wt = int(pm.loc[pm["genotype_group"] == "WT", col_aw].notna().sum())
    n_tsc = int(pm.loc[pm["genotype_group"] == "Tsc1_LKO", col_aw].notna().sum())
    n_dko = int(pm.loc[pm["genotype_group"] == "dKO_nontumor", col_aw].notna().sum())
    xlabels = [
        f"WT\n(n={n_wt})",
        f"$Tsc1^{{\\mathrm{{LKO}}}}$\n(n={n_tsc}; 8 blk)",
        f"dKO\nnon-tumor\n(n={n_dko})",
        "dKO\nescaper 726\n(n=1; 2 blk)",
    ]
    ax.set_xticks(x_pos)
    ax.set_xticklabels(xlabels, fontsize=7.6)
    ax.set_ylabel(ylabel, fontsize=8.6)
    ax.set_title(title, fontsize=9.4, pad=7)
    ax.grid(axis="y", linestyle=":", alpha=0.4, zorder=0)
    ax.set_xlim(-0.55, 3.55)

    # Vertical dashed divider before escaper 726
    ax.axvline(2.5, color="#CBD5E0", linestyle="--", lw=0.9, zorder=1)

    # Auto ylim + statistical brackets
    all_y = np.concatenate([
        pm[col_aw].dropna().values,
        ps_st[base_col].dropna().values,
    ])
    ymin_data, ymax_data = float(np.min(all_y)), float(np.max(all_y))
    span = max(ymax_data - ymin_data, 1e-6)
    if ylim is not None:
        ax.set_ylim(ylim)
        y_top = ylim[1]
        span_use = ylim[1] - ylim[0]
    else:
        y_lo = min(0.0, ymin_data - 0.08 * span) if ymin_data >= 0 else ymin_data - 0.1 * span
        y_hi = ymax_data + (0.36 * span if show_brackets else 0.16 * span)
        ax.set_ylim(y_lo, y_hi)
        y_top = y_hi
        span_use = y_hi - y_lo

    if show_brackets:
        aw = stats_entry["aggregations"]["aw"]
        p_wt = aw["pairwise"]["Tsc1LKO_vs_WT"]["mwu_p"]
        d_wt = aw["pairwise"]["Tsc1LKO_vs_WT"]["cliffs_delta"]
        p_dko = aw["pairwise"]["Tsc1LKO_vs_dKO_nontumor"]["mwu_p"]
        d_dko = aw["pairwise"]["Tsc1LKO_vs_dKO_nontumor"]["cliffs_delta"]
        kw_p = aw["kruskal_dKO_nontumor"]["kw_perm_10k_p"]

        h = 0.022 * span_use
        # Keep brackets strictly inside [ymin, y_top - 0.05*span_use]
        y1 = min(ymax_data + 0.05 * span_use, y_top - 0.22 * span_use)
        y2 = min(y1 + 0.105 * span_use, y_top - 0.09 * span_use)
        add_sig_bracket(ax, 0, 1, y1, h, f"p={fmt_p(p_wt)} (δ={d_wt:+.2f})", fontsize=7.0)
        add_sig_bracket(ax, 1, 2, y2, h, f"p={fmt_p(p_dko)} (δ={d_dko:+.2f})", fontsize=7.0)
        ax.text(
            0.02, 0.975, f"KW perm p={fmt_p(kw_p)}",
            transform=ax.transAxes, ha="left", va="top", fontsize=6.9,
            color="#4A5568", bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#E2E8F0", alpha=0.92),
        )


# ---------------------------------------------------------------------------
# Figure 1: vv011_multistain_comparison.{png,pdf}
# ---------------------------------------------------------------------------
def build_fig1_multistain(summary: dict, db: dict) -> None:
    print("  Building Figure 1: vv011_multistain_comparison.{png,pdf}...")
    pm, ps = db["pm"], db["ps"]
    ms = summary["mouse_level_multistain"]

    fig = plt.figure(figsize=(13.6, 10.2))
    outer = gridspec.GridSpec(2, 2, wspace=0.24, hspace=0.34, left=0.065, right=0.985, top=0.90, bottom=0.09)

    # Panel A: Ki67 20x Nuclear LI (>= 0.20 sensitive; strong >= 0.30 dynamically pulled from summary)
    axA = fig.add_subplot(outer[0, 0])
    plot_mouse_and_block_panel(
        axA, pm, ps, "Ki67", "ki67_20x_li_pct_020",
        ylabel="Ki67+ Nuclei (%, 20x DAB/H ≥ 0.45, OD ≥ 0.20)",
        title="A. Ki67 20x Proliferation (228 Stratified Tiles, 12,182 Nuclei)",
        stats_entry=ms["ki67_20x_li_pct_020"],
        annotate_blocks={
            "659D": ("659D (1.51%)", (8, 4)),
            "652": ("dKO 652\n(inflamm.)", (8, 4)),
            "660": ("WT 660\n(steatosis)", (8, 2)),
            "726A": ("726A (4.98%)", (-58, -4)),
            "726C": ("726C (1.07%)", (-58, -5)),
        },
        ylim=(-0.25, 6.85),
    )
    tv_020 = ms["ki67_20x_li_pct_020"]["aggregations"]["aw"]["pairwise"]["Tumor_vs_NonTumor"]
    s_030 = ms["ki67_20x_li_pct_030"]["aggregations"]["aw"]["summary"]
    axA.text(
        0.02, 0.72,
        f"Strong ≥0.30: WT {s_030['WT']['median']:.2f}% (4/5=0)\n"
        f"Tsc1^LKO {s_030['Tsc1_LKO']['median']:.2f}% (4/4+), 726 {s_030['dKO_escaper_726']:.2f}%\n"
        f"Tumor vs NT (≥0.20): MWU p={fmt_p(tv_020['mwu_p'])},\n"
        f"exact perm p={fmt_p(tv_020['perm_exact_mean_p'])} (δ={tv_020['cliffs_delta']:+.2f})",
        transform=axA.transAxes, ha="left", va="top", fontsize=6.6, color="#2D3748",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFFBEB", ec="#ECC94B", lw=0.7),
    )

    # Panel B: Arginase-1 Viable Hepatocyte Lineage OD + Necrotic Drop-Out inset annotation
    axB = fig.add_subplot(outer[0, 1])
    plot_mouse_and_block_panel(
        axB, pm, ps, "Arginase1", "arg1_viable_dab_mean_ge015",
        ylabel="Arginase-1 Viable-Tissue Mean DAB OD (≥ 0.15)",
        title="B. Arginase-1 Viable Hepatocyte Lineage Retention",
        stats_entry=ms["arg1_viable_dab_mean_ge015"],
        annotate_blocks={
            "659B": ("659B viable rim\n(32.6% necrotic <0.10)", (-108, -22)),
            "723B": ("723B (16.2% nec.)", (8, -14)),
            "726A": ("726A", (-28, 6)),
            "726C": ("726C", (-28, -10)),
        },
        ylim=(0.18, 0.48),
    )
    axB.text(
        0.98, 0.04,
        "Viable HCC retains Arg1 (90% of WT, 105% of dKO);\nNecrotic drop-out (<0.10): 659B=32.6%, 723B=16.2%\nNote: 644 missing Arg1; Tray T-3 (NT) vs T-4 (Tumor)",
        transform=axB.transAxes, ha="right", va="bottom", fontsize=6.7, color="#2D3748",
        bbox=dict(boxstyle="round,pad=0.25", fc="#F7FAFC", ec="#CBD5E0", lw=0.7),
    )

    # Panel C: Glutamine Synthetase (GS) — Paired subpanels: % GS+ Area AND Spatial Gini
    gs_sub = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 0], wspace=0.32)
    axC1 = fig.add_subplot(gs_sub[0, 0])
    axC2 = fig.add_subplot(gs_sub[0, 1])

    plot_mouse_and_block_panel(
        axC1, pm, ps, "GS", "gs_pct_pos_035",
        ylabel="GS+ Interior Area (%, DAB ≥ 0.35)",
        title="C1. GS+ Area (Zonation Loss)",
        stats_entry=ms["gs_pct_pos_035"],
        annotate_blocks={
            "659B": ("659B", (-34, 4)),
            "737B": ("737B", (8, -4)),
            "737A": ("737A\n(10% HCC)", (7, -2)),
            "726A": ("726A", (-30, 4)),
            "726C": ("726C", (-30, -8)),
        },
        ylim=(-0.8, 16.8),
    )
    plot_mouse_and_block_panel(
        axC2, pm, ps, "GS", "gs_spatial_gini",
        ylabel="GS Spatial Gini (Concentration)",
        title="C2. GS Spatial Gini (Zero Overlap)",
        stats_entry=ms["gs_spatial_gini"],
        annotate_blocks={
            "726A": ("726A", (-30, 5)),
            "726C": ("726C", (-30, 8)),
        },
        ylim=(0.06, 0.78),
    )
    axC2.text(
        0.03, 0.025,
        "GS kurtosis non-monotonic (KW p=0.60);\nGini & % GS+ are monotonic metrics",
        transform=axC2.transAxes, ha="left", va="bottom", fontsize=6.1, color="#4A5568",
        bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="#E2E8F0", alpha=0.92),
    )

    # Panel D: H&E 20x Nuclear Morphometry — Paired subpanels: Hepatocyte Median Nuclear Area & Nuclear Density
    he_sub = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1, 1], wspace=0.32)
    axD1 = fig.add_subplot(he_sub[0, 0])
    axD2 = fig.add_subplot(he_sub[0, 1])

    plot_mouse_and_block_panel(
        axD1, pm, ps, "H&E", "he_20x_hep_nuc_area_median_um2",
        ylabel="Hepatocyte (≥28 µm²) Nuclear Area (µm²)",
        title="D1. H&E Polyploid Nuclear Size",
        stats_entry=ms["he_20x_hep_nuc_area_median_um2"],
        annotate_blocks={
            "660": ("WT 660\n(steatosis)", (5, -2)),
            "737B": ("737B", (6, -6)),
            "737A": ("737A", (6, 2)),
        },
        ylim=(34, 88),
    )
    axD1.text(
        0.02, 0.03,
        "Excl. WT 660: dKO vs WT\np=1.00 (δ=0.00; aged WT\nalready polyploid)",
        transform=axD1.transAxes, ha="left", va="bottom", fontsize=6.4, color="#4A5568",
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#E2E8F0", alpha=0.9),
    )

    plot_mouse_and_block_panel(
        axD2, pm, ps, "H&E", "he_20x_nuclei_per_mm2",
        ylabel="Whole-Section Density (nuclei / mm²)",
        title="D2. H&E Cellularity Density",
        stats_entry=ms["he_20x_nuclei_per_mm2"],
        annotate_blocks={
            "659B": ("659B\n(necrosis)", (10, -3)),
            "659A": ("659A", (7, 2)),
        },
        ylim=(1700, 5200),
    )
    axD2.text(
        0.98, 0.03,
        "Viable HCC reaches 3,678–3,983/mm²\n(4,933/mm² in 720 tumor tile);\n659B necrosis pulls down mean",
        transform=axD2.transAxes, ha="right", va="bottom", fontsize=6.4, color="#4A5568",
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#E2E8F0", alpha=0.9),
    )

    # Compact x-labels on narrower paired subpanels
    for ax_s in [axC1, axC2, axD1, axD2]:
        col_n = [t.get_text() for t in ax_s.get_xticklabels()]
        ax_s.set_xticklabels(["WT", "$Tsc1^{\\mathrm{LKO}}$", "dKO\nNT", "dKO\n726"], fontsize=7.5)

    # Legend & Master Title
    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#4A5568", markeredgecolor="#1A202C",
                   markersize=7.5, label="Mouse-level area-weighted mean (unit of statistical inference)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#4A5568",
                   markersize=5.8, markeredgewidth=1.1, label="Individual tissue block (connected to parent mouse mean)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=PAL["dKO_escaper_HCC"], markeredgecolor="#1A202C",
                   markersize=7.5, label="dKO escaper HCC mouse 726 (TFE3-/Y; 2 blocks: 726A, 726C)"),
    ]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=True,
               facecolor="white", edgecolor="#CBD5E0", bbox_to_anchor=(0.52, 0.008), fontsize=8.0)

    fig.suptitle(
        "CPC35142 (vv011) Mouse-Level Multi-Stain Histopathology: dKO Preserves Zonation & Quiescence; Escaper 726 Phenocopies Tsc1^LKO HCC",
        fontsize=11.4, fontweight="bold", y=0.968,
    )
    fig.text(
        0.5, 0.935,
        "Mouse = unit of inference (WT n=5 [Arg1 n=4]; Tsc1^LKO n=4 mice / 8 blocks; dKO non-tumor n=4 IHC / 5 H&E; dKO escaper 726 n=1 / 2 blocks) | Exact two-sided Mann-Whitney U, Cliff's δ & 10,000-perm KW",
        ha="center", fontsize=8.2, color="#4A5568",
    )

    for ext in ["png", "pdf"]:
        out_p = FIG_DIR / f"vv011_multistain_comparison.{ext}"
        fig.savefig(out_p, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 2: vv011_ck19_ki67_zhang_test.{png,pdf}
# ---------------------------------------------------------------------------
def build_fig2_ck19_zhang(summary: dict, db: dict) -> None:
    print("  Building Figure 2: vv011_ck19_ki67_zhang_test.{png,pdf}...")
    pm, ps, sens, tiles = db["pm"], db["ps"], db["sens"], db["tiles"]
    ztest = summary["zhang_jci2026_comparison"]

    fig = plt.figure(figsize=(13.5, 9.8))
    gs = gridspec.GridSpec(2, 2, wspace=0.26, hspace=0.35, left=0.07, right=0.98, top=0.89, bottom=0.08)

    # --- Panel A: Head-to-Head Categorical Incidence Comparison vs Zhang et al. (JCI 2026) ---
    axA = fig.add_subplot(gs[0, 0])
    cats = [
        "Zhang et al.\nAlb-Cre\nTsc1^LKO\n(CK19+ Mixed)",
        "Our Adult\nAAV-Cre\nTsc1^LKO\n(CK19+ Mixed)",
        "Our Adult\nAAV-Cre\n+ 726\n(CK19+ Mixed)",
        "Zhang et al.\nAlb-Cre\nTsc1/Tfeb dKO\n(Any Tumor)",
        "Our Adult\nAAV-Cre\nTsc1/Tfe3 dKO\n(Any Tumor)",
    ]
    ks = [14, 0, 0, 16, 2]
    ns = [14, 4, 5, 18, 14]
    pcts = [100.0 * k / n for k, n in zip(ks, ns)]
    cis = [wilson_ci(k, n) for k, n in zip(ks, ns)]
    yerr_lo = [max(0.0, p - c[0]) for p, c in zip(pcts, cis)]
    yerr_hi = [max(0.0, c[1] - p) for p, c in zip(pcts, cis)]
    colors_a = ["#9B2C2C", PAL["Tsc1_LKO"], PAL["dKO_escaper_HCC"], "#744210", PAL["dKO_nontumor"]]
    hatches_a = ["//", "", "", "//", ""]
    xs_a = np.array([0, 1.0, 2.0, 3.4, 4.4])

    bars = axA.bar(xs_a, pcts, width=0.68, color=colors_a, edgecolor="#1A202C", linewidth=1.0, zorder=3)
    for b, h in zip(bars, hatches_a):
        if h:
            b.set_hatch(h)
            b.set_alpha(0.80)
    axA.errorbar(xs_a, pcts, yerr=[yerr_lo, yerr_hi], fmt="none", ecolor="#1A202C", elinewidth=1.1, capsize=3.5, zorder=4)

    for x, p, k, n, eh in zip(xs_a, pcts, ks, ns, yerr_hi):
        yt = min(p + eh + 3.0, 106.5) if p < 95 else p + 3.0
        axA.text(x, yt, f"{k}/{n}\n({p:.0f}%)", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    axA.axvline(2.7, color="#CBD5E0", linestyle="--", lw=1.0)
    p_ck19_4 = ztest["ck19_mixed_hcc_cca_mice_Tsc1LKO_0of4_vs_Zhang_14of14"]["fisher_two_sided_p"]
    p_ck19_5 = ztest["ck19_mixed_hcc_cca_mice_incl726_0of5_vs_Zhang_14of14"]["fisher_two_sided_p"]
    p_dko_t = ztest["dko_overall_tumor_incidence_Tsc1Tfe3_2of14_vs_Zhang_Tsc1Tfeb_16of18"]["fisher_two_sided_p"]
    add_sig_bracket(axA, 0.0, 1.0, 114, 3.0, f"Fisher p={fmt_p(p_ck19_4)}", fontsize=7.4)
    add_sig_bracket(axA, 0.0, 2.0, 125, 3.0, f"incl. 726: p={fmt_p(p_ck19_5)}", fontsize=7.2)
    add_sig_bracket(axA, 3.4, 4.4, 114, 3.0, f"Fisher p={fmt_p(p_dko_t)}", fontsize=7.4)

    axA.set_xticks(xs_a)
    axA.set_xticklabels(cats, fontsize=7.1)
    axA.set_ylabel("Mice Affected (% ± 95% Wilson CI)")
    axA.set_ylim(0, 140)
    axA.set_yticks([0, 20, 40, 60, 80, 100])
    axA.set_title("A. Head-to-Head Model Contrast vs. Zhang et al. (JCI 2026)")
    axA.grid(axis="y", linestyle=":", alpha=0.4)
    axA.text(1.0, 134, "CK19+ Mixed HCC-CCA", ha="center", fontsize=7.8, fontweight="bold", color="#9B2C2C")
    axA.text(3.9, 134, "dKO Tumor Incidence", ha="center", fontsize=7.8, fontweight="bold", color="#2F855A")

    # --- Panel B: Slide-Wide CK19+ Area & Ductular Density + 659B Artifact Proof ---
    axB = fig.add_subplot(gs[0, 1])
    ms = summary["mouse_level_multistain"]
    plot_mouse_and_block_panel(
        axB, pm, ps, "Keratin19", "ck19_pct_pos_030_brownfilt",
        ylabel="Authentic CK19+ Interior Area (%, brown-filt ≥ 0.30)",
        title="B. Whole-Slide Authentic CK19+ Area Across Genotypes",
        stats_entry=ms["ck19_pct_pos_030_brownfilt"],
        annotate_blocks={
            "659A": ("659A normal\nhilar duct (0.044%)", (8, -6)),
            "659B": ("659B: 0.0008%\n(raw=0.074% calcif.)", (-82, 16)),
            "726A": ("726A rim only\n(0.014%)", (-72, 6)),
            "726C": ("726C (0.003%)", (-66, -7)),
            "652": ("dKO 652\n(0.026%)", (8, 2)),
        },
        ylim=(-0.004, 0.092),
    )
    # Inset callout for 20x artifact proofs (positioned cleanly below top bracket)
    axB.text(
        0.985, 0.79,
        "20x Artifact & Compartment Proofs:\n"
        "• 659B #1 hotspot (mineralized necrosis):\n"
        "   51.08% raw DAB → 0.25% brown-filt (0 ducts)\n"
        "• 726A: 29.2% atrophic rim vs 0.00% HCC core\n"
        "• Ducts/mm²: WT 0.11, dKO 0.09, Tsc1^LKO 0.04 (KW p=0.95)",
        transform=axB.transAxes, ha="right", va="top", fontsize=6.5, color="#2D3748",
        bbox=dict(boxstyle="round,pad=0.25", fc="#FFF5F5", ec="#FEB2B2", lw=0.8),
    )

    # --- Panel C: Threshold, Deconvolution Method & Erosion Sensitivity Sweep for CK19 ---
    axC = fig.add_subplot(gs[1, 0])
    # Collect group medians & IQRs across 7 parameterizations
    sweep_specs = [
        ("Ruifrok\n≥0.20 BF", "pm", "ck19_pct_pos_020_brownfilt_aw"),
        ("Ruifrok\n≥0.30 BF\n(Primary)", "pm", "ck19_pct_pos_030_brownfilt_aw"),
        ("Ruifrok\n≥0.45 BF", "pm", "ck19_pct_pos_045_brownfilt_aw"),
        ("Macenko\n≥0.30 BF", "pm", "ck19_macenko_ck19_pct_pos_030_brownfilt_aw"),
        ("Ruifrok\n0 µm ero.", "pm", "ck19_pct_pos_030_brownfilt_e0_aw"),
        ("Ruifrok\nRaw ≥0.30", "pm", "ck19_pct_pos_030_aw"),
        ("20x Bulk\nParen/HCC", "pm", "ck19_20x_parenchyma_pct_auth_030_aw"),
    ]
    x_sw = np.arange(len(sweep_specs))
    g_list = [("WT", -0.22, "WT (n=5)"), ("Tsc1_LKO", 0.0, "$Tsc1^{\\mathrm{LKO}}$ (n=4)"), ("dKO_nontumor", +0.22, "dKO NT (n=4)")]
    for g_key, dx, g_lbl in g_list:
        meds, q25s, q75s = [], [], []
        for _, _, col in sweep_specs:
            vals = pm.loc[pm["genotype_group"] == g_key, col].dropna().values
            meds.append(float(np.median(vals)))
            q25s.append(float(np.percentile(vals, 25)))
            q75s.append(float(np.percentile(vals, 75)))
        meds = np.array(meds)
        err_lo = np.maximum(0.0, meds - np.array(q25s))
        err_hi = np.maximum(0.0, np.array(q75s) - meds)
        axC.errorbar(
            x_sw + dx, meds, yerr=[err_lo, err_hi], fmt="o", markersize=5.5,
            color=PAL[g_key], markeredgecolor="#1A202C", markeredgewidth=0.6,
            ecolor=PAL[g_key], elinewidth=1.2, capsize=2.8, label=g_lbl, zorder=4,
        )
    # Also plot escaper 726 diamonds
    v726_sw = [float(pm.loc[pm["genotype_group"] == "dKO_escaper_HCC", col].iloc[0]) for _, _, col in sweep_specs]
    axC.scatter(x_sw + 0.34, v726_sw, marker="D", s=26, color=PAL["dKO_escaper_HCC"],
                edgecolor="#1A202C", lw=0.6, label="dKO 726 (n=1)", zorder=5)

    # Horizontal reference line showing Zhang et al. order of magnitude (~5-30% CK19+ area in mixed HCC-CCA)
    axC.axhline(1.0, color="#9B2C2C", linestyle="--", lw=1.0, alpha=0.8)
    axC.text(0.05, 1.18, "1% CK19+ threshold (mixed HCC-CCA typically >5–30%)", fontsize=7.0, color="#9B2C2C", fontweight="bold")
    axC.set_yscale("symlog", linthresh=0.01)
    axC.set_ylim(-0.002, 5.0)
    axC.set_yticks([0.0, 0.01, 0.05, 0.1, 0.5, 1.0, 5.0])
    axC.set_yticklabels(["0", "0.01", "0.05", "0.1", "0.5", "1.0", "5.0"])
    axC.set_xticks(x_sw)
    axC.set_xticklabels([s[0] for s in sweep_specs], fontsize=7.2)
    axC.set_ylabel("CK19+ Area (%, median ± IQR, symlog)")
    axC.set_title("C. CK19 Sensitivity Sweep (Thresholds, Macenko, Erosion & 20x)")
    axC.legend(loc="upper left", ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E0", fontsize=7.2)
    axC.grid(axis="y", linestyle=":", alpha=0.4)

    # --- Panel D: Lineage Space Scatter — Ki67 20x LI vs CK19 20x Interior/Slide % ---
    axD = fig.add_subplot(gs[1, 1])
    # Join per-block Ki67, CK19, Arg1
    b_ki = ps[ps["stain"] == "Ki67"][["block_id", "mouse_id", "genotype_group", "pathologist_pct_carcinoma", "ki67_20x_li_pct_020", "ki67_20x_li_pct_030"]].copy()
    b_ck = ps[ps["stain"] == "Keratin19"][["block_id", "ck19_pct_pos_030_brownfilt", "ck19_20x_parenchyma_pct_auth_030"]].copy()
    b_ar = ps[ps["stain"] == "Arginase1"][["block_id", "arg1_viable_dab_mean_ge015"]].copy()
    b_m = b_ki.merge(b_ck, on="block_id", how="inner").merge(b_ar, on="block_id", how="left")
    assert len(b_m) == 19

    # Expected zone for Zhang et al. CK19+ mixed HCC-CCA (>2-30% diffuse CK19+ tumor area)
    rect_zhang = patches.Rectangle((2.0, 0.45), 13.0, 5.1, linewidth=1.1, edgecolor="#9B2C2C",
                                   facecolor="#FED7D7", alpha=0.35, linestyle="--", zorder=1)
    axD.add_patch(rect_zhang)
    axD.text(6.0, 4.75, "Zhang et al. (Alb-Cre)\nCK19+ Mixed HCC-CCA\nExpected Regime\n(0/10 adult blocks here!)",
             ha="center", va="top", fontsize=7.5, color="#9B2C2C", fontweight="bold")

    # Pure HCC zone
    rect_hcc = patches.Rectangle((-0.02, 0.45), 1.65, 5.1, linewidth=1.0, edgecolor="#2D3748",
                                 facecolor="#FEFCBF", alpha=0.22, linestyle=":", zorder=1)
    axD.add_patch(rect_hcc)
    axD.text(0.24, 3.85, "Pure Arg1+ / CK19-\nProliferating HCC", ha="center", va="center",
             fontsize=7.4, color="#744210", fontweight="bold")

    for g, g_lbl in [("WT", "WT"), ("dKO_nontumor", "dKO non-tumor"), ("Tsc1_LKO", "$Tsc1^{\\mathrm{LKO}}$ HCC"), ("dKO_escaper_HCC", "dKO escaper 726")]:
        sub = b_m[b_m["genotype_group"] == g]
        mk = "D" if g == "dKO_escaper_HCC" else "o"
        sizes = 42 + 1.1 * sub["pathologist_pct_carcinoma"].fillna(0).values
        axD.scatter(
            sub["ck19_20x_parenchyma_pct_auth_030"], sub["ki67_20x_li_pct_020"],
            s=sizes, marker=mk, color=PAL[g], edgecolor="#1A202C", lw=0.85, alpha=0.92, label=g_lbl, zorder=4,
        )

    # Label key blocks cleanly without overlap (using offset points for crisp symlog spacing!)
    lbl_pts = {
        "726A": ("726A (70% HCC)\n3/4 core=0%; 1 rim tile=5%", (-118, -14)),
        "726C": ("726C (90%)", (22, 16)),
        "659D": ("659D (65%)", (26, 8)),
        "659A": ("659A (20%)", (42, 4)),
        "720": ("720 (40%)", (26, 6)),
        "737B": ("737B (90%)", (24, -10)),
        "652": ("dKO 652", (54, 2)),
        "660": ("WT 660", (22, -14)),
    }
    for _, r in b_m.iterrows():
        bid = r["block_id"]
        if bid in lbl_pts:
            tag, (ox, oy) = lbl_pts[bid]
            x0, y0 = float(r["ck19_20x_parenchyma_pct_auth_030"]), float(r["ki67_20x_li_pct_020"])
            axD.annotate(
                tag, xy=(x0, y0), xytext=(ox, oy), textcoords="offset points",
                fontsize=6.7, color="#2D3748",
                arrowprops=dict(arrowstyle="-", color="#718096", lw=0.6),
                zorder=6,
            )

    axD.set_xscale("symlog", linthresh=0.1)
    axD.set_xlim(-0.02, 16.0)
    axD.set_xticks([0.0, 0.1, 0.5, 1.0, 5.0, 10.0])
    axD.set_xticklabels(["0%", "0.1%", "0.5%", "1%", "5%", "10%"])
    axD.set_ylim(-0.25, 5.75)
    axD.set_xlabel("CK19+ 20x Bulk Interior Parenchyma / Tumor Core (%, symlog)")
    axD.set_ylabel("Ki67+ 20x Nuclear Labeling Index (%, OD ≥ 0.20)")
    axD.set_title("D. Multi-Stain Lineage Space: Pure Arg1+/CK19- HCC vs. Mixed HCC-CCA")
    axD.legend(loc="center right", frameon=True, facecolor="white", edgecolor="#CBD5E0", fontsize=7.4)
    axD.grid(True, linestyle=":", alpha=0.4)

    fig.suptitle(
        "Direct Quantitative Test vs. Zhang et al. (JCI 2026): Adult AAV-Cre Tsc1^LKO Produces Pure CK19-Negative HCC",
        fontsize=11.4, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.928,
        "Rat anti-CK19 (DAB-rt, 19 slides + 152 20x tiles) confirms crisp portal bile duct controls & 0/10 CK19+ mixed HCC-CCA blocks (adult AAV8-TBG-Cre vs. neonatal Alb-Cre 14/14)",
        ha="center", fontsize=8.3, color="#4A5568",
    )

    for ext in ["png", "pdf"]:
        fig.savefig(FIG_DIR / f"vv011_ck19_ki67_zhang_test.{ext}", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 3: vv011_pathologist_integration.{png,pdf}
# ---------------------------------------------------------------------------
def build_fig3_pathologist(summary: dict, db: dict) -> None:
    print("  Building Figure 3: vv011_pathologist_integration.{png,pdf}...")
    pm, ps, hist55 = db["pm"], db["ps"], db["hist55"]
    conc = summary["pathologist_concordance"]
    full = summary["full_vv011_cohort"]

    fig = plt.figure(figsize=(13.8, 10.0))
    gs = gridspec.GridSpec(2, 2, wspace=0.25, hspace=0.35, left=0.068, right=0.982, top=0.895, bottom=0.08)

    # --- Panel A: Full vv011 (CPC19000, n=55) Blinded Pathologist Lesion Spectrum ---
    axA = fig.add_subplot(gs[0, 0])
    geno_ord = ["WT", "TFE3 KO", "TSC KO", "DKO"]
    geno_lbls = ["WT\n(n=15)", "$Tfe3^{-/Y}$\n(n=12*)", "$Tsc1^{\\mathrm{LKO}}$\n(n=14)", "dKO\n(n=14†)"]
    lesion_order = [
        ("HCC (Carcinoma)", "#C53030"),
        ("Adenoma only", "#ED8936"),
        ("Hemangiosarcoma", "#805AD5"),
        ("Dysplastic foci (FCA)", "#ECC94B"),
        ("Adaptive / Reactive", "#90CDF4"),
        ("Normal", "#E2E8F0"),
    ]
    bottom = np.zeros(len(geno_ord))
    xs = np.arange(len(geno_ord))
    for les_name, col in lesion_order:
        vals = []
        for g in geno_ord:
            sg = hist55[hist55["genotype_key"] == g]
            vals.append(100.0 * (sg["highest_lesion"] == les_name).sum() / len(sg))
        vals = np.array(vals)
        axA.bar(xs, vals, bottom=bottom, width=0.58, color=col, edgecolor="#1A202C", lw=0.7, label=les_name, zorder=3)
        for i, v in enumerate(vals):
            if v >= 9.0:
                cnt = int((hist55.loc[hist55["genotype_key"] == geno_ord[i], "highest_lesion"] == les_name).sum())
                tc = "white" if col in ("#C53030", "#805AD5") else "#1A202C"
                axA.text(xs[i], bottom[i] + v / 2.0, f"{cnt}", ha="center", va="center",
                         fontsize=7.8, fontweight="bold", color=tc, zorder=4)
        bottom += vals

    # Exact Fisher brackets on HCC+Adenoma and Any Neoplasia
    add_sig_bracket(axA, 2, 3, 104, 3.0, "HCC+Ad: 8/14 vs 2/14 (p=0.046)\nAny Neo: 10/14 vs 2/14 (p=0.0063)", fontsize=6.9)
    add_sig_bracket(axA, 0, 2, 125, 3.0, "HCC+Ad vs WT: p=0.0007 (excl. 752/753: 8/12 vs 2/14, p=0.014)", fontsize=6.9)

    axA.set_xticks(xs)
    axA.set_xticklabels(geno_lbls, fontsize=8.0)
    axA.set_ylabel("Fraction of Mice by Highest Blinded Lesion (%)")
    axA.set_ylim(0, 144)
    axA.set_yticks([0, 20, 40, 60, 80, 100])
    axA.set_title("A. Full vv011 Cohort Blinded Pathology Spectrum (CPC19000, n=55)")
    axA.legend(loc="upper left", bbox_to_anchor=(0.0, 0.85), ncol=2, frameon=True,
               facecolor="white", edgecolor="#CBD5E0", fontsize=6.7)
    axA.text(
        0.01, -0.17,
        "*Mouse 741 (TFE3 KO, normal) is WT by post-sac liver PCR (1/11=9.1%).  †Mouse 747B (dKO) rescued from Figure_4.R regex collapse (2/14=14.3%).",
        transform=axA.transAxes, fontsize=6.5, color="#4A5568",
    )

    # --- Panel B: CPC35142 Selection Bias & Serum AFP Concordance Across Full vv011 ---
    axB = fig.add_subplot(gs[0, 1])
    geno_map_x = {"WT": 0, "TFE3 KO": 1, "TSC KO": 2, "DKO": 3}
    rng_j = np.random.default_rng(77)
    for g in geno_ord:
        sg = hist55[hist55["genotype_key"] == g].copy()
        x0 = geno_map_x[g]
        for _, r in sg.iterrows():
            jx = x0 + float(rng_j.uniform(-0.22, 0.22))
            yv = float(r["mean_pct_hcc_plus_ad"])
            sel = bool(r["in_cpc35142"])
            if sel:
                fc = PAL["dKO_escaper_HCC"] if r["mouse_id"] == "726" else (PAL["Tsc1_LKO"] if g == "TSC KO" else (PAL["WT"] if g == "WT" else PAL["dKO_nontumor"]))
                axB.scatter(jx, yv, s=58, marker="D" if r["mouse_id"] == "726" else "o",
                            facecolors=fc, edgecolors="#1A202C", lw=1.0, zorder=5)
            else:
                axB.scatter(jx, yv, s=34, marker="o", facecolors="#EDF2F7", edgecolors="#718096",
                            lw=0.85, alpha=0.9, zorder=3)
            # Label key mice
            if r["mouse_id"] in ("659", "720", "723", "737", "726", "738", "650", "759", "647"):
                ox, oy = {
                    "659": (7, 2), "720": (7, -3), "723": (-26, 2), "737": (7, 2),
                    "726": (-76, -3), "738": (7, 0), "650": (7, 0), "759": (-28, -3), "647": (8, 5),
                }[r["mouse_id"]]
                lbl = f"{r['mouse_id']} (AFP 235)" if r["mouse_id"] == "647" else (f"726 (CPC35142)" if r["mouse_id"] == "726" else str(r["mouse_id"]))
                axB.annotate(lbl, xy=(jx, yv), xytext=(ox, oy), textcoords="offset points",
                             fontsize=6.7, color="#1A202C" if sel else "#4A5568",
                             fontweight="bold" if sel else "normal",
                             arrowprops=dict(arrowstyle="-", color="#A0AEC0", lw=0.55) if r["mouse_id"] in ("647", "726") else None)

    axB.set_xticks([0, 1, 2, 3])
    axB.set_xticklabels(["WT\n(5/15 IHC)", "$Tfe3^{-/Y}$\n(0/12 IHC)", "$Tsc1^{\\mathrm{LKO}}$\n(4/14 IHC)", "dKO\n(6/14 IHC)"], fontsize=7.8)
    axB.set_ylabel("Pathologist Mean % Adenoma + Carcinoma per Mouse")
    axB.set_ylim(-6, 102)
    axB.set_title("B. CPC35142 Selection Bias & Tumor Burden (Full vv011, n=55)")
    axB.grid(axis="y", linestyle=":", alpha=0.4)

    # Legend for selected vs unselected + callout
    hB = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#C53030", markeredgecolor="#1A202C", markersize=7, label="Selected for CPC35142 IHC (n=15)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#EDF2F7", markeredgecolor="#718096", markersize=6, label="Unselected vv011 mice (n=40)"),
    ]
    axB.legend(handles=hB, loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E0", fontsize=7.2)
    rho_afp = full["elisa_concordance"]["afp_wayne_vs_pct_hcc_plus_ad"]["rho"]
    p_afp = full["elisa_concordance"]["afp_wayne_vs_pct_hcc_plus_ad"]["perm_10k_p"]
    p_sel = full["selection_bias"]["TSC_KO_carcinoma_enrichment_fisher_p"]
    axB.text(
        0.02, 0.72,
        f"Selection Bias Alert:\n"
        f"• 4/4 (100%) CPC35142 Tsc1^LKO mice\n"
        f"  had HCC (44.4% vs 8.1% unselected,\n"
        f"  Fisher p={fmt_p(p_sel)})\n"
        f"• 0/12 TFE3 KO in CPC35142\n"
        f"• Full vv011 AFP vs % Tumor:\n"
        f"  ρ={rho_afp:+.2f} (perm p={fmt_p(p_afp)}, n=49)",
        transform=axB.transAxes, ha="left", va="top", fontsize=6.9, color="#2D3748",
        bbox=dict(boxstyle="round,pad=0.28", fc="#FFFBEB", ec="#ECC94B", lw=0.8),
    )

    # --- Panel C: Pathologist % Carcinoma vs Automated GS Zonation Loss (Block-Level + Within-Tumor Dose-Response!) ---
    axC = fig.add_subplot(gs[1, 0])
    gs_blks = ps[ps["stain"] == "GS"].copy()
    for g, g_lbl in [("WT", "WT (Tray T-6)"), ("dKO_nontumor", "dKO NT (Tray T-6)"),
                     ("Tsc1_LKO", "$Tsc1^{\\mathrm{LKO}}$ (Tray T-7)"), ("dKO_escaper_HCC", "dKO 726 (Tray T-7)")]:
        sub = gs_blks[gs_blks["genotype_group"] == g]
        mk = "D" if g == "dKO_escaper_HCC" else "o"
        axC.scatter(sub["pathologist_pct_carcinoma"], sub["gs_pct_pos_035"], s=56, marker=mk,
                    color=PAL[g], edgecolor="#1A202C", lw=0.85, label=g_lbl, zorder=4)

    # Fit linear trend STRICTLY within the 10 tumor-bearing blocks (all on Tray T-7!)
    t_gs = gs_blks[gs_blks["pathologist_pct_carcinoma"] > 0].sort_values("pathologist_pct_carcinoma")
    slope, intercept = np.polyfit(t_gs["pathologist_pct_carcinoma"], t_gs["gs_pct_pos_035"], 1)
    x_line = np.linspace(5, 95, 50)
    axC.plot(x_line, np.maximum(0, slope * x_line + intercept), color="#C53030", linestyle="--", lw=1.3,
             label="Within-Tray-T7 trend (n=10)", zorder=3)

    for _, r in t_gs.iterrows():
        bid = r["block_id"]
        ox, oy = {
            "737A": (6, 4), "723C": (6, -9), "659A": (6, 3), "720": (6, 3),
            "659D": (-32, 4), "723B": (8, -9), "726A": (8, 6),
            "659B": (-42, -5), "737B": (-42, 11), "726C": (-12, 20),
        }.get(bid, (5, 3))
        axC.annotate(bid, xy=(r["pathologist_pct_carcinoma"], r["gs_pct_pos_035"]),
                     xytext=(ox, oy), textcoords="offset points", fontsize=6.9, color="#2D3748",
                     arrowprops=dict(arrowstyle="-", color="#A0AEC0", lw=0.55) if bid in ("659B", "737B", "726C") else None)

    c_all = conc["block_all"]["gs_pct_pos_035"]["vs_pct_carcinoma"]
    c_tum = conc["block_tumor_only"]["gs_pct_pos_035"]["vs_pct_carcinoma"]
    c_gini = conc["block_all"]["gs_spatial_gini"]["vs_pct_carcinoma"]
    axC.text(
        0.98, 0.97,
        f"All blocks (n=19): ρ={c_all['rho']:+.3f} (perm p={fmt_p(c_all['perm_10k_p'])})\n"
        f"Within Tumor Tray T-7 ONLY (n=10):\n"
        f"  ρ={c_tum['rho']:+.3f} (perm p={fmt_p(c_tum['perm_10k_p'])}) — tray-unconfounded!\n"
        f"GS Gini vs % Carc: ρ={c_gini['rho']:+.3f} (p={fmt_p(c_gini['perm_10k_p'])})",
        transform=axC.transAxes, ha="right", va="top", fontsize=7.0, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.3", fc="#F0FFF4", ec="#68D391", lw=0.8),
    )
    axC.set_xlabel("Blinded Pathologist % Carcinoma (CPC19000)")
    axC.set_ylabel("Automated GS+ Interior Area (%, DAB ≥ 0.35)")
    axC.set_xlim(-6, 100)
    axC.set_ylim(-0.6, 12.8)
    axC.set_title("C. Pathologist % Carcinoma vs. Automated GS Zonation Loss")
    axC.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CBD5E0", fontsize=7.0)
    axC.grid(True, linestyle=":", alpha=0.4)

    # --- Panel D: Pathologist % Carcinoma vs H&E Nuclear Size & Ki67 20x LI (Dual-metric summary) ---
    axD = fig.add_subplot(gs[1, 1])
    he_blks = ps[ps["stain"] == "H&E"].copy()
    for g, g_lbl in [("WT", "WT"), ("dKO_nontumor", "dKO NT"),
                     ("Tsc1_LKO", "$Tsc1^{\\mathrm{LKO}}$"), ("dKO_escaper_HCC", "dKO 726")]:
        sub = he_blks[he_blks["genotype_group"] == g]
        mk = "D" if g == "dKO_escaper_HCC" else "o"
        axD.scatter(sub["pathologist_pct_carcinoma"], sub["he_20x_hep_nuc_area_median_um2"],
                    s=56, marker=mk, color=PAL[g], edgecolor="#1A202C", lw=0.85, label=g_lbl, zorder=4)

    t_he = he_blks[he_blks["pathologist_pct_carcinoma"] > 0].sort_values("pathologist_pct_carcinoma")
    s_he, i_he = np.polyfit(t_he["pathologist_pct_carcinoma"], t_he["he_20x_hep_nuc_area_median_um2"], 1)
    axD.plot(x_line, s_he * x_line + i_he, color="#C53030", linestyle="--", lw=1.3, label="Within-tumor trend (n=10)", zorder=3)

    for _, r in he_blks.iterrows():
        bid = r["block_id"]
        if bid in ("660", "737A", "720", "737B", "659B", "726A", "726C", "659D", "723B"):
            ox, oy = {
                "660": (7, -2), "737A": (6, 3), "720": (6, 3), "737B": (-32, -8),
                "659B": (-32, 7), "726A": (-34, -8), "726C": (-30, 14),
                "659D": (-28, -9), "723B": (6, 4),
            }[bid]
            tag = "WT 660 (steatosis)" if bid == "660" else bid
            axD.annotate(tag, xy=(r["pathologist_pct_carcinoma"], r["he_20x_hep_nuc_area_median_um2"]),
                         xytext=(ox, oy), textcoords="offset points", fontsize=6.9, color="#2D3748")

    c_he_all = conc["block_all"]["he_20x_hep_nuc_area_median_um2"]["vs_pct_carcinoma"]
    c_he_tum = conc["block_tumor_only"]["he_20x_hep_nuc_area_median_um2"]["vs_pct_carcinoma"]
    c_ki_all = conc["block_all"]["ki67_20x_li_pct_020"]["vs_pct_carcinoma"]
    c_ck_tum = conc["block_tumor_only"]["ck19_cc_per_mm2_030_brownfilt"]["vs_pct_carcinoma"]
    axD.text(
        0.98, 0.97,
        f"H&E Hep. Nuc. Size vs % Carc:\n"
        f"  All blocks (n=20): ρ={c_he_all['rho']:+.3f} (perm p={fmt_p(c_he_all['perm_10k_p'])})\n"
        f"  Tumor only (n=10): ρ={c_he_tum['rho']:+.3f} (perm p={fmt_p(c_he_tum['perm_10k_p'])})\n"
        f"Other automated concordance vs % Carc:\n"
        f"  Ki67 ≥0.20 (n=19): ρ={c_ki_all['rho']:+.3f} (perm p={fmt_p(c_ki_all['perm_10k_p'])})\n"
        f"  CK19 ducts (n=10 tumor): ρ={c_ck_tum['rho']:+.3f} (displaced!)",
        transform=axD.transAxes, ha="right", va="top", fontsize=6.85, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.3", fc="#F7FAFC", ec="#CBD5E0", lw=0.8),
    )
    axD.set_xlabel("Blinded Pathologist % Carcinoma (CPC19000)")
    axD.set_ylabel("H&E 20x Hepatocyte Median Nuclear Area (µm²)")
    axD.set_xlim(-6, 100)
    axD.set_ylim(36, 78)
    axD.set_title("D. Pathologist % Carcinoma vs. H&E Nuclear Dedifferentiation")
    axD.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#CBD5E0", fontsize=7.0)
    axD.grid(True, linestyle=":", alpha=0.4)

    fig.suptitle(
        "Integration of Blinded Pathologist Review (CPC19000, n=55) with Automated CPC35142 IHC & H&E Quantification",
        fontsize=11.4, fontweight="bold", y=0.962,
    )
    fig.text(
        0.5, 0.928,
        "Full vv011 cohort re-audit (Dr. Enrico Radaelli, blinded) confirms Tfe3 deletion suppresses hepatocellular neoplasia, flags CPC35142 selection bias, & validates automated metrics within Tray B",
        ha="center", fontsize=8.2, color="#4A5568",
    )

    for ext in ["png", "pdf"]:
        fig.savefig(FIG_DIR / f"vv011_pathologist_integration.{ext}", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Figure 4: vv011_suppfig3_audit.{png,pdf}
# ---------------------------------------------------------------------------
def build_fig4_suppfig3_audit(summary: dict, db: dict) -> None:
    print("  Building Figure 4: vv011_suppfig3_audit.{png,pdf}...")
    sf3_path = REPO_ROOT / "Manuscript" / "Supplementary_Figure_3.png"
    assert sf3_path.exists()
    sf3 = np.array(Image.open(sf3_path).convert("RGB"))
    assert sf3.shape == (2953, 2056, 3)

    # Exact verified panel boxes from 01_audit_vv011_metadata_and_figs.py
    x_gs = (1407, 2033)
    y_runs = [(83, 540), (543, 1000), (1037, 1494), (1497, 1953), (1991, 2448), (2451, 2907)]
    gs_wt1 = sf3[y_runs[0][0]:y_runs[0][1], x_gs[0]:x_gs[1]]   # 457 x 626
    gs_wt2 = sf3[y_runs[1][0]:y_runs[1][1], x_gs[0]:x_gs[1]]   # 457 x 626
    gs_tsc1 = sf3[y_runs[2][0]:y_runs[2][1], x_gs[0]:x_gs[1]]  # 457 x 626
    gs_dko1 = sf3[y_runs[4][0]:y_runs[4][1], x_gs[0]:x_gs[1]]  # 457 x 626
    gs_dko2 = sf3[y_runs[5][0]:y_runs[5][1], x_gs[0]:x_gs[1]]  # 456 x 626

    # Exact pixel difference maps
    # Defect 1: WT_2 vs dKO_1 at dy=+10, dx=0 (447 x 626 overlap)
    ov1_a = gs_wt2[10:, :]
    ov1_b = gs_dko1[:447, :]
    diff1 = np.abs(ov1_a.astype(float) - ov1_b.astype(float)).mean(axis=2)
    # Mask bottom-right scalebar for display clarity
    diff1_vis = diff1.copy()
    diff1_vis[int(447 * 0.80):, int(626 * 0.72):] = 0.0

    # Defect 2: WT_1 vs dKO_2 piecewise aligned (y<99 dy=0, y>=99 dy=+1)
    pw_a = np.concatenate([gs_wt1[:99, :], gs_wt1[100:457, :]], axis=0)
    pw_b = gs_dko2
    diff2 = np.abs(pw_a.astype(float) - pw_b.astype(float)).mean(axis=2)
    diff2_vis = diff2.copy()
    diff2_vis[int(456 * 0.80):, int(626 * 0.72):] = 0.0

    # Load 726A GS overview to extract matched region for Defect 3 (l0=(36290, 20343))
    ov_726A_matches = list((OUT_DIR / "overviews" / "GS").glob("726A_GS_*.png"))
    assert len(ov_726A_matches) == 1
    ov_726A = np.array(Image.open(ov_726A_matches[0]).convert("RGB"))
    # Compute scale from master dimensions of 726A GS
    ps = db["ps"]
    row_726A = ps[(ps["stain"] == "GS") & (ps["block_id"] == "726A")].iloc[0]
    w0_726A, h0_726A = float(row_726A["width_px"]), float(row_726A["height_px"])
    oh, ow = ov_726A.shape[:2]
    sx, sy = ow / w0_726A, oh / h0_726A
    # Locate exact 1:1 framing & scale of gs_tsc1 inside ov_726A via multi-scale FFT NCC
    from scipy.signal import fftconvolve
    Ag = ov_726A.mean(axis=2).astype(float)
    best_match = (-1.0, 0, 0, 0, 0)
    for sc in [0.85, 0.90, 0.95, 1.00, 1.05, 1.10, 1.15]:
        w_ov, h_ov = int(round(7630 * sx * sc)), int(round(5556 * sy * sc))
        tmpl = np.array(Image.fromarray(gs_tsc1).resize((w_ov, h_ov), Image.Resampling.BILINEAR)).mean(axis=2).astype(float)
        th_s, tw_s = int(h_ov * 0.78), int(w_ov * 0.80)  # mask scalebar & 'T' label on right
        T = tmpl[:th_s, :tw_s]
        T0 = T - T.mean()
        tnorm = float(np.sqrt(np.sum(T0 ** 2)))
        num = fftconvolve(Ag, T0[::-1, ::-1], mode="valid")
        sA = fftconvolve(Ag, np.ones(T0.shape), mode="valid")
        sA2 = fftconvolve(Ag ** 2, np.ones(T0.shape), mode="valid")
        ncc_map = num / (np.sqrt(np.maximum(sA2 - (sA ** 2) / T0.size, 1e-12)) * tnorm)
        by, bx = np.unravel_index(np.argmax(ncc_map), ncc_map.shape)
        r_val = float(ncc_map[by, bx])
        if r_val > best_match[0]:
            best_match = (r_val, int(by), int(bx), w_ov, h_ov)
    match_r_726A, by, bx, w_ov, h_ov = best_match
    crop_726A_gs = ov_726A[by:min(oh, by + h_ov), bx:min(ow, bx + w_ov)]
    assert match_r_726A > 0.82, f"Unexpectedly weak 726A match: {match_r_726A}"

    # Load verified authentic replacement GS panels from CPC35143 (explorer verified crops!)
    crops_dir = OUT_DIR / "crops_20x"
    rep_specs = [
        ("Authentic WT #1\n(Mouse 645 GS)", crops_dir / "sf3_wt1_645_GS.png", PAL["WT"]),
        ("Authentic WT #2\n(Mouse 668 GS)", crops_dir / "sf3_wt2_668_GS_v2.png", PAL["WT"]),
        ("Authentic Tsc1^LKO #1\n(Mouse 720 GS)", crops_dir / "sf3_tsc1_720_GS_v2.png", PAL["Tsc1_LKO"]),
        ("Authentic dKO #1\n(Mouse 652 GS)", crops_dir / "sf3_dko1_652_GS.png", PAL["dKO_nontumor"]),
        ("Authentic dKO #2\n(Mouse 656 GS)", crops_dir / "sf3_dko2_656_GS.png", PAL["dKO_nontumor"]),
    ]
    for _, rp, _ in rep_specs:
        assert rp.exists(), f"Missing replacement crop: {rp}"

    # Build clean 4-row forensic figure
    fig = plt.figure(figsize=(14.4, 13.0))
    outer = gridspec.GridSpec(4, 1, height_ratios=[1.05, 1.05, 1.05, 1.0], hspace=0.45,
                              left=0.04, right=0.98, top=0.905, bottom=0.035)

    def show_panel_img(ax, img, title, border_col, subtitle=None):
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color(border_col)
            sp.set_linewidth(2.0)
        ax.set_title(title, fontsize=8.4, fontweight="bold", color=border_col, pad=4)
        if subtitle:
            ax.set_xlabel(subtitle, fontsize=7.2, color="#2D3748", labelpad=3)

    # --- ROW 1: Defect 1 (WT_2 == dKO_1, exact bit-for-bit duplicate from dKO 658) ---
    g1 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], wspace=0.14)
    ax1a = fig.add_subplot(g1[0, 0])
    ax1b = fig.add_subplot(g1[0, 1])
    ax1c = fig.add_subplot(g1[0, 2])
    show_panel_img(ax1a, gs_wt2, "SF3 Row 2: Labeled 'WT #2' GS", "#C53030",
                   "Actual slide source: dKO mouse 658 (r=0.927)")
    show_panel_img(ax1b, gs_dko1, "SF3 Row 5: Labeled 'dKO #1' GS", "#C53030",
                   "Actual slide source: dKO mouse 658 (r=0.933)")
    im1 = ax1c.imshow(diff1_vis, cmap="magma", vmin=0, vmax=30)
    ax1c.set_xticks([]); ax1c.set_yticks([])
    for sp in ax1c.spines.values():
        sp.set_visible(True); sp.set_color("#1A202C"); sp.set_linewidth(1.5)
    ax1c.set_title("Defect 1 Proof: |WT_2 − dKO_1| (dy=+10 px)", fontsize=8.4, fontweight="bold", color="#9B2C2C", pad=4)
    ax1c.text(
        0.5, 0.5,
        "EXACT BIT-FOR-BIT IDENTITY\n\n"
        "Per-channel RGB r = 1.000000\n"
        "MAE = 0.0000  |  RMSE = 0.0000\n"
        "100.00% exact 0-diff pixels\n"
        "Local SSIM = 1.000000\n"
        "(Overlap: 447 × 626 px, scalebar masked)",
        transform=ax1c.transAxes, ha="center", va="center", fontsize=7.8, fontweight="bold",
        color="white", bbox=dict(boxstyle="round,pad=0.45", fc="#1A202C", ec="#FC8181", alpha=0.88, lw=1.2),
    )

    # --- ROW 2: Defect 2 (WT_1 == dKO_2, 1-px height-resized duplicate from dKO 657) ---
    g2 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], wspace=0.14)
    ax2a = fig.add_subplot(g2[0, 0])
    ax2b = fig.add_subplot(g2[0, 1])
    ax2c = fig.add_subplot(g2[0, 2])
    show_panel_img(ax2a, gs_wt1, "SF3 Row 1: Labeled 'WT #1' GS (457 px)", "#C53030",
                   "Actual slide source: dKO mouse 657 (r=0.923)")
    show_panel_img(ax2b, gs_dko2, "SF3 Row 6: Labeled 'dKO #2' GS (456 px)", "#C53030",
                   "Actual slide source: dKO mouse 657 (r=0.922)")
    im2 = ax2c.imshow(diff2_vis, cmap="magma", vmin=0, vmax=30)
    ax2c.set_xticks([]); ax2c.set_yticks([])
    for sp in ax2c.spines.values():
        sp.set_visible(True); sp.set_color("#1A202C"); sp.set_linewidth(1.5)
    ax2c.set_title("Defect 2 Proof: Piecewise |WT_1 − dKO_2| (y<99:0; ≥99:+1)", fontsize=8.3, fontweight="bold", color="#9B2C2C", pad=4)
    ax2c.text(
        0.5, 0.14,
        "1-PX HEIGHT-RESIZED DUPLICATE (dKO 657)\n"
        "327/456 (71.71%) full scanlines MAE = 0.000\n"
        "Piecewise RGB r = 0.9899 | MAE = 1.61 | SSIM = 0.9767",
        transform=ax2c.transAxes, ha="center", va="bottom", fontsize=7.2, fontweight="bold",
        color="white", bbox=dict(boxstyle="round,pad=0.35", fc="#1A202C", ec="#FC8181", alpha=0.86, lw=1.1),
    )

    # --- ROW 3: Defect 3 (Wrong Genotype: TSC_1 GS = dKO escaper 726A) + All-153-Pairs Correlation Audit ---
    g3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], width_ratios=[1.0, 1.0, 1.25], wspace=0.42)
    ax3a = fig.add_subplot(g3[0, 0])
    ax3b = fig.add_subplot(g3[0, 1])
    ax3c = fig.add_subplot(g3[0, 2])

    show_panel_img(ax3a, gs_tsc1, "SF3 Row 3: Labeled 'TSC^LKO #1' GS", "#D69E2E",
                   "Mislabeled genotype (scale bar also 1.52× off: 90 px = 304 µm)")
    show_panel_img(ax3b, crop_726A_gs, "Matched CPC35143 Slide: dKO Escaper 726A GS", "#D69E2E",
                   "Exact provenance match at l0=(36290, 20343), r = 0.928 (TFE3-/Y!)")

    # Exhaustive 153-pair RGB correlation lollipop/bar plot
    sf3_sum = summary["suppfig3_integrity_summary"]
    top_pairs = [
        ("GS: WT_2 vs dKO_1\n(Exact dup, dKO 658)", 1.0000, "#C53030"),
        ("GS: WT_1 vs dKO_2\n(1-px resize, dKO 657)", 0.9899, "#E53E3E"),
        ("Next highest of 151\n(GS: TSC_2 vs dKO_1)", sf3_sum["max_non_duplicate_r_rgb_channel_mean"], "#718096"),
        ("4th pair of 153\n(GS: dKO_1 vs dKO_2)", 0.1415, "#A0AEC0"),
        ("Fig 4D H&E max\n(0/15 pairs dup.)", 0.1234, "#4A5568"),
    ]
    yp = np.arange(len(top_pairs))[::-1]
    ax3c.barh(yp, [t[1] for t in top_pairs], height=0.58, color=[t[2] for t in top_pairs],
              edgecolor="#1A202C", lw=0.8, zorder=3)
    for y, (_, val, col) in zip(yp, top_pairs):
        ax3c.text(val + 0.02, y, f"r = {val:.4f}", va="center", ha="left",
                  fontsize=7.6, fontweight="bold" if val > 0.5 else "normal", color="#1A202C")
    ax3c.set_yticks(yp)
    ax3c.set_yticklabels([t[0] for t in top_pairs], fontsize=7.3)
    ax3c.set_xlim(0, 1.24)
    ax3c.set_xlabel("Max Per-Channel RGB Pearson r (Across All 8 Dihedral Transforms)")
    ax3c.set_title("Exhaustive 1,224-Test Audit (153 Pairs × 8 Transforms)", fontsize=8.4, fontweight="bold", pad=4)
    ax3c.axvline(0.5, color="#CBD5E0", linestyle="--", lw=0.9)
    ax3c.grid(axis="x", linestyle=":", alpha=0.4)

    # --- ROW 4: Verified Authentic Replacement GS Panels from CPC35143 (exact 200 um bars) ---
    fig.text(
        0.5, 0.226,
        "Verified Authentic CPC35143 GS Replacement Panels (Zero Duplication, Single-Mouse Matched, Exact 0.27 µm/px Calibration)",
        ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#22543D",
    )
    g4 = gridspec.GridSpecFromSubplotSpec(1, 5, subplot_spec=outer[3], wspace=0.08)
    for i, (lbl, rp, bcol) in enumerate(rep_specs):
        axr = fig.add_subplot(g4[0, i])
        img_r = np.array(Image.open(rp).convert("RGB"))
        # Burn exact 200 um scale bar on replacement panel (FOV = 6200 l0 px = 1674 um -> 200/1674 = 11.95% width)
        rh, rw = img_r.shape[:2]
        bar_w = int(round(rw * (200.0 / 1674.0)))
        bar_h = max(8, int(round(rh * 0.018)))
        img_disp = img_r.copy()
        y_b1, y_b0 = rh - int(rh * 0.055), rh - int(rh * 0.055) - bar_h
        x_b1, x_b0 = rw - int(rw * 0.045), rw - int(rw * 0.045) - bar_w
        img_disp[y_b0 - 4:y_b1 + 4, x_b0 - 6:x_b1 + 6] = 255
        img_disp[y_b0:y_b1, x_b0:x_b1] = 0
        show_panel_img(axr, img_disp, lbl, bcol, "Verified CPC35143 | exact 200 µm bar")
        axr.text(
            0.945, 0.105, "200 µm", transform=axr.transAxes, ha="right", va="bottom",
            fontsize=6.6, fontweight="bold", color="#1A202C",
            bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none", alpha=0.82),
        )

    fig.suptitle(
        "Forensic Integrity Audit of Manuscript Supplementary Figure 3 & Verified Authentic CPC35143 GS Replacements",
        fontsize=11.6, fontweight="bold", y=0.968,
    )
    fig.text(
        0.5, 0.938,
        "Confirmed 4 pre-submission defects in current Supplementary_Figure_3.png: (1-2) Both WT GS panels are duplicated dKO mice (657, 658) leaving 0 authentic WT GS; "
        "(3) TSC_1 GS is mislabeled dKO escaper 726A; (4) 1.52× scale-bar error. Bottom row: verified spotless replacements.",
        ha="center", fontsize=8.0, color="#4A5568",
    )

    for ext in ["png", "pdf"]:
        fig.savefig(FIG_DIR / f"vv011_suppfig3_audit.{ext}", dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Entry Point & Console Summary
# ---------------------------------------------------------------------------
def main() -> None:
    summary, mouse_df, db = run_all_statistics()

    print("[5/5] Generating publication-grade figures (.png + .pdf)...")
    build_fig1_multistain(summary, db)
    build_fig2_ck19_zhang(summary, db)
    build_fig3_pathologist(summary, db)
    expected_figs = [
        "vv011_multistain_comparison",
        "vv011_ck19_ki67_zhang_test",
        "vv011_pathologist_integration",
    ]
    sf3_png = REPO_ROOT / "Manuscript" / "Supplementary_Figure_3.png"
    if sf3_png.exists() and (OUT_DIR / "overviews" / "GS").exists() and (OUT_DIR / "crops_20x").exists():
        build_fig4_suppfig3_audit(summary, db)
        expected_figs.append("vv011_suppfig3_audit")
    else:
        print("  [skip] vv011_suppfig3_audit (raw pre-revision PNG / WSI overview cache not bundled)")
    for stem in expected_figs:
        for ext in ["png", "pdf"]:
            p = FIG_DIR / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 10_000, f"Missing/tiny figure: {p}"

    # Print concise quantitative recap for verification
    print("\n=== KEY VERIFIED NUMBERS ===")
    ms = summary["mouse_level_multistain"]
    for m in ["ki67_20x_li_pct_030", "ki67_20x_li_pct_020", "ck19_pct_pos_030_brownfilt",
              "ck19_cc_per_mm2_030_brownfilt", "ck19_20x_parenchyma_pct_auth_030",
              "gs_pct_pos_035", "gs_spatial_gini", "gs_tile250_dab_p90_minus_p10",
              "arg1_viable_dab_mean_ge015", "arg1_pct_pos_015", "arg1_pct_neg_lt010",
              "he_20x_hep_nuc_area_median_um2", "he_20x_nuclei_per_mm2"]:
        aw = ms[m]["aggregations"]["aw"]
        s = aw["summary"]
        p1 = aw["pairwise"]["Tsc1LKO_vs_WT"]
        p2 = aw["pairwise"]["Tsc1LKO_vs_dKO_nontumor"]
        p3 = aw["pairwise"]["Tsc1LKO_vs_dKO_all"]
        pt = aw["pairwise"]["Tumor_vs_NonTumor"]
        mlm = ms[m]["block_models_dKO_nontumor"]["mixedlm"]
        cr = ms[m]["block_models_dKO_nontumor"]["cluster_robust_ols"]
        print(
            f"{m:34s} | med WT={s['WT']['median']:7.3f} TSC={s['Tsc1_LKO']['median']:7.3f} dKOnt={s['dKO_nontumor']['median']:7.3f} 726={s['dKO_escaper_726']:7.3f} "
            f"| KWp={aw['kruskal_dKO_nontumor']['kw_perm_10k_p']:.4f} "
            f"| TSCvWT mwu={p1['mwu_p']:.4f} exPerm={p1['perm_exact_mean_p']:.4f} d={p1['cliffs_delta']:+.2f} g={p1['hedges_g']:+.2f} "
            f"| TSCvdKOnt mwu={p2['mwu_p']:.4f} d={p2['cliffs_delta']:+.2f} | TSCvdKOall mwu={p3['mwu_p']:.4f} "
            f"| TumVsNT exPerm={pt['perm_exact_mean_p']:.4f} d={pt['cliffs_delta']:+.2f} "
            f"| CR_p(WT)={cr['WT_vs_Tsc1_LKO']['p_cluster']:.4f} ICC={mlm['icc'] if mlm['icc'] is not None else -1:.2f}"
        )

    print("\n=== ESCAPER 726 MULTIVARIATE 5-STAIN Z-DISTANCE ===")
    print(json.dumps(summary["special_sensitivities"]["escaper_726_phenocopy"]["multivariate_z_distances_5stain"], indent=2))

    print("\n=== TRAY HEMATOXYLIN COUNTERSTAIN DRIFT CHECK ===")
    for st, td in summary["tray_confounding_audit"].items():
        r = td["hem_od_mean_trayA_vs_trayB"]
        print(f"  {st:10s} ({td['tray_A_nontumor']} vs {td['tray_B_tumor']}): medA={r['median_b']:.4f} vs medB={r['median_a']:.4f}, mwu_p={r['mwu_p']:.4f}, d={r['cliffs_delta']:+.2f}")

    print("\n[done] 05_vv011_stats_and_plots.py finished with 0 errors.")


if __name__ == "__main__":
    main()
