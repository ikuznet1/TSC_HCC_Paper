#!/usr/bin/env python3
"""
02_figure4_panels_BCF.py

Publication-grade standalone vector PDF panels (B, C, F) and statistical audit
JSON for Manuscript Figure 4, reproduced directly from the bundled vv011 source
tables (no proprietary Illustrator .ai file required).

Inputs (under data/):
  - vv011_pathologist_mouse_summary.csv  (n=66 vv011 cohort, n=55 CPC19000, n=51 ELISA)
  - Fig4F_quant.xlsx                     (n=5/group liver pS6K & S6K western quant)

Outputs:
  - figures/py_panels/Fig4B_ALT_AFP.pdf
  - figures/py_panels/Fig4C_hepatocellular_tumor.pdf
  - figures/py_panels/Fig4F_pS6K_quant.pdf
  - outputs/figure4_stats_audit.json
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

FIG4_ROOT = Path(os.environ.get("FIG4_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = FIG4_ROOT / "data"
PANEL_DIR = FIG4_ROOT / "figures" / "py_panels"
OUT_DIR = FIG4_ROOT / "outputs"
PANEL_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

SUMMARY_CSV = DATA_DIR / "vv011_pathologist_mouse_summary.csv"
FIG4F_XLSX = DATA_DIR / "Fig4F_quant.xlsx"

DPI = 300.0
FS = 7.0
FS_NS_BC = 6.0
STAR_FS_BC = 7.0
STAR_FS_F = 10.0
FS_NS_F = 7.0
LW = 0.75

COL_BAR = "#B5B5B5"
COL_EDGE = "#111111"
COL_DOT = "#111111"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "mathtext.default": "regular",
    "font.size": FS,
    "axes.labelsize": FS,
    "xtick.labelsize": FS,
    "ytick.labelsize": FS,
    "axes.linewidth": LW,
    "xtick.major.size": 2.2,
    "xtick.major.width": LW,
    "xtick.major.pad": 1.8,
    "ytick.major.size": 2.2,
    "ytick.major.width": LW,
    "ytick.major.pad": 1.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})


def stars(p: float) -> str:
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def style_clean_ax(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(LW)
    ax.spines["bottom"].set_linewidth(LW)
    ax.tick_params(direction="out", colors="#111111")


def add_vbracket_pt(
    ax, x_data_base: float, dx_pt: float, y1: float, y2: float, label: str,
    gap_pt: float = 8.0, lw: float = LW, star_fs: float = STAR_FS_BC,
    ns_fs: float = FS_NS_BC, bold_stars: bool = True,
) -> None:
    fig = ax.figure
    ax_w_pt = ax.get_position().width * fig.get_figwidth() * 72.0
    x_span = ax.get_xlim()[1] - ax.get_xlim()[0]
    du_per_pt = x_span / max(ax_w_pt, 1.0)

    xb = x_data_base + dx_pt * du_per_pt
    tick_du = 2.0 * du_per_pt
    ax.plot([xb - tick_du, xb, xb, xb - tick_du], [y1, y1, y2, y2],
            color="#111111", lw=lw, clip_on=False)
    is_star = label != "ns"
    ax.text(
        xb + (1.6 if is_star else 2.0) * du_per_pt,
        0.5 * (y1 + y2),
        label,
        ha="left", va="center",
        rotation=90 if is_star else 270,
        fontsize=star_fs if is_star else ns_fs,
        fontweight="bold" if (is_star and bold_stars) else "normal",
        color="#111111", clip_on=False,
    )


def load_data() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    pm = pd.read_csv(SUMMARY_CSV, dtype={"mouse_id": str})
    assert len(pm) == 66, f"Expected 66 vv011 mice, got {len(pm)}"
    pm["genotype_pcr_verified"] = pm["genotype_key"].str.strip()
    assert (pm["mouse_id"] == "741").sum() == 1
    pm.loc[pm["mouse_id"] == "741", "genotype_pcr_verified"] = "WT"

    elisa = pm[pm["afp_wayne_ng_ml"].notna()].copy()
    assert len(elisa) == 51
    elisa["alt_undil_ng_ml"] = elisa["alt_wayne_pg_ml"] * 0.2

    histo = pm[pm["in_cpc19000"] == True].copy()
    assert len(histo) == 55
    assert "747" in set(histo["mouse_id"]) and "747B" in set(histo["mouse_id"])

    wb = openpyxl.load_workbook(FIG4F_XLSX, data_only=True)
    ws = wb["Sheet1"]
    rows = []
    for r in range(2, 17):
        g = str(ws.cell(r, 1).value).strip()
        rows.append({
            "genotype": g,
            "pS6K": float(ws.cell(r, 3).value),
            "S6K": float(ws.cell(r, 5).value),
            "ratio": float(ws.cell(r, 6).value),
        })
    wb_df = pd.DataFrame(rows)
    assert len(wb_df) == 15
    return elisa, histo, wb_df


def draw_panel_B_sub(ax, df: pd.DataFrame, col: str, xlabel: str,
                     xlim: tuple[float, float], xticks: list[float]) -> dict:
    order = ["WT", "TSC KO", "TFE3 KO", "DKO"]
    labels = ["WT", "TSC$^{\\mathrm{LKO}}$", "TFE3$^{-/\\mathrm{Y}}$", "dKO"]
    rng = np.random.default_rng(42)

    vals_list = [df.loc[df["genotype_pcr_verified"] == g, col].dropna().to_numpy() for g in order]
    ax.boxplot(
        vals_list, positions=np.arange(4), vert=False, widths=0.56,
        patch_artist=True, showfliers=False,
        boxprops=dict(facecolor=COL_BAR, edgecolor=COL_EDGE, linewidth=LW),
        medianprops=dict(color=COL_EDGE, linewidth=1.1),
        whiskerprops=dict(color=COL_EDGE, linewidth=LW),
        capprops=dict(color=COL_EDGE, linewidth=LW),
        zorder=2,
    )
    for yi, vals in enumerate(vals_list):
        jit = rng.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(vals, np.full_like(vals, yi) + jit, s=6.5, color=COL_DOT,
                   edgecolors="white", linewidths=0.3, zorder=4)

    ax.set_yticks(np.arange(4))
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.55, 3.55)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xlabel(xlabel, labelpad=2.0)
    style_clean_ax(ax)

    p_tsc_wt = float(stats.mannwhitneyu(vals_list[1], vals_list[0], alternative="two-sided").pvalue)
    p_tsc_tfe3 = float(stats.mannwhitneyu(vals_list[1], vals_list[2], alternative="two-sided").pvalue)
    p_tsc_dko = float(stats.mannwhitneyu(vals_list[1], vals_list[3], alternative="two-sided").pvalue)
    p_dko_wt = float(stats.mannwhitneyu(vals_list[3], vals_list[0], alternative="two-sided").pvalue)

    gap_pt = 8.0
    add_vbracket_pt(ax, xlim[1], 3.5, 0.0, 1.0, stars(p_tsc_wt), gap_pt=gap_pt)
    add_vbracket_pt(ax, xlim[1], 3.5 + gap_pt, 1.0, 2.0, stars(p_tsc_tfe3), gap_pt=gap_pt)
    add_vbracket_pt(ax, xlim[1], 3.5 + 2 * gap_pt, 1.0, 3.0, stars(p_tsc_dko), gap_pt=gap_pt)

    return {
        "n_per_group": {g: int(len(v)) for g, v in zip(order, vals_list)},
        "median_per_group": {g: round(float(np.median(v)), 2) for g, v in zip(order, vals_list)},
        "mw_p_TSC_vs_WT": round(p_tsc_wt, 6),
        "mw_p_TSC_vs_TFE3": round(p_tsc_tfe3, 6),
        "mw_p_TSC_vs_dKO": round(p_tsc_dko, 6),
        "mw_p_dKO_vs_WT": round(p_dko_wt, 6),
    }


def draw_panel_C_bar(ax, histo: pd.DataFrame) -> dict:
    order = ["WT", "TSC KO", "TFE3 KO", "DKO"]
    labels = ["WT", "TSC$^{\\mathrm{LKO}}$", "TFE3$^{-/\\mathrm{Y}}$", "dKO"]
    counts = {}
    pcts = []
    for g in order:
        sub = histo[histo["genotype_pcr_verified"] == g]["has_hcc_or_adenoma"].astype(bool)
        k, n = int(sub.sum()), int(len(sub))
        counts[g] = (k, n)
        pcts.append(100.0 * k / n)

    ys = np.arange(4)
    ax.barh(ys, pcts, height=0.60, color=COL_BAR, edgecolor=COL_EDGE, linewidth=LW, zorder=2)
    for yi, g in enumerate(order):
        k, n = counts[g]
        ax.text(pcts[yi] + 1.8, yi, f"{k}/{n}", va="center", ha="left", fontsize=6.0, color="#111111")

    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.55, 3.55)
    ax.set_xlim(0, 72)
    ax.set_xticks([0, 20, 40, 60])
    ax.set_xlabel("% Hepatocellular Tumor", labelpad=2.0)
    style_clean_ax(ax)

    def fp(a: str, b: str) -> float:
        ka, na = counts[a]
        kb, nb = counts[b]
        return float(stats.fisher_exact([[ka, na - ka], [kb, nb - kb]])[1])

    p_tsc_wt = fp("TSC KO", "WT")
    p_tsc_tfe3 = fp("TSC KO", "TFE3 KO")
    p_tsc_dko = fp("TSC KO", "DKO")
    p_dko_wt = fp("DKO", "WT")

    gap_pt = 8.0
    add_vbracket_pt(ax, 72.0, 3.5, 0.0, 1.0, stars(p_tsc_wt), gap_pt=gap_pt)
    add_vbracket_pt(ax, 72.0, 3.5 + gap_pt, 1.0, 2.0, stars(p_tsc_tfe3), gap_pt=gap_pt)
    add_vbracket_pt(ax, 72.0, 3.5 + 2 * gap_pt, 1.0, 3.0, stars(p_tsc_dko), gap_pt=gap_pt)

    return {
        "counts_k_n": counts,
        "pct": {g: round(100.0 * counts[g][0] / counts[g][1], 2) for g in order},
        "fisher_p_TSC_vs_WT": round(p_tsc_wt, 6),
        "fisher_p_TSC_vs_TFE3": round(p_tsc_tfe3, 6),
        "fisher_p_TSC_vs_dKO": round(p_tsc_dko, 6),
        "fisher_p_dKO_vs_WT": round(p_dko_wt, 6),
    }


def draw_panel_F_sub(ax, wb_df: pd.DataFrame, col: str, xlabel: str,
                     xlim: tuple[float, float], xticks: list[float]) -> dict:
    order = ["WT", "TSC KO", "dKO"]
    labels = ["WT", "TSC$^{\\mathrm{LKO}}$", "dKO"]
    rng = np.random.default_rng(42)

    vals_list = [wb_df.loc[wb_df["genotype"] == g, col].to_numpy() for g in order]
    means = [float(v.mean()) for v in vals_list]
    sems = [float(v.std(ddof=1) / np.sqrt(len(v))) for v in vals_list]
    ys = np.arange(3)

    ax.barh(ys, means, height=0.56, color=COL_BAR, edgecolor=COL_EDGE, linewidth=LW, zorder=2)
    ax.errorbar(means, ys, xerr=sems, fmt="none", ecolor=COL_EDGE,
                elinewidth=LW, capsize=2.0, capthick=LW, zorder=3)
    for yi, vals in enumerate(vals_list):
        jit = rng.uniform(-0.11, 0.11, size=len(vals))
        ax.scatter(vals, np.full_like(vals, yi) + jit, s=8.0, color=COL_DOT,
                   edgecolors="white", linewidths=0.35, zorder=4)

    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_ylim(-0.55, 2.55)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.set_xlabel(xlabel, labelpad=2.0)
    style_clean_ax(ax)

    p_wt_tsc = float(stats.mannwhitneyu(vals_list[0], vals_list[1], alternative="two-sided").pvalue)
    p_wt_dko = float(stats.mannwhitneyu(vals_list[0], vals_list[2], alternative="two-sided").pvalue)
    p_tsc_dko = float(stats.mannwhitneyu(vals_list[1], vals_list[2], alternative="two-sided").pvalue)

    gap_pt = 9.0
    add_vbracket_pt(ax, xlim[1], 4.5, 0.0, 1.0, stars(p_wt_tsc),
                    gap_pt=gap_pt, lw=LW, star_fs=STAR_FS_F, ns_fs=FS_NS_F, bold_stars=False)
    add_vbracket_pt(ax, xlim[1], 4.5 + gap_pt, 0.0, 2.0, stars(p_wt_dko),
                    gap_pt=gap_pt, lw=LW, star_fs=STAR_FS_F, ns_fs=FS_NS_F, bold_stars=False)
    add_vbracket_pt(ax, xlim[1], 4.5 + 2 * gap_pt, 1.0, 2.0, stars(p_tsc_dko),
                    gap_pt=gap_pt, lw=LW, star_fs=STAR_FS_F, ns_fs=FS_NS_F, bold_stars=False)

    return {
        "mean_sem": {g: [round(m, 3), round(s, 3)] for g, m, s in zip(order, means, sems)},
        "mw_p_WT_vs_TSC": round(p_wt_tsc, 6),
        "mw_p_WT_vs_dKO": round(p_wt_dko, 6),
        "mw_p_TSC_vs_dKO": round(p_tsc_dko, 6),
    }


def main() -> None:
    elisa, histo, wb_df = load_data()

    fig = plt.figure(figsize=(2.45, 2.35), dpi=DPI, facecolor="white")
    ax1 = fig.add_axes([0.23, 0.59, 0.63, 0.36])
    st_alt = draw_panel_B_sub(ax1, elisa, "alt_undil_ng_ml", "ALT (ng/mL)", (0, 2000), [0, 500, 1000, 1500, 2000])
    ax2 = fig.add_axes([0.23, 0.12, 0.63, 0.36])
    st_afp = draw_panel_B_sub(ax2, elisa, "afp_wayne_ng_ml", "AFP (ng/mL)", (0, 260), [0, 50, 100, 150, 200, 250])
    fig.savefig(PANEL_DIR / "Fig4B_ALT_AFP.pdf", dpi=DPI)
    plt.close(fig)

    fig = plt.figure(figsize=(2.45, 1.35), dpi=DPI, facecolor="white")
    ax = fig.add_axes([0.23, 0.24, 0.63, 0.68])
    st_c = draw_panel_C_bar(ax, histo)
    fig.savefig(PANEL_DIR / "Fig4C_hepatocellular_tumor.pdf", dpi=DPI)
    plt.close(fig)

    fig = plt.figure(figsize=(4.65, 1.35), dpi=DPI, facecolor="white")
    ax1 = fig.add_axes([0.10, 0.24, 0.30, 0.68])
    st_f1 = draw_panel_F_sub(ax1, wb_df, "pS6K", "pS6K (a.u.)", (0, 255), [0, 50, 100, 150, 200, 250])
    ax2 = fig.add_axes([0.62, 0.24, 0.30, 0.68])
    st_f2 = draw_panel_F_sub(ax2, wb_df, "ratio", "pS6K/S6K", (0, 2.08), [0.0, 0.5, 1.0, 1.5, 2.0])
    fig.savefig(PANEL_DIR / "Fig4F_pS6K_quant.pdf", dpi=DPI)
    plt.close(fig)

    stats_out = {
        "panelB_ALT": st_alt,
        "panelB_AFP": st_afp,
        "panelC_tumor": st_c,
        "panelF_pS6K": st_f1,
        "panelF_ratio": st_f2,
    }
    audit_path = OUT_DIR / "figure4_stats_audit.json"
    audit_path.write_text(json.dumps(stats_out, indent=2))
    print(f"[saved] Vector panels -> {PANEL_DIR}")
    print(f"[saved] Stats audit   -> {audit_path}")


if __name__ == "__main__":
    main()
