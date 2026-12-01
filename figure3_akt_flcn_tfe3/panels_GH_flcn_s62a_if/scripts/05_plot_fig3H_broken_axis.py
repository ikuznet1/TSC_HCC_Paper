#!/usr/bin/env python3
"""
Figure 3 (Panel H) — Broken Y-Axis Plot (0–2.15 // 2.35–5.15)

Reproduces the manuscript Figure 3H broken-axis boxplot + jittered per-cell
distribution resolving the 0–2 nuclear:cytoplasmic ratio range while retaining
both FLCN WT outliers (2.72 and 4.62; WT n=64, S62A n=53, two-sided
Mann-Whitney U test).

Inputs (under data/):
  - TFE3GFP_NucCyto_FLCN_WT_vs_S62A_auto.xlsx  (sheet 'PerCell')

Outputs (under figures/):
  - Fig3H_broken_yaxis.pdf
  - Fig3H_broken_yaxis.png
"""
from __future__ import annotations

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
import numpy as np
import pandas as pd
from scipy import stats

PANEL_ROOT = Path(os.environ.get("FIG3_GH_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = PANEL_ROOT / "data"
FIG_DIR = PANEL_ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

XLSX = DATA_DIR / "TFE3GFP_NucCyto_FLCN_WT_vs_S62A_auto.xlsx"

COL = {"FLCN WT": "#2a5f7f", "FLCN S62A": "#dc7842"}
ORDER = ["FLCN WT", "FLCN S62A"]
INK = "#231F20"
LW = 0.80

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 7.0,
    "axes.linewidth": LW,
    "xtick.major.width": LW,
    "ytick.major.width": LW,
    "xtick.major.size": 2.4,
    "ytick.major.size": 2.4,
    "xtick.major.pad": 2.2,
    "ytick.major.pad": 2.2,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def load_panel3h_data() -> pd.DataFrame:
    d = pd.read_excel(XLSX, "PerCell")
    manual = d.Manual_exclude.fillna("").astype(str).str.strip() != ""
    keep = (d.Requested | d.Series.isin(["AB351"])) & d.Include & ~manual
    sub = d[keep].copy()
    sub["Ratio_plot"] = sub["Ratio_wholecyto"]
    return sub


def draw_broken_3h(d: pd.DataFrame, out_pdf: Path, out_png: Path) -> None:
    box_w_pt = 91.5
    box_h_pt = 136.0
    fig = plt.figure(figsize=(box_w_pt / 72.0, box_h_pt / 72.0), dpi=300, facecolor="white")

    ax_x0 = (32.41 - 6.0) / box_w_pt
    ax_w = (96.04 - 32.41) / box_w_pt

    y_bot_pt = 23.36
    total_h_pt = 101.5
    gap_pt = 4.8
    bot_h_pt = 76.5
    top_h_pt = total_h_pt - bot_h_pt - gap_pt

    ax_bot = fig.add_axes([ax_x0, y_bot_pt / box_h_pt, ax_w, bot_h_pt / box_h_pt])
    ax_top = fig.add_axes(
        [ax_x0, (y_bot_pt + bot_h_pt + gap_pt) / box_h_pt, ax_w, top_h_pt / box_h_pt],
        sharex=ax_bot,
    )

    data = [d.loc[d.FLCN == g, "Ratio_plot"].to_numpy() for g in ORDER]
    p_mw = float(stats.mannwhitneyu(data[0], data[1], alternative="two-sided").pvalue)
    stars_lbl = "***" if p_mw < 0.001 else "**" if p_mw < 0.01 else "*" if p_mw < 0.05 else "ns"
    print(
        f"[Fig3H broken axis] WT n={len(data[0])} med={np.median(data[0]):.3f}, "
        f"S62A n={len(data[1])} med={np.median(data[1]):.3f}, "
        f"MW p={p_mw:.3e} ({stars_lbl})"
    )

    rng = np.random.default_rng(1)
    jit_list = [rng.uniform(-0.20, 0.20, len(vals)) for vals in data]

    ax_bot.boxplot(
        data,
        positions=[0, 1],
        widths=0.58,
        showfliers=False,
        zorder=2,
        medianprops=dict(color="#0B0B0B", lw=1.25),
        boxprops=dict(color=INK, lw=0.80),
        whiskerprops=dict(color=INK, lw=0.80),
        capprops=dict(color=INK, lw=0.80),
    )

    for ax in (ax_bot, ax_top):
        for i, (g, vals, jit) in enumerate(zip(ORDER, data, jit_list)):
            ax.scatter(
                i + jit,
                vals,
                s=8.5,
                marker="o",
                color=COL[g],
                alpha=0.78,
                linewidths=0,
                zorder=3,
            )

    ax_bot.axhline(1.0, ls="--", lw=0.80, color="#8A8984", zorder=1)

    ax_bot.set_xlim(-0.55, 1.55)
    ax_bot.set_ylim(0.0, 2.15)
    ax_bot.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax_bot.set_yticklabels(["0.0", "0.5", "1.0", "1.5", "2.0"], fontsize=7.0, color=INK)
    ax_bot.set_xticks([0, 1])
    ax_bot.set_xticklabels(["FLCN\nWT", "FLCN\nS62A"], fontsize=7.0, color=INK, linespacing=1.08)

    ax_top.set_ylim(2.35, 5.15)
    ax_top.set_yticks([3.0, 5.0])
    ax_top.set_yticklabels(["3.0", "5.0"], fontsize=7.0, color=INK)
    ax_top.tick_params(axis="x", bottom=False, labelbottom=False)

    for ax in (ax_bot, ax_top):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color(INK)
        ax.spines["bottom"].set_color(INK)
        ax.tick_params(colors=INK, direction="out")
    ax_top.spines["bottom"].set_visible(False)

    dx_pt = 2.6
    dy_pt = 1.6
    for ax_ref, y_ax in [(ax_bot, 1.0), (ax_top, 0.0)]:
        t_left = ax_ref.transAxes + ScaledTranslation(-dx_pt / 72.0, -dy_pt / 72.0, fig.dpi_scale_trans)
        t_right = ax_ref.transAxes + ScaledTranslation(dx_pt / 72.0, dy_pt / 72.0, fig.dpi_scale_trans)
        p1 = fig.transFigure.inverted().transform(t_left.transform((0.0, y_ax)))
        p2 = fig.transFigure.inverted().transform(t_right.transform((0.0, y_ax)))
        fig.add_artist(
            plt.Line2D([p1[0], p2[0]], [p1[1], p2[1]], transform=fig.transFigure, color=INK, lw=0.80, clip_on=False)
        )

    y_mid_fig = (y_bot_pt + 0.5 * total_h_pt) / box_h_pt
    fig.text(
        (9.2 - 6.0) / box_w_pt,
        y_mid_fig,
        "nuclear:cytoplasmic ratio",
        rotation=90,
        ha="left",
        va="center",
        fontsize=7.0,
        color=INK,
    )

    ax_top.plot([0, 1], [5.20, 5.20], color=INK, lw=0.75, clip_on=False)
    ax_top.text(0.5, 5.30, stars_lbl, ha="center", va="bottom",
                fontsize=9.5, fontweight="bold", color=INK, clip_on=False)

    fig.savefig(out_pdf, dpi=300, facecolor="white")
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"[saved] {out_pdf}")
    print(f"[saved] {out_png}")


def main() -> None:
    d = load_panel3h_data()
    draw_broken_3h(d, FIG_DIR / "Fig3H_broken_yaxis.pdf", FIG_DIR / "Fig3H_broken_yaxis.png")


if __name__ == "__main__":
    main()
