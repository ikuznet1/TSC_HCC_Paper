#!/usr/bin/env python3
"""
Figure 3 (Panel F) — GFP-TFE3 Phosphorylation (pTFE3 S320) Densitometry Quantification

Reproduces the manuscript Figure 3F bar plot comparing background-normalized
pTFE3 S320 signal in FLCN S62A vs. FLCN WT cells (n = 3 biological replicates
per group, mean +/- SEM, two-sided equal-variance Student's t-test).

Note on raw workbook header:
  In `data/pTFE3_quant_S62A.xlsx`, column G is titled `STD`, while the underlying
  Excel formula `=STDEV.S(D2:D4)/SQRT(3)` computes the standard error of the
  mean (SEM). This script computes `Sub = Sig / Back - 1`, group means, SEM,
  and the two-sided Student's t-test directly from raw densitometry values and
  verifies exact agreement with the cached Excel workbook values.

Inputs (under data/):
  - pTFE3_quant_S62A.xlsx

Outputs:
  - figures/Fig3F_pTFE3_ratio.pdf
  - figures/Fig3F_pTFE3_ratio.png
  - outputs/Fig3F_pTFE3_quant_summary.csv
"""
from __future__ import annotations

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

PANEL_ROOT = Path(os.environ.get("FIG3_F_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = PANEL_ROOT / "data"
FIG_DIR = PANEL_ROOT / "figures"
OUT_DIR = PANEL_ROOT / "outputs"
FIG_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

XLSX = DATA_DIR / "pTFE3_quant_S62A.xlsx"

COL = {"S62A": "#ea7131", "WT": "#116082"}
ORDER = ["S62A", "WT"]
INK = "#231F20"
LW = 0.75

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


def load_ptfe3_quant(xlsx_path: Path) -> pd.DataFrame:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb["Sheet1"]
    rows = []
    for r in range(2, ws.max_row + 1):
        grp = ws.cell(r, 1).value
        sig = ws.cell(r, 2).value
        back = ws.cell(r, 3).value
        cached_sub = ws.cell(r, 4).value
        if grp is None or sig is None or back is None:
            continue
        sub = float(sig) / float(back) - 1.0
        if cached_sub is not None:
            assert abs(sub - float(cached_sub)) < 1e-9, (
                f"Row {r} mismatch: computed {sub} vs cached {cached_sub}"
            )
        rows.append({
            "group": str(grp).strip(),
            "signal": float(sig),
            "background": float(back),
            "ratio_pTFE3": sub,
        })
    return pd.DataFrame(rows)


def main() -> None:
    df = load_ptfe3_quant(XLSX)
    wt = df.loc[df["group"] == "WT", "ratio_pTFE3"].to_numpy()
    s62a = df.loc[df["group"] == "S62A", "ratio_pTFE3"].to_numpy()

    wt_mean = float(np.mean(wt))
    wt_sem = float(np.std(wt, ddof=1) / np.sqrt(len(wt)))
    s62a_mean = float(np.mean(s62a))
    s62a_sem = float(np.std(s62a, ddof=1) / np.sqrt(len(s62a)))

    t_stat, p_val = stats.ttest_ind(wt, s62a, equal_var=True)
    t_stat = float(t_stat)
    p_val = float(p_val)
    stars = "***" if p_val < 0.001 else "**" if p_val < 0.01 else "*" if p_val < 0.05 else "ns"

    print(
        f"[Fig3F pTFE3 WB quant] "
        f"FLCN WT = {wt_mean:.3f} +/- {wt_sem:.3f} (n={len(wt)}), "
        f"FLCN S62A = {s62a_mean:.3f} +/- {s62a_sem:.3f} (n={len(s62a)}), "
        f"two-sided Student t-test t = {t_stat:.4f}, p = {p_val:.4f} ({stars})"
    )

    summary = pd.DataFrame([
        {
            "group": "FLCN WT",
            "n": len(wt),
            "mean": wt_mean,
            "sd": float(np.std(wt, ddof=1)),
            "sem": wt_sem,
            "t_stat_wt_vs_s62a": t_stat,
            "p_value_two_sided_student_t": p_val,
            "significance": stars,
        },
        {
            "group": "FLCN S62A",
            "n": len(s62a),
            "mean": s62a_mean,
            "sd": float(np.std(s62a, ddof=1)),
            "sem": s62a_sem,
            "t_stat_wt_vs_s62a": t_stat,
            "p_value_two_sided_student_t": p_val,
            "significance": stars,
        },
    ])
    summary_csv = OUT_DIR / "Fig3F_pTFE3_quant_summary.csv"
    summary.to_csv(summary_csv, index=False)
    print(f"[saved] {summary_csv}")

    means = [s62a_mean, wt_mean]
    sems = [s62a_sem, wt_sem]
    colors = [COL[g] for g in ORDER]

    fig, ax = plt.subplots(figsize=(1.35, 1.55), dpi=300, facecolor="white")
    x = np.array([0.0, 1.0])
    ax.bar(
        x,
        means,
        width=0.76,
        color=colors,
        edgecolor="none",
        zorder=2,
    )
    ax.errorbar(
        x,
        means,
        yerr=sems,
        fmt="none",
        ecolor=INK,
        elinewidth=0.75,
        capsize=2.0,
        capthick=0.75,
        zorder=3,
    )

    ax.set_xlim(-0.60, 1.60)
    ax.set_ylim(0.0, 1.25)
    ax.set_yticks([0.0, 0.4, 0.8, 1.2])
    ax.set_yticklabels(["0.0", "0.4", "0.8", "1.2"], fontsize=7.0, color=INK)
    ax.set_xticks(x)
    ax.set_xticklabels(ORDER, fontsize=7.0, color=INK)
    ax.set_xlabel("FLCN", fontsize=7.0, color=INK, labelpad=2.5)
    ax.set_ylabel("Ratio pTFE3", fontsize=7.0, color=INK, labelpad=3.0)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_color(INK)
    ax.tick_params(colors=INK, direction="out")

    ax.text(
        0.5,
        max(m + s for m, s in zip(means, sems)) + 0.04,
        stars,
        ha="center",
        va="bottom",
        fontsize=11.0,
        fontweight="bold",
        color=INK,
        clip_on=False,
    )

    fig.tight_layout(pad=0.35)
    out_pdf = FIG_DIR / "Fig3F_pTFE3_ratio.pdf"
    out_png = FIG_DIR / "Fig3F_pTFE3_ratio.png"
    fig.savefig(out_pdf, dpi=300, facecolor="white")
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"[saved] {out_pdf}")
    print(f"[saved] {out_png}")


if __name__ == "__main__":
    main()
