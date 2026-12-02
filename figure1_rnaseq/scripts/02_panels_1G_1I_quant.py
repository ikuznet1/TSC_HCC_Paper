#!/usr/bin/env python3
"""Figure 1 (Panels G & I) — Western Blot LAMP1 & TFE3/GFP IF Quantification.

Reads:
  - data/LAMP1Quant.xlsx          (Panel 1G: mouse liver LAMP1 densitometry; n = 5, 5, 5, 6)
  - data/Fig1I_TFE3_IF_Quant.xlsx (Panel 1I: C2C12 anti-TFE3 & anti-GFP Nuc/Cyto ratios)

Outputs:
  - figures/Fig1G_LAMP1_quant.pdf
  - figures/Fig1I_TFE3_GFP_NucCyto_quant.pdf
  - outputs/Fig1G_LAMP1_stats.csv
  - outputs/Fig1I_TFE3_GFP_stats.csv
"""

from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from scipy import stats


def p_to_stars(p: float) -> str:
    if p < 1e-4:
        return "****"
    if p < 1e-3:
        return "***"
    if p < 1e-2:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def load_lamp1_data(xlsx_path: Path) -> dict[str, np.ndarray]:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb.active
    groups: dict[str, list[float]] = {"WT": [], "TSC KO": [], "TFE3 KO": [], "dKO": []}
    for row in ws.iter_rows(min_row=1, max_row=ws.max_row, max_col=2, values_only=True):
        label, val = row
        if isinstance(label, str) and label.strip() in groups and val is not None:
            groups[label.strip()].append(float(val) / 1000.0)
    return {k: np.asarray(v, dtype=float) for k, v in groups.items()}


def load_if_data(xlsx_path: Path) -> dict[str, np.ndarray]:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb.active
    # Column mapping in Fig1I_TFE3_IF_Quant.xlsx (R = Nuc / Cyto):
    #   Cols A-C: NTC - GFP     (col 3 = R)
    #   Cols D-F: TSC KO - GFP  (col 6 = R)
    #   Cols G-I: NTC - IR      (col 9 = R; endogenous TFE3 immunofluorescence)
    #   Cols J-L: TSC KO - IR   (col 12 = R; endogenous TFE3 immunofluorescence)
    col_map = {
        "GFP_NTC": (1, 2, 3),
        "GFP_TSC1KO": (4, 5, 6),
        "TFE3_NTC": (7, 8, 9),
        "TFE3_TSC1KO": (10, 11, 12),
    }
    out: dict[str, list[float]] = {k: [] for k in col_map}
    for r in range(3, ws.max_row + 1):
        for key, (c_cyto, c_nuc, c_ratio) in col_map.items():
            cyto = ws.cell(r, c_cyto).value
            nuc = ws.cell(r, c_nuc).value
            ratio = ws.cell(r, c_ratio).value
            if isinstance(cyto, (int, float)) and isinstance(nuc, (int, float)):
                val = float(nuc) / float(cyto)
                out[key].append(val)
            elif isinstance(ratio, (int, float)):
                out[key].append(float(ratio))
    return {k: np.asarray(v, dtype=float) for k, v in out.items()}


def plot_panel_1g(groups: dict[str, np.ndarray], fig_path: Path, stats_csv: Path) -> None:
    order = ["WT", "TSC KO", "TFE3 KO", "dKO"]
    display_labels = [
        "TSC1$^{\\mathrm{fl/fl}}$\nTFE3$^{\\mathrm{+/Y}}$",
        "TSC1$^{\\mathrm{LKO}}$\nTFE3$^{\\mathrm{+/Y}}$",
        "TSC1$^{\\mathrm{fl/fl}}$\nTFE3$^{\\mathrm{-/Y}}$",
        "TSC1$^{\\mathrm{LKO}}$\nTFE3$^{\\mathrm{-/Y}}$",
    ]
    means = [float(np.mean(groups[g])) for g in order]
    sems = [float(stats.sem(groups[g], ddof=1)) for g in order]
    ns = [int(groups[g].size) for g in order]

    # Two-sided Welch's t-tests matching LAMP1Quant.xlsx (=T.TEST(..., 2, 3))
    comparisons = [
        ("TSC KO vs WT", "TSC KO", "WT"),
        ("dKO vs TSC KO", "dKO", "TSC KO"),
        ("TFE3 KO vs TSC KO", "TFE3 KO", "TSC KO"),
    ]
    test_results: dict[str, tuple[float, float]] = {}
    for name, g1, g2 in comparisons:
        t_stat, p_val = stats.ttest_ind(groups[g1], groups[g2], equal_var=False)
        test_results[name] = (float(t_stat), float(p_val))

    with open(stats_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["section", "group_or_comparison", "n", "mean_au", "sem_au", "t_welch", "p_two_sided", "sig"])
        for g, n_val, m_val, s_val in zip(order, ns, means, sems):
            w.writerow(["summary", g, n_val, f"{m_val:.6f}", f"{s_val:.6f}", "", "", ""])
        for name, _, _ in comparisons:
            t_stat, p_val = test_results[name]
            w.writerow(["welch_t_test", name, "", "", "", f"{t_stat:.6f}", f"{p_val:.6g}", p_to_stars(p_val)])

    # Broken horizontal x-axis plot: 0 // 15-30 with unbroken bars (matching Figure 1G)
    # Visual coordinate mapping: 0 stays at 0; values >= 15 map linearly via v - 10.5
    # so x_vis(15)=4.5, x_vis(20)=9.5, x_vis(25)=14.5, x_vis(30)=19.5.
    offset = 10.5
    vis_means = [m - offset for m in means]
    y_pos = np.arange(len(order))

    fig, ax = plt.subplots(figsize=(3.2, 3.0))
    bar_color = "#7F7F7F"
    bar_h = 0.56

    ax.barh(y_pos, vis_means, height=bar_h, color=bar_color, edgecolor="none")
    ax.errorbar(
        vis_means, y_pos, xerr=sems, fmt="none", ecolor="black",
        elinewidth=1.1, capsize=2.8, capthick=1.1,
    )
    ax.set_xlim(0.0, 20.8)
    ax.set_xticks([0.0, 15.0 - offset, 20.0 - offset, 25.0 - offset, 30.0 - offset])
    ax.set_xticklabels(["0", "15", "20", "25", "30"], fontsize=9)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(display_labels, fontsize=8.5, linespacing=1.05)
    ax.set_ylim(-0.62, 3.62)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.1)
    ax.spines["bottom"].set_linewidth(1.1)
    ax.tick_params(axis="both", width=1.1, length=3.5)

    # Clean double vertical break marks (||) on the bottom x-axis spine between 0 and 15
    bx1, bx2 = 1.65, 2.55
    ax.plot([bx1, bx2], [-0.62, -0.62], color="white", lw=3.0, clip_on=False, zorder=5)
    for bx in (bx1, bx2):
        ax.plot([bx, bx], [-0.76, -0.48], color="black", lw=1.1, clip_on=False, zorder=6)

    # Significance lines on right matching Figure 1G
    p_wt = test_results["TSC KO vs WT"][1]
    p_dko = test_results["dKO vs TSC KO"][1]
    x_br_wt = 19.6
    x_br_dko = 18.0
    ax.plot([x_br_wt, x_br_wt], [0.0, 1.0], color="black", lw=1.1, clip_on=False)
    ax.text(x_br_wt + 0.65, 0.5, p_to_stars(p_wt), va="center", ha="left", fontsize=11,
            fontweight="bold", rotation=90)
    ax.plot([x_br_dko, x_br_dko], [1.0, 3.0], color="black", lw=1.1, clip_on=False)
    ax.text(x_br_dko + 0.65, 2.0, p_to_stars(p_dko), va="center", ha="left", fontsize=11,
            fontweight="bold", rotation=90)

    ax.set_xlabel("LAMP1 Intensity (a.u.)", fontsize=9.5, labelpad=5)
    fig.subplots_adjust(left=0.33, right=0.89, top=0.96, bottom=0.19)
    fig.savefig(fig_path, format="pdf")
    plt.close(fig)

    print(f"[Fig1G] WT (n={ns[0]}): {means[0]:.2f} ± {sems[0]:.2f}; "
          f"TSC KO (n={ns[1]}): {means[1]:.2f} ± {sems[1]:.2f} (Welch p={p_wt:.5f} {p_to_stars(p_wt)}); "
          f"TFE3 KO (n={ns[2]}): {means[2]:.2f} ± {sems[2]:.2f} (vs TSC p={test_results['TFE3 KO vs TSC KO'][1]:.5f}); "
          f"dKO (n={ns[3]}): {means[3]:.2f} ± {sems[3]:.2f} (vs TSC p={p_dko:.5f} {p_to_stars(p_dko)})")
    print(f"[saved] {fig_path}")
    print(f"[saved] {stats_csv}")


def plot_panel_1i(if_data: dict[str, np.ndarray], fig_path: Path, stats_csv: Path) -> None:
    panels = [
        ("TFE3", if_data["TFE3_NTC"], if_data["TFE3_TSC1KO"], (0.0, 1.25), [0.0, 0.6, 1.2]),
        ("GFP",  if_data["GFP_NTC"],  if_data["GFP_TSC1KO"],  (0.0, 1.65), [0.0, 0.8, 1.6]),
    ]

    rows = []
    fig, axes = plt.subplots(2, 1, figsize=(3.1, 3.2), gridspec_kw={"hspace": 0.42})
    colors = ["#1F637D", "#E86F2C"]

    for ax, (name, arr_ntc, arr_ko, xlim, xticks) in zip(axes, panels):
        u_stat, p_val = stats.mannwhitneyu(arr_ntc, arr_ko, alternative="two-sided", method="exact")
        _, p_asymp = stats.mannwhitneyu(arr_ntc, arr_ko, alternative="two-sided", method="asymptotic")
        p_val = float(p_val)
        p_asymp = float(p_asymp)
        u_stat = float(u_stat)
        for cond, arr in [("NTC", arr_ntc), ("TSC1 KO", arr_ko)]:
            q25, med, q75 = np.percentile(arr, [25, 50, 75])
            rows.append([
                name, cond, int(arr.size),
                f"{med:.6f}", f"{q25:.6f}", f"{q75:.6f}",
                f"{float(np.min(arr)):.6f}", f"{float(np.max(arr)):.6f}",
                f"{u_stat:.1f}" if cond == "TSC1 KO" else "",
                f"{p_val:.6g}" if cond == "TSC1 KO" else "",
                f"{p_asymp:.6g}" if cond == "TSC1 KO" else "",
                p_to_stars(p_val) if cond == "TSC1 KO" else "",
            ])

        bp = ax.boxplot(
            [arr_ntc, arr_ko],
            vert=False,
            positions=[0, 1],
            widths=0.58,
            whis=(0, 100),
            patch_artist=True,
            boxprops={"linewidth": 1.2, "color": "#231F20"},
            whiskerprops={"linewidth": 1.2, "color": "#231F20"},
            capprops={"linewidth": 1.2, "color": "#231F20"},
            medianprops={"linewidth": 1.2, "color": "#231F20"},
        )
        for patch, c in zip(bp["boxes"], colors):
            patch.set_facecolor(c)

        ax.set_yticks([0, 1])
        ax.set_yticklabels(["NTC", "TSC1 KO"], fontsize=8.5)
        ax.set_ylabel(name, fontsize=9.5, labelpad=6)
        ax.set_xlim(*xlim)
        ax.set_xticks(xticks)
        ax.set_xticklabels([f"{t:.1f}" for t in xticks], fontsize=9)
        ax.set_ylim(-0.6, 1.6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_linewidth(1.1)
        ax.spines["bottom"].set_linewidth(1.1)
        ax.tick_params(axis="y", length=0)
        ax.tick_params(axis="x", width=1.1, length=3.0)

        # Significance bracket on right
        bx = xticks[-1] * 0.96
        ax.plot([bx, bx], [0.0, 1.0], color="#231F20", lw=1.1)
        ax.text(bx + (xticks[-1] * 0.045), 0.5, p_to_stars(p_val),
                va="center", ha="left", fontsize=10.5, fontweight="bold", rotation=90)

        print(f"[Fig1I {name}] NTC (n={arr_ntc.size}) med={np.median(arr_ntc):.3f} vs "
              f"TSC1 KO (n={arr_ko.size}) med={np.median(arr_ko):.3f}; "
              f"MW U={u_stat:.1f}, two-sided p={p_val:.5f} ({p_to_stars(p_val)})")

    axes[-1].set_xlabel("Nuc/Cyto Ratio", fontsize=9.5, labelpad=5)
    fig.subplots_adjust(left=0.33, right=0.88, top=0.95, bottom=0.16)
    fig.savefig(fig_path, format="pdf")
    plt.close(fig)

    with open(stats_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow([
            "assay", "condition", "n", "median", "q25", "q75",
            "min", "max", "mw_u", "p_two_sided_exact", "p_two_sided_asymptotic", "sig",
        ])
        w.writerows(rows)

    print(f"[saved] {fig_path}")
    print(f"[saved] {stats_csv}")


def main() -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

    fig1_root = Path(os.environ.get("FIG1_ROOT", Path(__file__).resolve().parent.parent))
    data_dir = fig1_root / "data"
    out_dir = fig1_root / "outputs"
    fig_dir = fig1_root / "figures"
    out_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    lamp1_xlsx = data_dir / "LAMP1Quant.xlsx"
    if_xlsx = data_dir / "Fig1I_TFE3_IF_Quant.xlsx"

    lamp1_groups = load_lamp1_data(lamp1_xlsx)
    plot_panel_1g(
        lamp1_groups,
        fig_dir / "Fig1G_LAMP1_quant.pdf",
        out_dir / "Fig1G_LAMP1_stats.csv",
    )

    if_data = load_if_data(if_xlsx)
    plot_panel_1i(
        if_data,
        fig_dir / "Fig1I_TFE3_GFP_NucCyto_quant.pdf",
        out_dir / "Fig1I_TFE3_GFP_stats.csv",
    )


if __name__ == "__main__":
    main()
