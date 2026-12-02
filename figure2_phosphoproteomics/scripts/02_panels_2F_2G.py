#!/usr/bin/env python3
"""
Figure 2 (Panels F & G) — Rapamycin TFE3 Immunofluorescence & Myr-AKT2 qPCR
===========================================================================
Reproduces:
  - Panel 2F: C2C12 TSC1 KO TFE3 Nuc/Cyto ratio (+Veh vs +Rapa)
      Source: data/Fig2F_Rapamycin_TFE3_IF_quant.xlsx
      Stats:  Veh 0.8636 +/- 0.1157 SEM (n=14 cells) vs
              Rapa 0.3081 +/- 0.0517 SEM (n=3 cells);
              exact two-sided Mann-Whitney U test, p = 0.020588 (*).
              (Note: cell K1 in the original Excel sheet is labeled 'STD'
              while its formula STDEV.S(...)/SQRT(n) computes the SEM.)
  - Panel 2G: C2C12 TSC KO vs TSC KO + Myr-AKT2 qPCR (GPNMB & UAP1L1)
      Source: data/Fig2G_MyrAKT2_qPCR.xlsx
      Stats:  GPNMB  1.0000 +/- 0.3539 (n=6 wells) vs 0.1946 +/- 0.1034 (n=4 wells),
              two-sided Student's t-test p = 0.0363 (*);
              UAP1L1 1.0000 +/- 0.1960 (n=6 wells) vs 0.6700 +/- 0.2097 (n=6 wells),
              two-sided Student's t-test p = 0.1351 (ns).
              (Error bars reproduce the original workbook formula
              STDEV.S(wells)/SQRT(3) reflecting n=3 biological replicates.)

Outputs:
  - figures/Fig2F_Rapamycin_TFE3_IF.pdf
  - figures/Fig2G_MyrAKT2_qPCR.pdf
  - outputs/Fig2F_rapamycin_tfe3_if_stats.csv
  - outputs/Fig2G_myrakt2_qpcr_stats.csv
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

# Publication vector styling matching Figure 2
mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.edgecolor": "#231f20",
        "axes.linewidth": 0.75,
        "xtick.color": "#231f20",
        "ytick.color": "#231f20",
        "text.color": "#231f20",
    }
)

TEAL = "#116082"    # rgb(0.06775, 0.37798, 0.51176)
ORANGE = "#ea7131"  # rgb(0.91788, 0.44314, 0.19251)
INK = "#231f20"     # rgb(0.13582, 0.12105, 0.12430)


def resolve_paths() -> tuple[Path, Path, Path, Path]:
    fig2_root = Path(os.environ.get("FIG2_ROOT", Path(__file__).resolve().parent.parent))
    data_dir = fig2_root / "data"
    fig_dir = Path(os.environ.get("FIG2_FIG_DIR", fig2_root / "figures"))
    out_dir = Path(os.environ.get("FIG2_OUT_DIR", fig2_root / "outputs"))
    fig_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    fig2f_xlsx = Path(os.environ.get("FIG2F_XLSX", data_dir / "Fig2F_Rapamycin_TFE3_IF_quant.xlsx"))
    fig2g_xlsx = Path(os.environ.get("FIG2G_XLSX", data_dir / "Fig2G_MyrAKT2_qPCR.xlsx"))
    return fig2f_xlsx, fig2g_xlsx, fig_dir, out_dir


def run_panel_2f(xlsx_path: Path, fig_dir: Path, out_dir: Path) -> None:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb["Sheet1"]

    rapa_cyto = np.array([ws.cell(r, 1).value for r in range(3, 6)], dtype=float)
    rapa_nuc = np.array([ws.cell(r, 2).value for r in range(3, 6)], dtype=float)
    rapa_ratio = rapa_nuc / rapa_cyto

    veh_cyto = np.array([ws.cell(r, 5).value for r in range(3, 17)], dtype=float)
    veh_nuc = np.array([ws.cell(r, 6).value for r in range(3, 17)], dtype=float)
    veh_ratio = veh_nuc / veh_cyto

    veh_mean = float(veh_ratio.mean())
    veh_sem = float(veh_ratio.std(ddof=1) / np.sqrt(len(veh_ratio)))
    rapa_mean = float(rapa_ratio.mean())
    rapa_sem = float(rapa_ratio.std(ddof=1) / np.sqrt(len(rapa_ratio)))

    mwu = stats.mannwhitneyu(veh_ratio, rapa_ratio, alternative="two-sided", method="exact")
    p_val = float(mwu.pvalue)

    # Verify numerical agreement against cached workbook summary cells
    assert np.isclose(veh_mean, float(ws["J3"].value), atol=1e-6)
    assert np.isclose(veh_sem, float(ws["K3"].value), atol=1e-6)
    assert np.isclose(rapa_mean, float(ws["J2"].value), atol=1e-6)
    assert np.isclose(rapa_sem, float(ws["K2"].value), atol=1e-6)
    assert np.isclose(p_val, float(ws["J6"].value), atol=1e-5)

    summary = pd.DataFrame(
        [
            {
                "group": "Veh",
                "n_cells": len(veh_ratio),
                "mean_nuc_cyto_ratio": veh_mean,
                "sem": veh_sem,
                "sd": float(veh_ratio.std(ddof=1)),
                "mwu_U": float(mwu.statistic),
                "mwu_p_exact_twosided": p_val,
                "significance": "*" if p_val < 0.05 else "ns",
            },
            {
                "group": "Rapa",
                "n_cells": len(rapa_ratio),
                "mean_nuc_cyto_ratio": rapa_mean,
                "sem": rapa_sem,
                "sd": float(rapa_ratio.std(ddof=1)),
                "mwu_U": float(mwu.statistic),
                "mwu_p_exact_twosided": p_val,
                "significance": "*" if p_val < 0.05 else "ns",
            },
        ]
    )
    summary.to_csv(out_dir / "Fig2F_rapamycin_tfe3_if_stats.csv", index=False)

    print(
        f"[Fig2F] Veh: {veh_mean:.4f} +/- {veh_sem:.4f} (n={len(veh_ratio)}) vs "
        f"Rapa: {rapa_mean:.4f} +/- {rapa_sem:.4f} (n={len(rapa_ratio)}), "
        f"exact MW U p = {p_val:.6f} (*)"
    )

    # Exact 1:1 publication geometry (54 pt x 102 pt)
    fig_w_pt, fig_h_pt = 54.0, 102.0
    fig = plt.figure(figsize=(fig_w_pt / 72.0, fig_h_pt / 72.0))

    ax = fig.add_axes(
        [
            15.5 / fig_w_pt,
            12.24 / fig_h_pt,
            33.4 / fig_w_pt,
            (1.18 * 56.0) / fig_h_pt,
        ]
    )

    x_pos = np.array([0.0, 1.0])
    means = np.array([veh_mean, rapa_mean])
    sems = np.array([veh_sem, rapa_sem])

    ax.bar(
        x_pos,
        means,
        width=0.66,
        color=TEAL,
        edgecolor="none",
        zorder=2,
    )
    ax.errorbar(
        x_pos,
        means,
        yerr=sems,
        fmt="none",
        ecolor=INK,
        elinewidth=0.75,
        capsize=1.45,
        capthick=0.75,
        zorder=3,
    )

    # Clean axes: y-axis spine spans exactly [0.0, 1.0] with ticks at 0.0, 0.5, 1.0
    ax.set_xlim(-0.50, 1.50)
    ax.set_ylim(0.0, 1.18)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_bounds(0.0, 1.0)
    ax.spines["left"].set_linewidth(0.75)
    ax.spines["bottom"].set_linewidth(0.75)

    ax.set_yticks([0.0, 0.5, 1.0])
    ax.set_yticklabels(["0.0", "0.5", "1.0"], fontsize=7.0)
    ax.tick_params(axis="y", direction="out", length=2.835, width=0.75, pad=2.0)

    ax.set_xticks(x_pos)
    ax.set_xticklabels(["Veh", "Rapa"], fontsize=7.0)
    ax.tick_params(axis="x", length=0, pad=2.5)

    # Significance bracket and asterisk cleanly above Veh mean+SEM (0.9793) and 1.0 tick
    bracket_y = 1.055
    ax.plot([0.0, 1.0], [bracket_y, bracket_y], color=INK, linewidth=0.75, clip_on=False)
    ax.text(
        0.5,
        bracket_y - 0.025,
        "*",
        ha="center",
        va="bottom",
        fontsize=12.0,
        fontweight="bold",
        color=INK,
        clip_on=False,
    )

    # Two-line panel title centered cleanly above the asterisk
    ax.text(
        0.5,
        1.27,
        "Nuc/Cyto\nRatio (a.u)",
        ha="center",
        va="bottom",
        fontsize=7.0,
        linespacing=1.18,
        color=INK,
        clip_on=False,
    )

    out_pdf = fig_dir / "Fig2F_Rapamycin_TFE3_IF.pdf"
    fig.savefig(out_pdf, transparent=True)
    plt.close(fig)
    print(f"[Fig2F] Saved {out_pdf}")


def run_panel_2g(xlsx_path: Path, fig_dir: Path, out_dir: Path) -> None:
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb["Sheet1"]

    def collect_dct(rows: range, gene_col: int) -> np.ndarray:
        vals = []
        for r in rows:
            bactin = ws.cell(r, 3).value
            gene_cq = ws.cell(r, gene_col).value
            if bactin is not None and gene_cq is not None:
                vals.append(float(gene_cq) - float(bactin))
        return np.array(vals, dtype=float)

    genes = [
        ("GPNMB", 4, "X", "AC", "AG2"),
        ("UAP1L1", 6, "Z", "AE", "AI2"),
    ]

    records = []
    for gene_name, col_idx, xl_m, xl_e, xl_p in genes:
        ctrl_dct = collect_dct(range(80, 92), col_idx)  # FLCN WT (VT110) reference rows
        ctrl_mean = float(ctrl_dct.mean())

        myr_dct = collect_dct(range(8, 14), col_idx)    # VT11: TSC KO + Myr-AKT2
        ko_dct = collect_dct(range(14, 20), col_idx)    # VT22: TSC KO

        myr_ddct = 2.0 ** (-(myr_dct - ctrl_mean))
        ko_ddct = 2.0 ** (-(ko_dct - ctrl_mean))

        ko_scale = float(ko_ddct.mean())
        ko_rel = ko_ddct / ko_scale
        myr_rel = myr_ddct / ko_scale

        ko_mean = float(ko_rel.mean())
        myr_mean = float(myr_rel.mean())
        # Matches Sheet1 formula STDEV.S(wells)/SQRT(3) for n=3 biological replicates
        ko_err = float(ko_rel.std(ddof=1) / np.sqrt(3.0))
        myr_err = float(myr_rel.std(ddof=1) / np.sqrt(3.0))
        t_stat, p_val = stats.ttest_ind(myr_ddct, ko_ddct, equal_var=True)
        p_val = float(p_val)

        # Verify exact match with workbook summary cells
        assert np.isclose(ko_mean, float(ws[f"{xl_m}16"].value), atol=1e-6)
        assert np.isclose(ko_err, float(ws[f"{xl_e}16"].value), atol=1e-6)
        assert np.isclose(myr_mean, float(ws[f"{xl_m}15"].value), atol=1e-6)
        assert np.isclose(myr_err, float(ws[f"{xl_e}15"].value), atol=1e-6)
        assert np.isclose(p_val, float(ws[xl_p].value), atol=1e-6)

        sig = "*" if p_val < 0.05 else "ns"
        records.append(
            {
                "gene": gene_name,
                "ko_n_wells": len(ko_rel),
                "ko_mean": ko_mean,
                "ko_err_sd_over_sqrt3": ko_err,
                "myrakt2_n_wells": len(myr_rel),
                "myrakt2_mean": myr_mean,
                "myrakt2_err_sd_over_sqrt3": myr_err,
                "t_stat": float(t_stat),
                "p_value_ttest_twosided": p_val,
                "significance": sig,
            }
        )
        print(
            f"[Fig2G] {gene_name}: TSC KO {ko_mean:.4f} +/- {ko_err:.4f} (n={len(ko_rel)}) vs "
            f"TSC KO + Myr-AKT2 {myr_mean:.4f} +/- {myr_err:.4f} (n={len(myr_rel)}), "
            f"p = {p_val:.4f} ({sig})"
        )

    df = pd.DataFrame(records)
    df.to_csv(out_dir / "Fig2G_myrakt2_qpcr_stats.csv", index=False)

    # Style-matched publication vector plot for Panel 2G
    fig, ax = plt.subplots(figsize=(2.10, 1.85))
    fig.subplots_adjust(left=0.28, right=0.93, top=0.90, bottom=0.25)

    x = np.arange(len(df))
    bar_w = 0.34
    offset = 0.19

    ax.bar(
        x - offset,
        df["ko_mean"],
        width=bar_w,
        color=ORANGE,
        edgecolor="none",
        label="TSC KO",
        zorder=2,
    )
    ax.bar(
        x + offset,
        df["myrakt2_mean"],
        width=bar_w,
        color=TEAL,
        edgecolor="none",
        label="TSC KO + Myr-AKT2",
        zorder=2,
    )

    ax.errorbar(
        x - offset,
        df["ko_mean"],
        yerr=df["ko_err_sd_over_sqrt3"],
        fmt="none",
        ecolor=INK,
        elinewidth=0.75,
        capsize=1.6,
        capthick=0.75,
        zorder=3,
    )
    ax.errorbar(
        x + offset,
        df["myrakt2_mean"],
        yerr=df["myrakt2_err_sd_over_sqrt3"],
        fmt="none",
        ecolor=INK,
        elinewidth=0.75,
        capsize=1.6,
        capthick=0.75,
        zorder=3,
    )

    ax.set_xlim(-0.58, 1.58)
    ax.set_ylim(0.0, 1.52)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.75)
    ax.spines["bottom"].set_linewidth(0.75)

    yticks = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4]
    ax.set_yticks(yticks)
    ax.set_yticklabels([f"{y:.1f}" for y in yticks], fontsize=7.0)
    ax.set_ylabel("Relative Expression (a.u.)", fontsize=7.0, labelpad=4.0)
    ax.tick_params(axis="y", direction="out", length=2.4, width=0.75, pad=2.2)

    ax.set_xticks(x)
    ax.set_xticklabels(df["gene"].tolist(), fontsize=7.0)
    ax.tick_params(axis="x", direction="out", length=2.4, width=0.75, pad=2.5)

    for idx, row in df.iterrows():
        top_y = max(
            row["ko_mean"] + row["ko_err_sd_over_sqrt3"],
            row["myrakt2_mean"] + row["myrakt2_err_sd_over_sqrt3"],
        )
        if row["significance"] == "*":
            ax.text(
                idx - offset,
                top_y - 0.02,
                "*",
                ha="center",
                va="bottom",
                fontsize=12.0,
                fontweight="bold",
                color=INK,
            )
        else:
            ax.text(
                idx,
                top_y + 0.04,
                "ns",
                ha="center",
                va="bottom",
                fontsize=7.0,
                fontweight="bold",
                color=INK,
            )

    handles = [
        mpatches.Patch(facecolor=ORANGE, edgecolor="none", label="TSC KO"),
        mpatches.Patch(facecolor=TEAL, edgecolor="none", label="TSC KO + Myr-AKT2"),
    ]
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.47, -0.17),
        ncol=2,
        frameon=False,
        fontsize=6.8,
        handlelength=0.95,
        handleheight=0.95,
        handletextpad=0.35,
        columnspacing=0.8,
    )

    out_pdf = fig_dir / "Fig2G_MyrAKT2_qPCR.pdf"
    fig.savefig(out_pdf, transparent=True)
    plt.close(fig)
    print(f"[Fig2G] Saved {out_pdf}")


def main() -> None:
    fig2f_xlsx, fig2g_xlsx, fig_dir, out_dir = resolve_paths()
    run_panel_2f(fig2f_xlsx, fig_dir, out_dir)
    run_panel_2g(fig2g_xlsx, fig_dir, out_dir)
    print("[done] Figure 2 Panels F & G completed.")


if __name__ == "__main__":
    main()
