#!/usr/bin/env python3
"""
Figure S2D & S2E:
  - Panel S2D: Quantification of TFE3 nuclear/cytoplasmic immunofluorescence
    ratio in C2C12 cells (NTC, caRagC, TSC KO, TSC KO + caRagC) from
    `data/Imaging_Quant.xlsx`.
  - Panel S2E: In vivo hepatic qPCR expression of TFE3/CLEAR target genes
    (PGC1A, CTSD, UAP1L1, GPNMB, RRAGD) in WT (n=6), TSC^LKO (n=7), and
    TSC^LKO + caRagC (n=10) mice from `data/InVivo_caRagC.xlsx` (supplemented
    by 3 WT controls from `data/vv055.csv`), using true STDEV.S / sqrt(n) SEMs.
"""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import ttest_ind

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]


def p_to_stars(p: float) -> str:
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def quantile_exc(values: np.ndarray, q: float) -> float:
    """Excel QUARTILE.EXC / Weibull plotting position quantile."""
    return float(np.quantile(values, q, method="weibull"))


def build_panel_s2d(data_dir: Path, fig_dir: Path, out_dir: Path) -> None:
    xlsx_path = data_dir / "Imaging_Quant.xlsx"
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)

    groups = [
        ("NTC", "NTC", "#116082"),
        ("caRagC", "caRagC", "#ea7131"),
        ("TSC KO", "TSC KO", "#1a6c36"),
        ("TSC KO with caRagC", "TSC KO\ncaRagC", "#119ed6"),
    ]

    data_map = {}
    rows = []
    for sheet_name, label, _ in groups:
        ws = wb[sheet_name]
        vals = []
        for r in range(2, ws.max_row + 1):
            nuc = ws.cell(r, 1).value
            cyto = ws.cell(r, 2).value
            if nuc is not None and cyto is not None:
                vals.append(float(nuc) / float(cyto))
        arr = np.array(vals, dtype=float)
        data_map[sheet_name] = arr
        rows.append(
            {
                "group": sheet_name,
                "n_cells": len(arr),
                "min": float(arr.min()),
                "q1_exc": quantile_exc(arr, 0.25),
                "median": float(np.median(arr)),
                "q3_exc": quantile_exc(arr, 0.75),
                "max": float(arr.max()),
                "mean": float(arr.mean()),
                "sem": float(arr.std(ddof=1) / np.sqrt(len(arr))),
            }
        )

    # Verify exact match with Combined sheet
    ws_comb = wb["Combined"]
    p_ntc_ko = float(ttest_ind(data_map["NTC"], data_map["TSC KO"], equal_var=True).pvalue)
    p_ko_caragc = float(
        ttest_ind(data_map["TSC KO"], data_map["TSC KO with caRagC"], equal_var=True).pvalue
    )
    p_ntc_caragc = float(
        ttest_ind(data_map["NTC"], data_map["TSC KO with caRagC"], equal_var=True).pvalue
    )
    # Cross-check workbook R20 formulas (C20: NTC vs TSC KO; E20: TSC KO vs TSC KO+caRagC)
    wb_p_ntc_ko = float(ws_comb.cell(20, 3).value)
    wb_p_ko_caragc = float(ws_comb.cell(20, 5).value)
    assert abs(p_ntc_ko - wb_p_ntc_ko) < 1e-12
    assert abs(p_ko_caragc - wb_p_ko_caragc) < 1e-12

    print("\n=== Panel S2D: TFE3 nuc/cyto IF quantification ===")
    df_s2d = pd.DataFrame(rows)
    df_s2d["p_NTC_vs_TSCKO"] = p_ntc_ko
    df_s2d["p_TSCKO_vs_TSCKO_caRagC"] = p_ko_caragc
    df_s2d["p_NTC_vs_TSCKO_caRagC"] = p_ntc_caragc
    print(df_s2d[["group", "n_cells", "min", "q1_exc", "median", "q3_exc", "max"]].to_string(index=False))
    print(
        f"  Two-sided Student's t-test: NTC vs TSC KO p = {p_ntc_ko:.4f} ({p_to_stars(p_ntc_ko)}); "
        f"TSC KO vs TSC KO + caRagC p = {p_ko_caragc:.4f} ({p_to_stars(p_ko_caragc)}); "
        f"NTC vs TSC KO + caRagC p = {p_ntc_caragc:.4f} ({p_to_stars(p_ntc_caragc)})"
    )

    stats_csv = out_dir / "FigS2D_caRagC_IF_stats.csv"
    df_s2d.to_csv(stats_csv, index=False)

    # Plot publication vector boxplot matching Panel S2D (Excel QUARTILE.EXC)
    fig, ax = plt.subplots(figsize=(2.75, 3.0))
    bxp_stats = []
    colors = []
    labels = []
    for sheet_name, label, color in groups:
        arr = data_map[sheet_name]
        bxp_stats.append(
            {
                "med": float(np.median(arr)),
                "q1": quantile_exc(arr, 0.25),
                "q3": quantile_exc(arr, 0.75),
                "whislo": float(arr.min()),
                "whishi": float(arr.max()),
                "fliers": [],
            }
        )
        colors.append(color)
        labels.append(label)

    positions = [1, 2, 3, 4]
    bxp = ax.bxp(
        bxp_stats,
        positions=positions,
        widths=0.68,
        showfliers=False,
        patch_artist=True,
        boxprops={"edgecolor": "#231f20", "linewidth": 1.0},
        whiskerprops={"color": "#231f20", "linewidth": 1.0},
        capprops={"color": "#231f20", "linewidth": 1.0},
        medianprops={"color": "#231f20", "linewidth": 1.0},
    )
    for patch, color in zip(bxp["boxes"], colors):
        patch.set_facecolor(color)

    # Significance brackets matching Panel S2D
    ax.plot([1.0, 3.0], [1.34, 1.34], color="#231f20", lw=1.0, clip_on=False)
    ax.text(2.0, 1.35, p_to_stars(p_ntc_ko), ha="center", va="bottom", fontsize=12, fontweight="bold")
    ax.plot([3.0, 4.0], [1.27, 1.27], color="#231f20", lw=1.0, clip_on=False)
    ax.text(3.5, 1.28, p_to_stars(p_ko_caragc), ha="center", va="bottom", fontsize=12, fontweight="bold")

    ax.set_xticks(positions)
    ax.set_xticklabels(labels, rotation=90, fontsize=9)
    ax.set_ylim(0.0, 1.48)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2])
    ax.set_ylabel("TFE3 nuc/cyto", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)
    ax.spines["left"].set_bounds(0.0, 1.2)
    ax.tick_params(direction="out", width=1.0, labelsize=9)

    fig.tight_layout()
    out_pdf = fig_dir / "FigS2D_caRagC_IF_quant.pdf"
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_pdf} and {stats_csv}")


def build_panel_s2e(data_dir: Path, fig_dir: Path, out_dir: Path) -> None:
    xlsx_path = data_dir / "InVivo_caRagC.xlsx"
    vv055_path = data_dir / "vv055.csv"

    # Cross-check the 3 supplemental WT mice (4067, 4072, 4146) present in vv055.csv
    vv055 = pd.read_csv(vv055_path)
    vv055_wt_ids = set(
        pd.to_numeric(vv055.loc[vv055.iloc[:, 0] == "WT", vv055.columns[1]], errors="coerce")
        .dropna()
        .astype(int)
    )
    assert {4067, 4072, 4146}.issubset(vv055_wt_ids), "Expected vv055 WT mice missing!"

    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb["Analysis"]

    genes = ["RRAGD", "GPNMB", "UAP1L1", "CTSD", "PGC1A"]
    cols = [21, 22, 23, 24, 25]  # U..Y
    wt_rows = [34, 38, 42, 54, 55, 56]  # n=6 (3 vv060 + 3 vv055 WT mice)
    ko_rows = [35, 40, 41, 44, 47, 51, 53]  # n=7
    ca_rows = [36, 37, 39, 43, 45, 46, 48, 49, 50, 52]  # n=10

    records = []
    for idx, (gene, col) in enumerate(zip(genes, cols)):
        wt = np.array([ws.cell(r, col).value for r in wt_rows], dtype=float)
        ko = np.array([ws.cell(r, col).value for r in ko_rows], dtype=float)
        ca = np.array([ws.cell(r, col).value for r in ca_rows], dtype=float)

        wt_mean, wt_sem = float(wt.mean()), float(wt.std(ddof=1) / np.sqrt(len(wt)))
        ko_mean, ko_sem = float(ko.mean()), float(ko.std(ddof=1) / np.sqrt(len(ko)))
        ca_mean, ca_sem = float(ca.mean()), float(ca.std(ddof=1) / np.sqrt(len(ca)))

        p_wt_ko = float(ttest_ind(wt, ko, equal_var=True).pvalue)
        p_ko_ca = float(ttest_ind(ko, ca, equal_var=True).pvalue)

        # Verify exact agreement with fixed workbook summary rows (59-61, 65-66)
        assert abs(wt_mean - float(ws.cell(59, 2 + idx).value)) < 1e-10
        assert abs(ko_mean - float(ws.cell(60, 2 + idx).value)) < 1e-10
        assert abs(ca_mean - float(ws.cell(61, 2 + idx).value)) < 1e-10
        assert abs(wt_sem - float(ws.cell(59, 9 + idx).value)) < 1e-10
        assert abs(ko_sem - float(ws.cell(60, 9 + idx).value)) < 1e-10
        assert abs(ca_sem - float(ws.cell(61, 9 + idx).value)) < 1e-10
        assert abs(p_wt_ko - float(ws.cell(65, 2 + idx).value)) < 1e-10
        assert abs(p_ko_ca - float(ws.cell(66, 2 + idx).value)) < 1e-10

        records.append(
            {
                "gene": gene,
                "WT_n": len(wt),
                "WT_mean": wt_mean,
                "WT_sem": wt_sem,
                "TSCLKO_n": len(ko),
                "TSCLKO_mean": ko_mean,
                "TSCLKO_sem": ko_sem,
                "TSCLKO_caRagC_n": len(ca),
                "TSCLKO_caRagC_mean": ca_mean,
                "TSCLKO_caRagC_sem": ca_sem,
                "p_WT_vs_TSCLKO": p_wt_ko,
                "sig_WT_vs_TSCLKO": p_to_stars(p_wt_ko),
                "p_TSCLKO_vs_TSCLKO_caRagC": p_ko_ca,
                "sig_TSCLKO_vs_TSCLKO_caRagC": p_to_stars(p_ko_ca),
            }
        )

    df_s2e = pd.DataFrame(records)
    print("\n=== Panel S2E: In vivo hepatic qPCR (fixed STDEV.S/sqrt(10) SEMs) ===")
    print(
        df_s2e[
            [
                "gene",
                "WT_mean",
                "WT_sem",
                "TSCLKO_mean",
                "TSCLKO_sem",
                "TSCLKO_caRagC_mean",
                "TSCLKO_caRagC_sem",
                "sig_WT_vs_TSCLKO",
                "sig_TSCLKO_vs_TSCLKO_caRagC",
            ]
        ].to_string(index=False)
    )
    stats_csv = out_dir / "FigS2E_caRagC_qPCR_stats.csv"
    df_s2e.to_csv(stats_csv, index=False)

    # Plot publication vector horizontal grouped bar chart matching fixed Panel S2E
    # Order bottom -> top: RRAGD, GPNMB, UAP1L1, CTSD, PGC1A
    fig, ax = plt.subplots(figsize=(3.55, 3.1))
    y = np.arange(len(genes), dtype=float)
    bar_h = 0.24

    c_wt = "#116083"
    c_ko = "#ea7131"
    c_ca = "#1a6c36"
    edge = "#231f20"

    ax.barh(
        y - bar_h,
        df_s2e["WT_mean"],
        height=bar_h,
        xerr=df_s2e["WT_sem"],
        color=c_wt,
        edgecolor=edge,
        linewidth=0.9,
        error_kw={"ecolor": edge, "elinewidth": 0.9, "capsize": 2.2, "capthick": 0.9},
        label="WT",
    )
    ax.barh(
        y,
        df_s2e["TSCLKO_mean"],
        height=bar_h,
        xerr=df_s2e["TSCLKO_sem"],
        color=c_ko,
        edgecolor=edge,
        linewidth=0.9,
        error_kw={"ecolor": edge, "elinewidth": 0.9, "capsize": 2.2, "capthick": 0.9},
        label=r"TSC$^{\mathrm{LKO}}$",
    )
    ax.barh(
        y + bar_h,
        df_s2e["TSCLKO_caRagC_mean"],
        height=bar_h,
        xerr=df_s2e["TSCLKO_caRagC_sem"],
        color=c_ca,
        edgecolor=edge,
        linewidth=0.9,
        error_kw={"ecolor": edge, "elinewidth": 0.9, "capsize": 2.2, "capthick": 0.9},
        label=r"TSC$^{\mathrm{LKO}}$ caRagC",
    )

    # Vertical comparison bars + significance annotations
    for i, row in df_s2e.iterrows():
        x_base = max(
            row["WT_mean"] + row["WT_sem"],
            row["TSCLKO_mean"] + row["TSCLKO_sem"],
            row["TSCLKO_caRagC_mean"] + row["TSCLKO_caRagC_sem"],
        )
        # Lower bracket: WT vs TSC^LKO
        x1 = x_base + 0.45
        ax.plot([x1, x1], [i - bar_h, i], color=edge, lw=0.9)
        ax.text(
            x1 + 0.18,
            i - bar_h / 2.0,
            row["sig_WT_vs_TSCLKO"],
            va="center",
            ha="left",
            fontsize=8.5,
            color=edge,
        )
        # Upper bracket: TSC^LKO vs TSC^LKO + caRagC
        x2 = x_base + 1.15
        ax.plot([x2, x2], [i, i + bar_h], color=edge, lw=0.9)
        ax.text(
            x2 + 0.18,
            i + bar_h / 2.0,
            row["sig_TSCLKO_vs_TSCLKO_caRagC"],
            va="center",
            ha="left",
            fontsize=8.5,
            color=edge,
        )

    ax.set_yticks(y)
    ax.set_yticklabels(genes, fontsize=9)
    ax.set_xlim(0, 17.2)
    ax.set_xticks([0, 2, 4, 6, 8, 10, 12, 14])
    ax.set_xlabel("Expression (au)", fontsize=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)
    ax.spines["bottom"].set_bounds(0, 15.0)
    ax.tick_params(direction="out", width=1.0, labelsize=9)

    legend_handles = [
        Patch(facecolor=c_wt, edgecolor=edge, lw=0.9, label="WT (n=6)"),
        Patch(facecolor=c_ko, edgecolor=edge, lw=0.9, label=r"TSC$^{\mathrm{LKO}}$ (n=7)"),
        Patch(facecolor=c_ca, edgecolor=edge, lw=0.9, label=r"TSC$^{\mathrm{LKO}}$ caRagC (n=10)"),
    ]
    ax.legend(
        handles=legend_handles,
        frameon=False,
        loc="upper right",
        fontsize=8,
        handlelength=1.0,
        handleheight=0.9,
        borderaxespad=0.2,
    )

    fig.tight_layout()
    out_pdf = fig_dir / "FigS2E_caRagC_qPCR.pdf"
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_pdf} and {stats_csv}")


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = Path(os.environ.get("FIGS2_DATA_DIR", root / "data"))
    fig_dir = root / "figures"
    out_dir = root / "outputs"
    fig_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    build_panel_s2d(data_dir, fig_dir, out_dir)
    build_panel_s2e(data_dir, fig_dir, out_dir)


if __name__ == "__main__":
    main()
