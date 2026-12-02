#!/usr/bin/env python3
"""
Figure 3 (Panel I) — CLEAR Target Gene Expression by RT-qPCR (+/- SC79)

Reproduces the manuscript Figure 3I plot measuring SC79-induced transcriptional
changes across 10 CLEAR/lysosomal target genes in TSC KO (DA312) C2C12 cells
expressing FLCN WT (AB365) or FLCN S62A (AB366).

For each gene and genotype, per-replicate fold changes are expressed on the log2
scale relative to the geometric mean of the matched vehicle group:
    log2_fc(i) = log2(SC79_i) - mean(log2(vehicle_1..3))
Plotted symbols show individual biological replicates (n = 3, translucent dots),
group means (solid dots), and +/- SD (vertical bars). Global directional
consistency across the 10 genes (FLCN WT + SC79 < FLCN S62A + SC79 in 9/10
genes) is tested with an exact two-sided binomial sign test
(P = 22/1024 = 0.021484 -> 0.021).

Gene-symbol note:
  The raw Bio-Rad CFX384 workbook (`20261007_qPCR_DA312_AB365_AB366_SC79.xlsx`)
  and processed export (`AB365_AB366_SC79.csv`) retain the original plate-label
  typo `Cstd` for Cathepsin D (`Ctsd`). Both raw files are deposited unaltered
  for provenance, and this script maps `Cstd` -> `Ctsd` in all plot labels and
  output summary tables.

Inputs (under data/):
  - AB365_AB366_SC79.csv
  - 20261007_qPCR_DA312_AB365_AB366_SC79.xlsx  (raw Cq & 2^-ddCt provenance check)

Outputs:
  - figures/Fig3I_SC79_CLEAR_qPCR.pdf
  - figures/Fig3I_SC79_CLEAR_qPCR.png
  - outputs/Fig3I_SC79_CLEAR_qPCR_summary.csv
"""
from __future__ import annotations

import csv
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

PANEL_ROOT = Path(os.environ.get("FIG3_I_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = PANEL_ROOT / "data"
FIG_DIR = PANEL_ROOT / "figures"
OUT_DIR = PANEL_ROOT / "outputs"
FIG_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)

CSV_PATH = DATA_DIR / "AB365_AB366_SC79.csv"
XLSX_PATH = DATA_DIR / "20261007_qPCR_DA312_AB365_AB366_SC79.xlsx"

# Raw qPCR sheet/CSV spells Cathepsin D as "Cstd"; correct to canonical MGI symbol "Ctsd".
GENE_LABEL_FIX = {"Cstd": "Ctsd"}

COL_WT = "#3273ba"
COL_S62A = "#d87928"
INK = "#231F20"
ZERO_LINE = "#808285"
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


def load_qpcr_csv(csv_path: Path) -> list[dict]:
    with csv_path.open("r", newline="") as f:
        rows = list(csv.reader(f))
    header = rows[0]
    group_cols: dict[str, list[int]] = {}
    for idx, col in enumerate(header):
        if idx == 0 or not col.strip():
            continue
        group_cols.setdefault(col.strip(), []).append(idx)

    records = []
    for row in rows[1:]:
        if not row or not row[0].strip():
            continue
        raw_gene = row[0].strip()
        gene = GENE_LABEL_FIX.get(raw_gene, raw_gene)

        def vals(group_key: str) -> np.ndarray:
            return np.array(
                [float(row[i]) for i in group_cols[group_key] if i < len(row) and row[i].strip() != ""],
                dtype=float,
            )

        records.append({
            "raw_gene": raw_gene,
            "gene": gene,
            "wt_veh": vals("DA312+AB365"),
            "wt_sc79": vals("DA312+AB365+SC79"),
            "s62a_veh": vals("DA312+AB366"),
            "s62a_sc79": vals("DA312+AB366+SC79"),
        })
    return records


def verify_against_raw_xlsx(records: list[dict], xlsx_path: Path) -> None:
    """Verify CSV 2^-ddCt values match the raw Bio-Rad CFX384 Excel workbook (Sheet1 rows 37-46)."""
    if not xlsx_path.exists():
        return
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb["Sheet1"]
    max_abs_diff = 0.0
    for idx, rec in enumerate(records):
        xr = 37 + idx
        xlsx_gene = str(ws.cell(xr, 1).value).strip()
        assert xlsx_gene == rec["raw_gene"], f"Gene order mismatch at row {xr}: {xlsx_gene} vs {rec['raw_gene']}"
        x_wt_veh = np.array([float(ws.cell(xr, c).value) for c in (5, 6, 7)])
        x_s62a_veh = np.array([float(ws.cell(xr, c).value) for c in (8, 9, 10)])
        x_wt_sc79 = np.array([float(ws.cell(xr, c).value) for c in (11, 12, 13)])
        x_s62a_sc79 = np.array([float(ws.cell(xr, c).value) for c in (14, 15, 16)])
        max_abs_diff = max(
            max_abs_diff,
            float(np.max(np.abs(rec["wt_veh"] - x_wt_veh))),
            float(np.max(np.abs(rec["s62a_veh"] - x_s62a_veh))),
            float(np.max(np.abs(rec["wt_sc79"] - x_wt_sc79))),
            float(np.max(np.abs(rec["s62a_sc79"] - x_s62a_sc79))),
        )
    assert max_abs_diff < 1e-3, f"CSV vs XLSX max diff too large: {max_abs_diff}"
    print(f"[Fig3I qPCR] Verified CSV vs raw XLSX 2^-ddCt consistency (max |diff| = {max_abs_diff:.5f})")


def main() -> None:
    records = load_qpcr_csv(CSV_PATH)
    verify_against_raw_xlsx(records, XLSX_PATH)

    summary_rows = []
    plot_data = []
    n_wt_lt_s62a = 0

    for rec in records:
        lfc_wt = np.log2(rec["wt_sc79"]) - np.mean(np.log2(rec["wt_veh"]))
        lfc_s62a = np.log2(rec["s62a_sc79"]) - np.mean(np.log2(rec["s62a_veh"]))

        wt_mean = float(np.mean(lfc_wt))
        wt_sd = float(np.std(lfc_wt, ddof=1))
        s62a_mean = float(np.mean(lfc_s62a))
        s62a_sd = float(np.std(lfc_s62a, ddof=1))
        wt_lt_s62a = bool(wt_mean < s62a_mean)
        n_wt_lt_s62a += int(wt_lt_s62a)

        plot_data.append({
            "gene": rec["gene"],
            "lfc_wt": lfc_wt,
            "lfc_s62a": lfc_s62a,
            "wt_mean": wt_mean,
            "wt_sd": wt_sd,
            "s62a_mean": s62a_mean,
            "s62a_sd": s62a_sd,
        })
        summary_rows.append({
            "gene": rec["gene"],
            "raw_label": rec["raw_gene"],
            "n_wt": len(lfc_wt),
            "wt_sc79_log2fc_mean": wt_mean,
            "wt_sc79_log2fc_sd": wt_sd,
            "n_s62a": len(lfc_s62a),
            "s62a_sc79_log2fc_mean": s62a_mean,
            "s62a_sc79_log2fc_sd": s62a_sd,
            "diff_wt_minus_s62a": wt_mean - s62a_mean,
            "wt_lt_s62a": wt_lt_s62a,
        })

    n_genes = len(records)
    p_sign = float(stats.binomtest(n_wt_lt_s62a, n_genes, p=0.5, alternative="two-sided").pvalue)
    assert n_wt_lt_s62a == 9 and n_genes == 10, f"Unexpected sign count: {n_wt_lt_s62a}/{n_genes}"

    print(
        f"[Fig3I qPCR] Global direction: {n_wt_lt_s62a}/{n_genes} genes WT < S62A, "
        f"exact two-sided binomial sign test P = {p_sign:.6f} ({p_sign:.3f})"
    )
    for row in summary_rows:
        print(
            f"  {row['gene']:10s}  WT = {row['wt_sc79_log2fc_mean']:+.3f} +/- {row['wt_sc79_log2fc_sd']:.3f}  "
            f"S62A = {row['s62a_sc79_log2fc_mean']:+.3f} +/- {row['s62a_sc79_log2fc_sd']:.3f}  "
            f"WT<S62A={row['wt_lt_s62a']}"
        )

    summary_df = pd.DataFrame(summary_rows)
    summary_df["global_sign_test_k"] = n_wt_lt_s62a
    summary_df["global_sign_test_n"] = n_genes
    summary_df["global_sign_test_p_two_sided"] = p_sign
    summary_csv = OUT_DIR / "Fig3I_SC79_CLEAR_qPCR_summary.csv"
    summary_df.to_csv(summary_csv, index=False)
    print(f"[saved] {summary_csv}")

    # Plot matching manuscript Figure 3I visual geometry
    fig, ax = plt.subplots(figsize=(3.35, 2.15), dpi=300, facecolor="white")
    ax.axhline(0.0, color=ZERO_LINE, lw=0.70, zorder=1)

    xs = np.arange(n_genes, dtype=float)
    offset = 0.19
    rng = np.random.default_rng(42)

    for i, item in enumerate(plot_data):
        x_wt = xs[i] - offset
        x_s62a = xs[i] + offset

        jit_wt = rng.uniform(-0.055, 0.055, size=len(item["lfc_wt"]))
        jit_s62a = rng.uniform(-0.055, 0.055, size=len(item["lfc_s62a"]))

        ax.scatter(
            x_wt + jit_wt,
            item["lfc_wt"],
            s=12.0,
            color=COL_WT,
            alpha=0.50,
            linewidths=0,
            zorder=2,
        )
        ax.scatter(
            x_s62a + jit_s62a,
            item["lfc_s62a"],
            s=12.0,
            color=COL_S62A,
            alpha=0.50,
            linewidths=0,
            zorder=2,
        )

        ax.errorbar(
            x_wt,
            item["wt_mean"],
            yerr=item["wt_sd"],
            fmt="o",
            markersize=4.6,
            color=COL_WT,
            ecolor=COL_WT,
            elinewidth=1.05,
            capsize=0,
            zorder=3,
        )
        ax.errorbar(
            x_s62a,
            item["s62a_mean"],
            yerr=item["s62a_sd"],
            fmt="o",
            markersize=4.6,
            color=COL_S62A,
            ecolor=COL_S62A,
            elinewidth=1.05,
            capsize=0,
            zorder=3,
        )

    ax.set_xlim(-0.55, n_genes - 0.30)
    ax.set_ylim(-1.02, 1.04)
    ax.set_yticks([-1.0, -0.5, 0.0, 0.5, 1.0])
    ax.set_yticklabels(["\u22121.0", "\u22120.5", "0.0", "0.5", "1.0"], fontsize=7.0, color=INK)
    ax.set_xticks(xs)
    ax.set_xticklabels(
        [item["gene"] for item in plot_data],
        rotation=45,
        ha="right",
        rotation_mode="anchor",
        fontsize=7.0,
        color=INK,
    )
    ax.set_ylabel("log2 fold change vs vehicle", fontsize=7.0, color=INK, labelpad=3.0)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_color(INK)
    ax.tick_params(colors=INK, direction="out")

    ax.text(
        0.025,
        0.95,
        f"Global direction: P = {p_sign:.3f}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=7.0,
        color=INK,
    )

    handles = [
        Line2D([0], [0], marker="o", color=COL_WT, linestyle="-", lw=1.05, markersize=4.4,
               label="TSC KO + FLCN WT + SC79"),
        Line2D([0], [0], marker="o", color=COL_S62A, linestyle="-", lw=1.05, markersize=4.4,
               label="TSC KO + FLCN S62A + SC79"),
    ]
    ax.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.48, -0.34),
        ncol=2,
        frameon=False,
        fontsize=6.6,
        handlelength=0.8,
        handletextpad=0.4,
        columnspacing=1.0,
        labelcolor=INK,
    )

    fig.subplots_adjust(left=0.16, right=0.98, top=0.95, bottom=0.33)
    out_pdf = FIG_DIR / "Fig3I_SC79_CLEAR_qPCR.pdf"
    out_png = FIG_DIR / "Fig3I_SC79_CLEAR_qPCR.png"
    fig.savefig(out_pdf, dpi=300, facecolor="white")
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)
    print(f"[saved] {out_pdf}")
    print(f"[saved] {out_png}")


if __name__ == "__main__":
    main()
