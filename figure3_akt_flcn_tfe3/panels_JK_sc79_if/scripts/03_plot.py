#!/usr/bin/env python3
"""
Figure 3 (Panels J & K) — Endogenous TFE3 Immunofluorescence Quantification in
C2C12 NTC, TSC KO, and FLCN KO Cells Treated with Vehicle or SC79 (10 uM, 1 h)

Reads bundled per-cell measurements from data/cells_all.csv and data/exclusions.csv,
computes two-sided Mann-Whitney U tests (per cell) plus per-image Welch t-tests and
genotype x SC79 log2 OLS interactions, writes outputs/TFE3_IF_SC79_quant.xlsx &
outputs/cells_final.csv, and saves publication vector PDFs/PNGs to figures/.
"""
from __future__ import annotations

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

PANEL_ROOT = Path(os.environ.get("FIG3_JK_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = PANEL_ROOT / "data"
OUT_DIR = PANEL_ROOT / "outputs"
FIG_DIR = PANEL_ROOT / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

ORDER = ["DA495", "DA495_SC79", "DA312", "DA312_SC79", "DA291"]
LBL = {"DA495": "NTC", "DA495_SC79": "NTC\n+ SC79", "DA312": "TSC KO",
       "DA312_SC79": "TSC KO\n+ SC79", "DA291": "FLCN KO"}
VEH, SCC = "#2a5f7f", "#dc7842"
SC79 = {"DA495_SC79", "DA312_SC79"}
COL = {c: SCC if c in SC79 else VEH for c in ORDER}
POS = {"DA495": 0, "DA495_SC79": 0.7, "DA312": 1.6, "DA312_SC79": 2.3, "DA291": 4.0}
BOX_W = 0.6
GENO = [("NTC", (POS["DA495"] + POS["DA495_SC79"]) / 2),
        ("TSC KO", (POS["DA312"] + POS["DA312_SC79"]) / 2),
        ("FLCN KO", POS["DA291"])]
FS, STAR_FS = 7, 10
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": FS, "axes.labelsize": FS, "xtick.labelsize": FS,
    "ytick.labelsize": FS, "legend.fontsize": FS,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
PAIRS = [("DA495", "DA312"), ("DA495", "DA291"), ("DA495", "DA495_SC79"), ("DA312", "DA312_SC79")]
MIN_CELL_TO_NUC = 2.5

df = pd.read_csv(DATA_DIR / "cells_all.csv")
df["flags"] = df["flags"].fillna("")
rounded = df.cell_area_um2 < MIN_CELL_TO_NUC * df.nuc_area_um2
df.loc[rounded, "flags"] = df.loc[rounded, "flags"].where(df.loc[rounded, "flags"] == "",
                                                          df.loc[rounded, "flags"] + "; ") + "rounded cell"
ex = pd.read_csv(DATA_DIR / "exclusions.csv")
for r in ex.itertuples():
    k = (df.image == r.image) & (df.nucleus_id == r.nucleus_id)
    df.loc[k, "flags"] = df.loc[k, "flags"].where(df.loc[k, "flags"] == "", df.loc[k, "flags"] + "; ") + r.reason
df["include"] = df["flags"] == ""
df.to_csv(OUT_DIR / "cells_final.csv", index=False)
d = df[df.include].copy()

METRICS = [
    ("nc_ring", "nuclear:cytoplasmic ratio", False),
    ("cell_tfe3", "whole-cell TFE3 (a.u.)", False),
    ("nuc_tfe3", "nuclear TFE3 (a.u.)", False),
    ("ring_tfe3", "cytoplasmic TFE3 (a.u.)", False),
]
SUPP = [("nc_whole", "TFE3 N:C (whole cytoplasm)"), ("nuc_fraction", "Nuclear fraction of cell TFE3")]


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def panel(ax, col, ylab, row_label=True):
    rng = np.random.default_rng(1)
    ymax = d[col].max()
    for c in ORDER:
        i = POS[c]
        y = d.loc[d.cond == c, col].values
        x = i + rng.uniform(-0.17, 0.17, len(y))
        ax.scatter(x, y, s=11, color=COL[c], alpha=0.85, linewidths=0, zorder=2)
        ax.boxplot(y, positions=[i], widths=BOX_W, showfliers=False, patch_artist=True, zorder=3,
                   boxprops=dict(facecolor="none", edgecolor="black", lw=0.9),
                   medianprops=dict(color="black", lw=1.2), whiskerprops=dict(color="black", lw=0.9),
                   capprops=dict(color="black", lw=0.9))
    ax.set_ylim(0, ymax * 1.3)
    ax.set_xticks([POS[c] for c in ORDER], ["+" if c in SC79 else "\u2212" for c in ORDER])
    ax.set_xlim(POS["DA495"] - 0.4, POS["DA291"] + 0.4)
    xy = ("data", "axes fraction")
    if row_label:
        ax.annotate("SC79", (POS["DA495"] - 0.5, 0), xycoords=xy, xytext=(0, -6.5),
                    textcoords="offset points", ha="right", va="top")
    ax.set_ylabel(ylab)
    ax.spines[["top", "right"]].set_visible(False)
    return [ax.annotate(g, (x, 0), xycoords=xy, xytext=(0, -17), textcoords="offset points",
                        ha="center", va="top") for g, x in GENO]


FIG_H = 1.84
MIN_LABEL_GAP_PT = 2.5
LEGEND_IN = 0.22
GAP_PT, LEG_PT, STEP_PT, TOP_PT = 2.5, 2.5, 10.5, 9.0


def brackets(ax, col):
    H = ax.get_window_extent().height * 72 / ax.figure.dpi
    gmax = {c: d.loc[d.cond == c, col].max() for c in ORDER}
    todo = sorted(PAIRS, key=lambda ab: abs(POS[ab[1]] - POS[ab[0]]))
    Y = ax.get_ylim()[1]
    for _ in range(8):
        k = Y / H
        placed = []
        for a, b in todo:
            i, j = sorted((POS[a], POS[b]))
            base = max(gmax[c] for c in ORDER if i <= POS[c] <= j) + GAP_PT * k
            for (pi, pj, pb) in placed:
                if not (pj < i or j < pi):
                    base = max(base, pb + STEP_PT * k)
            placed.append((i, j, base))
        Y = max(pb for *_, pb in placed) + (LEG_PT + TOP_PT) * k
    ax.set_ylim(0, Y)
    for (a, b), (i, j, base) in zip(todo, placed):
        p = stats.mannwhitneyu(d.loc[d.cond == a, col], d.loc[d.cond == b, col]).pvalue
        top = base + LEG_PT * k
        ax.plot([i, i, j, j], [base, top, top, base], color="black", lw=0.6, clip_on=False)
        s = stars(p)
        if s == "ns":
            ax.text((i + j) / 2, top + 0.8 * k, s, ha="center", va="bottom", fontsize=FS)
        else:
            ax.text((i + j) / 2, top - 2.2 * k, s, ha="center", va="bottom", fontsize=STAR_FS)


def render(mets, w):
    fig, axs = plt.subplots(1, len(mets), figsize=(w, FIG_H))
    labels = []
    for k, (ax, (col, ylab, _)) in enumerate(zip(axs, mets)):
        labels.append(panel(ax, col, ylab, row_label=k == 0))
        if col == "nc_ring":
            ax.axhline(1, color="grey", lw=0.8, ls="--", zorder=1)
    handles = [plt.Line2D([], [], marker="o", ls="", color=VEH, markersize=4, label="Vehicle"),
               plt.Line2D([], [], marker="o", ls="", color=SCC, markersize=4, label="SC79 (1 h)")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, -0.01), handletextpad=0.2, columnspacing=1.5)
    rect = (0, LEGEND_IN / FIG_H, 1, 1)
    fig.tight_layout(rect=rect, pad=0.2, w_pad=0.6)
    for ax, (col, *_) in zip(axs, mets):
        brackets(ax, col)
    fig.tight_layout(rect=rect, pad=0.2, w_pad=0.6)
    for ax, (col, *_) in zip(axs, mets):
        for art in list(ax.lines[-len(PAIRS):]) + [t for t in ax.texts if t.get_text() in ("*", "**", "***", "ns")]:
            art.remove()
        brackets(ax, col)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    gap = min(b.get_window_extent(r).x0 - a.get_window_extent(r).x1
              for row in labels for a, b in zip(row, row[1:])) * 72 / fig.dpi
    return fig, gap


for stem, mets, w in (("Fig3JK_TFE3_IF_SC79_summary", METRICS, 5.6),
                      ("Fig3JK_TFE3_IF_SC79_nuc_cyto", METRICS[2:], 3.58)):
    while True:
        fig, gap = render(mets, w)
        if gap >= MIN_LABEL_GAP_PT:
            break
        plt.close(fig)
        w += 0.05
    print(f"{stem}: {w:.2f} x {FIG_H:.2f} in (label gap {gap:.1f} pt)")
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"{stem}.{ext}", dpi=300)
    plt.close(fig)

rows = []
for col, lab, _ in METRICS + [(c, l, False) for c, l in SUPP]:
    for a, b in PAIRS:
        x, y = d.loc[d.cond == a, col], d.loc[d.cond == b, col]
        rows.append(dict(
            metric=col, comparison=f"{LBL[b]} vs {LBL[a]}".replace("\n", " "),
            n_a=len(x), n_b=len(y), median_a=x.median(), median_b=y.median(),
            ratio_of_medians=y.median() / x.median(), mw_p=stats.mannwhitneyu(x, y).pvalue,
        ))
st = pd.DataFrame(rows)

g = d[d.cond.isin(["DA495", "DA495_SC79", "DA312", "DA312_SC79"])].copy()
g["tsc"] = g.cond.str.startswith("DA312").astype(int)
g["sc79"] = g.cond.str.endswith("SC79").astype(int)
inter = []
for col, *_ in METRICS + [(c, l, False) for c, l in SUPP]:
    gg = g[g[col] > 0].assign(y=lambda x: np.log2(x[col]))
    fit = smf.ols("y ~ tsc * sc79", data=gg).fit()
    for term in ("tsc", "sc79", "tsc:sc79"):
        inter.append(dict(metric=col, term=term, log2_effect=fit.params[term],
                          fold=2 ** fit.params[term], p=fit.pvalues[term], n=len(gg)))
inter = pd.DataFrame(inter)

per_img = d.groupby(["cond", "rep"])[[m for m, *_ in METRICS] + [c for c, _ in SUPP]].mean().reset_index()
img_rows = []
for col, *_ in METRICS:
    for a, b in PAIRS:
        x = per_img.loc[per_img.cond == a, col]
        y = per_img.loc[per_img.cond == b, col]
        img_rows.append(dict(
            metric=col, comparison=f"{LBL[b]} vs {LBL[a]}".replace("\n", " "),
            mean_a=x.mean(), mean_b=y.mean(),
            welch_t_p=stats.ttest_ind(x, y, equal_var=False).pvalue,
        ))

with pd.ExcelWriter(OUT_DIR / "TFE3_IF_SC79_quant.xlsx") as xw:
    df.to_excel(xw, "Cells", index=False)
    st.to_excel(xw, "Stats_percell", index=False)
    inter.to_excel(xw, "Stats_interaction", index=False)
    per_img.to_excel(xw, "PerImage", index=False)
    pd.DataFrame(img_rows).to_excel(xw, "Stats_perimage", index=False)

print("Included cell counts per condition:", dict(d.groupby("cond").size().reindex(ORDER)))
print(f"[saved] Figures -> {FIG_DIR}")
print(f"[saved] Stats   -> {OUT_DIR / 'TFE3_IF_SC79_quant.xlsx'}")
