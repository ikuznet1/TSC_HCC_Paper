#!/usr/bin/env python3
"""
Figure 3 (Panel H) — Automated Nuclear:Cytoplasmic TFE3-GFP Quantification
(FLCN WT [AB199] vs FLCN S62A [AB351])

Reads the bundled per-cell measurement workbook in data/TFE3GFP_NucCyto_FLCN_WT_vs_S62A_auto.xlsx
and manual validation sheet data/Quant_FLCN_WT_and_S62.xlsx, computes Mann-Whitney U
and linear mixed-effects statistics (log2(N:C) ~ S62A + (1|Image)), writes an updated
results workbook to outputs/, and renders publication PDF/PNG boxplots to figures/.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from openpyxl import load_workbook
from scipy import stats

PANEL_ROOT = Path(os.environ.get("FIG3_GH_ROOT", Path(__file__).resolve().parent.parent))
DATA_DIR = PANEL_ROOT / "data"
OUT_DIR = PANEL_ROOT / "outputs"
FIG_DIR = PANEL_ROOT / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

XLSX_IN = DATA_DIR / "TFE3GFP_NucCyto_FLCN_WT_vs_S62A_auto.xlsx"
XLSX_OUT = OUT_DIR / "TFE3GFP_NucCyto_FLCN_WT_vs_S62A_auto_with_stats.xlsx"
MANUAL = DATA_DIR / "Quant_FLCN_WT_and_S62.xlsx"

COL = {"FLCN WT": "#2a5f7f", "FLCN S62A": "#dc7842"}
MARK = {"AB199": "o", "AB199_alt": "s", "AB351": "^", "AB351_alt": "D"}
METRICS = {
    "Ratio": ("", "TFE3-GFP nuclear : cytoplasmic ratio\n(perinuclear ring 0.5-3 µm)"),
    "Ratio_wholecyto": ("_wholecyto", "TFE3-GFP nuclear : cytoplasmic ratio\n(whole cytoplasm)"),
}
SETS = {
    "requested": ("", []),
    "matched (+AB351_5-9)": ("_matched", ["AB351"]),
}
ORDER = ["FLCN WT", "FLCN S62A"]

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
})


def load(extra_series=()):
    d = pd.read_excel(XLSX_IN, "PerCell")
    manual = d.Manual_exclude.fillna("").astype(str).str.strip() != ""
    keep = (d.Requested | d.Series.isin(extra_series)) & d.Include & ~manual
    return d, d[keep].copy()


def run_stats(d):
    wt, mu = (d[d.FLCN == g].Ratio for g in ORDER)
    img = d.groupby(["Image", "FLCN"]).Ratio.median().reset_index()
    iwt, imu = (img[img.FLCN == g].Ratio for g in ORDER)
    d = d.assign(log2r=np.log2(d.Ratio.clip(lower=1e-3)), S62A=(d.FLCN == "FLCN S62A").astype(int))
    lmm = smf.mixedlm("log2r ~ S62A", d, groups=d["Image"]).fit(reml=True)
    rows = [
        ("Cells (n)", len(wt), len(mu), ""),
        ("Images (n)", d[d.FLCN == ORDER[0]].Image.nunique(), d[d.FLCN == ORDER[1]].Image.nunique(), ""),
        ("Median N:C (cells)", wt.median(), mu.median(), ""),
        ("IQR N:C (cells)", f"{wt.quantile(.25):.3f}-{wt.quantile(.75):.3f}",
         f"{mu.quantile(.25):.3f}-{mu.quantile(.75):.3f}", ""),
        ("Mean N:C (cells)", wt.mean(), mu.mean(), ""),
        ("Cells with N:C > 1 (%)", 100 * (wt > 1).mean(), 100 * (mu > 1).mean(), ""),
        ("Mann-Whitney, per cell (p)", "", "",
         stats.mannwhitneyu(wt, mu, alternative="two-sided").pvalue),
        ("Mann-Whitney, per-image medians (p)", "", "",
         stats.mannwhitneyu(iwt, imu, alternative="two-sided").pvalue),
        ("Mixed model log2(N:C) ~ FLCN + (1|image): S62A effect (log2)", "", "", lmm.params["S62A"]),
        ("Mixed model: fold change S62A/WT", "", "", 2 ** lmm.params["S62A"]),
        ("Mixed model: p", "", "", lmm.pvalues["S62A"]),
    ]
    dk = d[d.Detected_as == "dark"]
    kw, km = (dk[dk.FLCN == g].Ratio for g in ORDER)
    rows += [
        ("Sensitivity, dark calls only: cells (n)", len(kw), len(km), ""),
        ("Sensitivity, dark calls only: median N:C", kw.median(), km.median(), ""),
        ("Sensitivity, dark calls only: Mann-Whitney p", "", "",
         stats.mannwhitneyu(kw, km, alternative="two-sided").pvalue),
    ]
    d["batch"] = np.where(d.Series.str.endswith("_alt"), "alt", "plain")
    for bt, sub in d.groupby("batch"):
        w, m = (sub[sub.FLCN == g].Ratio for g in ORDER)
        if len(w) and len(m):
            rows += [
                (f"Within {bt} series: cells (n)", len(w), len(m), ""),
                (f"Within {bt} series: median N:C", w.median(), m.median(), ""),
                (f"Within {bt} series: Mann-Whitney p", "", "",
                 stats.mannwhitneyu(w, m, alternative="two-sided").pvalue),
            ]
    if d.groupby("batch").FLCN.nunique().min() == 2:
        adj = smf.mixedlm("log2r ~ S62A + C(batch)", d, groups=d["Image"]).fit(reml=True)
        rows += [
            ("Mixed model + series term: fold change S62A/WT", "", "", 2 ** adj.params["S62A"]),
            ("Mixed model + series term: p", "", "", adj.pvalues["S62A"]),
        ]
    return pd.DataFrame(rows, columns=["Statistic", ORDER[0], ORDER[1], "Value"]), lmm


def plot(d, st, suffix="", ylabel=METRICS["Ratio"][1]):
    rng = np.random.default_rng(1)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.4), width_ratios=[1, 2.4], sharey=True)
    data = [d[d.FLCN == g].Ratio for g in ORDER]
    a1.boxplot(data, positions=[0, 1], widths=0.55, showfliers=False, zorder=1,
               medianprops=dict(color="#0b0b0b", lw=1.5), boxprops=dict(lw=1),
               whiskerprops=dict(lw=1), capprops=dict(lw=1))
    for i, g in enumerate(ORDER):
        sub = d[d.FLCN == g]
        a1.scatter(i + rng.uniform(-0.18, 0.18, len(sub)), sub.Ratio, s=14, marker="o",
                   color=COL[g], alpha=0.75, lw=0, zorder=2)
    a1.set_xticks([0, 1], [f"{g}\n({c})\nn={len(data[i])} cells\n{d[d.FLCN == g].Image.nunique()} images"
                           for i, (g, c) in enumerate(zip(ORDER, ["AB199", "AB351"]))])
    a1.set_ylabel(ylabel)
    p = st.set_index("Statistic").Value
    title = f"Mann-Whitney p = {p['Mann-Whitney, per cell (p)']:.2g}"
    within = [f"{bt} {p[f'Within {bt} series: Mann-Whitney p']:.2g}" for bt in ("plain", "alt")
              if f"Within {bt} series: Mann-Whitney p" in p.index]
    if len(within) == 2:
        title += "\nwithin series: " + ", ".join(within)
    a1.set_title(title, fontsize=8)

    imgs = (d.groupby(["FLCN", "Series", "Image"]).size().reset_index()
            .assign(o=lambda x: x.FLCN.map({g: i for i, g in enumerate(ORDER)}))
            .sort_values(["o", "Series", "Image"]))
    for j, (_, r) in enumerate(imgs.iterrows()):
        v = d[d.Image == r.Image].Ratio
        a2.boxplot([v], positions=[j], widths=0.6, showfliers=False,
                   medianprops=dict(color=COL[r.FLCN], lw=2), boxprops=dict(lw=0.8, color="#52514e"),
                   whiskerprops=dict(lw=0.8, color="#52514e"), capprops=dict(lw=0.8, color="#52514e"))
        a2.scatter(j + rng.uniform(-0.15, 0.15, len(v)), v, s=9, marker=MARK.get(r.Series, "o"),
                   color=COL[r.FLCN], alpha=0.75, lw=0, label=r.Series)
    a2.set_xticks(range(len(imgs)), [i.replace("DA256_", "") for i in imgs.Image], rotation=60,
                  ha="right", fontsize=7)
    a2.set_title("per image", fontsize=8)
    for a in (a1, a2):
        a.axhline(1, ls="--", lw=0.8, color="#8a8984", zorder=0)
    h, l = a2.get_legend_handles_labels()
    u = dict(zip(l, h))
    a2.legend(u.values(), u.keys(), fontsize=7, frameon=False, loc="upper right", title="image series",
              title_fontsize=7)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"Fig3H_TFE3GFP_FLCN_WT_vs_S62A_boxplot{suffix}.{ext}", dpi=300)
    plt.close(fig)


def validation(allcells):
    m = pd.read_excel(MANUAL).dropna(subset=["Nuc", "Cyto"])
    m["Ratio_manual"] = m.Nuc / m.Cyto
    rows = []
    for name, g in m.groupby("Name"):
        a = allcells[(allcells.Image == name) & allcells.Include]
        rows.append(dict(
            Image=name, n_manual=len(g), n_auto=len(a),
            manual_median=g.Ratio_manual.median(), auto_raw_median=a.Ratio_raw.median(),
            auto_bgsub_median=a.Ratio.median(),
            manual_mean_nuc=g.Nuc.mean(), auto_mean_nuc=a.Nuc_mean.mean(),
            manual_mean_cyto=g.Cyto.mean(), auto_mean_cyto=a.Cyto_ring_mean.mean(),
            manual_pct_gt1=100 * (g.Ratio_manual > 1).mean(),
            auto_pct_gt1=100 * (a.Ratio > 1).mean(),
        ))
    return pd.DataFrame(rows)


def write_sheets(sheets):
    shutil.copy2(XLSX_IN, XLSX_OUT)
    wb = load_workbook(XLSX_OUT)
    for nm in sheets:
        if nm in wb.sheetnames:
            del wb[nm]
    wb.save(XLSX_OUT)
    with pd.ExcelWriter(XLSX_OUT, engine="openpyxl", mode="a") as xw:
        for nm, df in sheets.items():
            df.to_excel(xw, sheet_name=nm, index=False)


if __name__ == "__main__":
    pd.set_option("display.width", 200)
    blocks = []
    allcells = None
    for metric, (msuffix, ylabel) in METRICS.items():
        for name, (suffix, extra) in SETS.items():
            allcells, d = load(extra)
            d = d.assign(Ratio=d[metric])
            st, _ = run_stats(d)
            plot(d, st, suffix + msuffix, ylabel)
            label = f"{name} | {ylabel.splitlines()[1].strip('()')}"
            blocks.append(st.assign(Comparison=label)[["Comparison"] + list(st.columns)])
            print(f"== {label}")
            print(st.to_string(index=False))
    val = validation(allcells)
    write_sheets({"Stats": pd.concat(blocks, ignore_index=True), "Validation_vs_manual": val})
    print(f"[saved] Figures -> {FIG_DIR}")
    print(f"[saved] Stats   -> {XLSX_OUT}")
