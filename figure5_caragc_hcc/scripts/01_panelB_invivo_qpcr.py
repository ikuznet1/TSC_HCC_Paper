#!/usr/bin/env python3
"""
Figure 5 (Panel B) — In Vivo caRagC CLEAR-Gene qPCR (short-term vv060 cohort)

Reads data/InVivo_caRagC.xlsx (sheet 'Analysis'; short-term vv060 cohort
shared with Figure S2E, mice #4346-#4417), averages both technical qPCR
replicates per gene (cols 3-10 and 14-21) via geometric mean matching the
Excel GEOMEAN block, normalizes CLEAR genes (RRAGD, GPNMB, UAP1L1, CTSD)
to the geometric mean of three housekeepers (BACTIN, 36B4, HPRT), rescales
so mean(Tsc1^LKO) = 1, tests group differences by two-sided Mann-Whitney U
on dCt, and writes outputs + vector PDF/PNG figures.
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

FIG5_ROOT = Path(os.environ.get("FIG5_ROOT", Path(__file__).resolve().parent.parent))
XLSX = FIG5_ROOT / "data" / "InVivo_caRagC.xlsx"
OUT_DIR = FIG5_ROOT / "outputs"
FIG_DIR = FIG5_ROOT / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

HK = ["BACTIN", "36B4", "HPRT"]
GENES = [("RRAGD", "RRAGD"), ("GPNMB", "GPNMB"), ("UAP1L1", "UAP1L1"), ("CTSD", "CTSD")]
GROUPS = [("KO", "TSC KO", "#dc7842"), ("KO+caRAGC", "TSC KO + caRagC", "#2a5f7f")]
SHOW_POINTS = False
ERRBAR = "sem"
err = lambda v: v.std(ddof=1) / (np.sqrt(len(v)) if ERRBAR == "sem" else 1)
FS, STAR_FS = 7, 10
BAR_W, FIG_W, FIG_H = 0.38, 2.9, 2.1

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": FS, "axes.labelsize": FS,
    "xtick.labelsize": FS, "ytick.labelsize": FS, "legend.fontsize": FS,
    "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "xtick.major.size": 3, "ytick.major.size": 3,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def load() -> pd.DataFrame:
    ws = openpyxl.load_workbook(XLSX, data_only=True)["Analysis"]
    c1 = {ws.cell(1, c).value: c for c in range(3, 11) if ws.cell(1, c).value is not None}
    c2 = {ws.cell(1, c).value: c for c in range(14, 22) if ws.cell(1, c).value is not None}
    for k in HK + [g for g, _ in GENES]:
        assert k in c1 and k in c2, f"Missing gene {k} in replicate headers: c1={c1}, c2={c2}"
    rows = []
    for r in range(2, 25):
        g = ws.cell(r, 1).value
        if not g:
            continue
        mid = int(ws.cell(r, 2).value)
        if not (4345 <= mid <= 4417):
            continue
        hk_per_gene = []
        for k in HK:
            reps = [x for x in (ws.cell(r, c1[k]).value, ws.cell(r, c2[k]).value) if x is not None]
            if reps:
                hk_per_gene.append(float(stats.gmean(reps)))
        hk_gm = float(stats.gmean(hk_per_gene))
        rec = dict(group=str(g).strip(), mouse=mid, batch="A" if mid <= 4354 else "B",
                   hk=hk_gm)
        for k, _ in GENES:
            reps = [x for x in (ws.cell(r, c1[k]).value, ws.cell(r, c2[k]).value) if x is not None]
            rec[k] = hk_gm - float(stats.gmean(reps)) if reps else np.nan
        rows.append(rec)
    df = pd.DataFrame(rows)
    for k, _ in GENES:
        fold = 2 ** df[k]
        df[k + "_rel"] = fold / fold[df.group == "KO"].mean()
    return df


def stars(p: float) -> str:
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def main() -> None:
    df = load()
    print("mice per group:", dict(df.groupby("group").size()))

    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
    rng = np.random.default_rng(0)
    xs = np.arange(len(GENES))
    top = 0.0
    for gi, (key, label) in enumerate(GENES):
        vals = {g: df.loc[df.group == g, key + "_rel"].dropna().values for g, *_ in GROUPS}
        for bi, (g, glab, col) in enumerate(GROUPS):
            x = gi + (bi - 0.5) * (BAR_W + 0.02)
            m, sd = vals[g].mean(), err(vals[g])
            ax.bar(x, m, BAR_W, color=col, linewidth=0, zorder=2, label=glab if gi == 0 else None)
            ax.errorbar(x, m, yerr=sd, fmt="none", ecolor="black", elinewidth=0.8,
                        capsize=2, capthick=0.8, zorder=3)
            if SHOW_POINTS:
                ax.scatter(x + rng.uniform(-0.1, 0.1, len(vals[g])), vals[g], s=5,
                           color="black", alpha=0.6, linewidths=0, zorder=4)
            top = max(top, m + sd, vals[g].max() if SHOW_POINTS else 0)
        p = stats.mannwhitneyu(df.loc[df.group == "KO", key].dropna(),
                               df.loc[df.group == "KO+caRAGC", key].dropna()).pvalue
        hi = max(vals[g].mean() + err(vals[g]) for g, *_ in GROUPS)
        s = stars(p)
        ax.text(gi, hi, s, ha="center", va="bottom", fontsize=STAR_FS if s != "ns" else FS)

    ax.set_ylim(0, top * 1.28)
    ax.set_xticks(xs, [lab for _, lab in GENES])
    ax.set_xlim(-0.6, len(GENES) - 0.4)
    ax.set_ylabel("Relative Expression (a.u.)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2, frameon=False,
              handlelength=1.0, handleheight=1.0, handletextpad=0.4, columnspacing=1.0,
              borderpad=0, borderaxespad=0)
    fig.tight_layout(pad=0.2)
    for ext in ("pdf", "png"):
        fig.savefig(FIG_DIR / f"Fig5B_invivo_caRagC_CLEAR_qPCR.{ext}", dpi=300,
                    bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)

    rec = []
    for key, label in GENES:
        v = {g: df.loc[df.group == g, key + "_rel"].dropna().values for g, *_ in GROUPS}
        row = dict(
            gene=label,
            **{f"mean_{g}": v[g].mean() for g, *_ in GROUPS},
            **{f"sd_{g}": v[g].std(ddof=1) for g, *_ in GROUPS},
            **{f"sem_{g}": v[g].std(ddof=1) / np.sqrt(len(v[g])) for g, *_ in GROUPS},
            **{f"n_{g}": len(v[g]) for g, *_ in GROUPS},
        )
        row["fold_caRagC_vs_KO"] = v["KO+caRAGC"].mean() / v["KO"].mean()
        row["p_mannwhitney"] = stats.mannwhitneyu(df.loc[df.group == "KO", key].dropna(),
                                                  df.loc[df.group == "KO+caRAGC", key].dropna()).pvalue
        for b in "AB":
            s = df[df.batch == b]
            row[f"p_batch{b}"] = stats.mannwhitneyu(
                s.loc[s.group == "KO", key].dropna(),
                s.loc[s.group == "KO+caRAGC", key].dropna(),
            ).pvalue
        rec.append(row)
    st = pd.DataFrame(rec)
    df.to_csv(OUT_DIR / "per_mouse_dCt.csv", index=False)
    st.to_csv(OUT_DIR / "qpcr_stats.csv", index=False)
    print(st.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
