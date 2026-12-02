#!/usr/bin/env python3
"""
Figure 5 (Panels B, C, E, F) — Standalone Publication Vector Panels

Reproduces the quantitative data panels of Manuscript Figure 5 directly from
bundled / freshly computed tabular outputs (no MacScope WSI server required):
  - Panel B: In vivo caRagC CLEAR-gene qPCR (outputs/per_mouse_dCt.csv)
  - Panel C: Corrected vv061 endpoints — AFP, liver/body %, and % HCC with
             aligned 2x2 contingency table (9+/6- vs 12+/17-; one-tailed
             Pearson chi-square p = 0.12) incorporating audit-verified
             corrections for mouse #4618 ('28,3' -> 28.3 g) and #4435 necrotic HCC
  - Panel E: Per-mouse whole-slide viable pS6 intensity (n=12 vs n=26; MW p=0.081)
  - Panel F: +/-20% and +/-15% TOST equivalence forest plot across 5 specifications

All non-superscript text is >= 7.0 pt (Cell Press guidelines).
Run after scripts/01..03 and scripts/05_ps6_stats_equivalence.py (enforced by run.sh).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation, blended_transform_factory
import numpy as np
import pandas as pd
from scipy import stats

FIG5_ROOT = Path(os.environ.get("FIG5_ROOT", Path(__file__).resolve().parent.parent))
DATA_PS6 = FIG5_ROOT / "data" / "cpc59402"
OUT_DIR = FIG5_ROOT / "outputs"
OUT_PS6 = OUT_DIR / "cpc59402"
PANEL_DIR = FIG5_ROOT / "figures" / "panels"
PANEL_DIR.mkdir(parents=True, exist_ok=True)

DPI = 300.0
FS = 7.0
FS_SMALL = 7.0
STAR_FS = 9.0
LW = 0.75

COL_KO = "#dc7842"
COL_CAR = "#2a5f7f"
COL_GREY = "#C4C4C4"
COL_DARK = "#111111"
COL_EQ20 = "#EEEEEE"
COL_EQ15 = "#E0E0E0"
COL_EQ_LINE = "#777777"

LKO_LAB = "TSC$^{\\mathrm{LKO}}$"
CAR_LAB = "+caRagC"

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
    "legend.fontsize": FS_SMALL,
    "axes.linewidth": LW,
    "xtick.major.size": 2.0,
    "xtick.major.width": LW,
    "xtick.major.pad": 1.8,
    "ytick.major.size": 2.0,
    "ytick.major.width": LW,
    "ytick.major.pad": 1.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})


def stars(p: float) -> str:
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def nice_axis(span: float):
    lim = span * 1.07
    step = 10 ** np.floor(np.log10(max(lim, 1e-6)))
    for m in (1, 2, 2.5, 5, 10):
        if lim / (m * step) <= 4:
            step *= m
            break
    ticks = np.arange(0, lim + step / 2, step)
    return lim, ticks[ticks <= lim]


def draw_panel_B(ax, qpcr_df: pd.DataFrame) -> None:
    genes = ["RRAGD", "GPNMB", "UAP1L1", "CTSD"]
    xs = np.arange(len(genes))
    bar_w = 0.36
    top = 0.0
    for gi, g in enumerate(genes):
        v_ko = qpcr_df.loc[qpcr_df["group"] == "KO", f"{g}_rel"].dropna().to_numpy()
        v_ca = qpcr_df.loc[qpcr_df["group"] == "KO+caRAGC", f"{g}_rel"].dropna().to_numpy()
        for bi, (vals, col, lab) in enumerate([
            (v_ko, COL_KO, f"{LKO_LAB} (n={len(v_ko)})"),
            (v_ca, COL_CAR, f"{LKO_LAB} + caRagC (n={len(v_ca)})"),
        ]):
            x = gi + (bi - 0.5) * (bar_w + 0.03)
            m = vals.mean()
            se = vals.std(ddof=1) / np.sqrt(len(vals))
            ax.bar(x, m, bar_w, color=col, edgecolor="none", zorder=2, label=lab if gi == 0 else None)
            ax.errorbar(x, m, yerr=se, fmt="none", ecolor="k", elinewidth=0.75,
                        capsize=1.8, capthick=0.75, zorder=3)
            top = max(top, m + se)
        p = stats.mannwhitneyu(
            qpcr_df.loc[qpcr_df["group"] == "KO", g].dropna(),
            qpcr_df.loc[qpcr_df["group"] == "KO+caRAGC", g].dropna(),
            alternative="two-sided",
        ).pvalue
        hi = max(
            v_ko.mean() + v_ko.std(ddof=1) / np.sqrt(len(v_ko)),
            v_ca.mean() + v_ca.std(ddof=1) / np.sqrt(len(v_ca)),
        )
        ax.text(gi, hi + 0.06, stars(p), ha="center", va="bottom", fontsize=STAR_FS)

    ax.set_ylim(0, max(1.50, top * 1.20))
    ax.set_yticks([0.00, 0.25, 0.50, 0.75, 1.00, 1.25, 1.50])
    ax.set_xticks(xs)
    ax.set_xticklabels(genes, fontsize=FS)
    ax.tick_params(axis="x", length=0, pad=3)
    ax.set_ylabel("Relative expression (a.u.)", labelpad=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.105),
              ncol=2, handlelength=0.9, handletextpad=0.35, columnspacing=0.9, fontsize=FS_SMALL)


def draw_panel_C_sub(
    ax,
    ylabel: str,
    kind: str,
    groups: list,
    pval: float,
    pval_label: str | None = None,
    counts_2x2: tuple[tuple[int, int], tuple[int, int]] | None = None,
    table_drop_pt: float = 30.5,
) -> None:
    xs = np.array([0.0, 1.0])
    if kind == "violin":
        top = max(g.max() for g in groups)
        lim, ticks = nice_axis(top)
        parts = ax.violinplot(groups, positions=xs, widths=0.78,
                              showmeans=False, showextrema=False, showmedians=False)
        for body in parts["bodies"]:
            body.set_facecolor(COL_GREY)
            body.set_edgecolor("k")
            body.set_linewidth(LW)
            body.set_alpha(1.0)
        rng = np.random.default_rng(7)
        for x, vals in zip(xs, groups):
            med = float(np.median(vals))
            ax.plot([x - 0.28, x + 0.28], [med, med], color="k", lw=1.05, zorder=4)
            ax.scatter(x + rng.uniform(-0.18, 0.18, len(vals)), vals,
                       s=5.5, color="k", edgecolors="none", zorder=5)
        y_line = top + 0.07 * lim
    else:
        pcts = [float(g) for g in groups]
        lim, ticks = nice_axis(max(pcts) * 1.08)
        ax.bar(xs, pcts, width=0.72, color=COL_GREY, edgecolor="k", linewidth=LW, zorder=2)
        y_line = max(pcts) + 0.11 * lim

    y_top = max(lim, y_line * 1.15)
    ax.plot([0, 1], [y_line, y_line], color="k", lw=LW, clip_on=False)
    if pval_label is not None:
        ax.text(0.5, y_line + 0.03 * y_top, pval_label,
                ha="center", va="bottom", fontsize=FS, color=COL_DARK, clip_on=False)
    else:
        s = stars(pval)
        ax.text(0.5, y_line + (0.015 if s != "ns" else 0.03) * y_top, s,
                ha="center", va="bottom",
                fontsize=STAR_FS if s != "ns" else FS, clip_on=False)

    ax.set_xlim(-0.55, 1.55)
    ax.set_ylim(0, y_top)
    ax.set_yticks(ticks)
    ax.set_xticks(xs)
    ax.set_ylabel(ylabel, labelpad=1.5)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    if counts_2x2 is not None:
        ax.set_xticklabels([])
        ax.tick_params(axis="x", length=0, pad=0)
        (cre_pos, cre_neg), (car_pos, car_neg) = counts_2x2
        fig = ax.figure
        base_t = blended_transform_factory(ax.transData, ax.transAxes)

        def pt_below(dy_pt: float):
            return base_t + ScaledTranslation(0.0, -dy_pt / 72.0, fig.dpi_scale_trans)

        y_top_pt, y_r1_pt, y_mid_pt, y_r2_pt, y_bot_pt = 5.0, 10.5, 16.0, 21.5, 27.0
        x_lbl, x_rule_l, x_rule_r = -0.56, -1.62, 1.48
        for yp, col_r in [(y_top_pt, "#333333"), (y_mid_pt, "#BBBBBB"), (y_bot_pt, "#333333")]:
            ax.plot([x_rule_l, x_rule_r], [0.0, 0.0], color=col_r, lw=LW,
                    transform=pt_below(yp), clip_on=False)
        ax.text(x_lbl, 0.0, "HCC+", ha="right", va="center", fontsize=FS,
                color=COL_DARK, transform=pt_below(y_r1_pt), clip_on=False)
        ax.text(0.0, 0.0, str(cre_pos), ha="center", va="center", fontsize=FS,
                color=COL_DARK, transform=pt_below(y_r1_pt), clip_on=False)
        ax.text(1.0, 0.0, str(car_pos), ha="center", va="center", fontsize=FS,
                color=COL_DARK, transform=pt_below(y_r1_pt), clip_on=False)
        ax.text(x_lbl, 0.0, "HCC\u2212", ha="right", va="center", fontsize=FS,
                color=COL_DARK, transform=pt_below(y_r2_pt), clip_on=False)
        ax.text(0.0, 0.0, str(cre_neg), ha="center", va="center", fontsize=FS,
                color=COL_DARK, transform=pt_below(y_r2_pt), clip_on=False)
        ax.text(1.0, 0.0, str(car_neg), ha="center", va="center", fontsize=FS,
                color=COL_DARK, transform=pt_below(y_r2_pt), clip_on=False)

        for xval, lab in zip(xs, [LKO_LAB, CAR_LAB]):
            ax.text(
                xval, 0.0, lab, rotation=40, ha="right", va="top",
                rotation_mode="anchor", fontsize=FS, color="black",
                transform=pt_below(table_drop_pt + 2.0), clip_on=False,
            )
    else:
        ax.set_xticklabels([LKO_LAB, CAR_LAB], rotation=40, ha="right", rotation_mode="anchor", fontsize=FS)
        ax.tick_params(axis="x", length=0, pad=2)


def draw_panel_E(ax, df38: pd.DataFrame) -> None:
    arms = ["cre", "cre+caRagC"]
    rng = np.random.default_rng(19)
    vals_list = [df38.loc[df38["treatment"] == a, "viable_dab_mean_ge015"].to_numpy() for a in arms]
    ax.boxplot(
        vals_list, positions=[0, 1], widths=0.46, patch_artist=True, showfliers=False,
        boxprops=dict(facecolor=COL_GREY, edgecolor=COL_DARK, linewidth=LW),
        medianprops=dict(color=COL_DARK, linewidth=1.15),
        whiskerprops=dict(color=COL_DARK, linewidth=LW),
        capprops=dict(color=COL_DARK, linewidth=LW),
        zorder=1,
    )
    for ai, vals in enumerate(vals_list):
        jit = rng.uniform(-0.15, 0.15, size=len(vals))
        ax.scatter(ai + jit, vals, s=11.0, facecolor=COL_DARK, edgecolor="white", linewidths=0.30, zorder=3)

    y_br = 0.818
    ax.plot([0, 1], [y_br, y_br], color="k", lw=LW, clip_on=False)
    p_mw = float(stats.mannwhitneyu(vals_list[0], vals_list[1], alternative="two-sided").pvalue)
    ax.text(0.5, y_br + 0.016, f"{stars(p_mw)} (p = {p_mw:.3f})",
            ha="center", va="bottom", fontsize=FS_SMALL, color=COL_DARK, clip_on=False)
    ax.set_ylim(0.36, 0.89)
    ax.set_yticks([0.4, 0.5, 0.6, 0.7, 0.8])
    ax.set_xticks([0, 1])
    ax.set_xticklabels([f"{LKO_LAB}\n(n=12)", f"{CAR_LAB}\n(n=26)"], fontsize=FS_SMALL)
    ax.set_xlim(-0.56, 1.56)
    ax.set_ylabel("pS6 intensity (DAB OD)", labelpad=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def draw_panel_F(ax, summary: dict, tost_df: pd.DataFrame) -> None:
    def row_from_tost(cohort: str, metric: str):
        r = tost_df[(tost_df["cohort"] == cohort) & (tost_df["metric"] == metric)].iloc[0]
        return (
            float(r["pct_diff_mean"]),
            float(r["welch_ci90_pct_lo"]), float(r["welch_ci90_pct_hi"]),
            float(r["welch_ci95_pct_lo"]), float(r["welch_ci95_pct_hi"]),
            float(r["tost_welch_20pct_p"]),
        )

    ols_v = summary["multivariable_and_cage_models"]["viable_dab_mean_ge015"]["n38"]["tray_plus_tumor_verified"]
    cre_m = float(summary["primary_comparisons"]["all_n38"]["viable_dab_mean_ge015"]["cre"]["mean"])
    lo90_o, hi90_o = ols_v["ci90_pct_ols"]
    lo95_o, hi95_o = [100.0 * v / cre_m for v in ols_v["ci95_ols"]]
    ols_entry = (float(ols_v["pct_of_cre_mean"]), float(lo90_o), float(hi90_o),
                 float(lo95_o), float(hi95_o), float(ols_v["tost_ols_rel_20pct"]["p_tost"]))

    nt_s = summary["tumor_stratification_and_subgroups"]["tumor_mouse_verified"]["n38"]["tumor_neg"]["dab_od_median"]
    nt_entry = (float(nt_s["pct_diff_mean"]),
                float(nt_s["welch"]["ci90_pct_of_cre"][0]), float(nt_s["welch"]["ci90_pct_of_cre"][1]),
                float(nt_s["welch"]["ci95_pct_of_cre"][0]), float(nt_s["welch"]["ci95_pct_of_cre"][1]),
                float(nt_s["tost_welch"]["rel_20pct"]["p_tost"]))

    entries = [
        ("Viable tissue pS6 (n=38)", *row_from_tost("all_n38", "viable_dab_mean_ge015")),
        ("Whole-liver med (n=37)", *row_from_tost("excl_4433_n37", "dab_od_median")),
        ("Non-tumor only (n=19)", *nt_entry),
        ("Tray + tumor OLS (n=38)", *ols_entry),
        ("20\u00d7 viable tiles (304 tiles)", *row_from_tost("all_n38", "tile20x_viable_dab_mean_ge015")),
    ]

    ax.axvspan(-20, 20, color=COL_EQ20, alpha=1.0, zorder=0)
    ax.axvspan(-15, 15, color=COL_EQ15, alpha=0.85, zorder=0)
    ax.axvline(0, color="#333333", ls="--", lw=0.75, zorder=1)
    ax.axvline(-20, color=COL_EQ_LINE, ls=":", lw=0.75, zorder=1)
    ax.axvline(20, color=COL_EQ_LINE, ls=":", lw=0.75, zorder=1)

    ys = np.arange(len(entries))[::-1]
    for y, (lab, est, lo90, hi90, lo95, hi95, pt) in zip(ys, entries):
        ax.plot([lo95, hi95], [y, y], color=COL_CAR, lw=0.95, zorder=2)
        ax.plot([lo90, hi90], [y, y], color=COL_CAR, lw=2.3, solid_capstyle="butt", zorder=3)
        ax.scatter([est], [y], s=18, facecolor=COL_CAR, edgecolor="white", linewidths=0.55, zorder=4)
        p_txt = "p < 0.001" if pt < 0.001 else f"p = {pt:.3f}"
        ax.text(22.2, y, p_txt, va="center", ha="left", fontsize=FS, color=COL_DARK)

    ax.set_yticks(ys)
    ax.set_yticklabels([e[0] for e in entries], fontsize=FS)
    ax.set_xlim(-23, 41)
    ax.set_xticks([-20, -10, 0, 10, 20])
    ax.set_ylim(-0.65, len(entries) - 0.30)
    ax.set_xlabel("% diff (+caRagC \u2212 TSC$^{\\mathrm{LKO}}$)", fontsize=FS, labelpad=2.5)
    ax.set_title("pS6 equivalence (\u00b120% TOST)", fontsize=7.5, fontweight="bold", color=COL_DARK, pad=4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def main() -> None:
    qpcr_df = pd.read_csv(OUT_DIR / "per_mouse_dCt.csv")
    afp_df = pd.read_csv(OUT_DIR / "afp_per_mouse.csv").query("expt == 'vv061'")
    tum_df = pd.read_csv(OUT_DIR / "weights_and_tumors.csv").query("expt == 'vv061'").copy()

    # Mouse #4618 ('28,3' -> 28.3 g) is parsed cleanly in 03_panelC_weights_tumors.py;
    # verify #4618 weight and apply histology-verified #4435 ~2 cm necrotic HCC call
    m4618 = tum_df["mouse"] == 4618
    assert m4618.sum() == 1 and np.isclose(tum_df.loc[m4618, "body_g"].iloc[0], 28.3)
    m4435 = tum_df["mouse"] == 4435
    assert m4435.sum() == 1
    tum_df.loc[m4435, "tumor"] = True

    afp_cre = afp_df.loc[afp_df["treatment"] == "cre", "afp_ng_ml"].dropna().to_numpy()
    afp_car = afp_df.loc[afp_df["treatment"] == "cre+caRagC", "afp_ng_ml"].dropna().to_numpy()
    p_afp = float(stats.mannwhitneyu(afp_cre, afp_car, alternative="two-sided").pvalue)

    lp_cre = tum_df.loc[tum_df["treatment"] == "cre", "liver_pct"].dropna().to_numpy()
    lp_car = tum_df.loc[tum_df["treatment"] == "cre+caRagC", "liver_pct"].dropna().to_numpy()
    p_lp = float(stats.mannwhitneyu(lp_cre, lp_car, alternative="two-sided").pvalue)

    hcc_cre_pos = int(tum_df.loc[tum_df["treatment"] == "cre", "tumor"].sum())
    hcc_cre_tot = int((tum_df["treatment"] == "cre").sum())
    hcc_cre_neg = hcc_cre_tot - hcc_cre_pos
    hcc_car_pos = int(tum_df.loc[tum_df["treatment"] == "cre+caRagC", "tumor"].sum())
    hcc_car_tot = int((tum_df["treatment"] == "cre+caRagC").sum())
    hcc_car_neg = hcc_car_tot - hcc_car_pos

    tab_hcc = np.array([[hcc_cre_pos, hcc_cre_neg], [hcc_car_pos, hcc_car_neg]])
    chi2_stat, p_hcc_chi2_2tail, _, _ = stats.chi2_contingency(tab_hcc, correction=False)
    p_hcc_chi2_1tail = float(p_hcc_chi2_2tail / 2.0)
    p_hcc_fisher_2tail = float(stats.fisher_exact(tab_hcc)[1])

    q_df = pd.read_csv(DATA_PS6 / "ps6_quant_per_slide.csv")
    df38 = q_df[~q_df["exclude_flag"]].copy()
    assert len(df38) == 38
    tost_df = pd.read_csv(OUT_PS6 / "ps6_tost_and_tests_table.csv")
    summary = json.load(open(OUT_PS6 / "ps6_stats_summary.json"))

    fb = plt.figure(figsize=(2.6, 2.0), facecolor="white")
    ax = fb.add_axes([0.22, 0.24, 0.74, 0.68])
    draw_panel_B(ax, qpcr_df)
    fb.savefig(PANEL_DIR / "Fig5B_qPCR.pdf", dpi=DPI)
    plt.close(fb)

    table_drop_pt = 30.5
    fc_h = 2.10
    fc = plt.figure(figsize=(3.05, fc_h), facecolor="white")
    c_bot_f = 0.24
    c_h_f = 0.66
    c3_drop_f = (table_drop_pt / 72.0) / fc_h
    for idx, (yl, kd, grps, pv, plab, c22) in enumerate([
        ("AFP (ng/mL)", "violin", [afp_cre, afp_car], p_afp, None, None),
        ("liver/body (%)", "violin", [lp_cre, lp_car], p_lp, None, None),
        (
            "% HCC",
            "bar",
            [100 * hcc_cre_pos / hcc_cre_tot, 100 * hcc_car_pos / hcc_car_tot],
            p_hcc_chi2_1tail,
            f"p = {p_hcc_chi2_1tail:.2f}",
            ((hcc_cre_pos, hcc_cre_neg), (hcc_car_pos, hcc_car_neg)),
        ),
    ]):
        if idx < 2:
            ax = fc.add_axes([0.19 + idx * 0.26, c_bot_f, 0.16, c_h_f])
        else:
            ax = fc.add_axes([0.75, c_bot_f + c3_drop_f, 0.21, c_h_f - c3_drop_f])
        draw_panel_C_sub(ax, yl, kd, grps, pv, pval_label=plab, counts_2x2=c22,
                         table_drop_pt=table_drop_pt)
    fc.savefig(PANEL_DIR / "Fig5C_vv061_endpoints.pdf", dpi=DPI)
    plt.close(fc)

    fe = plt.figure(figsize=(2.2, 1.95), facecolor="white")
    ax = fe.add_axes([0.27, 0.19, 0.68, 0.72])
    draw_panel_E(ax, df38)
    fe.savefig(PANEL_DIR / "Fig5E_pS6_quant.pdf", dpi=DPI)
    plt.close(fe)

    ff = plt.figure(figsize=(4.4, 1.85), facecolor="white")
    ax = ff.add_axes([0.38, 0.24, 0.58, 0.62])
    draw_panel_F(ax, summary, tost_df)
    ff.savefig(PANEL_DIR / "Fig5F_TOST_forest.pdf", dpi=DPI)
    plt.close(ff)

    print(
        f"[Fig5C] AFP MW p={p_afp:.4f} (n={len(afp_cre)} vs {len(afp_car)}) | "
        f"liver/body MW p={p_lp:.4f} (n={len(lp_cre)} vs {len(lp_car)}) | "
        f"HCC {hcc_cre_pos}/{hcc_cre_tot} ({hcc_cre_pos}+/{hcc_cre_neg}-) vs "
        f"{hcc_car_pos}/{hcc_car_tot} ({hcc_car_pos}+/{hcc_car_neg}-) | "
        f"Pearson chi2={chi2_stat:.4f}, 1-tail p={p_hcc_chi2_1tail:.4f}, "
        f"2-tail p={p_hcc_chi2_2tail:.4f} | Fisher 2-tail p={p_hcc_fisher_2tail:.4f}"
    )
    print(f"[saved] Standalone Figure 5 vector panels -> {PANEL_DIR}")


if __name__ == "__main__":
    main()
