#!/usr/bin/env python3
"""
Figure S2B: Exponential kinetic fit for LAMP1-iLID optogenetic recruitment
of TFE3 to the lysosome (pTFE3 S320 / total TFE3 normalized time course).

Reproduces MATLAB `scripts/Build_Curve.m` in Python using nonlinear least
squares (`y = 1 - exp(-t / tau)`) with 95% confidence band on `data/Data_All.xlsx`.
"""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import t as tdist

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]


def exp_rise(x: np.ndarray, tau: float) -> np.ndarray:
    return 1.0 - np.exp(-x / tau)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    data_dir = Path(os.environ.get("FIGS2_DATA_DIR", root / "data"))
    fig_dir = root / "figures"
    out_dir = root / "outputs"
    fig_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    xlsx_path = data_dir / "Data_All.xlsx"
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    ws = wb["Raw_Data"]

    times = np.array([ws.cell(r, 1).value for r in range(2, 50)], dtype=float)
    normed = np.array([ws.cell(r, 17).value for r in range(2, 50)], dtype=float)
    assert len(times) == 48 and len(normed) == 48

    # Nonlinear least-squares fit matching MATLAB Build_Curve.m (Lower=0, StartPoint=1)
    popt, pcov = curve_fit(exp_rise, times, normed, p0=[1.0], bounds=(0.0, np.inf))
    tau = float(popt[0])
    se = float(np.sqrt(pcov[0, 0]))
    tcrit = float(tdist.ppf(0.975, df=len(times) - 1))
    ci_lo, ci_hi = tau - tcrit * se, tau + tcrit * se

    y_hat = exp_rise(times, tau)
    ss_res = float(np.sum((normed - y_hat) ** 2))
    ss_tot = float(np.sum((normed - np.mean(normed)) ** 2))
    r2 = 1.0 - ss_res / ss_tot

    # Timepoint means across 6 biological replicates (rows 2..49 arranged as 6 blocks of 8)
    uniq_t = times[:8]
    mat = normed.reshape(6, 8)
    means = mat.mean(axis=0)
    sems = mat.std(axis=0, ddof=1) / np.sqrt(6)

    print(
        f"Figure S2B fit: tau = {tau:.4f} min "
        f"(95% CI: [{ci_lo:.4f}, {ci_hi:.4f}]), R^2 = {r2:.4f}"
    )
    summary = pd.DataFrame(
        {
            "time_min": uniq_t,
            "n_replicates": 6,
            "mean_norm_pTFE3_TFE3": means,
            "sem_norm_pTFE3_TFE3": sems,
            "fitted_curve": exp_rise(uniq_t, tau),
            "ci95_low_tau": exp_rise(uniq_t, ci_hi),
            "ci95_high_tau": exp_rise(uniq_t, ci_lo),
            "tau_min": tau,
            "tau_ci95_lo": ci_lo,
            "tau_ci95_hi": ci_hi,
            "r_squared": r2,
        }
    )
    summary_csv = out_dir / "FigS2B_ilid_kinetics_summary.csv"
    summary.to_csv(summary_csv, index=False)
    print(summary[["time_min", "mean_norm_pTFE3_TFE3", "fitted_curve"]].to_string(index=False))

    # Plot publication vector figure matching Supplementary Figure 2B
    fig, ax = plt.subplots(figsize=(3.3, 2.55))
    t_dense = np.linspace(0.0, 60.0, 300)

    ax.fill_between(
        t_dense,
        exp_rise(t_dense, ci_hi),
        exp_rise(t_dense, ci_lo),
        color="#d9e4f1",
        alpha=0.45,
        zorder=1,
    )
    ax.plot(t_dense, exp_rise(t_dense, ci_lo), color="#231f20", ls="--", lw=1.0, zorder=2)
    ax.plot(t_dense, exp_rise(t_dense, ci_hi), color="#231f20", ls="--", lw=1.0, zorder=2)
    ax.plot(t_dense, exp_rise(t_dense, tau), color="#231f20", ls="-", lw=1.4, zorder=3)
    ax.scatter(
        uniq_t,
        means,
        s=26,
        color="#231f20",
        edgecolors="#231f20",
        linewidths=0.5,
        clip_on=False,
        zorder=4,
    )

    ax.set_xlim(0, 62)
    ax.set_ylim(0, 1.1)
    ax.set_xticks([0, 10, 20, 30, 40, 50, 60])
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Time (min)", fontsize=10)
    ax.set_ylabel("pTFE3/TFE3 (a.u.)", fontsize=10)
    ax.text(
        0.96,
        0.10,
        f"$\\tau$ = {tau:.2f} min\n95% CI [{ci_lo:.2f}, {ci_hi:.2f}]\n$R^2$ = {r2:.3f}",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8,
        color="#231f20",
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(1.1)
    ax.spines["bottom"].set_linewidth(1.1)
    ax.tick_params(direction="out", width=1.1, labelsize=9)

    fig.tight_layout()
    out_pdf = fig_dir / "FigS2B_iLID_curve.pdf"
    fig.savefig(out_pdf, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_pdf} and {summary_csv}")


if __name__ == "__main__":
    main()
