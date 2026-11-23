"""Stage 4: is the perinuclear ring a fair 'cytoplasm'? Uses the masks written by 02_quantify.py.

1. Radial profile: background-subtracted GFP vs distance from the nuclear edge, inside each
   cell's own territory, expressed relative to the cell's 0.5-3 um ring.
2. Sensitivity: the N:C comparison redone with several cytoplasm definitions.
Writes Cyto_definition sheet into the xlsx and TFE3GFP_cyto_radial_profile.pdf/png.
"""
import glob, os
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, tifffile
from scipy import ndimage as ndi, stats
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PANEL_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IMG_DIR = os.environ.get("RAW_IMG_DIR", os.path.join(PANEL_ROOT, "raw"))
OUT_DIR = PANEL_ROOT
XLSX = os.path.join(OUT_DIR, "TFE3GFP_NucCyto_FLCN_WT_vs_S62A_auto.xlsx")
PX = 1 / 17.003131
NUC_ERODE_UM = 0.5
BINS = np.arange(0, 12.5, 0.5)                    # um from nuclear edge
DEFS = {"ring 0.5-2 um": (0.5, 2), "ring 0.5-3 um (used)": (0.5, 3), "ring 1-5 um": (1, 5),
        "ring 3-8 um": (3, 8), "whole cytoplasm (>0.5 um)": (0.5, np.inf)}
COL = {"FLCN WT": "#2a5f7f", "FLCN S62A": "#dc7842"}   # paper palette


def per_image(args):
    name, cells = args
    img = tifffile.imread(f"{IMG_DIR}/FinalTSCImages.lif - {name} - C=1.tif").astype(np.float32)
    nuc, inner, _, cell = tifffile.imread(f"{OUT_DIR}/masks/{name}_masks.tif")
    dist = ndi.distance_transform_edt(nuc == 0) * PX
    rows, prof = [], []
    for _, c in cells.iterrows():
        cid, bg = c.Cell_ID, c.Background
        n_mean = img[inner == cid].mean() - bg
        own = (cell == cid) & (nuc == 0)
        d, v = dist[own], img[own] - bg
        r = dict(Image=name, Cell_ID=cid, FLCN=c.FLCN, Series=c.Series, Detected_as=c.Detected_as)
        for k, (lo, hi) in DEFS.items():
            sel = (d >= lo) & (d < hi)
            r[k] = n_mean / v[sel].mean() if sel.sum() > 200 else np.nan
        ring = v[(d >= 0.5) & (d < 3)].mean()
        idx = np.digitize(d, BINS) - 1
        means = np.array([v[idx == i].mean() if (idx == i).sum() > 200 else np.nan
                          for i in range(len(BINS) - 1)])
        prof.append(dict(Image=name, Cell_ID=cid, FLCN=c.FLCN, rel=means / ring))
        rows.append(r)
    return rows, prof


def main():
    pc = pd.read_excel(XLSX, "PerCell")
    manual = pc.Manual_exclude.fillna("").astype(str).str.strip() != ""
    pc = pc[(pc.Requested | (pc.Series == "AB351")) & pc.Include & ~manual]   # matched set: more cells
    jobs = [(n, g) for n, g in pc.groupby("Image")]
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(per_image, jobs))
    rows = pd.DataFrame([r for a, _ in res for r in a])
    prof = [p for _, b in res for p in b]

    out = []
    for k in DEFS:
        w, m = (rows[rows.FLCN == g][k].dropna() for g in COL)
        out.append(dict(Cytoplasm_definition=k, WT_median=w.median(), S62A_median=m.median(),
                        WT_n=len(w), S62A_n=len(m),
                        Mann_Whitney_p=stats.mannwhitneyu(w, m, alternative="two-sided").pvalue))
    sens = pd.DataFrame(out)
    centers = (BINS[:-1] + BINS[1:]) / 2
    prof_tab = pd.DataFrame({"distance_um": centers})
    fig, ax = plt.subplots(figsize=(4.2, 3.2))
    for g, col in COL.items():
        P = np.array([p["rel"] for p in prof if p["FLCN"] == g])
        med = np.nanmedian(P, 0); q1, q3 = np.nanpercentile(P, [25, 75], 0)
        nval = np.sum(~np.isnan(P), 0)
        ok = nval >= 5
        ax.plot(centers[ok], med[ok], color=col, lw=2, label=f"{g} (n={len(P)} cells)")
        ax.fill_between(centers[ok], q1[ok], q3[ok], color=col, alpha=0.15, lw=0)
        prof_tab[f"{g} median"] = med; prof_tab[f"{g} n_cells"] = nval
    ax.axvspan(0.5, 3, color="#8a8984", alpha=0.12, lw=0)
    ax.axhline(1, ls="--", lw=0.8, color="#8a8984")
    ax.set_xlabel("distance from nuclear edge (µm)")
    ax.set_ylabel("cytoplasmic GFP / ring (0.5-3 µm) mean")
    ax.set_title("cytoplasmic TFE3-GFP vs distance (median, IQR)", fontsize=8)
    ax.legend(fontsize=7, frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(OUT_DIR, f"TFE3GFP_cyto_radial_profile.{ext}"), dpi=300)

    from openpyxl import load_workbook
    wb = load_workbook(XLSX)
    for nm in ("Cyto_definition", "Cyto_radial_profile"):
        if nm in wb.sheetnames:
            del wb[nm]
    wb.save(XLSX)
    with pd.ExcelWriter(XLSX, engine="openpyxl", mode="a", if_sheet_exists="overlay") as xw:
        sens.to_excel(xw, sheet_name="Cyto_definition", index=False)
        rows.to_excel(xw, sheet_name="Cyto_definition", index=False, startrow=len(sens) + 3)
        prof_tab.to_excel(xw, sheet_name="Cyto_radial_profile", index=False)
    pd.set_option("display.width", 200)
    print(sens.round(3).to_string(index=False))
    print(prof_tab.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
