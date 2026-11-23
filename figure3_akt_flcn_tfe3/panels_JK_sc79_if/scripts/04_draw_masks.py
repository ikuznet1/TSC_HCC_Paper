"""Draw the segmentation for every field: merge | TFE3 + outlines (ID, ring N:C) | filled masks.

Writes masks/<image>_masks.png, masks/TFE3_masks_all.pdf, and masks/<image>_labels.tif
(3-channel uint16 label image for Fiji: nucleus, perinuclear ring, cell territory).
"""
import glob, os
import numpy as np, pandas as pd, tifffile
from scipy import ndimage as ndi
from skimage import segmentation, color
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MD = os.path.join(HERE, "masks")
ORDER = ["DA495", "DA495_SC79", "DA312", "DA312_SC79", "DA291"]
LBL = {"DA495": "NTC", "DA495_SC79": "NTC + SC79", "DA312": "TSC-KO",
       "DA312_SC79": "TSC-KO + SC79", "DA291": "FLCN-KO"}
NUC_C, RING_C, TERR_C = [1.0, 0.85, 0.0], [0.0, 0.85, 1.0], [1.0, 0.2, 0.8]

cells = pd.read_csv(os.path.join(HERE, "cells_final.csv"))


def outline(rgb, lab, col, it):
    b = segmentation.find_boundaries(lab, mode="inner")
    rgb[ndi.binary_dilation(b, iterations=it)] = col


with PdfPages(os.path.join(MD, "TFE3_masks_all.pdf")) as pdf:
    for cond in ORDER:
        for rep in ("rep1", "rep2", "rep3"):
            name = f"{cond}_{rep}"
            dapi, tfe3 = tifffile.imread(os.path.join(HERE, "raw", name + ".tif")).astype(float)
            z = np.load(os.path.join(MD, name + "_labels.npz"))
            nuc, ring, terr = z["nucleus"], z["ring"], z["territory"]
            tifffile.imwrite(os.path.join(MD, name + "_labels.tif"), np.stack([nuc, ring, terr]),
                             imagej=True, metadata={"axes": "CYX"})
            t = np.clip((tfe3 - z["bg"]) / np.percentile(tfe3, 99.7), 0, 1)
            d = np.clip(dapi / np.percentile(dapi, 99.7), 0, 1)

            merge = np.dstack([t * 0.9, t, np.clip(t * 0.9 + d * 0.8, 0, 1)])
            over = np.dstack([t] * 3)
            outline(over, terr, TERR_C, 1)
            outline(over, ring, RING_C, 1)
            outline(over, nuc, NUC_C, 2)
            filled = color.label2rgb(terr, bg_label=0, alpha=1.0, colors=plt.cm.tab20.colors[1::2])
            filled[nuc > 0] = filled[nuc > 0] * 0.45
            filled[ring > 0] = filled[ring > 0] * 0.45 + np.array(RING_C) * 0.55

            fig, ax = plt.subplots(1, 3, figsize=(18, 6.4))
            for a, im, title in zip(ax, (merge, over, filled),
                                    ("DAPI (blue) + TFE3 (white)",
                                     "nucleus (yellow) / 0.5-3 um ring (cyan) / cell (magenta)",
                                     "masks: cell territory, nucleus (dark), ring (cyan)")):
                a.imshow(im); a.set_axis_off(); a.set_title(title, fontsize=10)
            ax[0].plot([1024 - 60 - 10 / 0.0901, 1024 - 60], [990, 990], color="w", lw=4)
            ax[0].text(1024 - 60 - 5 / 0.0901, 970, "10 um", color="w", ha="center", fontsize=9)
            for _, r in cells[cells.image == name].iterrows():
                ok = r["include"]
                txt = f"{r['nucleus_id']}\n{r['nc_ring']:.2f}" if ok else f"{r['nucleus_id']}\nexcl."
                for a in ax[1:]:
                    a.text(r["cx"], r["cy"], txt, color="white" if ok else "red", fontsize=10,
                           ha="center", va="center", weight="bold")
            ex = cells[(cells.image == name) & ~cells.include]
            note = "; ".join(f"#{r.nucleus_id}: {r.flags}" for r in ex.itertuples())
            fig.suptitle(f"{LBL[cond]}  {rep}   (labels = cell ID / ring N:C)" + (f"\nexcluded {note}" if note else ""),
                         fontsize=12)
            plt.tight_layout()
            fig.savefig(os.path.join(MD, name + "_masks.png"), dpi=90)
            pdf.savefig(fig, dpi=110)
            plt.close(fig)
            print("drew", name)
