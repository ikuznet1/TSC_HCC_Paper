"""Stage 1: Cellpose segmentation of TFE3-GFP confocal images.

Only the GFP channel (C=1) was exported from FinalTSCImages.lif, so nuclei are found
from the GFP signal itself:
  - whole cells : Cellpose cyto3 on GFP, 4x downsampled (0.235 um/px)
  - nuclei      : Cellpose nuclei model on GFP, 2x downsampled (0.118 um/px), smoothed +
                  CLAHE, run in two polarities and pooled for stage 2:
                    'dark'   = inverted GFP inside cells (nucleus dimmer than cytoplasm)
                    'bright' = GFP as is             (nucleus brighter than cytoplasm)
If a matching DAPI export ('... - C=0.tif') is present next to the GFP file, nuclei are
segmented from DAPI instead (polarity 'dapi') - preferred, as it is GFP-independent.

Outputs cache/<image>.npz, consumed by 02_quantify.py.
"""
import glob, os, sys
import numpy as np, tifffile
from scipy import ndimage as ndi
from skimage import filters, exposure
from skimage.transform import downscale_local_mean, resize
from cellpose import models

PANEL_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IMG_DIR = os.environ.get("RAW_IMG_DIR", os.path.join(PANEL_ROOT, "raw"))
OUT_DIR = PANEL_ROOT
CACHE = os.path.join(OUT_DIR, "cache")
DS_CELL, DS_NUC = 4, 2
CELL_DIAM = 150             # px at DS_CELL (~35 um)
NUC_DIAM = 120              # px at DS_NUC  (~14 um)

os.makedirs(CACHE, exist_ok=True)


def image_list():
    fs = sorted(glob.glob(os.path.join(IMG_DIR, "FinalTSCImages.lif - DA256_AB*_* - C=1.tif")))
    return [f for f in fs if "AB199" in f or "AB351" in f]


def smooth(a, ds, sigma):
    s = downscale_local_mean(a.astype(np.float32), (ds, ds))
    s = ndi.median_filter(s, 3)                     # kill hot pixels
    return filters.gaussian(s, sigma, preserve_range=True).astype(np.float32)


def pnorm(x, ref, lo=1, hi=99.7):
    p1, p2 = np.percentile(ref, [lo, hi])
    return np.clip((x - p1) / (p2 - p1), 0, 1).astype(np.float32)


def main(files):
    cyto = models.CellposeModel(gpu=False, model_type="cyto3")
    nuc = models.CellposeModel(gpu=False, model_type="nuclei")
    for f in files:
        name = os.path.basename(f).split(" - ")[1]
        out = os.path.join(CACHE, name + ".npz")
        if os.path.exists(out):
            print("cached", name); continue
        a = tifffile.imread(f)

        s4 = smooth(a, DS_CELL, 1)
        cells, _, _ = cyto.eval(pnorm(s4, s4), diameter=CELL_DIAM, channels=[0, 0],
                                flow_threshold=0.4, cellprob_threshold=-1)

        s2 = smooth(a, DS_NUC, 3)
        # search for nuclei inside cyto3 cells AND any other GFP-positive area (cyto3 misses cells)
        gfp_fg = ndi.binary_fill_holes(s4 > filters.threshold_otsu(s4)) | (cells > 0)
        fg2 = resize(gfp_fg, s2.shape, order=0, preserve_range=True, anti_aliasing=False) > 0
        cl = exposure.equalize_adapthist(pnorm(s2, s2[fg2]), kernel_size=200, clip_limit=0.01)
        cl = np.where(fg2, cl, 0).astype(np.float32)
        res = dict(cells=cells.astype(np.int32), clahe=(cl * 255).astype(np.uint8))

        dapi_f = f.replace(" - C=1.tif", " - C=0.tif")
        if os.path.exists(dapi_f):
            d2 = smooth(tifffile.imread(dapi_f), DS_NUC, 1)
            m, fl, _ = nuc.eval(pnorm(d2, d2), diameter=NUC_DIAM, channels=[0, 0],
                                flow_threshold=0.4, cellprob_threshold=-1)
            res.update(nuc_dapi=m.astype(np.int32), prob_dapi=fl[2].astype(np.float16))
        else:
            for pol, im in [("dark", np.where(fg2, 1 - cl, 0).astype(np.float32)), ("bright", cl)]:
                m, fl, _ = nuc.eval(im, diameter=NUC_DIAM, channels=[0, 0],
                                    flow_threshold=0.4, cellprob_threshold=-1)
                res.update({f"nuc_{pol}": m.astype(np.int32), f"prob_{pol}": fl[2].astype(np.float16)})
        np.savez_compressed(out, **res)
        print(name, "cells", cells.max(),
              {k: int(v.max()) for k, v in res.items() if k.startswith("nuc_")}, flush=True)


if __name__ == "__main__":
    main(sys.argv[1:] if len(sys.argv) > 1 else image_list())
