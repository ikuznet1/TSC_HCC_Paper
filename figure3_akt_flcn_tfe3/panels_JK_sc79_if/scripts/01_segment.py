"""Segment nuclei (Cellpose 'nuclei' on DAPI) and cells (Cellpose 'cyto3' on TFE3 + DAPI).

Runs at half resolution (0.18 um/px); label images are cached to cache/<image>.npz and
upsampled in 02_quantify.py.  Delete cache/ to re-segment.
"""
import glob, os, sys
import numpy as np, tifffile
from cellpose import models

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = os.path.join(HERE, "cache")
os.makedirs(CACHE, exist_ok=True)
NUC_DIAM, CELL_DIAM = 75, 220          # px at half resolution

files = sorted(glob.glob(os.path.join(HERE, "raw", "*.tif")))
if len(sys.argv) > 1:
    files = [f for f in files if any(k in f for k in sys.argv[1:])]

nuc_model = models.Cellpose(gpu=False, model_type="nuclei")
cyto_model = models.Cellpose(gpu=False, model_type="cyto3")

for f in files:
    name = os.path.basename(f)[:-4]
    out = os.path.join(CACHE, name + ".npz")
    if os.path.exists(out):
        continue
    dapi, tfe3 = tifffile.imread(f).astype(np.float32)
    d2 = dapi.reshape(512, 2, 512, 2).mean((1, 3))
    t2 = tfe3.reshape(512, 2, 512, 2).mean((1, 3))
    nuc, _, _, _ = nuc_model.eval(d2, diameter=NUC_DIAM, channels=[0, 0])
    cell, flows, _, _ = cyto_model.eval(np.stack([t2, d2]), channel_axis=0, diameter=CELL_DIAM,
                                         channels=[1, 2])
    np.savez_compressed(out, nuc=nuc.astype(np.int32), cell=cell.astype(np.int32),
                        cellprob=flows[2].astype(np.float32))
    print(name, "nuclei", nuc.max(), "cells", cell.max(), flush=True)
