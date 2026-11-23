"""Per-cell TFE3 nuclear:cytoplasmic ratio from raw 12-bit .lif planes + cached Cellpose masks.

  nucleus   = Cellpose 'nuclei' mask on DAPI, eroded NUC_ERODE_UM (avoids the blurred rim)
  territory = this nucleus' share of its Cellpose cell (watershed from the nuclei inside the
              cell, so binucleate / merged cells are split)
  ring      = RING_IN_UM..RING_OUT_UM shell outside the nucleus, inside the territory and
              outside every (dilated) nucleus  -> primary N:C denominator
  wholecyto = territory minus the nucleus dilated RING_IN_UM -> sensitivity readout
  N:C       = (mean nucleus - bg) / (mean cytoplasm - bg); bg = median of cell-free pixels
  Intensities are rescaled to 6.38 % 488-nm power (DA495 vehicle and DA291 were 5.92 %).
"""
import glob, os, re, json
import numpy as np, pandas as pd, tifffile
from scipy import ndimage as ndi
from skimage import measure, segmentation, morphology, filters
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PX = 0.0901                                   # um / px
NUC_ERODE_UM = 0.5
RING_IN_UM, RING_OUT_UM = 0.5, 3.0
MIN_RING_FRAC = 0.5      # fraction of the full shell that must lie in the territory
MIN_RING_PX = int(10 / PX**2)                 # 10 um^2
REF_LASER = 6.38
LASER = {r["cond"]: r["laser488"] for r in json.load(open(os.path.join(HERE, "raw_meta.json")))}
LBL = {"DA495": "NTC", "DA495_SC79": "NTC + SC79", "DA312": "TSC-KO",
       "DA312_SC79": "TSC-KO + SC79", "DA291": "FLCN-KO"}

disk = lambda um: morphology.disk(max(1, int(round(um / PX))))
up = lambda lab: np.repeat(np.repeat(lab, 2, 0), 2, 1)
half = lambda a: a.reshape(512, 2, 512, 2).mean((1, 3))
PX2 = 2 * PX                                  # um / px of the cached half-res masks


def rescue_nuclei(nuc, d2):
    """Cellpose 'nuclei' misses some obvious in-focus nuclei (DA495_rep3): add Otsu DAPI blobs
    that do not overlap an existing nucleus."""
    sm = filters.gaussian(d2, 2, preserve_range=True)
    blobs = measure.label(ndi.binary_fill_holes(sm > filters.threshold_otsu(sm)))
    nxt, added = nuc.max() + 1, []
    for r in measure.regionprops(blobs):
        m = blobs == r.label
        if r.area * PX2**2 < 50 or (nuc[m] > 0).mean() > 0.2:
            continue
        nuc[m & (nuc == 0)] = nxt
        added.append(nxt); nxt += 1
    return nuc, added


def tfe3_foreground(t2):
    sm = filters.gaussian(t2, 1.0 / PX2, preserve_range=True)
    lg = np.log1p(sm)
    return sm > np.expm1(filters.threshold_otsu(lg))


def rescue_cells(cell, nuc, fg):
    """Nuclei with no Cellpose cell get the TFE3-foreground region around them that no
    Cellpose cell claims (split among such nuclei by nearest-nucleus watershed)."""
    orphans = [n for n in np.unique(nuc)[1:] if not (cell[nuc == n] > 0).any()]
    if not orphans:
        return cell, []
    free = (fg | (nuc > 0)) & (cell == 0)
    markers = np.where(np.isin(nuc, orphans), nuc, 0)
    dist = ndi.distance_transform_edt(markers == 0)
    ws = segmentation.watershed(dist, markers, mask=free)
    nxt, added = cell.max() + 1, []
    for n in orphans:
        cell[ws == n] = nxt
        added.append(nxt); nxt += 1
    return cell, added


def territories(nuc, cell):
    """Split every Cellpose cell among the nuclei it contains (nearest-nucleus watershed)."""
    terr = np.zeros_like(nuc)
    host = {}
    for n in np.unique(nuc)[1:]:
        ov = cell[nuc == n]
        ov = ov[ov > 0]
        host[n] = np.bincount(ov).argmax() if ov.size else 0
    for c in np.unique(cell)[1:]:
        ns = [n for n, h in host.items() if h == c]
        if not ns:
            continue
        cm = cell == c
        markers = np.where(np.isin(nuc, ns), nuc, 0)
        dist = ndi.distance_transform_edt(markers == 0)
        terr[cm] = segmentation.watershed(dist, markers, mask=cm)[cm]
    # nuclei with no host cell: territory = nucleus + 3 um, unconstrained (flagged later)
    return terr, host


rows, imgrows = [], []
for f in sorted(glob.glob(os.path.join(HERE, "raw", "*.tif"))):
    name = os.path.basename(f)[:-4]
    cond, rep = re.match(r"(.+)_(rep\d)$", name).groups()
    dapi, tfe3 = tifffile.imread(f).astype(np.float64)
    scale = REF_LASER / LASER[cond]
    tfe3 *= scale
    z = np.load(os.path.join(HERE, "cache", name + ".npz"))
    nuc2, cell2 = z["nuc"].copy(), z["cell"].copy()
    nuc2, nuc_added = rescue_nuclei(nuc2, half(dapi))
    fg2 = tfe3_foreground(half(tfe3))
    cell2, cell_added = rescue_cells(cell2, nuc2, fg2)
    nuc, cell, tfe3_fg = up(nuc2), up(cell2), up(fg2.astype(np.uint8)).astype(bool)
    terr, host = territories(nuc, cell)

    fg = ndi.binary_dilation(tfe3_fg | (cell > 0) | (nuc > 0), disk(2.0))
    bg_px = tfe3[~fg]
    bg = float(np.median(bg_px)) if bg_px.size > 5000 else float(np.percentile(tfe3, 1))
    allnuc_dil = ndi.binary_dilation(nuc > 0, disk(RING_IN_UM))
    H, W = nuc.shape
    nuc_areas = {n: (nuc == n).sum() for n in np.unique(nuc)[1:]}
    med_area = np.median(list(nuc_areas.values()))
    dapi_means = {n: dapi[nuc == n].mean() for n in nuc_areas}
    med_dapi = np.median(list(dapi_means.values()))

    ring_map = np.zeros_like(nuc)
    for n in nuc_areas:
        m = nuc == n
        core = ndi.binary_erosion(m, disk(NUC_ERODE_UM))
        inner = ndi.binary_dilation(m, disk(RING_IN_UM))
        shell = ndi.binary_dilation(m, disk(RING_OUT_UM)) & ~inner
        t = terr == n
        ring = shell & t & ~allnuc_dil
        whole = t & ~allnuc_dil
        rp = measure.regionprops(m.astype(np.uint8))[0]
        ys, xs = np.nonzero(m)
        flags = []
        if ys.min() == 0 or xs.min() == 0 or ys.max() == H - 1 or xs.max() == W - 1:
            flags.append("nucleus on border")
        if host[n] == 0:
            flags.append("no cell")
        if shell.sum() and ring.sum() / shell.sum() < MIN_RING_FRAC:
            flags.append("ring <50% in cell")
        if ring.sum() < MIN_RING_PX:
            flags.append("ring too small")
        if nuc_areas[n] < 0.4 * med_area or dapi_means[n] > 2.0 * med_dapi:
            flags.append("condensed/small nucleus")
        tb = terr == n
        cell_border = bool(tb[0].any() or tb[-1].any() or tb[:, 0].any() or tb[:, -1].any())
        nuc_i = tfe3[core].mean() - bg
        ring_i = tfe3[ring].mean() - bg if ring.sum() else np.nan
        whole_i = tfe3[whole].mean() - bg if whole.sum() else np.nan
        ring_map[ring] = n
        rows.append(dict(
            image=name, cond=cond, group=LBL[cond], rep=rep, nucleus_id=int(n),
            cy=int(rp.centroid[0]), cx=int(rp.centroid[1]),
            nuc_source="otsu rescue" if n in nuc_added else "cellpose",
            cell_source="TFE3-foreground rescue" if host[n] in cell_added else "cellpose",
            nuc_area_um2=nuc_areas[n] * PX**2, cell_area_um2=tb.sum() * PX**2,
            nuc_dapi=dapi_means[n], bg=bg, laser_scale=scale,
            nuc_tfe3=nuc_i, ring_tfe3=ring_i, wholecyto_tfe3=whole_i,
            # total-level readouts: mean over the whole territory (nucleus + cytoplasm)
            cell_tfe3=tfe3[tb].mean() - bg, cell_tfe3_sum=(tfe3[tb] - bg).sum(),
            nc_ring=nuc_i / ring_i if ring_i > 0 else np.nan,
            nc_whole=nuc_i / whole_i if whole_i > 0 else np.nan,
            # fraction of the cell's TFE3 signal (this optical section) inside the nucleus
            nuc_fraction=(nuc_i * m.sum()) / (nuc_i * m.sum() + whole_i * whole.sum())
            if whole_i == whole_i else np.nan,
            ring_frac_in_cell=ring.sum() / max(shell.sum(), 1),
            cell_on_border=cell_border, flags="; ".join(flags), include=not flags))
    imgrows.append(dict(image=name, cond=cond, bg=bg, bg_px=int(bg_px.size), n_nuclei=len(nuc_areas),
                        nuclei_rescued=len(nuc_added), cells_rescued=len(cell_added)))
    os.makedirs(os.path.join(HERE, "masks"), exist_ok=True)
    np.savez_compressed(os.path.join(HERE, "masks", name + "_labels.npz"),
                        nucleus=nuc.astype(np.uint16), ring=ring_map.astype(np.uint16),
                        territory=terr.astype(np.uint16), bg=bg)

    # QC overlay
    disp = np.clip(tfe3 / np.percentile(tfe3[fg], 99.5), 0, 1)
    rgb = np.dstack([disp] * 3)
    for lab, col, it in ((terr, [0.1, 0.8, 0.1], 1), (ring_map, [0.0, 0.8, 1.0], 1), (nuc, [1.0, 0.9, 0.0], 2)):
        b = segmentation.find_boundaries(lab, mode="inner")
        rgb[ndi.binary_dilation(b, iterations=it)] = col
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(rgb); ax.set_axis_off()
    for r in [r for r in rows if r["image"] == name]:
        ok = r["include"]
        ax.text(r["cx"], r["cy"], f"{r['nucleus_id']}\n{r['nc_ring']:.2f}" if ok else f"{r['nucleus_id']}\nX",
                color="white" if ok else "red", fontsize=11, ha="center", va="center", weight="bold")
    ax.set_title(f"{LBL[cond]} {rep}  yellow=nucleus cyan=ring green=territory  (ID / ring N:C; X=excluded)", fontsize=9)
    plt.tight_layout(); plt.savefig(os.path.join(HERE, "qc", f"{name}_qc.png"), dpi=80); plt.close()

df = pd.DataFrame(rows)
df.to_csv(os.path.join(HERE, "cells_all.csv"), index=False)
pd.DataFrame(imgrows).to_csv(os.path.join(HERE, "images.csv"), index=False)
print(pd.DataFrame(imgrows).to_string())
print(df[["image", "nucleus_id", "nuc_source", "cell_source", "nuc_area_um2", "cell_area_um2", "nuc_tfe3", "ring_tfe3", "nc_ring", "nc_whole", "flags"]].round(2).to_string())
