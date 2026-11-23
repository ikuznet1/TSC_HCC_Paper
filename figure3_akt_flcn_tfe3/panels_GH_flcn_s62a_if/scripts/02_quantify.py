"""Stage 2: pick one nucleus per cell, measure nuclear vs cytoplasmic TFE3-GFP, write
masks / QC overlays / xlsx. Plot + stats are made by 03_plot.py (run at the end).

Nucleus selection (GFP-only mode): candidates from the 'dark' and 'bright' Cellpose runs
are pooled; a candidate must look like a nucleus (size, convexity, aspect ratio), sit
inside one cell and be surrounded by that cell's cytoplasm, not touch the image border and
not be a gap between cells. Within each cell the candidate with the highest Cellpose
cell-probability wins; overlapping lower-scoring candidates are discarded.

Measurement (full resolution, 0.0588 um/px):
  nucleus   = selected nucleus eroded by NUC_ERODE_UM (avoids the blurred rim)
  cytoplasm = perinuclear ring RING_IN_UM..RING_OUT_UM outside the nucleus, clipped to the
              cell's own mask and to its Voronoi territory (no pixels from neighbours)
  ratio     = (mean nucleus - bg) / (mean ring - bg); bg = median of cell-free pixels
"""
import glob, os, re
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd, tifffile, roifile
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, segmentation
from skimage.transform import resize, downscale_local_mean
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

PANEL_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IMG_DIR = os.environ.get("RAW_IMG_DIR", os.path.join(PANEL_ROOT, "raw"))
OUT_DIR = PANEL_ROOT
CACHE, MASKS, QC = (os.path.join(OUT_DIR, d) for d in ("cache", "masks", "qc"))
XLSX = os.path.join(OUT_DIR, "TFE3GFP_NucCyto_FLCN_WT_vs_S62A_auto.xlsx")
for d in (MASKS, QC):
    os.makedirs(d, exist_ok=True)

PX = 1 / 17.003131            # um per full-res pixel (from TIFF resolution tag)
DS_CELL, DS_NUC = 4, 2
SAT = 4095                    # 12-bit detector max

# candidate filters
AREA_UM2 = (40, 600)
MIN_SOLIDITY = 0.90
MAX_AXIS_RATIO = 3.0
MIN_FRAC_IN_CELL = 0.85
MIN_RING_IN_CELL = 0.50       # fraction of a 1.5 um shell around the candidate lying in its cell
MAX_GAP_FRAC = 0.20           # fraction of candidate pixels at ~background level
MIN_PROB = 0.5                # mean Cellpose cellprob inside candidate
MIN_PROB_BRIGHT = 3.0         # stricter cutoff for 'bright' (nuclear-TFE3) calls
PLAUSIBLE_DARK_PROB = 1.0     # a dark candidate this confident vetoes nearby bright calls
VETO_UM = 3.0                 # ...when > VETO_FRAC of the bright call lies within this distance
VETO_FRAC = 0.25
HOLE_DEPTH = 0.35             # classical detector: >= 35% darker than surrounding cytoplasm
HOLE_MAX_UM = 20             # largest dark hole the greyscale closing fills
HOLE_MIN_UM2, HOLE_MIN_SOLIDITY = 80, 0.92   # smaller holes are usually a nucleus core or a vacuole
# measurement
NUC_ERODE_UM = 0.5
RING_IN_UM, RING_OUT_UM = 0.5, 3.0
MIN_RING_UM2 = 10
MIN_CELL_UM2 = 150          # smallest GFP-foreground fragment treated as a cell
MAX_SAT_FRAC = 0.005

REQUESTED = {  # image-name regex -> (series, construct, FLCN allele)
    r"^DA256_AB199_\d+$": ("AB199", "AB199", "FLCN WT"),
    r"^DA256_AB199_alt_\d+$": ("AB199_alt", "AB199", "FLCN WT"),
    r"^DA256_AB351_alt_\d+$": ("AB351_alt", "AB351", "FLCN S62A"),
}
OTHER = {  # plain S62A series: same stain/settings as AB199_1-3 -> used for the matched comparison
    r"^DA256_AB351_\d+$": ("AB351", "AB351", "FLCN S62A"),
}
# not measured: the _TFE3_ series is a different antibody (Alexa 647, 653 nm line), not the GFP readout
SKIP = r"^DA256_AB(199|351)_TFE3_\d+$"


def classify(name):
    if re.match(SKIP, name):
        return None
    for table, req in ((REQUESTED, True), (OTHER, False)):
        for pat, v in table.items():
            if re.match(pat, name):
                return (*v, req)
    return None


def up(lab, shape):
    return resize(lab, shape, order=0, preserve_range=True, anti_aliasing=False).astype(np.int32)


def augment_cells(cells, img):
    """cyto3 sometimes misses a cell outright. GFP-positive pixels not claimed by any cyto3 cell
    become extra 'cells' (connected components), so nuclei inside them still get a host."""
    s = filters.gaussian(ndi.median_filter(downscale_local_mean(img, (DS_CELL, DS_CELL)), 3), 1,
                         preserve_range=True)          # same foreground as 01_segment.py
    fg = ndi.binary_fill_holes(s > filters.threshold_otsu(s))
    left = ndi.binary_opening(fg & (cells == 0), iterations=3)
    extra, n = ndi.label(left)
    sizes = ndi.sum(left, extra, range(1, n + 1)) * (PX * DS_CELL) ** 2
    extra[np.isin(extra, np.nonzero(sizes < MIN_CELL_UM2)[0] + 1)] = 0
    out = cells.copy()
    out[extra > 0] = extra[extra > 0] + cells.max()
    return out, int(cells.max())


def hole_candidates(r2, cells2, bg, cell_level):
    """Classical dark-nucleus detector (Cellpose misses some obvious ones): regions at least
    HOLE_DEPTH darker than the surrounding cytoplasm, found by greyscale closing."""
    px2 = PX * DS_NUC
    s = filters.gaussian(ndi.median_filter(r2, 3), 2, preserve_range=True)
    closed = ndi.grey_closing(s, size=int(HOLE_MAX_UM / px2))
    depth = 1 - (s - bg) / np.maximum(closed - bg, 1)
    hole = (depth > HOLE_DEPTH) & (cells2 > 0) & (closed - bg > 0.3 * (cell_level - bg))
    hole = ndi.binary_fill_holes(ndi.binary_opening(hole, morphology.disk(int(1.5 / px2))))
    return measure.label(hole).astype(np.int32)


def candidate_table(cache, r2, bg, cells2, shape2):
    """Score every nucleus candidate on the DS_NUC grid."""
    px2 = PX * DS_NUC
    shell = morphology.disk(int(round(1.5 / px2)))
    cell_level = np.median(r2[cells2 > 0]) if (cells2 > 0).any() else bg
    gap_thr = bg + 0.10 * (cell_level - bg)
    rows, labs = [], {}
    sources = {k[4:]: (cache[k], cache["prob_" + k[4:]].astype(np.float32))
               for k in cache.files if k.startswith("nuc_")}
    if "dapi" not in sources:
        sources["hole"] = (hole_candidates(r2, cells2, bg, cell_level), np.full(shape2, np.nan, np.float32))
    for pol, (lab, prob) in sources.items():
        labs[pol] = lab
        for r in measure.regionprops(lab):
            y0, x0, y1, x1 = r.bbox
            pad = shell.shape[0]
            Y0, X0 = max(0, y0 - pad), max(0, x0 - pad)
            Y1, X1 = min(shape2[0], y1 + pad), min(shape2[1], x1 + pad)
            m = lab[Y0:Y1, X0:X1] == r.label
            c = cells2[Y0:Y1, X0:X1]
            ids, cnt = np.unique(c[m], return_counts=True)
            host = int(ids[np.argmax(cnt)]); frac_in = cnt.max() / m.sum()
            ring = ndi.binary_dilation(m, shell) & ~m
            ring_in = (c[ring] == host).mean() if host else 0.0
            rr = r2[Y0:Y1, X0:X1]
            ring_c = ring & (c == host)
            nuc_i = rr[m].mean() - bg
            ring_i = rr[ring_c].mean() - bg if ring_c.sum() > 20 else np.nan
            border = y0 <= 1 or x0 <= 1 or y1 >= shape2[0] - 1 or x1 >= shape2[1] - 1
            rows.append(dict(pol=pol, lab=r.label, host=host, area_um2=r.area * px2 ** 2,
                             Centroid_x_px=r.centroid[1] * DS_NUC, Centroid_y_px=r.centroid[0] * DS_NUC,
                             solidity=r.solidity,
                             axis_ratio=r.major_axis_length / max(r.minor_axis_length, 1e-6),
                             frac_in=frac_in, ring_in=ring_in, border=border,
                             gap_frac=(rr[m] < gap_thr).mean(), prob=prob[r.coords[:, 0], r.coords[:, 1]].mean(),
                             contrast=np.log2(max(nuc_i, 1) / max(ring_i, 1)) if ring_i == ring_i else np.nan))
    df = pd.DataFrame(rows)
    if df.empty:
        return df, labs
    why = []
    for _, c in df.iterrows():
        w = []
        if not AREA_UM2[0] <= c.area_um2 <= AREA_UM2[1]: w.append("size")
        if c.solidity < MIN_SOLIDITY: w.append("not convex")
        if c.axis_ratio > MAX_AXIS_RATIO: w.append("elongated")
        if c.host == 0 or c.frac_in < MIN_FRAC_IN_CELL: w.append("outside cell")
        if c.ring_in < MIN_RING_IN_CELL: w.append("not enclosed by cytoplasm")
        if c.border: w.append("touches border")
        if c.gap_frac > MAX_GAP_FRAC: w.append("gap between cells")
        if c.prob < MIN_PROB: w.append("low Cellpose prob")
        if c.pol == "hole" and (c.area_um2 < HOLE_MIN_UM2 or c.solidity < HOLE_MIN_SOLIDITY):
            w.append("small/irregular hole")
        why.append("; ".join(w))
    df["reject"] = why
    # 'bright' calls are often bright cytoplasm lobes wrapped around a dark nucleus: demand more
    # confidence, and veto a bright call if > VETO_FRAC of it lies within VETO_UM of a plausible
    # dark nucleus (a neighbouring cell's nucleus only touches that shell)
    if "bright" in labs:
        dark_union = np.zeros(shape2, bool)
        for pol in ("dark", "hole"):
            if pol not in labs:
                continue
            d = df[df.pol == pol]
            plaus = d[((d.prob >= PLAUSIBLE_DARK_PROB) | d.prob.isna()) & (d.gap_frac <= MAX_GAP_FRAC)
                      & (d.host > 0) & d.area_um2.between(*AREA_UM2) & (d.solidity >= MIN_SOLIDITY)].lab
            dark_union |= np.isin(labs[pol], plaus.values)
        near_dark = ndi.distance_transform_edt(~dark_union) * px2 <= VETO_UM
        for i in df.index[df.pol == "bright"]:
            w = [df.at[i, "reject"]] if df.at[i, "reject"] else []
            m = labs["bright"] == df.at[i, "lab"]
            if df.at[i, "prob"] < MIN_PROB_BRIGHT: w.append("bright call below prob cutoff")
            if (near_dark[m] & ~dark_union[m]).mean() > VETO_FRAC: w.append("wraps a dark nucleus")
            df.at[i, "reject"] = "; ".join(w)
    return df, labs


def select(df, labs, shape2):
    """Greedy, highest Cellpose prob first ('hole' calls last), no overlaps. Several nuclei may
    share a cyto3 cell, since cyto3 sometimes merges neighbours."""
    sel = np.zeros(shape2, np.int32)
    chosen = []
    ok = df[df.reject == ""].sort_values("prob", ascending=False, na_position="last")
    for _, c in ok.iterrows():
        m = labs[c.pol] == c.lab
        if (sel[m] > 0).mean() > 0.10:
            continue
        nid = len(chosen) + 1
        sel[m & (sel == 0)] = nid
        chosen.append(dict(c, cell_id=nid))
    return sel, pd.DataFrame(chosen)


def write_rois(path, nuc_full, cell_full, ids):
    rois = []
    for cid in ids:
        for kind, lab in (("nucleus", nuc_full), ("cell", cell_full)):
            m = lab == cid
            if not m.any():
                continue
            cs = measure.find_contours(np.pad(m, 1).astype(np.uint8), 0.5)
            cnt = max(cs, key=len)[::4] - 1           # (row, col), subsampled
            r = roifile.ImagejRoi.frompoints(np.fliplr(cnt).astype(np.float32))
            r.roitype = roifile.ROI_TYPE.POLYGON
            r.name = f"c{cid:03d}_{kind}"
            rois.append(r)
    if os.path.exists(path):
        os.remove(path)
    roifile.roiwrite(path, rois)


def qc_png(path, name, img_full, nuc_full, ring_full, cell_full, cells_tab, rejected_hosts):
    k = 2
    im = downscale_local_mean(img_full.astype(np.float32), (k, k))
    p1, p2 = np.percentile(im, [1, 99.7])
    im = np.clip((im - p1) / (p2 - p1), 0, 1)
    sl = (slice(None, None, k), slice(None, None, k))
    nb, rb, cb = (segmentation.find_boundaries(x[sl], mode="inner") for x in (nuc_full, ring_full, cell_full))
    rgb = np.dstack([im] * 3)
    rgb[ndi.binary_dilation(cb)] = [0.1, 0.8, 0.1]
    rgb[ndi.binary_dilation(rb)] = [0.0, 0.8, 1.0]
    rgb[ndi.binary_dilation(nb, iterations=2)] = [1.0, 0.9, 0.0]
    fig = plt.figure(figsize=(im.shape[1] / 100, im.shape[0] / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(rgb); ax.axis("off")
    for _, c in cells_tab.iterrows():
        col = "red" if not c.Include else ("orange" if c.Review else "white")
        ax.text(c.Centroid_x_px / k, c.Centroid_y_px / k,
                f"{c.Cell_ID}\n{c.Ratio:.2f}" + ("" if c.Include else f"\nX {c.QC_flag}"),
                color=col, fontsize=11, ha="center", va="center", weight="bold")
    for hx, hy in rejected_hosts:
        ax.text(hx / k, hy / k, "?", color="magenta", fontsize=16, ha="center", va="center", weight="bold")
    ax.text(10, 30, f"{name}  yellow=nucleus  cyan=cyto ring  green=cell  number=ID / N:C ratio  "
                    f"orange=review  magenta ?=cell with no accepted nucleus", color="white", fontsize=13,
            bbox=dict(facecolor="black", alpha=0.6))
    fig.savefig(path); plt.close(fig)


def process(f):
    name = os.path.basename(f).split(" - ")[1]
    meta = classify(name)
    if meta is None:
        return None, None
    series, construct, allele, requested = meta
    cache = np.load(os.path.join(CACHE, name + ".npz"))
    img = tifffile.imread(f).astype(np.float32)
    H, W = img.shape
    cells4, n_cyto3 = augment_cells(cache["cells"], img)
    cells_full = up(cells4, (H, W))
    fg_far = ndi.binary_dilation(cells_full[::4, ::4] > 0, iterations=12)
    bg = float(np.median(img[::4, ::4][~fg_far]))

    r2 = downscale_local_mean(img, (DS_NUC, DS_NUC))
    shape2 = r2.shape
    cells2 = up(cells4, shape2)
    cand, labs = candidate_table(cache, r2, bg, cells2, shape2)
    sel2, chosen = select(cand, labs, shape2)
    cand.insert(0, "Image", name)

    # full-resolution regions
    nuc_full = up(sel2, (H, W))
    host_of = {int(c.cell_id): int(c.host) for _, c in chosen.iterrows()}
    # each nucleus owns the part of its host cell that is closer to it than to any other nucleus
    lut = np.zeros(nuc_full.max() + 1, np.int32)
    for cid, h in host_of.items():
        lut[cid] = h
    vor = segmentation.expand_labels(nuc_full, distance=max(H, W))
    cell_full = np.where((lut[vor] == cells_full) & (cells_full > 0), vor, 0)
    erode_px = NUC_ERODE_UM / PX
    inner = nuc_full * (ndi.distance_transform_edt(
        (nuc_full > 0) & ~segmentation.find_boundaries(nuc_full, mode="inner")) > erode_px)
    terr = segmentation.expand_labels(nuc_full, RING_OUT_UM / PX)
    near = segmentation.expand_labels(nuc_full, RING_IN_UM / PX) > 0
    ring = np.where((terr > 0) & ~near & (terr == cell_full), terr, 0)

    rows = []
    idx = np.arange(1, sel2.max() + 1)
    for cid in idx:
        n_m, r_m = inner == cid, ring == cid
        cy_m = (cell_full == cid) & ~near
        c = chosen[chosen.cell_id == cid].iloc[0]
        nv, rv, cv = img[n_m], img[r_m], img[cy_m]
        yy, xx = np.nonzero(nuc_full == cid)
        row = dict(Image=name, Series=series, Construct=construct, FLCN=allele, Requested=requested,
                   Cell_ID=int(cid), Detected_as=c.pol, Cellpose_prob=c.prob,
                   Cell_source="cyto3" if c.host <= n_cyto3 else "GFP foreground", Host_cell=int(c.host),
                   Nuc_area_um2=(nuc_full == cid).sum() * PX ** 2, Nuc_solidity=c.solidity,
                   Centroid_x_px=xx.mean(), Centroid_y_px=yy.mean(),
                   Background=bg, Nuc_mean=nv.mean() if nv.size else np.nan,
                   Cyto_ring_mean=rv.mean() if rv.size else np.nan,
                   Cyto_whole_mean=cv.mean() if cv.size else np.nan,
                   Nuc_median=np.median(nv) if nv.size else np.nan,
                   Cyto_ring_median=np.median(rv) if rv.size else np.nan,
                   Ring_area_um2=r_m.sum() * PX ** 2,
                   Sat_frac=max((nv >= SAT).mean() if nv.size else 0, (rv >= SAT).mean() if rv.size else 0))
        rows.append(row)
    cells_tab = pd.DataFrame(rows)
    rejected_hosts = []
    if not cells_tab.empty:
        t = cells_tab
        t["Nuc_bgsub"] = t.Nuc_mean - bg
        t["Cyto_bgsub"] = t.Cyto_ring_mean - bg
        t["Ratio"] = t.Nuc_bgsub / t.Cyto_bgsub
        t["Ratio_raw"] = t.Nuc_mean / t.Cyto_ring_mean
        t["Ratio_median"] = (t.Nuc_median - bg) / (t.Cyto_ring_median - bg)
        t["Ratio_wholecyto"] = t.Nuc_bgsub / (t.Cyto_whole_mean - bg)
        flag = []
        for _, c in t.iterrows():
            w = []
            if c.Ring_area_um2 < MIN_RING_UM2: w.append("ring too small")
            if c.Sat_frac > MAX_SAT_FRAC: w.append("saturated")
            if not (c.Cyto_bgsub > 0): w.append("cyto at background")
            flag.append("; ".join(w))
        t["QC_flag"] = flag
        t["Include"] = t.QC_flag == ""
        t["Review"] = t.Detected_as.map({"bright": "bright call: check it is a nucleus, not a cytoplasm lobe",
                                         "hole": "classical call: check outline covers the whole nucleus"}).fillna("")
        t["Manual_exclude"] = ""
    # cells (cyto3) left without an accepted nucleus -> shown as '?' for audit
    hosts_used = set(host_of.values())
    for r in measure.regionprops(cells4):
        if r.label <= n_cyto3 and r.label not in hosts_used and r.area * (PX * DS_CELL) ** 2 > MIN_CELL_UM2:
            cy, cx = r.centroid
            rejected_hosts.append((cx * DS_CELL, cy * DS_CELL))

    # masks: 4-page label TIFF (value = Cell_ID) + ImageJ ROI set + QC overlay
    stack = np.stack([nuc_full, inner, ring, cell_full]).astype(np.uint16)
    tifffile.imwrite(os.path.join(MASKS, f"{name}_masks.tif"), stack, imagej=True, compression="zlib",
                     resolution=(1 / PX, 1 / PX),
                     metadata={"axes": "ZYX", "unit": "um",
                               "Labels": ["nucleus", "nucleus_measured", "cyto_ring_measured", "cell"]})
    write_rois(os.path.join(MASKS, f"{name}_RoiSet.zip"), nuc_full, cell_full, idx)
    qc_png(os.path.join(QC, f"{name}_QC.png"), name, img, nuc_full, ring, cell_full,
           cells_tab, rejected_hosts)
    img_row = dict(Image=name, Series=series, Construct=construct, FLCN=allele, Requested=requested,
                   Background=bg, Cells_cyto3=n_cyto3, Cells_GFP_foreground=int(cells4.max()) - n_cyto3,
                   Nuclei_candidates=len(cand), Nuclei_accepted=len(cells_tab),
                   Cells_without_nucleus=len(rejected_hosts),
                   Cells_included=int(cells_tab.Include.sum()) if len(cells_tab) else 0)
    return cells_tab, (img_row, cand)


def apply_exclusions(cells):
    """exclusions.csv (Image, Centroid_x_px, Centroid_y_px, Reason) -> Manual_exclude column.
    Matched by nucleus centroid (within 4 um), so it survives Cell_ID renumbering; '*' = whole image."""
    path = os.path.join(OUT_DIR, "exclusions.csv")
    if not os.path.exists(path):
        return
    for _, e in pd.read_csv(path, dtype=str).iterrows():
        on_img = cells.Image == e.Image
        if e.Centroid_x_px == "*":
            cells.loc[on_img, "Manual_exclude"] = e.Reason
            continue
        d = np.hypot(cells.Centroid_x_px - float(e.Centroid_x_px), cells.Centroid_y_px - float(e.Centroid_y_px))
        d[~on_img] = np.inf
        if d.min() * PX <= 4:
            cells.loc[d.idxmin(), "Manual_exclude"] = e.Reason
        else:
            print("exclusion not matched:", e.Image, e.Centroid_x_px, e.Centroid_y_px)


def main():
    files = sorted(glob.glob(os.path.join(IMG_DIR, "FinalTSCImages.lif - DA256_AB*_* - C=1.tif")))
    per_cell, per_img, cands = [], [], []
    with ProcessPoolExecutor(max_workers=6) as ex:
        results = list(ex.map(process, files))
    for t, extra in results:
        if t is None:
            continue
        per_cell.append(t); per_img.append(extra[0]); cands.append(extra[1])
        print(extra[0]["Image"], "accepted", extra[0]["Nuclei_accepted"],
              "no-nucleus cells", extra[0]["Cells_without_nucleus"], flush=True)
    cells = pd.concat(per_cell, ignore_index=True)
    apply_exclusions(cells)
    imgs = pd.DataFrame(per_img)
    med = cells[cells.Include].groupby("Image").Ratio.agg(["median", "mean"]).rename(
        columns={"median": "Ratio_median_of_cells", "mean": "Ratio_mean_of_cells"})
    imgs = imgs.merge(med, left_on="Image", right_index=True, how="left")
    cand = pd.concat(cands, ignore_index=True)
    params = pd.DataFrame([(k, str(v)) for k, v in globals().items()
                           if k.isupper() and k not in ("REQUESTED", "OTHER", "README")], columns=["Parameter", "Value"])
    readme = pd.DataFrame({"README": README.strip().split("\n")})
    with pd.ExcelWriter(XLSX, engine="openpyxl") as xw:
        readme.to_excel(xw, sheet_name="README", index=False)
        cells.to_excel(xw, sheet_name="PerCell", index=False)
        imgs.to_excel(xw, sheet_name="PerImage", index=False)
        cand.to_excel(xw, sheet_name="NucleusCandidates", index=False)
        params.to_excel(xw, sheet_name="Parameters", index=False)
        for nm, ws in xw.sheets.items():
            ws.freeze_panes = "A2"
            for col in ws.columns:
                w = max(len(str(c.value)) if c.value is not None else 0 for c in col[:200])
                ws.column_dimensions[col[0].column_letter].width = 110 if nm == "README" else min(max(w, 8) + 2, 40)
                for c in col[1:]:
                    if isinstance(c.value, float):
                        c.number_format = "0.000"
    print("wrote", XLSX)


README = """
Automated nuclear:cytoplasmic TFE3-GFP quantification, FLCN WT (AB199) vs FLCN S62A (AB351), DA256 TFE3-GFP cells.
Source: FinalTSCImages.lif exports in ../ ('... - C=1.tif' = GFP channel, 2nd of 2; the DAPI channel was NOT exported).
Requested image sets (Requested=TRUE): DA256_AB199_1-3, DA256_AB199_alt_3-7 (alt_6 = duplicate field of alt_5, excluded), DA256_AB351_alt_1-3.
Also quantified: DA256_AB351_5-9 (Requested=FALSE) - plain S62A series, same stain/settings as AB199_1-3; plotted in the 'matched' figure.\nNOT measured: DA256_AB351_TFE3_1-3 and DA256_AB199_TFE3_1-2 - different antibody (Alexa 647, 653 nm line), not the GFP readout.
Pipeline: 01_segment.py (Cellpose 3.1 cyto3 cells + nuclei model on GFP) -> 02_quantify.py (selection, measurement, masks, this file) -> 03_plot.py (box plot, Stats, Validation). -> 04_cyto_definition.py (cytoplasm-definition sensitivity, radial profile). 02 rewrites this workbook: re-run 03 and 04 after it.
Nuclei come from the GFP image itself, in two polarities: 'dark' (nucleus dimmer than cytoplasm) and 'bright' (nucleus brighter; nuclear TFE3).
'bright' calls are held to a higher Cellpose confidence and are vetoed in cells that already contain a plausible dark nucleus (bright cytoplasm lobes are the main false positive).
Per cell: Nuc_mean = mean GFP in the nucleus eroded by 0.5 um; Cyto_ring_mean = mean GFP in a 0.5-3 um perinuclear ring inside the same cell; Background = median of cell-free pixels.
Ratio = (Nuc_mean - Background) / (Cyto_ring_mean - Background)  [primary]. Ratio_raw = no background subtraction (comparable to the manual sheet). Ratio_median = same with medians. Ratio_wholecyto = whole-cell cytoplasm instead of the ring.
Include = automatic QC pass (ring >= 10 um2, <0.5% saturated pixels). Review = bright/classical calls worth a look (orange labels in QC). Manual_exclude: type anything in a row to drop that cell, save, then run `python3 03_plot.py` to redraw the plot and Stats. Re-running 02_quantify.py rewrites this sheet; exclusions that must persist go in exclusions.csv (matched by nucleus centroid; '*' = whole image). Pre-filled entries starting 'audit:' / 'duplicate:' are Claude's QC audit - clear them to re-include.
Audit files: qc/<image>_QC.png (yellow nucleus, cyan measured ring, green cell, label = Cell_ID / ratio, magenta ? = cell with no accepted nucleus);
masks/<image>_masks.tif (4-page label image, full resolution, value = Cell_ID: 1 nucleus, 2 nucleus as measured, 3 cytoplasmic ring as measured, 4 cell);
masks/<image>_RoiSet.zip (ImageJ ROI Manager polygons c###_nucleus / c###_cell, overlay on the original TIFF in Fiji).
NucleusCandidates lists every Cellpose candidate with its rejection reason (blank = passed filters; one passing candidate per cell is kept, highest Cellpose prob).
CAVEAT: without DAPI, nuclei whose GFP intensity equals the cytoplasm can be missed in both polarities; check the '?' cells in the QC images, especially in the dim AB351_TFE3 series.
If '... - C=0.tif' (DAPI) files are exported next to the GFP files, 01_segment.py segments nuclei from DAPI automatically (delete cache/ first).
"""


if __name__ == "__main__":
    main()
