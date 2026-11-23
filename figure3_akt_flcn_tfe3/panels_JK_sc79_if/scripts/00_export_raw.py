"""Export raw 12-bit DAPI/TFE3 planes from the .lif (the *_SV.tif files are 8-bit LUT renders)."""
import os, re, json
import numpy as np, tifffile
from readlif.reader import LifFile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIF = os.environ.get("SC79_LIF_PATH", os.path.join(HERE, "raw", "20261028_C2C12_TSCko_SC79.lif"))
OUT = os.path.join(HERE, "raw")
os.makedirs(OUT, exist_ok=True)

# 488 excitation differed between groups (gain identical, 212.7)
LASER488 = {"DA495": 5.92, "DA291": 5.92, "DA495_SC79": 6.38, "DA312": 6.38, "DA312_SC79": 6.38}

lf = LifFile(LIF)
meta = []
for im in lf.get_iter_image():
    if "Snapshot" in im.name or im.channels != 2:
        continue
    name = im.name.strip().rstrip("_").replace("DA4291", "DA291")   # .lif typo
    cond, rep = re.match(r"(.+)_63X2X_(rep\d)", name).groups()
    dapi = np.asarray(im.get_frame(z=0, t=0, c=0), dtype=np.uint16)
    tfe3 = np.asarray(im.get_frame(z=0, t=0, c=1), dtype=np.uint16)
    tifffile.imwrite(os.path.join(OUT, f"{cond}_{rep}.tif"), np.stack([dapi, tfe3]),
                     imagej=True, metadata={"axes": "CYX"}, resolution=(1 / 0.0901, 1 / 0.0901))
    meta.append(dict(cond=cond, rep=rep, laser488=LASER488[cond],
                     dapi_max=int(dapi.max()), tfe3_max=int(tfe3.max()),
                     tfe3_sat_frac=float((tfe3 >= 4095).mean()), dapi_sat_frac=float((dapi >= 4095).mean()),
                     tfe3_p50=float(np.percentile(tfe3, 50)), tfe3_p99=float(np.percentile(tfe3, 99))))
    print(meta[-1])
json.dump(meta, open(os.path.join(HERE, "raw_meta.json"), "w"), indent=1)
