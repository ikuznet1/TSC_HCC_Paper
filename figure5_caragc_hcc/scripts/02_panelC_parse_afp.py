#!/usr/bin/env python3
"""
Figure 5 (Panel C, step 1) — Parse vv061 AFP ELISA Workbook
Reads data/vv061_ELISA_AFP_weights_tumors.xlsx and writes outputs/afp_per_mouse.csv.
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import pandas as pd

FIG5_ROOT = Path(os.environ.get("FIG5_ROOT", Path(__file__).resolve().parent.parent))
XLSX = FIG5_ROOT / "data" / "vv061_ELISA_AFP_weights_tumors.xlsx"
OUT_DIR = FIG5_ROOT / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

DILUTION = 200
ROWS = list("ABCDEFGH")


def _blocks(df):
    idx = {}
    for i in range(len(df)):
        lab = str(df.iloc[i, 1])
        if re.search(r"Sample name", lab, re.I):
            idx.setdefault("names", []).append(i)
        elif re.search(r"OD450", lab, re.I):
            idx.setdefault("od", []).append(i)
        elif re.search(r"Results", lab, re.I):
            idx.setdefault("res", []).append(i)
    return idx


def _grid(df, header_row):
    out = {}
    for r, letter in enumerate(ROWS):
        i = header_row + 2 + r
        if i >= len(df) or str(df.iloc[i, 1]).strip() != letter:
            continue
        for c in range(12):
            out[(letter, c + 1)] = df.iloc[i, 2 + c]
    return out


def parse_plate(df, expt):
    b = _blocks(df)
    if not all(k in b for k in ("names", "res")):
        raise ValueError(f"{expt}: expected sample-name and results blocks, found {list(b)}")
    recs = []
    for pi, (nrow, rrow) in enumerate(zip(b["names"], b["res"]), start=1):
        names, res = _grid(df, nrow), _grid(df, rrow)
        for well, nm in names.items():
            if pd.isna(nm):
                continue
            s = str(nm).strip()
            if not re.fullmatch(r"\d{4}(\.0)?", s):
                continue
            v = res.get(well)
            if v is None or pd.isna(v):
                continue
            recs.append(dict(expt=expt, plate=pi, well=f"{well[0]}{well[1]}",
                             mouse=str(int(float(s))), conc_diluted=float(v)))
    return pd.DataFrame(recs)


def parse_mice(df, expt):
    hdr = [str(x).strip() for x in df.iloc[0].tolist()]
    mouse_i = next(i for i, h in enumerate(hdr) if re.search(r"Mouse", h, re.I))
    body = df.iloc[1:]
    treat_i = None
    for i in range(body.shape[1]):
        col = body.iloc[:, i].astype(str).str.lower()
        if col.str.contains(r"\bcre\b", regex=True).any():
            treat_i = i
    if treat_i is None:
        raise ValueError(f"{expt}: no column containing a cre/caRagC treatment label")
    out = pd.DataFrame({
        "mouse": body.iloc[:, mouse_i],
        "treatment": body.iloc[:, treat_i].astype(str).str.strip(),
    }).dropna(subset=["mouse"])
    out = out[out.mouse.astype(str).str.match(r"^\d{3,5}(\.0)?$", na=False)]
    out["mouse"] = out["mouse"].apply(lambda x: str(int(float(x))))
    out["expt"] = expt
    return out[~out.treatment.str.lower().isin(["nan", ""])]


def main() -> None:
    xl = pd.ExcelFile(XLSX)
    afp, mice = [], []
    for expt in ("vv061",):
        s_afp = f"{expt} AFP"
        s_mice = f"{expt} Mice"
        if s_afp in xl.sheet_names:
            afp.append(parse_plate(pd.read_excel(XLSX, s_afp, header=None), expt))
        if s_mice in xl.sheet_names:
            mice.append(parse_mice(pd.read_excel(XLSX, s_mice, header=None), expt))
    A = pd.concat(afp, ignore_index=True)
    M = pd.concat(mice, ignore_index=True)

    per_mouse = (A.groupby(["expt", "mouse"], as_index=False)
                   .agg(conc_diluted=("conc_diluted", "mean"), n_wells=("conc_diluted", "size")))
    per_mouse["afp_ng_ml"] = per_mouse.conc_diluted * DILUTION

    df = per_mouse.merge(M, on=["expt", "mouse"], how="left")
    out_csv = OUT_DIR / "afp_per_mouse.csv"
    df.to_csv(out_csv, index=False)
    print(f"wells parsed {len(A)} | mice {len(per_mouse)} -> {out_csv}")
    print(df.groupby(["expt", "treatment"]).afp_ng_ml
            .agg(n="size", median="median", mean="mean").round(1).to_string())


if __name__ == "__main__":
    main()
