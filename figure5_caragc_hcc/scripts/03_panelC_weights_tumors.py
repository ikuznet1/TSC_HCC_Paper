#!/usr/bin/env python3
"""
Figure 5 (Panel C, step 2) — Parse vv061 Liver Weight, Body Weight & Tumor Incidence
Reads data/vv061_ELISA_AFP_weights_tumors.xlsx and writes outputs/weights_and_tumors.csv.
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

ARMS = {"vv061": ["cre", "cre+caRagC"]}


def _to_numeric_clean(series: pd.Series) -> pd.Series:
    """Parse numeric weights while handling comma decimal typos (e.g. mouse #4618 '28,3' -> 28.3)."""
    def _clean(val):
        if pd.isna(val):
            return val
        if isinstance(val, str):
            s = val.strip()
            if re.fullmatch(r"\d+,\d+", s):
                return s.replace(",", ".")
            return s
        return val
    return pd.to_numeric(series.map(_clean), errors="coerce")


def find_col(hdr, body, pattern=None, values=None):
    if pattern:
        for i, h in enumerate(hdr):
            if re.search(pattern, str(h), re.I):
                return i
    if values:
        hit = None
        for i in range(body.shape[1]):
            col = body.iloc[:, i].astype(str).str.strip()
            if col.isin(values).any():
                hit = i
        return hit
    return None


def parse(expt):
    d = pd.read_excel(XLSX, sheet_name=f"{expt} Mice", header=None)
    hdr = [str(x).strip() for x in d.iloc[0].tolist()]
    b = d.iloc[1:].reset_index(drop=True)
    i_mouse = find_col(hdr, b, r"^Mouse")
    i_tum   = find_col(hdr, b, r"Tumor")
    i_bw    = find_col(hdr, b, r"Body Weight")
    i_lw    = find_col(hdr, b, r"Liver Weight")
    i_grp   = find_col(hdr, b, values=set(ARMS[expt]))
    t = pd.DataFrame({
        "expt": expt,
        "mouse": b.iloc[:, i_mouse],
        "treatment": b.iloc[:, i_grp].astype(str).str.strip(),
        "tumor_raw": b.iloc[:, i_tum],
        "body_g": _to_numeric_clean(b.iloc[:, i_bw]),
        "liver_g": _to_numeric_clean(b.iloc[:, i_lw]),
    })
    t = t[t.mouse.notna() & t.treatment.isin(ARMS[expt])].copy()
    t["tumor"] = t.tumor_raw.astype(str).str.strip().str.upper().eq("YES")
    t["liver_pct"] = 100 * t.liver_g / t.body_g
    return t


def main() -> None:
    A = pd.concat([parse(e) for e in ARMS], ignore_index=True)
    out_csv = OUT_DIR / "weights_and_tumors.csv"
    A.to_csv(out_csv, index=False)
    print(f"written: {out_csv} ({len(A)} rows)")
    for e, arms in ARMS.items():
        s = A[A.expt == e]
        print(f"\n=== {e} ===")
        for g in arms:
            x = s[s.treatment == g]
            print(f"  {g:12s} tumor={x.tumor.sum():2d}/{len(x):2d} ({100*x.tumor.mean():.1f}%) | weighed={x.liver_pct.notna().sum()}")


if __name__ == "__main__":
    main()
