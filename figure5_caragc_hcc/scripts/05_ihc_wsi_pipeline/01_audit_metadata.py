#!/usr/bin/env python3
"""01_audit_metadata.py — Canonical metadata audit & master table builder for CPC59402 pS6 IHC.

Strict execution rules (per .living/conventions/robust-analysis/analysis-conventions.md):
- Every input file, sheet, API payload, merge, and type conversion is explicitly asserted.
- Zero silent type coercions or dropped rows; every known data anomaly (e.g., mouse 4618
  Body Weight '28,3' comma decimal typo, Cyrillic OCR homoglyphs on Slides 18/21/23/25/28/34/37-39,
  Slide4-001 scanner naming, missing mouse 4589, and unknown excluded Slide33 W34) is explicitly
  validated, logged, and recorded in `qc_note` and `label_ocr_flags`.
"""

from __future__ import annotations

import csv
import json
import os
import re
import sys
import urllib.request
from collections import Counter
from datetime import datetime
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats

ROOT = Path(os.environ.get("TSC_PAPER_ROOT", str(Path(__file__).resolve().parents[2])))
MAPPING_CSV = ROOT / "Histology/CPC59402_mapping.csv"
EXCEL_XLSX = ROOT / "Histology/vv061&vv062_ELISA_AFP_CPC59402.xlsx"
AFP_CSV = ROOT / "analysis/caragc-afp-elisa/outputs/afp_per_mouse.csv"
WEIGHTS_CSV = ROOT / "analysis/caragc-afp-elisa/outputs/weights_and_tumors.csv"
LIVER_PICS_DIR = ROOT / "Histology/vv061_liver_pictures"
MACSCOPE_URL = os.environ.get("MACSCOPE_BASE", "http://127.0.0.1:8767") + "/api/library/slides?limit=200"
MACSCOPE_ASSOC_DIR = Path(os.environ.get("MACSCOPE_ASSOC_DIR", Path.home() / ".macscope" / "associated"))

OUT_DIR = ROOT / "analysis/ps6-ihc-caragc-cpc59402/outputs"
OUT_CSV = OUT_DIR / "cpc59402_master_table.csv"
OUT_JSON = OUT_DIR / "metadata_audit_summary.json"

# All 39 slide labels were directly visually inspected on 2026-11-21
# from ~/.macscope/associated/<slide_id>_label.jpg.
# This dictionary stores the visually verified ground-truth adhesive label fields
# (SampleID, Cohort, Stain, Tray, StainDate) for strict cross-checking against OCR.
VISUALLY_VERIFIED_LABELS: dict[str, dict[str, str]] = {
    "be697f5c3e4abaab": {"sample_id": "4618", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "e89b0569ff4d36af": {"sample_id": "4593", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "00482c0f66f7c71a": {"sample_id": "4592", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "bf9b6f6ae443c9af": {"sample_id": "4591", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "519080c9dd6cbddf": {"sample_id": "4590", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "bee0d5569a81d627": {"sample_id": "4621", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "076acff74543c53c": {"sample_id": "4620", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "d5af2b9a9dcf8d05": {"sample_id": "4619", "cohort": "CPC53055", "stain": "pS6", "tray": "T-15", "stain_date": "2026-10-29"},
    "21421d34a99386b0": {"sample_id": "4579", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "3d684f33f74edd5e": {"sample_id": "4580", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "5d22275d39e64ec3": {"sample_id": "4581", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "21938f78830c4e71": {"sample_id": "4582", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "11064b053692ffa9": {"sample_id": "4583", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "c2104b77ce9bd29f": {"sample_id": "4584", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "eb782320eda0976b": {"sample_id": "4585", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "4bd16e2fdbce8c29": {"sample_id": "4588", "cohort": "CPC53055", "stain": "pS6", "tray": "T-14", "stain_date": "2026-10-29"},
    "4dcc0bb6151b627d": {"sample_id": "4433", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "128d11f0f5d0a2fd": {"sample_id": "4674", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "9484a59c711fb4e6": {"sample_id": "4672", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "8ebc60ce41d1b4a0": {"sample_id": "4670", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "51421a253e99575f": {"sample_id": "4671", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "0b4347872f31c24c": {"sample_id": "4666", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "1ed3617a34df19c2": {"sample_id": "4664", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "c71d034f15b3ec54": {"sample_id": "4622", "cohort": "CPC53055", "stain": "pS6", "tray": "T-1", "stain_date": "2026-10-30"},
    "6b79e46861210058": {"sample_id": "4558", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "466ef1ff55dc5d6b": {"sample_id": "4557", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "5f08f326b56080ac": {"sample_id": "4491", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "c20c64396f6318cc": {"sample_id": "4490", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "87e22a6acb1e4142": {"sample_id": "4489", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "f2e0f8df85ab7058": {"sample_id": "4436", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "575c3264f6ac20d6": {"sample_id": "4437", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "902ab54635406799": {"sample_id": "4435", "cohort": "CPC53055", "stain": "pS6", "tray": "T-2", "stain_date": "2026-10-30"},
    "d45031604a7544e5": {"sample_id": "W34",  "cohort": "CPC53055", "stain": "pS6", "tray": "T-3", "stain_date": "2026-10-30"},
    "d2638a50c4f0dbd6": {"sample_id": "4663", "cohort": "CPC53055", "stain": "pS6", "tray": "T-3", "stain_date": "2026-10-30"},
    "bdc3fb6e2c164fc6": {"sample_id": "4587", "cohort": "CPC53055", "stain": "pS6", "tray": "T-3", "stain_date": "2026-10-30"},
    "c251f1be9ddc0dec": {"sample_id": "4562", "cohort": "CPC53055", "stain": "pS6", "tray": "T-3", "stain_date": "2026-10-30"},
    "08263d9c3ef052cb": {"sample_id": "4561", "cohort": "CPC53055", "stain": "pS6", "tray": "T-3", "stain_date": "2026-10-30"},
    "a15d368adb54ad5c": {"sample_id": "4560", "cohort": "CPC53055", "stain": "pS6", "tray": "T-3", "stain_date": "2026-10-30"},
    "89ae9d571c43a3d9": {"sample_id": "4559", "cohort": "CPC53055", "stain": "pS6", "tray": "T-3", "stain_date": "2026-10-30"},
}


def parse_slide_num_token(filename: str) -> str:
    m = re.search(r"_Slide(\d+)(-\d+)?\.scn$", filename)
    assert m is not None, f"Unexpected filename format: {filename}"
    num = int(m.group(1))
    suffix = m.group(2) or ""
    return f"Slide{num:02d}{suffix}"


def parse_notes_field(notes: str) -> dict[str, str]:
    out = {}
    for line in notes.splitlines():
        if ":" in line:
            k, v = line.split(":", 1)
            out[k.strip()] = v.strip()
    return out


def load_macscope_cpc59402() -> pd.DataFrame:
    with urllib.request.urlopen(MACSCOPE_URL, timeout=15) as resp:
        assert resp.status == 200, f"MacScope HTTP status {resp.status}"
        payload = json.loads(resp.read().decode("utf-8"))
    slides = payload["slides"]
    assert len(slides) == payload["total"], (
        f"MacScope returned {len(slides)} slides but total={payload['total']}; increase limit!"
    )
    cpc = [s for s in slides if s["filename"].startswith("CPC59402_2026_11_12_pS6_Slide")]
    assert len(cpc) == 39, f"Expected 39 CPC59402 slides from MacScope, got {len(cpc)}"

    rows = []
    for s in cpc:
        notes = parse_notes_field(s["notes"])
        ocr = s.get("label_ocr") or {}
        lbl_path = MACSCOPE_ASSOC_DIR / f"{s['id']}_label.jpg"
        assert lbl_path.exists(), f"Missing cached label JPEG: {lbl_path}"
        assert s["mpp_x"] == s["mpp_y"], f"Non-square MPP on {s['filename']}: {s['mpp_x']} vs {s['mpp_y']}"
        rows.append({
            "slide_id": s["id"],
            "filename": s["filename"],
            "slide_num": parse_slide_num_token(s["filename"]),
            "api_sample_id": str(s["sample_id"]).strip(),
            "api_sample_conf": ocr.get("sample_confidence"),
            "api_cohort": ocr.get("cohort") or "",
            "api_stain": ocr.get("stain") or "",
            "api_tray": ocr.get("cassette_id") or "",
            "api_date": ocr.get("slide_date") or "",
            "api_protocol": ocr.get("protocol") or "",
            "api_raw_label_text": (s.get("label_text") or "").replace("\n", " | "),
            "width_px": int(s["width"]),
            "height_px": int(s["height"]),
            "mpp_x": float(s["mpp_x"]),
            "remote_url": str(s["path"]),
            "aperio_slide_id": int(notes["Slide ID"]),
            "captured_at": notes["Captured"],
            "aperio_comment": notes.get("Comment", ""),
        })
    df = pd.DataFrame(rows)
    assert df["slide_id"].nunique() == 39
    assert df["filename"].nunique() == 39
    assert df["aperio_slide_id"].nunique() == 39
    return df


def load_mapping_csv() -> pd.DataFrame:
    df = pd.read_csv(MAPPING_CSV, dtype=str, keep_default_na=False)
    assert len(df) == 39, f"Expected 39 rows in CPC59402_mapping.csv, got {len(df)}"
    assert df["Filename"].nunique() == 39
    assert df["SampleID"].nunique() == 39
    return df


def parse_excel_vv061_and_vv062() -> tuple[pd.DataFrame, pd.DataFrame, list[str]]:
    wb = openpyxl.load_workbook(EXCEL_XLSX, data_only=True)
    assert "vv061 Mice" in wb.sheetnames and "vv062 Mice" in wb.sheetnames
    ws61 = wb["vv061 Mice"]

    # Validate merged cell ranges for Cage # on cols C (3) and N (14) match identically
    c_merges = sorted(
        [(rng.min_row, rng.max_row) for rng in ws61.merged_cells.ranges if rng.min_col == 3 and rng.max_col == 3]
    )
    n_merges = sorted(
        [(rng.min_row, rng.max_row) for rng in ws61.merged_cells.ranges if rng.min_col == 14 and rng.max_col == 14]
    )
    assert c_merges == n_merges, f"Cage merged ranges mismatch: C={c_merges} vs N={n_merges}"

    # Verify headers explicitly
    headers = [ws61.cell(1, c).value for c in range(1, 23)]
    assert headers[2] == "Cage #" and headers[3] == "Mouse #"
    assert headers[11] == "Tumor?" and headers[12] == "Dead before Sac?"
    assert headers[13] == "Cage #" and headers[14] == "Mouse #"
    assert headers[16] == "Body Weight" and headers[17] == "Liver Weight"
    assert headers[19] == "cre (+/- tumor)" and headers[20] == "cre+caragc" and headers[21] == "caragc (low and high tumor)"

    rows61 = []
    cur_cage_l = None
    cur_cage_r = None
    explicit_fixes = []
    for r in range(2, 46):  # Rows 2..45 = 44 mice
        status = ws61.cell(r, 1).value
        assert status == "vv061", f"Row {r} unexpected status={status}"
        cage_l = ws61.cell(r, 3).value
        cage_r = ws61.cell(r, 14).value
        if cage_l is not None:
            cur_cage_l = int(cage_l)
        if cage_r is not None:
            cur_cage_r = int(cage_r)
        assert cur_cage_l == cur_cage_r, f"Row {r} cage mismatch: {cur_cage_l} vs {cur_cage_r}"

        mouse_l = int(ws61.cell(r, 4).value)
        mouse_r = int(ws61.cell(r, 15).value)
        assert mouse_l == mouse_r, f"Row {r} mouse mismatch: {mouse_l} vs {mouse_r}"

        trt_l = str(ws61.cell(r, 10).value).strip()
        trt_r = str(ws61.cell(r, 16).value).strip()
        assert trt_l in ("cre", "cre+caRagC"), f"Row {r} unexpected treatment {trt_l}"
        if trt_r != trt_l:
            # Known explicit annotation: mouse 4673 has 'cre+caRagC (missing)'
            assert mouse_l == 4673 and trt_r == "cre+caRagC (missing)", (
                f"Unexpected treatment mismatch on row {r} mouse {mouse_l}: {trt_l} vs {trt_r}"
            )

        tumor_raw = ws61.cell(r, 12).value
        assert tumor_raw in (None, "YES"), f"Unexpected Tumor? value on mouse {mouse_l}: {tumor_raw}"
        tumor = tumor_raw == "YES"

        dead_raw = ws61.cell(r, 13).value
        assert dead_raw in (None, "YES, plasma collected"), f"Unexpected Dead before Sac? on {mouse_l}: {dead_raw}"
        dead_flag = dead_raw is not None

        bw_raw = ws61.cell(r, 17).value
        lw_raw = ws61.cell(r, 18).value
        body_g = np.nan
        liver_g = np.nan
        bw_note = ""
        if bw_raw is None:
            pass
        elif isinstance(bw_raw, (int, float)):
            body_g = float(bw_raw)
        elif isinstance(bw_raw, str):
            s_bw = bw_raw.strip()
            if s_bw.lower() == "hist":
                bw_note = "hist_only_no_weight"
            elif re.fullmatch(r"\d+,\d+", s_bw):
                assert mouse_l == 4618 and s_bw == "28,3", f"Unexpected comma-decimal weight on {mouse_l}: {s_bw}"
                body_g = float(s_bw.replace(",", "."))
                bw_note = "body_weight_comma_typo_fixed_28,3_to_28.3"
                explicit_fixes.append(f"Mouse 4618: Body Weight '{s_bw}' parsed as 28.3 g (silently coerced to NaN in weights_and_tumors.csv)")
            else:
                raise ValueError(f"Unrecognized Body Weight string on mouse {mouse_l}: {bw_raw!r}")
        else:
            raise TypeError(f"Unexpected Body Weight type on mouse {mouse_l}: {type(bw_raw)}")

        if lw_raw is None:
            pass
        elif isinstance(lw_raw, (int, float)):
            liver_g = float(lw_raw)
        else:
            raise ValueError(f"Unexpected Liver Weight value on mouse {mouse_l}: {lw_raw!r}")

        hist_n_raw = ws61.cell(r, 19).value
        hist_sections_n = int(hist_n_raw) if hist_n_raw is not None else np.nan

        c20 = (str(ws61.cell(r, 20).value).strip() if ws61.cell(r, 20).value is not None else "")
        c21 = (str(ws61.cell(r, 21).value).strip() if ws61.cell(r, 21).value is not None else "")
        c22 = (str(ws61.cell(r, 22).value).strip() if ws61.cell(r, 22).value is not None else "")
        assert not (c20 and c21), f"Mouse {mouse_l} marked in BOTH col 20 and col 21"
        marked_ps6 = c20 if c20 else c21

        dob_val = ws61.cell(r, 8).value
        assert isinstance(dob_val, datetime), f"Unexpected DOB on mouse {mouse_l}: {dob_val!r}"

        liver_pct = (100.0 * liver_g / body_g) if (pd.notna(body_g) and pd.notna(liver_g)) else np.nan
        rows61.append({
            "sample_id": str(mouse_l),
            "cohort_expt": "vv061",
            "genotype": str(ws61.cell(r, 2).value).strip(),
            "cage": cur_cage_l,
            "sex": str(ws61.cell(r, 5).value).strip(),
            "ear": str(ws61.cell(r, 6).value).strip(),
            "origin": str(ws61.cell(r, 7).value).strip(),
            "dob": dob_val.strftime("%Y-%m-%d"),
            "treatment": trt_l,
            "treatment_right_col": trt_r,
            "tumor": tumor,
            "tumor_raw": tumor_raw or "",
            "dead_before_sac": dead_flag,
            "dead_before_sac_note": dead_raw or "",
            "body_g": body_g,
            "liver_g": liver_g,
            "liver_pct": liver_pct,
            "weight_recorded": pd.notna(body_g) and pd.notna(liver_g),
            "bw_note": bw_note,
            "hist_sections_n": hist_sections_n,
            "marked_ps6_col": marked_ps6,
            "marked_ha_col": c22,
            "in_16mouse_ps6_subset": bool(marked_ps6),
        })

    df61 = pd.DataFrame(rows61)
    assert len(df61) == 44, f"Expected 44 vv061 mice, got {len(df61)}"
    assert df61["sample_id"].nunique() == 44
    assert int(df61["hist_sections_n"].notna().sum()) == 39, "Expected 39 mice with histology col 19"
    assert int(df61["in_16mouse_ps6_subset"].sum()) == 16, "Expected 16 mice marked pS6K/pS6k in cols 20-21"
    # Verify summary counts at bottom of vv061 Mice (rows 47-48) match!
    assert ws61.cell(47, 10).value == "cre+caRagC" and ws61.cell(47, 12).value == 11 and ws61.cell(47, 13).value == 18
    assert ws61.cell(48, 10).value == "cre" and ws61.cell(48, 12).value == 9 and ws61.cell(48, 13).value == 6
    assert int(df61.loc[df61["treatment"] == "cre+caRagC", "tumor"].sum()) == 11
    assert int((~df61.loc[df61["treatment"] == "cre+caRagC", "tumor"]).sum()) == 18
    assert int(df61.loc[df61["treatment"] == "cre", "tumor"].sum()) == 9
    assert int((~df61.loc[df61["treatment"] == "cre", "tumor"]).sum()) == 6
    assert ws61.cell(51, 15).value == "remove 4673"
    assert ws61.cell(55, 15).value == "add 4587"

    # Parse vv062 Mice IDs for reconciliation check
    ws62 = wb["vv062 Mice"]
    rows62 = []
    for r in range(2, 52):
        assert ws62.cell(r, 1).value == "vv062", f"vv062 row {r} unexpected status={ws62.cell(r, 1).value}"
        rows62.append({
            "sample_id": str(int(ws62.cell(r, 4).value)),
            "treatment": str(ws62.cell(r, 10).value).strip(),
        })
    df62 = pd.DataFrame(rows62)
    assert len(df62) == 50 and df62["sample_id"].nunique() == 50
    return df61, df62, explicit_fixes


def cross_check_afp_and_weights(df61: pd.DataFrame) -> pd.DataFrame:
    afp = pd.read_csv(AFP_CSV, dtype={"expt": str, "mouse": str})
    afp61 = afp[afp["expt"] == "vv061"].copy()
    assert len(afp61) == 40, f"Expected 40 vv061 AFP rows, got {len(afp61)}"
    assert afp61["mouse"].nunique() == 40
    # Verify treatment matches Excel for all 40 AFP mice
    m_afp = afp61.merge(df61[["sample_id", "treatment"]], left_on="mouse", right_on="sample_id", how="inner")
    assert len(m_afp) == 40, "Some vv061 AFP mice did not match vv061 Mice!"
    assert (m_afp["treatment_x"] == m_afp["treatment_y"]).all(), "AFP treatment mismatch!"

    # Also verify afp_per_mouse.csv directly against Excel sheet 'vv061 AFP'
    wb = openpyxl.load_workbook(EXCEL_XLSX, data_only=True)
    ws_afp = wb["vv061 AFP"]
    excel_afp = {}
    for ri in range(4, 12):  # rows A-H
        for ci in range(5, 15, 2):  # sample cols 3..12 -> openpyxl cols 5..14 (offset by 2)
            # wait: col 1=None, col 2='A', col 3=std1, col 4=std2, col 5..14=samples
            m1 = ws_afp.cell(ri, ci).value
            m2 = ws_afp.cell(ri, ci + 1).value
            assert m1 == m2, f"Duplicate well mouse mismatch at row {ri} col {ci}: {m1} vs {m2}"
            v1 = float(ws_afp.cell(ri + 24, ci).value)
            v2 = float(ws_afp.cell(ri + 24, ci + 1).value)
            excel_afp[str(int(m1))] = 200.0 * 0.5 * (v1 + v2)
    assert len(excel_afp) == 40
    for _, row in afp61.iterrows():
        diff = abs(float(row["afp_ng_ml"]) - excel_afp[row["mouse"]])
        assert diff < 1e-9, f"AFP mismatch on mouse {row['mouse']}: {row['afp_ng_ml']} vs {excel_afp[row['mouse']]}"

    # Cross-check weights_and_tumors.csv
    wt = pd.read_csv(WEIGHTS_CSV, dtype={"expt": str, "mouse": str})
    wt61 = wt[wt["expt"] == "vv061"].copy()
    assert len(wt61) == 44
    chk = df61.merge(wt61, left_on="sample_id", right_on="mouse", suffixes=("_xl", "_csv"), how="inner")
    assert len(chk) == 44
    assert (chk["treatment_xl"] == chk["treatment_csv"]).all()
    assert (chk["tumor_xl"] == chk["tumor_csv"]).all()
    # Every weight must agree EXCEPT mouse 4618 where CSV coerced '28,3' -> NaN
    for _, r in chk.iterrows():
        if r["sample_id"] == "4618":
            assert pd.isna(r["body_g_csv"]) and abs(r["body_g_xl"] - 28.3) < 1e-9
            assert abs(r["liver_g_xl"] - r["liver_g_csv"]) < 1e-9
        else:
            if pd.isna(r["body_g_xl"]):
                assert pd.isna(r["body_g_csv"]), f"Body weight mismatch on {r['sample_id']}"
            else:
                assert abs(r["body_g_xl"] - r["body_g_csv"]) < 1e-9, f"Body weight diff on {r['sample_id']}"
            if pd.isna(r["liver_g_xl"]):
                assert pd.isna(r["liver_g_csv"]), f"Liver weight mismatch on {r['sample_id']}"
            else:
                assert abs(r["liver_g_xl"] - r["liver_g_csv"]) < 1e-9, f"Liver weight diff on {r['sample_id']}"

    # Join AFP onto df61 (left join: 4 mice 4671-4674 were not on the 40-sample plate)
    df61 = df61.merge(
        afp61[["mouse", "afp_ng_ml", "conc_diluted", "n_wells"]],
        left_on="sample_id",
        right_on="mouse",
        how="left",
    ).drop(columns=["mouse"])
    assert len(df61) == 44
    missing_afp = sorted(df61.loc[df61["afp_ng_ml"].isna(), "sample_id"].tolist())
    assert missing_afp == ["4671", "4672", "4673", "4674"], f"Unexpected missing AFP mice: {missing_afp}"

    # Check gross liver pictures
    pics = sorted(p.name for p in LIVER_PICS_DIR.glob("vv061_*.jpg"))
    pic_ids = {re.search(r"vv061_(\d+)\.jpg$", p).group(1) for p in pics}
    assert len(pic_ids) == len(pics)
    assert pic_ids.issubset(set(df61["sample_id"])), f"Unexpected liver picture IDs: {pic_ids - set(df61['sample_id'])}"
    df61["has_liver_photo"] = df61["sample_id"].isin(pic_ids)
    return df61


def exact_contingency_p(table: np.ndarray, seed: int = 42, n_mc: int = 100000) -> dict:
    """Compute exact Fisher p (for 2x2) or Monte Carlo hypergeometric/chi2 exact p (for r x c)."""
    table = np.asarray(table, dtype=int)
    r, c = table.shape
    out = {"shape": [int(r), int(c)], "table": table.tolist()}
    if r == 2 and c == 2:
        odds, p_fisher = stats.fisher_exact(table)
        out["test"] = "fisher_exact_2x2"
        out["odds_ratio"] = None if np.isinf(odds) or np.isnan(odds) else float(odds)
        out["p_value"] = float(p_fisher)
    else:
        chi2, p_chi2, dof, expected = stats.chi2_contingency(table)
        # Monte Carlo exact p-value via scipy contingency / multinomial permutation
        rng = np.random.default_rng(seed)
        row_sums = table.sum(axis=1)
        col_sums = table.sum(axis=0)
        n = int(table.sum())
        # Expand labels and permute for exact conditional distribution with fixed margins
        row_labels = np.repeat(np.arange(r), row_sums)
        col_labels = np.repeat(np.arange(c), col_sums)
        # Compute observed G-test / chi2
        obs_stat = chi2
        ge_count = 0
        exp = np.outer(row_sums, col_sums) / n
        for _ in range(n_mc):
            perm_cols = rng.permutation(col_labels)
            sim = np.zeros((r, c), dtype=int)
            np.add.at(sim, (row_labels, perm_cols), 1)
            stat = np.sum((sim - exp) ** 2 / np.where(exp > 0, exp, 1.0))
            if stat >= obs_stat - 1e-12:
                ge_count += 1
        p_mc = (ge_count + 1) / (n_mc + 1)
        out["test"] = "chi2_plus_mc_exact_permutation"
        out["chi2"] = float(chi2)
        out["dof"] = int(dof)
        out["p_chi2_asymptotic"] = float(p_chi2)
        out["p_value"] = float(p_mc)
        out["min_expected_cell"] = float(expected.min())
    return out


def mann_whitney_summary(x: pd.Series, y: pd.Series, name_x: str, name_y: str) -> dict:
    xv = x.dropna().astype(float).values
    yv = y.dropna().astype(float).values
    res = {
        name_x: {
            "n": int(len(xv)),
            "mean": float(np.mean(xv)) if len(xv) else None,
            "sd": float(np.std(xv, ddof=1)) if len(xv) > 1 else None,
            "median": float(np.median(xv)) if len(xv) else None,
            "iqr": [float(np.percentile(xv, 25)), float(np.percentile(xv, 75))] if len(xv) else None,
        },
        name_y: {
            "n": int(len(yv)),
            "mean": float(np.mean(yv)) if len(yv) else None,
            "sd": float(np.std(yv, ddof=1)) if len(yv) > 1 else None,
            "median": float(np.median(yv)) if len(yv) else None,
            "iqr": [float(np.percentile(yv, 25)), float(np.percentile(yv, 75))] if len(yv) else None,
        },
    }
    if len(xv) >= 2 and len(yv) >= 2:
        u_stat, p_val = stats.mannwhitneyu(xv, yv, alternative="two-sided")
        res["mann_whitney_u"] = float(u_stat)
        res["p_value"] = float(p_val)
    else:
        res["mann_whitney_u"] = None
        res["p_value"] = None
    return res


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print("=== [1/6] Loading MacScope live API, CPC59402_mapping.csv, Excel, AFP, weights ===")
    df_api = load_macscope_cpc59402()
    df_map = load_mapping_csv()
    df61, df62, explicit_fixes = parse_excel_vv061_and_vv062()
    df61 = cross_check_afp_and_weights(df61)
    print(f"  MacScope CPC59402 slides: {len(df_api)}")
    print(f"  CPC59402_mapping.csv rows: {len(df_map)}")
    print(f"  vv061 Mice: {len(df61)} (histology col 19: {df61['hist_sections_n'].notna().sum()}, AFP: {df61['afp_ng_ml'].notna().sum()}, liver photos: {df61['has_liver_photo'].sum()})")
    print(f"  vv062 Mice: {len(df62)}")
    for fix in explicit_fixes:
        print(f"  [EXPLICIT FIX] {fix}")

    print("\n=== [2/6] Reconciling MacScope API vs CPC59402_mapping.csv & visual label verification ===")
    df_slides = df_api.merge(df_map, left_on="filename", right_on="Filename", how="inner", validate="1:1")
    assert len(df_slides) == 39, f"API-to-CSV merge produced {len(df_slides)} rows!"
    assert (df_slides["api_sample_id"] == df_slides["SampleID"]).all(), "SampleID mismatch API vs CSV!"
    assert (df_slides["width_px"] == df_slides["Width_px"].astype(int)).all(), "Width mismatch!"
    assert (df_slides["height_px"] == df_slides["Height_px"].astype(int)).all(), "Height mismatch!"
    assert (np.abs(df_slides["mpp_x"] - df_slides["MPP_X"].astype(float)) < 1e-9).all(), "MPP mismatch!"
    assert (df_slides["remote_url"] == df_slides["FullPath"]).all(), "FullPath/remote_url mismatch!"

    # Sort chronologically by Aperio capture timestamp & assert strict alignment with Aperio Slide ID
    df_slides = df_slides.sort_values("captured_at").reset_index(drop=True)
    df_slides["scan_order"] = np.arange(1, len(df_slides) + 1)
    assert (df_slides["aperio_slide_id"].values == np.arange(43516, 43555)).all(), (
        "Chronological capture order does not match contiguous Aperio Slide IDs 43516..43554!"
    )

    # Verify against all 39 visually verified label JPEGs
    assert set(df_slides["slide_id"]) == set(VISUALLY_VERIFIED_LABELS.keys())
    ocr_flags_list = []
    verified_trays = []
    verified_dates = []
    verified_cohorts = []
    verified_stains = []
    qc_notes = []

    for _, row in df_slides.iterrows():
        sid = row["slide_id"]
        vis = VISUALLY_VERIFIED_LABELS[sid]
        assert row["api_sample_id"] == vis["sample_id"], (
            f"OCR SampleID mismatch vs visual check on {row['filename']}: {row['api_sample_id']} vs {vis['sample_id']}"
        )
        flags = []
        notes = []
        if row["LabelCohort"] != vis["cohort"]:
            flags.append("cyrillic_ocr_cohort_empty")
            notes.append(f"OCR LabelCohort='{row['LabelCohort']}' repaired to '{vis['cohort']}' (Cyrillic homoglyph; visually verified)")
        if row["LabelStain"] != vis["stain"]:
            flags.append("cyrillic_ocr_stain_fallback_DABrb")
            notes.append(f"OCR LabelStain='{row['LabelStain']}' repaired to '{vis['stain']}' (Cyrillic homoglyph; visually verified)")
        if row["LabelCassette"] != vis["tray"]:
            flags.append("cyrillic_ocr_tray_empty")
            notes.append(f"OCR LabelCassette='{row['LabelCassette']}' repaired to '{vis['tray']}' (Cyrillic 'Т-3'; visually verified)")
        # Verify OCR date matches visual date
        ocr_dt = datetime.strptime(row["LabelDate"], "%m/%d/%y").strftime("%Y-%m-%d")
        assert ocr_dt == vis["stain_date"], f"Date mismatch on {row['filename']}: {ocr_dt} vs {vis['stain_date']}"
        if row["slide_num"] == "Slide04-001":
            flags.append("scanner_filename_Slide4_001")
            notes.append("Scanner filename collision (Slide4-001, no Slide5); verified distinct slide for mouse 4590 vs Slide4=4591")
        if vis["sample_id"] == "W34":
            flags.append("unknown_sample_W34_excluded")
            notes.append("EXCLUDED: Label reads 'W34' (unmatched in vv061/vv062; frosted glass ID obscured under sticker; possibly missing mouse 4589 but unverifiable per user instruction)")

        verified_trays.append(vis["tray"])
        verified_dates.append(vis["stain_date"])
        verified_cohorts.append(vis["cohort"])
        verified_stains.append(vis["stain"])
        ocr_flags_list.append(";".join(flags) if flags else "none")
        qc_notes.append("; ".join(notes))

    df_slides["tray"] = verified_trays
    df_slides["stain_date"] = verified_dates
    df_slides["label_cohort"] = verified_cohorts
    df_slides["label_stain"] = verified_stains
    df_slides["label_verified"] = True
    df_slides["label_ocr_flags"] = ocr_flags_list
    df_slides["slide_qc_note"] = qc_notes

    print("  100% (39/39) SampleIDs verified against visual label JPEGs (0 SampleID OCR errors).")
    print("  OCR parser quirks repaired after visual confirmation:")
    print(f"    Empty LabelCohort (Cyrillic C/P): {(df_slides['LabelCohort'] == '').sum()} slides")
    print(f"    Fallback LabelStain='DAB-rb' (Cyrillic p): {(df_slides['LabelStain'] != 'pS6').sum()} slides")
    print(f"    Empty LabelCassette (Cyrillic T-3): {(df_slides['LabelCassette'] == '').sum()} slides")

    print("\n=== [3/6] Reconciling 39 slides against vv061 Mice (44) and vv062 Mice (50) ===")
    slide_ids_set = set(df_slides["api_sample_id"])
    vv61_set = set(df61["sample_id"])
    vv62_set = set(df62["sample_id"])
    vv61_hist_set = set(df61.loc[df61["hist_sections_n"].notna(), "sample_id"])

    in_vv61 = slide_ids_set & vv61_set
    in_vv62 = slide_ids_set & vv62_set
    unmatched_slides = slide_ids_set - vv61_set - vv62_set
    hist_missing_slide = vv61_hist_set - slide_ids_set
    no_hist_vv61 = vv61_set - vv61_hist_set

    assert len(in_vv61) == 38, f"Expected 38 slides in vv061, got {len(in_vv61)}"
    assert len(in_vv62) == 0, f"Unexpected overlap with vv062: {in_vv62}"
    assert unmatched_slides == {"W34"}, f"Unexpected unmatched slides: {unmatched_slides}"
    assert hist_missing_slide == {"4589"}, f"Unexpected histology-marked mouse missing slide: {hist_missing_slide}"
    assert no_hist_vv61 == {"4434", "4492", "4586", "4665", "4673"}, f"Unexpected no-hist mice: {no_hist_vv61}"

    print(f"  Matched to vv061: {len(in_vv61)} slides")
    print(f"  Matched to vv062: {len(in_vv62)} slides")
    print(f"  Unmatched slides: {sorted(unmatched_slides)}")
    print(f"  vv061 with hist col 19 but missing slide: {sorted(hist_missing_slide)} (marked 'pS6K (test)', 10 sections)")
    print(f"  vv061 without hist col 19: {sorted(no_hist_vv61)}")

    # Left join vv061 metadata onto all 39 slides
    master = df_slides.merge(
        df61,
        left_on="api_sample_id",
        right_on="sample_id",
        how="left",
        validate="1:1",
    )
    assert len(master) == 39, f"Master join changed row count to {len(master)}"

    # Populate W34 fields explicitly per coordinator directive #5
    w34_mask = master["api_sample_id"] == "W34"
    assert w34_mask.sum() == 1
    master["sample_id"] = master["api_sample_id"]
    master.loc[w34_mask, "cohort_expt"] = "unknown"
    master.loc[w34_mask, "treatment"] = "unknown_excluded"
    master["exclude_flag"] = w34_mask
    master.loc[w34_mask, "marked_ps6_col"] = ""
    master.loc[w34_mask, "marked_ha_col"] = ""
    master.loc[w34_mask, "in_16mouse_ps6_subset"] = False
    master.loc[w34_mask, "has_liver_photo"] = False
    master.loc[w34_mask, "weight_recorded"] = False
    master.loc[w34_mask, "dead_before_sac_note"] = ""
    master.loc[w34_mask, "bw_note"] = ""

    # Explicit boolean casts (prevent object-dtype bitwise-invert bugs!)
    for bcol in ["exclude_flag", "in_16mouse_ps6_subset", "has_liver_photo", "weight_recorded", "label_verified"]:
        master[bcol] = master[bcol].astype(bool)

    # Gross-photo tumor discrepancy QC flag (do NOT alter Excel `tumor` column per #8!)
    # All 20 Tumor?=blank mice in the 38-slide cohort were visually audited against vv061_liver_pictures/*.jpg:
    # 19/20 grossly normal; ONLY 4435 shows a ~2 cm mottled/necrotic tumor despite blank Tumor? in Excel.
    master["gross_photo_tumor_discrepancy"] = master["sample_id"] == "4435"

    # Combine qc_note from slide QC + weight/AFP/death/gross-photo notes
    combined_notes = []
    for _, r in master.iterrows():
        parts = []
        if r["slide_qc_note"]:
            parts.append(r["slide_qc_note"])
        if r["bw_note"] == "body_weight_comma_typo_fixed_28,3_to_28.3":
            parts.append("Excel Body Weight '28,3' fixed to 28.3 g (was NaN in weights_and_tumors.csv)")
        if pd.notna(r["dead_before_sac"]) and bool(r["dead_before_sac"]):
            parts.append(f"Dead before sac ({r['dead_before_sac_note']}); histology collected")
        if r["cohort_expt"] == "vv061" and pd.isna(r["afp_ng_ml"]):
            parts.append("No AFP ELISA (beyond 40-sample plate capacity: 4671-4674)")
        if r["sample_id"] == "4587":
            parts.append("Excel R55 note 'add 4587'; stained on T-3 (10/30/2026)")
        if r["sample_id"] == "4435":
            parts.append("GROSS PHOTO / HISTOLOGY DISCREPANCY: Excel Tumor? is blank (kept False), but vv061_4435.jpg shows a ~2 cm mottled/necrotic tumor confirmed as necrotic HCC on 20x pS6 IHC")
        combined_notes.append("; ".join(parts))
    master["qc_note"] = combined_notes

    # Nullable integer types
    master["cage"] = master["cage"].astype("Int64")
    master["hist_sections_n"] = master["hist_sections_n"].astype("Int64")

    # Select canonical columns in clean order (all required fields + helpful extras)
    cols = [
        "slide_id",
        "scan_order",
        "slide_num",
        "aperio_slide_id",
        "filename",
        "sample_id",
        "cohort_expt",
        "treatment",
        "exclude_flag",
        "tumor",
        "gross_photo_tumor_discrepancy",
        "dead_before_sac",
        "dead_before_sac_note",
        "cage",
        "origin",
        "dob",
        "body_g",
        "liver_g",
        "liver_pct",
        "weight_recorded",
        "afp_ng_ml",
        "hist_sections_n",
        "marked_ps6_col",
        "marked_ha_col",
        "in_16mouse_ps6_subset",
        "has_liver_photo",
        "stain_date",
        "tray",
        "label_cohort",
        "label_stain",
        "captured_at",
        "width_px",
        "height_px",
        "mpp_x",
        "remote_url",
        "label_verified",
        "label_ocr_flags",
        "qc_note",
    ]
    master = master[cols]

    # Final integrity assertions before saving
    assert len(master) == 39
    assert master["slide_id"].notna().all() and master["slide_id"].nunique() == 39
    assert master["sample_id"].notna().all() and master["sample_id"].nunique() == 39
    assert int((~master["exclude_flag"]).sum()) == 38
    assert int((master["treatment"] == "cre").sum()) == 12
    assert int((master["treatment"] == "cre+caRagC").sum()) == 26
    assert int((master["treatment"] == "unknown_excluded").sum()) == 1
    assert set(master["stain_date"]) == {"2026-10-29", "2026-10-30"}
    assert set(master["tray"]) == {"T-15", "T-14", "T-1", "T-2", "T-3"}
    assert master["label_verified"].all()

    master.to_csv(OUT_CSV, index=False)
    print(f"\n  Written canonical master table: {OUT_CSV} ({len(master)} rows x {len(master.columns)} cols)")

    print("\n=== [4/6] Experimental balance, batch & confounder audit (38 analyzable vv061 slides) ===")
    v38 = master[~master["exclude_flag"]].copy()
    v38["tumor_bool"] = v38["tumor"].astype(bool)
    v38["dob_ord"] = pd.to_datetime(v38["dob"]).map(datetime.toordinal)

    summary: dict = {
        "counts": {
            "total_slides": int(len(master)),
            "analyzable_vv061_slides": int(len(v38)),
            "excluded_slides": int(master["exclude_flag"].sum()),
            "vv061_total_mice": int(len(df61)),
            "vv061_with_hist_col19": int(df61["hist_sections_n"].notna().sum()),
            "vv061_missing_slides_all": sorted(list(vv61_set - in_vv61)),
            "vv061_missing_slide_despite_hist": sorted(list(hist_missing_slide)),
            "vv061_no_hist_col19": sorted(list(no_hist_vv61)),
            "vv061_no_liver_photo": sorted(df61.loc[~df61["has_liver_photo"], "sample_id"].tolist()),
            "vv061_no_afp": sorted(df61.loc[df61["afp_ng_ml"].isna(), "sample_id"].tolist()),
            "treatment_in_38": v38["treatment"].value_counts().to_dict(),
            "treatment_in_44": df61["treatment"].value_counts().to_dict(),
        },
        "explicit_fixes": explicit_fixes,
        "batch_tests_38": {},
        "phenotype_by_treatment_38": {},
        "selection_bias_checks": {},
        "subset_16_vs_full": {},
    }

    # Treatment x Tumor in 38 vs 44 (and sensitivity if 4435 treated as tumor+)
    v38["tumor_sens_4435"] = v38["tumor_bool"] | v38["gross_photo_tumor_discrepancy"]
    ct_trt_tum_38 = pd.crosstab(v38["treatment"], v38["tumor_bool"])
    ct_trt_tum_38_sens = pd.crosstab(v38["treatment"], v38["tumor_sens_4435"])
    ct_trt_tum_44 = pd.crosstab(df61["treatment"], df61["tumor"])
    summary["phenotype_by_treatment_38"]["treatment_x_tumor_38"] = {
        "crosstab": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in ct_trt_tum_38.to_dict(orient="index").items()},
        "test": exact_contingency_p(ct_trt_tum_38.values),
    }
    summary["phenotype_by_treatment_38"]["treatment_x_tumor_38_sens_4435_pos"] = {
        "crosstab": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in ct_trt_tum_38_sens.to_dict(orient="index").items()},
        "test": exact_contingency_p(ct_trt_tum_38_sens.values),
    }
    summary["phenotype_by_treatment_38"]["treatment_x_tumor_44"] = {
        "crosstab": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in ct_trt_tum_44.to_dict(orient="index").items()},
        "test": exact_contingency_p(ct_trt_tum_44.values),
    }

    # Continuous phenotypes by treatment in 38
    cre38 = v38[v38["treatment"] == "cre"]
    rag38 = v38[v38["treatment"] == "cre+caRagC"]
    for col in ["body_g", "liver_g", "liver_pct", "afp_ng_ml", "scan_order", "dob_ord"]:
        summary["phenotype_by_treatment_38"][col] = mann_whitney_summary(cre38[col], rag38[col], "cre", "cre+caRagC")

    # Batch / confounder tests on 38 analyzable slides
    # 1) stain_date x treatment
    ct_date_trt = pd.crosstab(v38["stain_date"], v38["treatment"])
    summary["batch_tests_38"]["stain_date_x_treatment"] = {
        "crosstab": ct_date_trt.to_dict(),
        "test": exact_contingency_p(ct_date_trt.values),
    }
    # 2) stain_date x tumor
    ct_date_tum = pd.crosstab(v38["stain_date"], v38["tumor_bool"])
    summary["batch_tests_38"]["stain_date_x_tumor"] = {
        "crosstab": ct_date_tum.to_dict(),
        "test": exact_contingency_p(ct_date_tum.values),
    }
    # 3) stain_date x weight_recorded
    ct_date_wt = pd.crosstab(v38["stain_date"], v38["weight_recorded"])
    summary["batch_tests_38"]["stain_date_x_weight_recorded"] = {
        "crosstab": ct_date_wt.to_dict(),
        "test": exact_contingency_p(ct_date_wt.values),
    }
    # 4) stain_date x AFP / liver_pct / DOB
    d29 = v38[v38["stain_date"] == "2026-10-29"]
    d30 = v38[v38["stain_date"] == "2026-10-30"]
    for col in ["afp_ng_ml", "liver_pct", "dob_ord"]:
        summary["batch_tests_38"][f"stain_date_vs_{col}"] = mann_whitney_summary(d29[col], d30[col], "2026-10-29", "2026-10-30")

    # 5) tray x treatment, tray x tumor, tray x cage
    tray_order = ["T-15", "T-14", "T-1", "T-2", "T-3"]
    ct_tray_trt = pd.crosstab(pd.Categorical(v38["tray"], categories=tray_order, ordered=True), v38["treatment"])
    summary["batch_tests_38"]["tray_x_treatment"] = {
        "crosstab": {str(k): v for k, v in ct_tray_trt.to_dict().items()},
        "row_counts": ct_tray_trt.to_dict(orient="index"),
        "test": exact_contingency_p(ct_tray_trt.values),
    }
    ct_tray_tum = pd.crosstab(pd.Categorical(v38["tray"], categories=tray_order, ordered=True), v38["tumor_bool"])
    summary["batch_tests_38"]["tray_x_tumor"] = {
        "row_counts": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in ct_tray_tum.to_dict(orient="index").items()},
        "test": exact_contingency_p(ct_tray_tum.values),
    }
    ct_tray_cage = pd.crosstab(pd.Categorical(v38["tray"], categories=tray_order, ordered=True), v38["cage"])
    summary["batch_tests_38"]["tray_x_cage"] = {
        "test": exact_contingency_p(ct_tray_cage.values),
    }

    # 6) cage x treatment, cage x tumor, origin x treatment, origin x tumor
    for cov in ["cage", "origin"]:
        ct_t = pd.crosstab(v38[cov], v38["treatment"])
        ct_m = pd.crosstab(v38[cov], v38["tumor_bool"])
        summary["batch_tests_38"][f"{cov}_x_treatment"] = {
            "row_counts": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in ct_t.to_dict(orient="index").items()},
            "test": exact_contingency_p(ct_t.values),
        }
        summary["batch_tests_38"][f"{cov}_x_tumor"] = {
            "row_counts": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in ct_m.to_dict(orient="index").items()},
            "test": exact_contingency_p(ct_m.values),
        }

    # 7) scan_order correlations
    for col in ["afp_ng_ml", "liver_pct", "dob_ord"]:
        sub = v38[["scan_order", col]].dropna()
        rho, p = stats.spearmanr(sub["scan_order"], sub[col])
        summary["batch_tests_38"][f"scan_order_vs_{col}"] = {"n": int(len(sub)), "spearman_rho": float(rho), "p_value": float(p)}
    tum_yes = v38[v38["tumor_bool"]]
    tum_no = v38[~v38["tumor_bool"]]
    summary["batch_tests_38"]["scan_order_vs_tumor"] = mann_whitney_summary(tum_yes["scan_order"], tum_no["scan_order"], "tumor_yes", "tumor_no")

    # 8) Selection bias check: 38 slides vs 6 unslided vv061 mice
    df61["has_slide"] = df61["sample_id"].isin(in_vv61)
    ct_sel_trt = pd.crosstab(df61["has_slide"], df61["treatment"])
    ct_sel_tum = pd.crosstab(df61["has_slide"], df61["tumor"])
    summary["selection_bias_checks"]["has_slide_x_treatment"] = {
        "row_counts": {str(k): v for k, v in ct_sel_trt.to_dict(orient="index").items()},
        "test": exact_contingency_p(ct_sel_trt.values),
    }
    summary["selection_bias_checks"]["has_slide_x_tumor"] = {
        "row_counts": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in ct_sel_tum.to_dict(orient="index").items()},
        "test": exact_contingency_p(ct_sel_tum.values),
    }
    summary["selection_bias_checks"]["has_slide_vs_afp"] = mann_whitney_summary(
        df61.loc[df61["has_slide"], "afp_ng_ml"],
        df61.loc[~df61["has_slide"], "afp_ng_ml"],
        "has_slide_38",
        "no_slide_6",
    )

    print("\n=== [5/6] Comparing 16-mouse marked pS6K/pS6k/HA subset vs full cohort ===")
    # In full 44-mouse vv061: 16 marked vs 28 unmarked
    # In 38-slide CPC59402: 15 marked (since 4589 is missing!) vs 23 unmarked
    m16_44 = df61[df61["in_16mouse_ps6_subset"]]
    u28_44 = df61[~df61["in_16mouse_ps6_subset"]]
    m15_38 = v38[v38["in_16mouse_ps6_subset"]]
    u23_38 = v38[~v38["in_16mouse_ps6_subset"]]

    assert len(m16_44) == 16 and len(m15_38) == 15
    summary["subset_16_vs_full"] = {
        "n_marked_in_vv061_44": int(len(m16_44)),
        "n_marked_in_slides_38": int(len(m15_38)),
        "missing_from_slides": sorted(list(set(m16_44["sample_id"]) - set(m15_38["sample_id"]))),
        "marked_ids_cre": sorted(m16_44.loc[m16_44["treatment"] == "cre", "sample_id"].tolist()),
        "marked_ids_caragc": sorted(m16_44.loc[m16_44["treatment"] == "cre+caRagC", "sample_id"].tolist()),
        "in_38_subset_x_treatment": {
            "row_counts": {str(k): v for k, v in pd.crosstab(v38["in_16mouse_ps6_subset"], v38["treatment"]).to_dict(orient="index").items()},
            "test": exact_contingency_p(pd.crosstab(v38["in_16mouse_ps6_subset"], v38["treatment"]).values),
        },
        "in_38_subset_x_tumor": {
            "row_counts": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in pd.crosstab(v38["in_16mouse_ps6_subset"], v38["tumor_bool"]).to_dict(orient="index").items()},
            "test": exact_contingency_p(pd.crosstab(v38["in_16mouse_ps6_subset"], v38["tumor_bool"]).values),
        },
        "in_38_subset_x_stain_date": {
            "row_counts": {str(k): v for k, v in pd.crosstab(v38["in_16mouse_ps6_subset"], v38["stain_date"]).to_dict(orient="index").items()},
            "test": exact_contingency_p(pd.crosstab(v38["in_16mouse_ps6_subset"], v38["stain_date"]).values),
        },
        "in_38_subset_x_tray": {
            "row_counts": {str(k): v for k, v in pd.crosstab(v38["in_16mouse_ps6_subset"], pd.Categorical(v38["tray"], categories=tray_order, ordered=True)).to_dict(orient="index").items()},
            "test": exact_contingency_p(pd.crosstab(v38["in_16mouse_ps6_subset"], pd.Categorical(v38["tray"], categories=tray_order, ordered=True)).values),
        },
        "in_38_subset_vs_afp": mann_whitney_summary(m15_38["afp_ng_ml"], u23_38["afp_ng_ml"], "marked_15", "unmarked_23"),
        "in_38_subset_vs_liver_pct": mann_whitney_summary(m15_38["liver_pct"], u23_38["liver_pct"], "marked_15", "unmarked_23"),
        "in_38_subset_within_cre_tumor": {
            "row_counts": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in pd.crosstab(cre38["in_16mouse_ps6_subset"], cre38["tumor_bool"]).to_dict(orient="index").items()},
            "test": exact_contingency_p(pd.crosstab(cre38["in_16mouse_ps6_subset"], cre38["tumor_bool"]).values),
        },
        "in_38_subset_within_caragc_tumor": {
            "row_counts": {str(k): {str(kk): int(vv) for kk, vv in v.items()} for k, v in pd.crosstab(rag38["in_16mouse_ps6_subset"], rag38["tumor_bool"]).to_dict(orient="index").items()},
            "test": exact_contingency_p(pd.crosstab(rag38["in_16mouse_ps6_subset"], rag38["tumor_bool"]).values),
        },
        "in_38_subset_cre_vs_caragc_stain_date": {
            "row_counts": {str(k): v for k, v in pd.crosstab(m15_38["treatment"], m15_38["stain_date"]).to_dict(orient="index").items()},
            "test": exact_contingency_p(pd.crosstab(m15_38["treatment"], m15_38["stain_date"]).values),
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"  Written structured audit summary: {OUT_JSON}")

    print("\n=== [6/6] Key Audit Summary Printout ===")
    print(f"  38 analyzable vv061 slides: cre={len(cre38)} (tumor+={int(cre38['tumor_bool'].sum())}, {100*cre38['tumor_bool'].mean():.1f}%), "
          f"cre+caRagC={len(rag38)} (tumor+={int(rag38['tumor_bool'].sum())}, {100*rag38['tumor_bool'].mean():.1f}%)")
    print(f"  Stain date x treatment (n=38): Fisher p = {summary['batch_tests_38']['stain_date_x_treatment']['test']['p_value']:.4f}")
    print(ct_date_trt.to_string())
    print(f"  Stain date x tumor (n=38): Fisher p = {summary['batch_tests_38']['stain_date_x_tumor']['test']['p_value']:.4f}")
    print(ct_date_tum.to_string())
    print(f"  Stain date x weight_recorded (n=38): Fisher p = {summary['batch_tests_38']['stain_date_x_weight_recorded']['test']['p_value']:.6f}")
    print(ct_date_wt.to_string())
    print(f"  Tray x treatment (n=38): exact MC p = {summary['batch_tests_38']['tray_x_treatment']['test']['p_value']:.4f}")
    print(ct_tray_trt.to_string())
    print(f"  Tray x tumor (n=38): exact MC p = {summary['batch_tests_38']['tray_x_tumor']['test']['p_value']:.4f}")
    print(ct_tray_tum.to_string())
    print(f"  15-mouse subset (in CPC59402) treatment x stain_date: Fisher p = {summary['subset_16_vs_full']['in_38_subset_cre_vs_caragc_stain_date']['test']['p_value']:.4f}")
    print(pd.crosstab(m15_38["treatment"], m15_38["stain_date"]).to_string())
    print("\nALL STRICT ASSERTIONS PASSED.")


if __name__ == "__main__":
    main()
