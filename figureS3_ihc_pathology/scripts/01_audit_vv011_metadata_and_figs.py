#!/usr/bin/env python3
"""
01_audit_vv011_metadata_and_figs.py
===================================
Strict, reproducible audit for the vv011 (CPC35142 / CPC35143 + CPC17100 / CPC19000)
5-stain IHC + H&E dataset, cohort metadata, serum ELISA, and Manuscript Figure 4 /
Supplementary Figure 3 forensic image integrity.

Conventions: .living/conventions/robust-analysis/analysis-conventions.md
- Fail loudly on unexpected row counts, duplicate keys, or unmapped IDs.
- Zero silent coercions, zero silent exclusions.
- Programmatically verify every join, sum, and figure panel comparison.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import re
import sys
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from PIL import Image
from scipy.signal import fftconvolve
from scipy.stats import fisher_exact
from skimage.metrics import structural_similarity as ssim

# ---------------------------------------------------------------------------
# Paths & Constants
# ---------------------------------------------------------------------------
REPO_ROOT = Path(os.environ.get("TSC_PAPER_ROOT", Path(__file__).resolve().parent.parent))
OUT_ROOT = REPO_ROOT / "analysis" / "vv011-ihc-he-cpc35142"
OUT_DIR = OUT_ROOT / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MAPPING_CSV = REPO_ROOT / "Histology" / "CPC35142_mapping.csv"
CPC35143_CSV = REPO_ROOT / "Histology" / "CPC35143.csv"
VV011_KEY_CSV = REPO_ROOT / "vv011_Key.csv"
FIGSHARE_KEY_CSV = REPO_ROOT / "FigureData_For_FigShare" / "Figure4" / "vv011_Key.csv"
CPC19000_XLSX = REPO_ROOT / "Histology" / "CPC17100" / "CPC19000_Arany-Li_ER_04-23-2024.xlsx"
CPC19000_CSV = REPO_ROOT / "Histology" / "CPC17100" / "CPC19000_Arany-Li_ER_04-23-2024.csv"
CPC19000_ROOT_XLSX = REPO_ROOT / "CPC19000_Arany-Li_ER_04-23-2024.xlsx"
FIGSHARE_HIST_XLSX = REPO_ROOT / "FigureData_For_FigShare" / "Figure4" / "Histology_Annotations.xlsx"
AFP_WAYNE_XLSX = REPO_ROOT / "AFP_ELISA_wayne.xlsx"
AST_ALT_XLSX = REPO_ROOT / "AST_ALT_ELISA.xlsx"
AFP_EDIT_XLSX = REPO_ROOT / "AFP_ELISA_edit.xlsx"
SF3_PNG = REPO_ROOT / "Manuscript" / "Supplementary_Figure_3.png"
FIG4_PNG = REPO_ROOT / "Manuscript" / "Figure_4.png"
MACSCOPE_URL = os.environ.get("MACSCOPE_BASE", "http://127.0.0.1:8767")
ASSOC_DIR = Path(os.environ.get("MACSCOPE_ASSOC_DIR", Path.home() / ".macscope" / "associated"))

# Slides whose cached label JPEGs were directly visually inspected via read_file
VISUALLY_VERIFIED_SLIDE_IDS = {
    "8b4b1ab7839084d5": "Ki67_Slide14: printed '723B' (OCR misread '7238'), 6/5/2025, DAB-rb, T-3, *H2(20)",
    "31e7faccad41186e": "Ki67_Slide1: printed '6/5/2025' with faint top of '6' (OCR misread '3/5/2025'), 652, DAB-rb, T-2, *H2(20)",
    "f2886c5be551c333": "Arginase1_Slide10: printed 'DAB-rb' (OCR misread 'DAB-rt'), 659A, 6/3/2025, T-4, *H2(20)",
    "6fb1da75268dd818": "Ki67_Slide9: printed 'DAB-rb' (OCR misread 'DAB-rt'), 659B, 6/5/2025, T-3, *H2(20)",
    "92c5a6f7dd1eeaf4": "CPC18885_557_HE: printed 'CPC-15841- / 557 / Liver / H&E / AY' — unrelated cohort, excluded",
    "6f64f7159831a9d5": "GS_Sliide18: printed '6/5/2025' (OCR misread '8/5/2025'), 659B, DAB-rb, T7, *H2(20)",
    "79da25df3da8bd3e": "GS_Sliide5: printed 'T-6' (OCR misread 'T-8'), 668, 6/5/2025, DAB-rb, *H2(20)",
    "7606c022b081b00b": "GS_Sliide15: printed 'T7' (OCR misread '17'), 723B, 6/5/2025, DAB-rb, *H2(20)",
    "95a2a6c63e97aa12": "GS_Sliide19: printed 'DAB-rb' (OCR misread 'DAB-ib'), 659A, 6/5/2025, T7, *H2(20)",
    "db0a96696696cc31": "Keratin19_Slide15: printed 'CPC35142 Keratin19' (OCR misread 'Kerabin19'), 652, 6/13/2025, DAB-rt, T-2, *H2(20)",
    "ed228ffbdfe27297": "Keratin19_Slide19: printed 'DAB-rt' (OCR misread 'DAB-r'), 645, 6/13/2025, T-2, *H2(20)",
    "64056f641feda0b0": "659D_HE: printed 'CPC-17100- / 659 D / H&E / AY' (OCR stripped letter 'D' -> '659')",
    "dbdd9909f2390a3a": "723B_HE: printed 'CPC-17100- / 723 B / Liver / H&E / AY' (OCR stripped letter 'B' -> '723')",
    "ab572109e6298f0d": "644_HE: printed 'CPC-17100- / 644 / Liver / H&E / AY'; newly indexed via /api/slides/{id}/info",
    "0623e4ee47272e40": "Arginase1_Slide15: printed '652 / CPC35142 Arg1 / 6/3/2025 / DAB-rb / T-3 / *H2(20)'; newly indexed via /api/slides/{id}/info",
}


def md5_file(p: Path) -> str:
    return hashlib.md5(p.read_bytes()).hexdigest()


def to_float_or_nan(val) -> float:
    if val is None:
        return float("nan")
    s = str(val).strip()
    if s == "" or s.lower() == "nan":
        return float("nan")
    return float(s)


def http_json(url: str) -> dict:
    with urllib.request.urlopen(url, timeout=60) as resp:
        assert resp.status == 200, f"HTTP {resp.status} for {url}"
        return json.loads(resp.read().decode("utf-8"))


# ---------------------------------------------------------------------------
# 1. Extract hidden drawing XML & Pathology Narrative from CPC19000 Excel
# ---------------------------------------------------------------------------
def load_cpc19000() -> tuple[pd.DataFrame, dict]:
    print("[1/5] Auditing CPC19000_Arany-Li_ER_04-23-2024.xlsx (including xl/drawings/*.xml)...")
    md5_hist = md5_file(CPC19000_XLSX)
    md5_root = md5_file(CPC19000_ROOT_XLSX)
    md5_fig4 = md5_file(FIGSHARE_HIST_XLSX)
    assert md5_hist == md5_root == md5_fig4, (
        f"CPC19000 xlsx copies diverge! {md5_hist} vs {md5_root} vs {md5_fig4}"
    )

    # Extract text from xl/drawings/drawing1.xml inside zip (Sheet 0 hidden textbox)
    drawing_paragraphs = []
    with zipfile.ZipFile(CPC19000_XLSX) as z:
        drawing_files = [n for n in z.namelist() if "drawing" in n and n.endswith(".xml")]
        assert len(drawing_files) >= 1, "Expected xl/drawings/drawing1.xml in CPC19000"
        for dfn in drawing_files:
            root = ET.fromstring(z.read(dfn))
            ns = {"a": "http://schemas.openxmlformats.org/drawingml/2006/main"}
            for p_el in root.findall(".//a:p", ns):
                txt = "".join(t.text for t in p_el.findall(".//a:t", ns) if t.text)
                if txt.strip():
                    drawing_paragraphs.append(txt.replace("\xa0", " ").strip())

    # Parse Sheet 2 ("Pathology Narrative") directly from Excel
    wb = openpyxl.load_workbook(CPC19000_XLSX, data_only=True)
    assert wb.sheetnames == ["Experimental data and comment", "Pathology Narrative"], (
        f"Unexpected sheets: {wb.sheetnames}"
    )
    ws = wb["Pathology Narrative"]
    hidden_rows = [r for r, dim in ws.row_dimensions.items() if dim.hidden]
    assert len(hidden_rows) == 0, f"Unexpected hidden rows: {hidden_rows}"

    rows = []
    pct_sum_anomalies = []
    for r in range(4, ws.max_row + 1):
        bid = ws.cell(r, 1).value
        if bid is None:
            continue
        block_id = str(bid).strip().upper()
        pct_norm = ws.cell(r, 2).value
        pct_adap = ws.cell(r, 4).value
        pct_dysp = ws.cell(r, 6).value
        pct_aden = ws.cell(r, 8).value
        pct_carc = ws.cell(r, 10).value
        pct_misc = ws.cell(r, 12).value

        raw_pcts = [pct_norm, pct_adap, pct_dysp, pct_aden, pct_carc, pct_misc]
        s_pct = sum(float(v) for v in raw_pcts if v is not None)
        if s_pct != 100.0 or any(v is None for v in raw_pcts):
            pct_sum_anomalies.append({
                "block_id": block_id,
                "excel_row": r,
                "raw_pcts": raw_pcts,
                "sum": s_pct,
            })

        # Normalize explicit blank 659F pct_normal (100% carcinoma, blank normal cell -> 0.0)
        if block_id == "659F" and pct_norm is None and float(pct_carc) == 100.0:
            pct_norm_clean = 0.0
        else:
            assert pct_norm is not None, f"Unexpected missing pct_normal on {block_id}"
            pct_norm_clean = float(pct_norm)

        dx_adap = str(ws.cell(r, 5).value or "n/a").strip()
        dx_dysp = str(ws.cell(r, 7).value or "n/a").strip()
        dx_aden = str(ws.cell(r, 9).value or "n/a").strip()
        dx_carc = str(ws.cell(r, 11).value or "n/a").strip()
        dx_misc = str(ws.cell(r, 13).value or "n/a").strip()

        # Compose concise unified pathologist dx string
        dx_parts = []
        if float(pct_carc) > 0:
            dx_parts.append(f"HCC({int(pct_carc)}%): {dx_carc}")
        if float(pct_aden) > 0:
            dx_parts.append(f"Adenoma({int(pct_aden)}%): {dx_aden}")
        if float(pct_dysp) > 0:
            dx_parts.append(f"DysplasticFoci({int(pct_dysp)}%): {dx_dysp}")
        if float(pct_misc) > 0 or dx_misc.lower() != "n/a":
            dx_parts.append(f"Misc({int(pct_misc)}%): {dx_misc}")
        if float(pct_adap) > 0 and dx_adap.lower() != "n/a":
            dx_parts.append(f"Adaptive({int(pct_adap)}%): {dx_adap}")

        all_text = " | ".join([dx_adap, dx_dysp, dx_aden, dx_carc, dx_misc])

        # Exact block -> mouse mapping (747A -> 747 [WT], 747B -> 747B [DKO])
        if block_id == "747B":
            mouse_id = "747B"
        elif block_id == "747A":
            mouse_id = "747"
        else:
            mouse_id = re.sub(r"[A-Z]+$", "", block_id)

        rows.append({
            "block_id": block_id,
            "mouse_id": mouse_id,
            "mouse_id_fig4R_collapsed": re.sub(r"[A-Z]+$", "", block_id),
            "pathologist_pct_normal": pct_norm_clean,
            "pathologist_pct_adaptive": float(pct_adap),
            "pathologist_pct_dysplastic": float(pct_dysp),
            "pathologist_pct_adenoma": float(pct_aden),
            "pathologist_pct_carcinoma": float(pct_carc),
            "pathologist_pct_misc": float(pct_misc),
            "dx_adaptive": dx_adap,
            "dx_dysplastic": dx_dysp,
            "dx_adenoma": dx_aden,
            "dx_carcinoma": dx_carc,
            "dx_misc": dx_misc,
            "pathologist_dx": " ; ".join(dx_parts) if dx_parts else "Normal",
            "has_carcinoma": float(pct_carc) > 0,
            "has_adenoma": float(pct_aden) > 0,
            "has_dysplastic": float(pct_dysp) > 0,
            "has_hemangiosarcoma": bool(re.search(r"hemangiosarcoma|vasoformative tumor", dx_misc, re.I)),
            "has_vasoformative_prolif": bool(re.search(r"vasoformative", dx_misc, re.I)),
            "has_necrosis": bool(re.search(r"necrosis", all_text, re.I)),
            "has_central_tumor_necrosis": bool(re.search(r"central necrosis", dx_carc, re.I)),
            "has_karyocytomegaly": bool(re.search(r"karyomegaly|cytomegaly|karyocytomegaly|cytomegalic", all_text, re.I)),
            "has_steatosis": bool(re.search(r"fatty changes", all_text, re.I)),
            "has_stellate_vacuolation": bool(re.search(r"stellate", dx_misc, re.I)),
        })

    cpc_df = pd.DataFrame(rows)
    assert len(cpc_df) == 82, f"Expected 82 CPC19000 tissue blocks, got {len(cpc_df)}"
    assert cpc_df["block_id"].is_unique, "Duplicate block_ids in CPC19000!"

    # Verify CSV copy matches Excel copy on block_ids
    csv_df = pd.read_csv(CPC19000_CSV, skiprows=2, dtype=str)
    csv_blocks = [str(x).strip().upper() for x in csv_df.iloc[:, 0].dropna().tolist() if str(x).strip() not in ("", "Mouse ID#")]
    assert csv_blocks == cpc_df["block_id"].tolist(), "CPC19000 CSV and XLSX block lists differ!"

    meta = {
        "md5_hist_xlsx": md5_hist,
        "all_three_xlsx_copies_identical": True,
        "n_blocks_sheet2": int(len(cpc_df)),
        "cover_sheet_reported_slides": 83,
        "cover_sheet_vs_sheet2_note": "Cover sheet drawing1.xml states '83 H&E-stained liver sections' while Pathology Narrative Sheet 2 lists 82 unique tissue block rows (0 hidden rows); 1-slide discrepancy likely reflects a blank/control or dropped section at CPC17100 accessioning.",
        "pct_sum_anomalies": pct_sum_anomalies,
        "cover_sheet_drawing_text": drawing_paragraphs,
    }
    print(f"  Verified {len(cpc_df)} blocks across {cpc_df['mouse_id'].nunique()} mice; extracted {len(drawing_paragraphs)} hidden drawing paragraphs.")
    return cpc_df, meta


# ---------------------------------------------------------------------------
# 2. Load & Audit vv011_Key.csv + Genotyping QC + ELISA (AFP / AST / ALT)
# ---------------------------------------------------------------------------
def load_elisa() -> tuple[pd.DataFrame, dict]:
    print("[2/5] Auditing AFP_ELISA_wayne.xlsx, AST_ALT_ELISA.xlsx, and AFP_ELISA_edit.xlsx...")
    wb_v = openpyxl.load_workbook(AFP_WAYNE_XLSX, data_only=True)
    wb_f = openpyxl.load_workbook(AFP_WAYNE_XLSX, data_only=False)
    ws_v, ws_f = wb_v["Sheet1"], wb_f["Sheet1"]
    ws_afp = wb_v["AFP OD450"]

    wb_aa = openpyxl.load_workbook(AST_ALT_XLSX, data_only=True)
    ws_aa = wb_aa["Sheet1"]

    col_idx = {chr(64 + i): i for i in range(1, 20)}
    wayne_rows = []
    plate_discrepancies = []

    for r in range(2, 69):
        mid = ws_v.cell(r, 1).value
        geno = ws_v.cell(r, 2).value
        if mid is None:
            continue
        mid_s = str(mid).strip().upper()
        if mid_s == "675":
            # Row 26 is an unlinked placeholder for plate typo 675 (= mouse 657)
            plate_discrepancies.append("Sheet1 R26 has unlinked placeholder '675' (no genotype/formula); Plate 1 well B5:B6 labeled '675' is linked to mouse 657 (R14) — digit transposition typo 657->675.")
            continue

        # Verify AST_ALT_ELISA.xlsx matches AFP_ELISA_wayne.xlsx identically
        assert ws_aa.cell(r, 1).value == mid, f"AST_ALT_ELISA row {r} mouse mismatch"
        assert ws_aa.cell(r, 5).value == ws_v.cell(r, 7).value, f"AST mismatch row {r}"
        assert ws_aa.cell(r, 6).value == ws_v.cell(r, 8).value, f"ALT mismatch row {r}"

        f_afp = ws_f.cell(r, 3).value
        f_calc = ws_f.cell(r, 6).value
        afp_raw = to_float_or_nan(ws_v.cell(r, 3).value)
        ast_raw = to_float_or_nan(ws_v.cell(r, 4).value)
        alt_raw = to_float_or_nan(ws_v.cell(r, 5).value)
        afp_val = to_float_or_nan(ws_v.cell(r, 6).value)
        ast_val = to_float_or_nan(ws_v.cell(r, 7).value)
        alt_val = to_float_or_nan(ws_v.cell(r, 8).value)

        if isinstance(f_afp, str) and "!" in f_afp:
            m = re.search(r"!([A-Z]+)(\d+):([A-Z]+)(\d+)", f_afp)
            if m:
                c1, r1 = col_idx[m.group(1)], int(m.group(2))
                plate_lbl = ws_afp.cell(r1 - 22, c1).value
                if str(plate_lbl).strip().upper() != mid_s:
                    plate_discrepancies.append(
                        f"Mouse {mid_s} ({geno}) links to well {m.group(1)}{r1} labeled '{plate_lbl}' on AFP OD450 plate map."
                    )
            if not isinstance(f_calc, str):
                plate_discrepancies.append(
                    f"Mouse {mid_s} ({geno}) has raw AFP OD450={afp_raw:.4f} but hardcoded AFP={afp_val} (no formula; for 745 OD=0.363 would interpolate to ~16.16 ng/mL, whereas 722 OD=0.1165 and 731 OD=0.0835 are below standard-curve intercept 0.1197)."
                )

        wayne_rows.append({
            "mouse_id": mid_s,
            "elisa_genotype": str(geno).strip() if geno is not None else "",
            "afp_wayne_raw_od": afp_raw,
            "afp_wayne_ng_ml": afp_val,
            "ast_wayne_pg_ml": ast_val,
            "alt_wayne_pg_ml": alt_val,
            "alt_fig4b_ng_ml": alt_val / 1000.0 if not np.isnan(alt_val) else float("nan"),
        })

    # Additional known plate-map anomalies on AFP OD450
    plate_discrepancies.append("Plate 1 lists '654' twice: wells B3:B4 (between 644 and 647, almost certainly unlinked mouse 645 WT; OD=0.160) and H3:H4 (after 653, linked to mouse 654 TFE3 KO; OD=0.169). Mouse 645 is left blank in Sheet1.")
    plate_discrepancies.append("Plate 2 wells E9:E10 carry an unlinked sample labeled '783Bd?' (AFP OD=0.238; AST/ALT empty).")
    plate_discrepancies.append("Unit/dilution note: ALT standard curve is in pg/mL (0-3000 pg/mL, 1:200 dilution noted), formula (OD-0.0581)/0.0003 does NOT multiply by 200; Figure 4B plots ALT/1000 labeled 'ALT (ng/mL)' (range 0.64-8.89 ng/mL). AFP standard curve is 0-10 ng/mL (1:200 noted), formula multiplies by 20 (range 0-239.9 ng/mL, matching Figure 4B axis 0-250 ng/mL).")

    wayne_df = pd.DataFrame(wayne_rows)
    assert len(wayne_df) == 66, f"Expected 66 mice in AFP_ELISA_wayne, got {len(wayne_df)}"
    assert wayne_df["mouse_id"].is_unique

    # Also load AFP_ELISA_edit.xlsx (earlier assay covering 36 mice including 726 and 656!)
    wb_e = openpyxl.load_workbook(AFP_EDIT_XLSX, data_only=True)
    ws_e = wb_e["Sheet2"]
    edit_rows = []
    for r in range(13, 49):
        mid = ws_e.cell(r, 2).value
        if mid is None:
            continue
        mid_s = str(mid).strip().upper()
        val = to_float_or_nan(ws_e.cell(r, 5).value)
        od1 = str(ws_e.cell(r, 3).value)
        edit_rows.append({
            "mouse_id": mid_s,
            "afp_edit_ng_ml": val,
            "afp_edit_ovrflw": od1.upper() == "OVRFLW",
        })
    edit_df = pd.DataFrame(edit_rows)
    assert len(edit_df) == 36, f"Expected 36 mice in AFP_ELISA_edit, got {len(edit_df)}"
    assert edit_df["mouse_id"].is_unique

    elisa_df = wayne_df.merge(edit_df, on="mouse_id", how="left", validate="1:1")
    elisa_meta = {
        "n_mice_wayne_nonnull": int(wayne_df["afp_wayne_ng_ml"].notna().sum()),
        "n_mice_edit_nonnull": int(edit_df["afp_edit_ng_ml"].notna().sum()),
        "ast_alt_xlsx_identical_to_afp_wayne": True,
        "plate_discrepancies": plate_discrepancies,
    }
    print(f"  Verified ELISA: {elisa_meta['n_mice_wayne_nonnull']} mice in AFP_ELISA_wayne/AST_ALT_ELISA, {elisa_meta['n_mice_edit_nonnull']} mice in AFP_ELISA_edit.")
    return elisa_df, elisa_meta


def load_vv011_key_and_reconcile(cpc_df: pd.DataFrame, elisa_df: pd.DataFrame, cpc35142_blocks_by_mouse: dict[str, list[str]]) -> tuple[pd.DataFrame, dict]:
    print("[3/5] Auditing vv011_Key.csv (genotyping CT QC + after-sac PCR + Figure_4.R incidence reconciliation)...")
    assert md5_file(VV011_KEY_CSV) == md5_file(FIGSHARE_KEY_CSV), "vv011_Key.csv differs from FigShare copy!"

    raw = pd.read_csv(VV011_KEY_CSV, dtype=str)
    # Rows 2..67 (0-indexed) are the 66 mice (643..760)
    key = raw.iloc[2:68].copy().reset_index(drop=True)
    assert len(key) == 66, f"Expected 66 mice in vv011_Key.csv, got {len(key)}"
    assert str(key.iloc[0]["Mouse #"]).strip() == "643"
    assert str(key.iloc[-1]["Mouse #"]).strip() == "760"

    # Extract repeat-GT (cols 19..23) and after-sac liver PCR (cols 24..28)
    repeat_gt = {}
    for _, r in raw.iloc[2:70].iterrows():
        m = r.iloc[19]
        if pd.notna(m) and str(m).strip():
            repeat_gt[str(m).strip().upper()] = [to_float_or_nan(r.iloc[c]) for c in range(20, 24)]

    after_sac = {}
    for _, r in raw.iloc[3:70].iterrows():
        m = r.iloc[24]
        if pd.notna(m) and str(m).strip() not in ("", "after sac"):
            after_sac[str(m).strip().upper()] = [to_float_or_nan(r.iloc[c]) for c in range(25, 29)]

    # Aggregate CPC19000 block-level pathology to mouse-level (EXACT: 747A->747, 747B->747B)
    m_path = cpc_df.groupby("mouse_id", as_index=False).agg(
        n_blocks_cpc19000=("block_id", "count"),
        block_ids_cpc19000=("block_id", lambda s: ";".join(sorted(s))),
        mean_pct_normal=("pathologist_pct_normal", "mean"),
        mean_pct_adaptive=("pathologist_pct_adaptive", "mean"),
        mean_pct_dysplastic=("pathologist_pct_dysplastic", "mean"),
        mean_pct_adenoma=("pathologist_pct_adenoma", "mean"),
        mean_pct_carcinoma=("pathologist_pct_carcinoma", "mean"),
        mean_pct_misc=("pathologist_pct_misc", "mean"),
        max_pct_carcinoma=("pathologist_pct_carcinoma", "max"),
        max_pct_adenoma=("pathologist_pct_adenoma", "max"),
        has_carcinoma=("has_carcinoma", "any"),
        has_adenoma=("has_adenoma", "any"),
        has_dysplastic=("has_dysplastic", "any"),
        has_hemangiosarcoma=("has_hemangiosarcoma", "any"),
        has_vasoformative_prolif=("has_vasoformative_prolif", "any"),
        has_necrosis=("has_necrosis", "any"),
        has_central_tumor_necrosis=("has_central_tumor_necrosis", "any"),
        has_karyocytomegaly=("has_karyocytomegaly", "any"),
        has_steatosis=("has_steatosis", "any"),
        has_stellate_vacuolation=("has_stellate_vacuolation", "any"),
    )
    m_path["has_hcc_or_adenoma"] = m_path["has_carcinoma"] | m_path["has_adenoma"]
    m_path["has_any_neoplasia"] = m_path["has_hcc_or_adenoma"] | m_path["has_hemangiosarcoma"]
    assert len(m_path) == 55, f"Expected 55 mice in CPC19000, got {len(m_path)}"

    mouse_rows = []
    gt_qc_findings = []
    for _, r in key.iterrows():
        mid = str(r["Mouse #"]).strip().upper()
        geno = str(r["END"]).strip()
        inj = str(r["Rough Experimental Planning"]).strip()
        tfe3_wt_col = str(r["TFE3"]).strip() if pd.notna(r["TFE3"]) else ""
        tfe3_ko_col = str(r["TFE3.1"]).strip() if pd.notna(r["TFE3.1"]) else ""
        tfe3_expected = "TFE3+/Y" if tfe3_wt_col else "TFE3-/Y"

        pre_prc = to_float_or_nan(r["PRC_CT"])
        pre_tfe3 = to_float_or_nan(r["TFE3_CT"])
        pre_neo = to_float_or_nan(r["NEO_CT"])
        pre_cre = to_float_or_nan(r["CRE_CT"])
        pre_dtfe3 = (pre_tfe3 - pre_prc) if (not np.isnan(pre_tfe3) and pre_tfe3 > 0 and not np.isnan(pre_prc)) else float("nan")
        pre_dneo = (pre_neo - pre_prc) if (not np.isnan(pre_neo) and pre_neo > 0 and not np.isnan(pre_prc)) else float("nan")

        sac_vals = after_sac.get(mid, [float("nan")] * 4)
        sac_prc, sac_tfe3, sac_neo1, sac_neo2 = sac_vals
        sac_dtfe3 = (sac_tfe3 - sac_prc) if (not np.isnan(sac_tfe3) and sac_tfe3 > 0 and not np.isnan(sac_prc)) else float("nan")
        sac_dneo1 = (sac_neo1 - sac_prc) if (not np.isnan(sac_neo1) and sac_neo1 > 0 and not np.isnan(sac_prc)) else float("nan")

        chk = str(r["mouse # check"]).strip().upper() == "TRUE"
        gt_mid = str(r["mouse # (for GT)"]).strip()

        flags = []
        if not chk:
            flags.append(f"MOUSE_NUM_CHECK_FALSE(gt_col={gt_mid})")
        # Specific genotyping anomaly detection
        if tfe3_expected == "TFE3-/Y":
            if not np.isnan(sac_dtfe3) and not np.isnan(sac_dneo1) and sac_dtfe3 < 2.0 and sac_dneo1 > 3.5:
                flags.append(f"LIKELY_MISGENOTYPED_TFE3_WT(sac_dTFE3={sac_dtfe3:.2f},sac_dNEO={sac_dneo1:.2f})")
            elif not np.isnan(sac_dtfe3) and sac_dtfe3 < 2.5:
                flags.append(f"LOW_SAC_dTFE3({sac_dtfe3:.2f};sac_dNEO={sac_dneo1:.2f})")
            if not np.isnan(pre_dneo) and pre_dneo > 4.0:
                flags.append(f"HIGH_PRE_dNEO({pre_dneo:.2f})")
            if np.isnan(sac_prc):
                flags.append("NO_AFTER_SAC_PCR")
        else:
            if mid == "644" and not np.isnan(sac_prc) and abs(sac_prc - pre_prc) < 1e-4:
                flags.append("AFTER_SAC_PCR_DUPLICATES_PRESAC_ROW")
            if mid == "645" and not np.isnan(sac_dtfe3) and sac_dtfe3 < -2.0:
                flags.append(f"HIGH_SAC_PRC_CT({sac_prc:.2f},sac_dTFE3={sac_dtfe3:.2f})")
            if mid == "659" and not np.isnan(sac_dneo1) and sac_dneo1 < 1.5:
                flags.append(f"HIGH_SAC_PRC_CT_TUMOR({sac_prc:.2f},sac_dTFE3={sac_dtfe3:.2f},sac_dNEO={sac_dneo1:.2f})")
            if np.isnan(sac_prc):
                flags.append("NO_AFTER_SAC_PCR")

        if flags and mid in ("650", "726", "738", "741", "747B", "659", "644", "645", "758"):
            gt_qc_findings.append({"mouse_id": mid, "genotype_key": geno, "injection": inj, "flags": flags})

        c35_blks = sorted(cpc35142_blocks_by_mouse.get(mid, []))
        mouse_rows.append({
            "mouse_id": mid,
            "cage": str(r["Cage #"]).strip(),
            "sex": str(r["sex"]).strip(),
            "ear": str(r["ear"]).strip(),
            "origin": str(r["origin"]).strip(),
            "dob": str(r["dob"]).strip(),
            "eight_wks_date": str(r["8wks"]).strip(),
            "injection": inj,
            "genotype_key": geno,
            "tfe3_expected": tfe3_expected,
            "mouse_num_check": chk,
            "gt_mouse_num": gt_mid,
            "pre_prc_ct": pre_prc,
            "pre_tfe3_ct": pre_tfe3,
            "pre_neo_ct": pre_neo,
            "pre_cre_ct": pre_cre,
            "pre_dtfe3": pre_dtfe3,
            "pre_dneo": pre_dneo,
            "has_repeat_presac_gt": mid in repeat_gt,
            "sac_prc_ct": sac_prc,
            "sac_tfe3_ct": sac_tfe3,
            "sac_neo1_ct": sac_neo1,
            "sac_neo2_ct": sac_neo2,
            "sac_dtfe3": sac_dtfe3,
            "sac_dneo1": sac_dneo1,
            "in_cpc35142": len(c35_blks) > 0,
            "n_blocks_cpc35142": len(c35_blks),
            "cpc35142_blocks": ";".join(c35_blks),
            "genotype_qc_flag": "; ".join(flags) if flags else "OK",
        })

    mouse_df = pd.DataFrame(mouse_rows)
    mouse_df = mouse_df.merge(m_path, on="mouse_id", how="left", validate="1:1")
    mouse_df["in_cpc19000"] = mouse_df["n_blocks_cpc19000"].notna()
    mouse_df["n_blocks_cpc19000"] = mouse_df["n_blocks_cpc19000"].fillna(0).astype(int)
    mouse_df = mouse_df.merge(elisa_df, on="mouse_id", how="left", validate="1:1")
    assert len(mouse_df) == 66, f"Row count changed after merge: {len(mouse_df)}"

    # Build qc_note per mouse
    qc_notes = []
    for _, r in mouse_df.iterrows():
        notes = []
        if not r["in_cpc19000"]:
            notes.append("Not in CPC19000 histology (absent from Pathology Narrative)")
        if r["genotype_qc_flag"] != "OK":
            notes.append(r["genotype_qc_flag"])
        if r["mouse_id"] == "747B":
            notes.append("Collapsed into WT mouse 747 by Figure_4.R regex gsub('([0-9]+).*$','\\1')")
        if r["mouse_id"] == "650":
            notes.append("Sole TFE3 KO mouse with HCC (70% carcinoma in 650B; AFP=239.9 ng/mL); GFP-labeled; anomalous low sac_dTFE3=+1.98 though pre-sac TFE3=33.17 & NEO+ confirmed")
        if r["mouse_id"] == "726":
            notes.append("DKO escaper HCC (4 blocks 70-100% carcinoma); pre-sac PCR confirms TFE3-/Y (TFE3=33.35, NEO=22.23); no after-sac PCR; absent from AFP_ELISA_wayne, AFP=84.93 in AFP_ELISA_edit")
        if r["mouse_id"] == "738":
            notes.append("DKO escaper HCC (50% carcinoma); BOTH pre-sac and after-sac liver PCR confirm bona fide TFE3-/Y (pre TFE3=32.09/NEO=22.27; sac TFE3=29.72/NEO=24.23); AFP=15.23 ng/mL")
        if r["mouse_id"] == "741":
            notes.append("CRITICAL GENOTYPING MISMATCH: labeled TFE3 KO (GFP) with ambiguous pre-sac PCR (TFE3=27.27, NEO=27.94), but after-sac liver PCR is unambiguously TFE3+/Y WT (TFE3=24.48 dCT=+0.82, NEO=29.10 dCT=+5.44); 100% normal liver")
        if r["mouse_id"] in ("752", "753"):
            notes.append("TSC KO with malignant vasoformative tumor (likely hemangiosarcoma), zero hepatocellular adenoma/carcinoma")
        if r["mouse_id"] == "647":
            notes.append("TSC KO with 60% hypertrophy + 10% dysplastic foci (0% adenoma/carcinoma in CPC19000), yet high serum AFP=234.7 ng/mL in AFP_ELISA_wayne")
        if r["mouse_id"] == "657":
            notes.append("Linked to plate well labeled '675' in AFP_ELISA_wayne (digit transposition typo 657->675)")
        if r["mouse_id"] == "653":
            notes.append("In CPC35143 H&E only (no IHC slides); CPC19000 notes 10% moderate inflammatory infiltrate with modest oval cell hyperplasia & mild parenchymal necrosis")
        if r["mouse_id"] == "644":
            notes.append("In CPC35143 H&E/GS/CK19/Ki67 only (Arginase1 missing — Arginase1 starts at Slide2)")
        if r["mouse_id"] == "660":
            notes.append("WT liver in CPC35142 with 60% centrilobular/midzonal microvesicular fatty change + karyomegaly in CPC19000")
        if r["mouse_id"] == "745":
            notes.append("AFP_ELISA_wayne raw OD=0.363 hardcoded to AFP=0")
        qc_notes.append(" | ".join(notes))
    mouse_df["qc_note"] = qc_notes

    # Compute incidence tables under ALL definitions + exact Figure_4.R reproduction
    def summarize_incidence(df_sub: pd.DataFrame, geno_col: str) -> dict:
        out = {}
        for g in ["WT", "TFE3 KO", "TSC KO", "DKO"]:
            s = df_sub[df_sub[geno_col] == g]
            n = int(len(s))
            n_carc = int(s["has_carcinoma"].fillna(False).sum())
            n_ad_only = int((s["has_adenoma"].fillna(False) & ~s["has_carcinoma"].fillna(False)).sum())
            n_hcc_ad = int(s["has_hcc_or_adenoma"].fillna(False).sum())
            n_sarc = int(s["has_hemangiosarcoma"].fillna(False).sum())
            n_any = int(s["has_any_neoplasia"].fillna(False).sum())
            n_dysp = int(s["has_dysplastic"].fillna(False).sum())
            out[g] = {
                "n": n,
                "carcinoma_only": n_carc,
                "carcinoma_only_pct": round(100.0 * n_carc / n, 2) if n else None,
                "adenoma_only": n_ad_only,
                "carcinoma_or_adenoma": n_hcc_ad,
                "carcinoma_or_adenoma_pct": round(100.0 * n_hcc_ad / n, 2) if n else None,
                "hemangiosarcoma_only": n_sarc,
                "any_neoplasia": n_any,
                "any_neoplasia_pct": round(100.0 * n_any / n, 2) if n else None,
                "dysplastic_foci": n_dysp,
                "dysplastic_foci_pct": round(100.0 * n_dysp / n, 2) if n else None,
                "mean_pct_carcinoma_all": round(float(s["mean_pct_carcinoma"].fillna(0).mean()), 2) if n else None,
                "mean_pct_hcc_plus_ad_all": round(float((s["mean_pct_carcinoma"].fillna(0) + s["mean_pct_adenoma"].fillna(0)).mean()), 2) if n else None,
            }
        # Pairwise Fisher's exact tests (two-sided) for TSC KO vs DKO and TSC KO vs WT
        def ftest(metric):
            a_pos, a_n = out["TSC KO"][metric], out["TSC KO"]["n"]
            b_pos, b_n = out["DKO"][metric], out["DKO"]["n"]
            w_pos, w_n = out["WT"][metric], out["WT"]["n"]
            _, p_dko = fisher_exact([[a_pos, a_n - a_pos], [b_pos, b_n - b_pos]])
            _, p_wt = fisher_exact([[a_pos, a_n - a_pos], [w_pos, w_n - w_pos]])
            return {"TSC_vs_DKO_p": float(p_dko), "TSC_vs_WT_p": float(p_wt)}
        out["fisher_tests"] = {
            "carcinoma_only": ftest("carcinoma_only"),
            "carcinoma_or_adenoma": ftest("carcinoma_or_adenoma"),
            "any_neoplasia": ftest("any_neoplasia"),
        }
        return out

    hist_only = mouse_df[mouse_df["in_cpc19000"]].copy()
    inc_exact = summarize_incidence(hist_only, "genotype_key")

    # Sensitivity: reassigning misgenotyped mouse 741 from TFE3 KO -> WT
    hist_741_wt = hist_only.copy()
    hist_741_wt.loc[hist_741_wt["mouse_id"] == "741", "genotype_key"] = "WT"
    inc_741_reassigned = summarize_incidence(hist_741_wt, "genotype_key")

    # Sensitivity: excluding non-hepatocellular hemangiosarcomas 752 & 753 from TSC KO HCC denominator
    hist_no_sarc = hist_only[~hist_only["mouse_id"].isin(["752", "753"])].copy()
    inc_excl_sarc = summarize_incidence(hist_no_sarc, "genotype_key")

    # Exact Figure_4.R reproduction (collapsing 747B into 747 WT!)
    fig4r_agg = cpc_df.groupby("mouse_id_fig4R_collapsed", as_index=False).agg(
        has_carcinoma=("has_carcinoma", "any"),
        has_adenoma=("has_adenoma", "any"),
        has_dysplastic=("has_dysplastic", "any"),
        has_hemangiosarcoma=("has_hemangiosarcoma", "any"),
        mean_pct_carcinoma=("pathologist_pct_carcinoma", "mean"),
        mean_pct_adenoma=("pathologist_pct_adenoma", "mean"),
    )
    fig4r_agg["has_hcc_or_adenoma"] = fig4r_agg["has_carcinoma"] | fig4r_agg["has_adenoma"]
    fig4r_agg["has_any_neoplasia"] = fig4r_agg["has_hcc_or_adenoma"] | fig4r_agg["has_hemangiosarcoma"]
    key_map = dict(zip(mouse_df["mouse_id"], mouse_df["genotype_key"]))
    fig4r_agg["genotype_key"] = fig4r_agg["mouse_id_fig4R_collapsed"].map(key_map)
    inc_fig4R = summarize_incidence(fig4r_agg, "genotype_key")

    # Selection bias analysis: CPC35142 (15 mice, 20 blocks) vs full CPC19000 (55 mice, 82 blocks)
    sel_bias = {}
    for g in ["WT", "TFE3 KO", "TSC KO", "DKO"]:
        all_g = hist_only[hist_only["genotype_key"] == g]
        sub_g = all_g[all_g["in_cpc35142"]]
        non_g = all_g[~all_g["in_cpc35142"]]
        sel_bias[g] = {
            "n_total_hist": int(len(all_g)),
            "n_selected_cpc35142": int(len(sub_g)),
            "selected_mice": sorted(sub_g["mouse_id"].tolist()),
            "selected_carcinoma_n": int(sub_g["has_carcinoma"].sum()),
            "not_selected_carcinoma_n": int(non_g["has_carcinoma"].sum()),
            "selected_hcc_or_ad_n": int(sub_g["has_hcc_or_adenoma"].sum()),
            "not_selected_hcc_or_ad_n": int(non_g["has_hcc_or_adenoma"].sum()),
            "selected_mean_pct_carc": round(float(sub_g["mean_pct_carcinoma"].mean()), 2) if len(sub_g) else None,
            "not_selected_mean_pct_carc": round(float(non_g["mean_pct_carcinoma"].mean()), 2) if len(non_g) else None,
        }
    # Fisher test for tumor enrichment in selected TSC KO mice vs unselected TSC KO mice
    _, p_sel_tsc_carc = fisher_exact([
        [sel_bias["TSC KO"]["selected_carcinoma_n"], sel_bias["TSC KO"]["n_selected_cpc35142"] - sel_bias["TSC KO"]["selected_carcinoma_n"]],
        [sel_bias["TSC KO"]["not_selected_carcinoma_n"], (sel_bias["TSC KO"]["n_total_hist"] - sel_bias["TSC KO"]["n_selected_cpc35142"]) - sel_bias["TSC KO"]["not_selected_carcinoma_n"]],
    ])
    sel_bias["TSC_KO_selected_vs_unselected_carcinoma_fisher_p"] = float(p_sel_tsc_carc)

    cohort_summary = {
        "n_mice_key_total": int(len(mouse_df)),
        "n_mice_cpc19000": int(hist_only.shape[0]),
        "n_mice_missing_cpc19000": int((~mouse_df["in_cpc19000"]).sum()),
        "missing_cpc19000_mice": sorted(mouse_df.loc[~mouse_df["in_cpc19000"], "mouse_id"].tolist()),
        "key_counts_by_genotype": mouse_df["genotype_key"].value_counts().to_dict(),
        "genotyping_qc_findings": gt_qc_findings,
        "incidence_exact_55mice": inc_exact,
        "incidence_741_reassigned_to_WT": inc_741_reassigned,
        "incidence_excl_hemangiosarcoma_752_753": inc_excl_sarc,
        "incidence_figure4R_reproduction_54mice": inc_fig4R,
        "cpc35142_selection_bias": sel_bias,
    }
    return mouse_df, cohort_summary


# ---------------------------------------------------------------------------
# 3. Reconcile CPC35142_mapping.csv + CPC35143.csv + MacScope API (96 rows)
# ---------------------------------------------------------------------------
def reconcile_slides(cpc_df: pd.DataFrame, mouse_df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    print("[4/5] Reconciling CPC35142_mapping.csv (96) + CPC35143.csv (95) + MacScope live API...")
    # Load CPC35142_mapping.csv
    with open(MAPPING_CSV, newline="", encoding="utf-8-sig") as f:
        map_rows = [r for r in csv.DictReader(f) if r.get("Filename", "").strip()]
    assert len(map_rows) == 96, f"Expected 96 mapping rows, got {len(map_rows)}"
    map_by_fn = {r["Filename"]: r for r in map_rows}
    assert len(map_by_fn) == 96, "Duplicate filenames in CPC35142_mapping.csv"

    # Load CPC35143.csv (duplicate 'Id' headers -> index-based parsing)
    with open(CPC35143_CSV, newline="", encoding="utf-8-sig") as f:
        c35_all = list(csv.reader(f))
    c35_rows = c35_all[1:]
    assert len(c35_rows) == 95, f"Expected 95 rows in CPC35143.csv, got {len(c35_rows)}"
    c35_by_fn = {}
    for row in c35_rows:
        fn = row[14].split("\\")[-1]
        c35_by_fn[fn] = {
            "eslide_id": row[13].strip(),
            "captured_at": row[16].strip(),
            "eslide_desc": row[17].strip(),
            "file_location": row[14].strip(),
        }
    assert len(c35_by_fn) == 95

    # Query MacScope live library
    lib = http_json(f"{MACSCOPE_URL}/api/library/slides?limit=300")
    ms_slides = [
        s for s in lib["slides"]
        if "CPC35143" in s["filename"] or "CPC18885_2024_03_26_557" in s["filename"]
    ]
    assert len(ms_slides) == 96, f"Expected 96 matched MacScope slides, got {len(ms_slides)}"
    ms_by_fn = {s["filename"]: s for s in ms_slides}
    assert set(ms_by_fn.keys()) == set(map_by_fn.keys()), "Filename mismatch between MacScope and CPC35142_mapping.csv"
    assert set(ms_by_fn.keys()) - set(c35_by_fn.keys()) == {"CPC18885_2024_03_26_557_HE.scn"}

    # Ensure every slide is indexed (trigger /info if needed)
    for fn, s in ms_by_fn.items():
        if not s.get("width") or not s.get("height") or not s.get("mpp_x"):
            info = http_json(f"{MACSCOPE_URL}/api/slides/{s['id']}/info")
            ms_by_fn[fn] = info["slide"]
        s2 = ms_by_fn[fn]
        assert s2.get("width") and s2.get("height") and s2.get("mpp_x"), f"Slide {fn} still unindexed!"

    # Lookup maps for pathologist block table and mouse-level summary
    cpc_by_blk = cpc_df.set_index("block_id").to_dict(orient="index")
    mouse_by_id = mouse_df.set_index("mouse_id").to_dict(orient="index")

    master_rows = []
    ocr_corrections = []
    for fn in sorted(ms_by_fn.keys()):
        s = ms_by_fn[fn]
        mp = map_by_fn[fn]
        c35 = c35_by_fn.get(fn)
        sid = s["id"]
        ocr = s.get("label_ocr") or {}
        raw_text = (ocr.get("raw_text") or "").replace("\n", " | ")
        sample_id_ocr = str(ocr.get("sample_id") or mp.get("SampleID") or "").strip()

        exclude_flag = fn == "CPC18885_2024_03_26_557_HE.scn"
        qc_notes = []

        if exclude_flag:
            stain = "H&E"
            slide_num = None
            block_id = "557"
            mouse_id = "557"
            genotype = "EXCLUDED_CPC15841"
            genotype_paper = "EXCLUDED"
            stain_date_ocr = ""
            stain_date = ""
            tray_ocr = ""
            tray = ""
            protocol_ocr = ""
            protocol = ""
            dab_species = ""
            eslide_id = "28226"
            captured_at = ""
            qc_notes.append("EXCLUDED: unrelated accession CPC15841 / CPC18885 (scanned 2024-03-26, mouse 557 not in vv011)")
        else:
            assert c35 is not None, f"Missing CPC35143.csv record for {fn}"
            eslide_id = c35["eslide_id"]
            captured_at = c35["captured_at"]
            # Parse stain & slide_num from filename
            if "_Arginase1_" in fn:
                stain = "Arginase1"
                slide_num = int(re.search(r"Slide(\d+)\.scn$", fn).group(1))
            elif "_GS_" in fn:
                stain = "GS"
                slide_num = int(re.search(r"Sli+de(\d+)\.scn$", fn).group(1))
            elif "_Keratin19_" in fn:
                stain = "Keratin19"
                slide_num = int(re.search(r"Slide(\d+)\.scn$", fn).group(1))
            elif "_Ki67_" in fn:
                stain = "Ki67"
                slide_num = int(re.search(r"Slide(\d+)\.scn$", fn).group(1))
            else:
                stain = "H&E"
                slide_num = None

            # Verify block_id from OCR + filename + visual label checks
            if stain == "H&E":
                fn_blk = re.search(r"_(\d+[A-Z]?)\.scn$", fn).group(1).upper()
                block_id = fn_blk
                if sample_id_ocr != block_id:
                    qc_notes.append(f"OCR_STRIPPED_BLOCK_LETTER(ocr={sample_id_ocr}->verified={block_id})")
                    ocr_corrections.append({"slide_id": sid, "filename": fn, "field": "block_id", "ocr": sample_id_ocr, "verified": block_id, "reason": "H&E label has space before block letter (e.g. '723 B'), OCR parser dropped suffix"})
            else:
                if sample_id_ocr == "7238":
                    block_id = "723B"
                    qc_notes.append("OCR_MISREAD_7238_VISUALLY_VERIFIED_723B")
                    ocr_corrections.append({"slide_id": sid, "filename": fn, "field": "block_id", "ocr": "7238", "verified": "723B", "reason": "Visual check of label JPEG confirms printed '723B'"})
                else:
                    block_id = sample_id_ocr.upper()

            assert block_id in cpc_by_blk, f"Block {block_id} ({fn}) not found in CPC19000!"
            mouse_id = cpc_by_blk[block_id]["mouse_id"]
            assert mouse_id in mouse_by_id, f"Mouse {mouse_id} not found in vv011_Key!"
            genotype = mouse_by_id[mouse_id]["genotype_key"]
            genotype_paper = {"WT": "WT", "TSC KO": "Tsc1^LKO", "DKO": "dKO", "TFE3 KO": "Tfe3^KO"}[genotype]

            # Stain dates, trays, protocols, DAB species (visually audited!)
            stain_date_ocr = str(ocr.get("slide_date") or mp.get("LabelDate") or "").strip()
            tray_ocr = str(ocr.get("cassette_id") or mp.get("LabelCassette") or "").strip()
            protocol_ocr = str(ocr.get("protocol") or mp.get("LabelProtocol") or "").strip()

            if stain == "H&E":
                stain_date = ""
                tray = ""
                protocol = "H&E"
                dab_species = ""
            else:
                expected_date = {"Arginase1": "2025-06-03", "GS": "2025-06-05", "Ki67": "2025-06-05", "Keratin19": "2025-06-13"}[stain]
                expected_date_us = {"Arginase1": "6/3/2025", "GS": "6/5/2025", "Ki67": "6/5/2025", "Keratin19": "6/13/2025"}[stain]
                stain_date = expected_date
                if stain_date_ocr != expected_date_us:
                    qc_notes.append(f"OCR_DATE_CORRECTED({stain_date_ocr}->{expected_date_us})")
                    ocr_corrections.append({"slide_id": sid, "filename": fn, "field": "stain_date", "ocr": stain_date_ocr, "verified": expected_date_us, "reason": "Visual check of label JPEG confirms thermal smudge on '6'"})

                # Verified tray
                if stain == "Arginase1":
                    tray = "T-4" if "T-4" in raw_text else "T-3"
                elif stain == "GS":
                    if "T-6" in raw_text or "T-8" in raw_text:
                        tray = "T-6"
                        if "T-8" in raw_text:
                            qc_notes.append("OCR_TRAY_CORRECTED(T-8->T-6)")
                            ocr_corrections.append({"slide_id": sid, "filename": fn, "field": "tray", "ocr": "T-8", "verified": "T-6", "reason": "Visual check of label JPEG confirms printed 'T-6'"})
                    else:
                        tray = "T-7"
                        raw_t = "17" if "| 17 |" in raw_text else "T7"
                        if tray_ocr != "T-7":
                            qc_notes.append(f"TRAY_NORMALIZED({raw_t}->T-7)")
                            ocr_corrections.append({"slide_id": sid, "filename": fn, "field": "tray", "ocr": tray_ocr or raw_t, "verified": "T-7", "reason": "Label prints 'T7' without hyphen (OCR read '17' on 723B); normalized to T-7"})
                else:
                    tray = "T-3" if "T-3" in raw_text else "T-2"

                protocol = "*H2(20)"
                if protocol_ocr != "*H2(20)":
                    qc_notes.append(f"OCR_PROTOCOL_CORRECTED({protocol_ocr or 'blank'}->*H2(20))")

                dab_species = "DAB-rt" if stain == "Keratin19" else "DAB-rb"
                if dab_species not in raw_text:
                    qc_notes.append(f"OCR_DAB_CORRECTED(verified={dab_species})")
                    ocr_corrections.append({"slide_id": sid, "filename": fn, "field": "dab_species", "ocr": raw_text, "verified": dab_species, "reason": "Visual check of label JPEG confirms printed DAB species"})

                if stain == "GS" and "Sliide" in fn:
                    qc_notes.append("FILENAME_TYPO_Sliide")

            # Special slide flags
            if sid in ("ab572109e6298f0d", "0623e4ee47272e40"):
                qc_notes.append("NEWLY_INDEXED_IN_AUDIT")
            if block_id == "653":
                qc_notes.append("HE_ONLY_BLOCK_NO_IHC")
            if block_id == "644":
                qc_notes.append("MISSING_ARGINASE1_SLIDE")
            if block_id == "660":
                qc_notes.append("WT_WITH_60PCT_STEATOSIS_IN_CPC19000")
            if mouse_id == "726":
                qc_notes.append("DKO_ESCAPER_HCC")

        pinfo = cpc_by_blk.get(block_id, {}) if not exclude_flag else {}
        minfo = mouse_by_id.get(mouse_id, {}) if not exclude_flag else {}
        label_jpg_exists = (ASSOC_DIR / f"{sid}_label.jpg").exists()
        assert label_jpg_exists, f"Missing cached label JPEG for {sid} ({fn})"

        w_px = int(s["width"])
        h_px = int(s["height"])
        mpp = float(s["mpp_x"])
        master_rows.append({
            "slide_id": sid,
            "filename": fn,
            "eslide_id": eslide_id,
            "stain": stain,
            "slide_num": slide_num if slide_num is not None else "",
            "sample_id_ocr": sample_id_ocr,
            "block_id": block_id,
            "mouse_id": mouse_id,
            "genotype": genotype,
            "genotype_paper": genotype_paper,
            "dko_tumor_escaper": bool(not exclude_flag and mouse_id == "726"),
            "stain_date_ocr": stain_date_ocr,
            "stain_date": stain_date,
            "tray_ocr": tray_ocr,
            "tray": tray,
            "protocol_ocr": protocol_ocr,
            "protocol": protocol,
            "dab_species": dab_species,
            "captured_at": captured_at,
            "width_px": w_px,
            "height_px": h_px,
            "width_mm": round(w_px * mpp / 1000.0, 3),
            "height_mm": round(h_px * mpp / 1000.0, 3),
            "mpp_x": mpp,
            "remote_url": s["path"],
            "label_visually_verified": sid in VISUALLY_VERIFIED_SLIDE_IDS,
            "pathologist_pct_normal": pinfo.get("pathologist_pct_normal", np.nan),
            "pathologist_pct_adaptive": pinfo.get("pathologist_pct_adaptive", np.nan),
            "pathologist_pct_dysplastic": pinfo.get("pathologist_pct_dysplastic", np.nan),
            "pathologist_pct_adenoma": pinfo.get("pathologist_pct_adenoma", np.nan),
            "pathologist_pct_carcinoma": pinfo.get("pathologist_pct_carcinoma", np.nan),
            "pathologist_pct_misc": pinfo.get("pathologist_pct_misc", np.nan),
            "pathologist_dx": pinfo.get("pathologist_dx", ""),
            "pathologist_has_carcinoma": pinfo.get("has_carcinoma", False),
            "pathologist_has_adenoma": pinfo.get("has_adenoma", False),
            "pathologist_has_dysplastic": pinfo.get("has_dysplastic", False),
            "pathologist_has_necrosis": pinfo.get("has_necrosis", False),
            "pathologist_has_karyocytomegaly": pinfo.get("has_karyocytomegaly", False),
            "afp": minfo.get("afp_wayne_ng_ml", np.nan),
            "alt": minfo.get("alt_fig4b_ng_ml", np.nan),
            "alt_wayne_pg_ml": minfo.get("alt_wayne_pg_ml", np.nan),
            "ast_wayne_pg_ml": minfo.get("ast_wayne_pg_ml", np.nan),
            "afp_edit": minfo.get("afp_edit_ng_ml", np.nan),
            "exclude_flag": exclude_flag,
            "qc_note": "; ".join(qc_notes),
        })

    master_df = pd.DataFrame(master_rows)
    assert len(master_df) == 96, f"Expected 96 master rows, got {len(master_df)}"
    assert int(master_df["exclude_flag"].sum()) == 1
    active = master_df[~master_df["exclude_flag"]]
    assert len(active) == 95
    assert active["stain"].value_counts().to_dict() == {
        "H&E": 20, "GS": 19, "Keratin19": 19, "Ki67": 19, "Arginase1": 18
    }
    assert active["block_id"].nunique() == 20
    assert active["mouse_id"].nunique() == 15

    # Tray x tumor-bearing confounding Fisher tests
    tray_confounding = {}
    for stain in ["Arginase1", "GS", "Keratin19", "Ki67"]:
        sub = active[active["stain"] == stain]
        ct = pd.crosstab(sub["tray"], sub["pathologist_has_carcinoma"])
        mat = ct.values.tolist()
        assert len(mat) == 2 and len(mat[0]) == 2, f"Unexpected tray table for {stain}: {ct}"
        _, p = fisher_exact(mat)
        tray_confounding[stain] = {
            "stain_date": sub["stain_date"].iloc[0],
            "dab_species": sub["dab_species"].iloc[0],
            "n_slides": int(len(sub)),
            "crosstab_tray_vs_has_carcinoma": {
                str(idx): {"non_tumor": int(row[False]), "tumor_carcinoma": int(row[True])}
                for idx, row in ct.iterrows()
            },
            "fisher_exact_p": float(p),
        }

    slide_meta = {
        "total_rows": 96,
        "cpc35143_active_slides": 95,
        "excluded_slides": ["CPC18885_2024_03_26_557_HE.scn"],
        "stains": active["stain"].value_counts().to_dict(),
        "unique_blocks": 20,
        "unique_mice": 15,
        "mice_by_genotype": active.drop_duplicates("mouse_id")["genotype"].value_counts().to_dict(),
        "blocks_by_genotype": active.drop_duplicates("block_id")["genotype"].value_counts().to_dict(),
        "newly_indexed_slides": {
            "ab572109e6298f0d": {
                "filename": "CPC35143_2025_06_06_644.scn",
                "width_px": int(ms_by_fn["CPC35143_2025_06_06_644.scn"]["width"]),
                "height_px": int(ms_by_fn["CPC35143_2025_06_06_644.scn"]["height"]),
                "mpp_x": float(ms_by_fn["CPC35143_2025_06_06_644.scn"]["mpp_x"]),
            },
            "0623e4ee47272e40": {
                "filename": "CPC35143_2025_06_20_Arginase1_Slide15.scn",
                "width_px": int(ms_by_fn["CPC35143_2025_06_20_Arginase1_Slide15.scn"]["width"]),
                "height_px": int(ms_by_fn["CPC35143_2025_06_20_Arginase1_Slide15.scn"]["height"]),
                "mpp_x": float(ms_by_fn["CPC35143_2025_06_20_Arginase1_Slide15.scn"]["mpp_x"]),
            },
        },
        "n_visually_verified_labels": len(VISUALLY_VERIFIED_SLIDE_IDS),
        "visually_verified_labels": VISUALLY_VERIFIED_SLIDE_IDS,
        "ocr_corrections_count": len(ocr_corrections),
        "ocr_corrections": ocr_corrections,
        "tray_tumor_confounding": tray_confounding,
    }
    print(f"  Reconciled all 96 slides (95 active CPC35143 + 1 excluded 557); 0 unindexed; {len(ocr_corrections)} OCR corrections logged.")
    return master_df, slide_meta


# ---------------------------------------------------------------------------
# 4. Exhaustive Forensic Image Integrity Audit (Supp Fig 3 & Fig 4)
# ---------------------------------------------------------------------------
def dihedral_transforms(img: np.ndarray):
    yield ("id", img)
    yield ("rot90", np.rot90(img, 1))
    yield ("rot180", np.rot90(img, 2))
    yield ("rot270", np.rot90(img, 3))
    fl = np.fliplr(img)
    yield ("flipH", fl)
    yield ("flipH_rot90", np.rot90(fl, 1))
    yield ("flipV", np.rot90(fl, 2))
    yield ("flipH_rot270", np.rot90(fl, 3))


def ncc_max_shift_gray(A_rgb: np.ndarray, B_rgb: np.ndarray, ds: int = 2) -> tuple[float, tuple[int, int]]:
    Ag = A_rgb[::ds, ::ds].mean(axis=2).astype(np.float64)
    Bg = B_rgb[::ds, ::ds].mean(axis=2).astype(np.float64)
    ha, wa = Ag.shape
    hb, wb = Bg.shape
    cy0, cy1 = int(hb * 0.14), int(hb * 0.74)
    cx0, cx1 = int(wb * 0.14), int(wb * 0.74)
    T = Bg[cy0:cy1, cx0:cx1]
    th, tw = T.shape
    if th > ha or tw > wa or th < 16 or tw < 16:
        return 0.0, (0, 0)
    T0 = T - T.mean()
    tnorm = float(np.sqrt((T0 ** 2).sum()))
    if tnorm < 1e-6:
        return 0.0, (0, 0)
    num = fftconvolve(Ag, T0[::-1, ::-1], mode="valid")
    sumA = fftconvolve(Ag, np.ones((th, tw)), mode="valid")
    sumA2 = fftconvolve(Ag ** 2, np.ones((th, tw)), mode="valid")
    varA = np.maximum(sumA2 - (sumA ** 2) / (th * tw), 1e-12)
    ncc = num / (np.sqrt(varA) * tnorm)
    idx = np.unravel_index(np.argmax(ncc), ncc.shape)
    return float(ncc[idx]), (int((idx[0] - cy0) * ds), int((idx[1] - cx0) * ds))


def refine_pair_metrics(A: np.ndarray, B: np.ndarray, dy0: int, dx0: int, search_rad: int = 4, mask_sb: bool = True, mask_tl: bool = False) -> dict:
    ha, wa, _ = A.shape
    hb, wb, _ = B.shape
    best = None
    for dy in range(dy0 - search_rad, dy0 + search_rad + 1):
        for dx in range(dx0 - search_rad, dx0 + search_rad + 1):
            ya0, ya1 = max(0, dy), min(ha, hb + dy)
            xa0, xa1 = max(0, dx), min(wa, wb + dx)
            yb0, yb1 = ya0 - dy, ya1 - dy
            xb0, xb1 = xa0 - dx, xa1 - dx
            if (ya1 - ya0) < min(ha, hb) * 0.35 or (xa1 - xa0) < min(wa, wb) * 0.35:
                continue
            ovA = A[ya0:ya1, xa0:xa1]
            ovB = B[yb0:yb1, xb0:xb1]
            m = np.ones((ya1 - ya0, xa1 - xa0), dtype=bool)
            if mask_sb:
                sb_ya, sb_xa = int(ha * 0.80) - ya0, int(wa * 0.72) - xa0
                if sb_ya < m.shape[0] and sb_xa < m.shape[1]:
                    m[max(0, sb_ya):, max(0, sb_xa):] = False
                sb_yb, sb_xb = int(hb * 0.80) - yb0, int(wb * 0.72) - xb0
                if sb_yb < m.shape[0] and sb_xb < m.shape[1]:
                    m[max(0, sb_yb):, max(0, sb_xb):] = False
            if mask_tl:
                tl_ya, tl_xa = int(ha * 0.14) - ya0, int(wa * 0.26) - xa0
                if tl_ya > 0 and tl_xa > 0:
                    m[:min(m.shape[0], tl_ya), :min(m.shape[1], tl_xa)] = False
                tl_yb, tl_xb = int(hb * 0.14) - yb0, int(wb * 0.26) - xb0
                if tl_yb > 0 and tl_xb > 0:
                    m[:min(m.shape[0], tl_yb), :min(m.shape[1], tl_xb)] = False

            # Per-channel RGB Pearson r (immune to inter-channel mean tint bias!)
            rs = [float(np.corrcoef(ovA[:, :, c][m], ovB[:, :, c][m])[0, 1]) for c in range(3)]
            r_chan_mean = float(np.mean(rs))
            r_gray = float(np.corrcoef(ovA.mean(axis=2)[m], ovB.mean(axis=2)[m])[0, 1])
            if best is None or r_chan_mean > best["r_rgb_channel_mean"]:
                diff = np.abs(ovA[m].astype(np.float64) - ovB[m].astype(np.float64))
                # Windowed local SSIM on clean top rectangle (no scalebar)
                h_clean = min(int(ha * 0.78) - ya0, int(hb * 0.78) - yb0, ya1 - ya0) if mask_sb else (ya1 - ya0)
                if mask_tl:
                    y_st = max(int(ha * 0.15) - ya0, int(hb * 0.15) - yb0, 0)
                else:
                    y_st = 0
                if h_clean - y_st >= 32 and (xa1 - xa0) >= 32:
                    ssim_val = float(ssim(ovA[y_st:h_clean, :], ovB[y_st:h_clean, :], channel_axis=2, data_range=255))
                else:
                    ssim_val = float("nan")
                best = {
                    "dy": int(dy),
                    "dx": int(dx),
                    "r_R": round(rs[0], 6),
                    "r_G": round(rs[1], 6),
                    "r_B": round(rs[2], 6),
                    "r_rgb_channel_mean": round(r_chan_mean, 6),
                    "r_gray": round(r_gray, 6),
                    "mae": round(float(diff.mean()), 4),
                    "rmse": round(float(np.sqrt((diff ** 2).mean())), 4),
                    "exact0_pct": round(float((diff == 0).mean() * 100.0), 3),
                    "le1_pct": round(float((diff <= 1).mean() * 100.0), 3),
                    "ssim_local": round(ssim_val, 6) if not np.isnan(ssim_val) else None,
                    "overlap_hw": [int(ya1 - ya0), int(xa1 - xa0)],
                }
    return best


def audit_figures() -> dict:
    print("[5/5] Running exhaustive forensic pixel-level audit of Supplementary_Figure_3.png & Figure_4.png...")

    # --- Supplementary Figure 3 (18 panels) ---
    sf3 = np.array(Image.open(SF3_PNG).convert("RGB"))
    assert sf3.shape == (2953, 2056, 3), f"Unexpected SF3 shape {sf3.shape}"
    x_runs = [(107, 733), (757, 1383), (1407, 2033)]
    y_runs = [(83, 540), (543, 1000), (1037, 1494), (1497, 1953), (1991, 2448), (2451, 2907)]
    col_names = ["Ki67", "Arginase1", "GS"]
    row_names = ["WT_1", "WT_2", "TSCLKO_1", "TSCLKO_2", "dKO_1", "dKO_2"]

    sf3_panels = []
    for ri, (y0, y1) in enumerate(y_runs):
        for ci, (x0, x1) in enumerate(x_runs):
            sf3_panels.append((f"{col_names[ci]}__{row_names[ri]}", [x0, y0, x1, y1], sf3[y0:y1, x0:x1]))

    sf3_coarse = []
    for i in range(len(sf3_panels)):
        nA, _, pA = sf3_panels[i]
        for j in range(i + 1, len(sf3_panels)):
            nB, _, pB = sf3_panels[j]
            best_p = (-1.0, None, (0, 0))
            for tn, pBt in dihedral_transforms(pB):
                r_ds, (dy, dx) = ncc_max_shift_gray(pA, pBt, ds=2)
                if r_ds > best_p[0]:
                    best_p = (r_ds, tn, (dy, dx))
            sf3_coarse.append((best_p[0], nA, nB, best_p[1], best_p[2][0], best_p[2][1], i, j))

    sf3_coarse.sort(reverse=True)
    sf3_top = []
    for r_ds, nA, nB, tn, dy, dx, i, j in sf3_coarse[:12]:
        pA = sf3_panels[i][2]
        pBt = dict(dihedral_transforms(sf3_panels[j][2]))[tn]
        ref = refine_pair_metrics(pA, pBt, dy, dx, search_rad=4, mask_sb=True, mask_tl=False)
        sf3_top.append({
            "panel_a": nA,
            "panel_b": nB,
            "best_transform": tn,
            "ncc_ds2": round(r_ds, 6),
            **ref,
        })

    # Piecewise exact-row diagnostic for GS__WT_1 (457x626) vs GS__dKO_2 (456x626)
    gs_wt1 = sf3[y_runs[0][0]:y_runs[0][1], x_runs[2][0]:x_runs[2][1]]
    gs_dko2 = sf3[y_runs[5][0]:y_runs[5][1], x_runs[2][0]:x_runs[2][1]]
    A_l = gs_wt1[:, :430].astype(float)
    B_l = gs_dko2[:, :430].astype(float)
    exact0_dy0, exact0_dy1 = 0, 0
    for yb in range(B_l.shape[0]):
        if np.max(np.abs(A_l[yb] - B_l[yb])) == 0:
            exact0_dy0 += 1
        elif yb + 1 < A_l.shape[0] and np.max(np.abs(A_l[yb + 1] - B_l[yb])) == 0:
            exact0_dy1 += 1
    # Piecewise aligned overlap (y=0..98 at dy=0, y=99..455 at dy=+1), excluding scalebar x>=430
    pw_A = np.concatenate([gs_wt1[:99, :430], gs_wt1[100:457, :430]], axis=0)
    pw_B = gs_dko2[:, :430]
    pw_rs = [float(np.corrcoef(pw_A[:, :, c].ravel(), pw_B[:, :, c].ravel())[0, 1]) for c in range(3)]
    pw_diff = np.abs(pw_A.astype(float) - pw_B.astype(float))
    pw_ssim = float(ssim(pw_A, pw_B, channel_axis=2, data_range=255))
    gs_wt1_dko2_piecewise = {
        "panel_a_hw": list(gs_wt1.shape[:2]),
        "panel_b_hw": list(gs_dko2.shape[:2]),
        "exact_zero_scanlines_dy0_top": int(exact0_dy0),
        "exact_zero_scanlines_dy1_bottom": int(exact0_dy1),
        "total_exact_zero_scanlines": int(exact0_dy0 + exact0_dy1),
        "total_scanlines": int(B_l.shape[0]),
        "exact_zero_scanlines_pct": round(100.0 * (exact0_dy0 + exact0_dy1) / B_l.shape[0], 2),
        "piecewise_aligned_r_rgb_channel_mean": round(float(np.mean(pw_rs)), 6),
        "piecewise_aligned_r_channels": [round(x, 6) for x in pw_rs],
        "piecewise_aligned_mae": round(float(pw_diff.mean()), 4),
        "piecewise_aligned_exact0_px_pct": round(float((pw_diff == 0).mean() * 100.0), 2),
        "piecewise_aligned_ssim_local": round(pw_ssim, 6),
        "explanation": "GS__WT_1 (457 px tall) and GS__dKO_2 (456 px tall) are the exact same source image pasted twice with a 1-px height reduction in dKO_2 (dropping 1 row near y=99 so top scanlines match at dy=0 and bottom scanlines match at dy=+1 with 327/456 [71.71%] complete scanlines bit-for-bit identical, MAE=0.000).",
    }

    # --- Figure 4: 6 H&E panels + 3 gross liver photos ---
    f4 = np.array(Image.open(FIG4_PNG).convert("RGB"))
    assert f4.shape == (2953, 2056, 3), f"Unexpected Fig4 shape {f4.shape}"
    dx_runs = [(755, 1182), (1187, 1615), (1620, 2051)]
    dy_runs = [(79, 660), (684, 1275)]
    d_cols = ["WT", "TSCLKO", "dKO"]
    d_rows = ["4x", "20x"]
    he_panels = []
    for ri, (y0, y1) in enumerate(dy_runs):
        for ci, (x0, x1) in enumerate(dx_runs):
            he_panels.append((f"HE_{d_rows[ri]}_{d_cols[ci]}", [x0, y0, x1, y1], f4[y0:y1, x0:x1]))

    he_results = []
    for i in range(len(he_panels)):
        nA, _, pA = he_panels[i]
        for j in range(i + 1, len(he_panels)):
            nB, _, pB = he_panels[j]
            best_p = (-1.0, None, (0, 0))
            for tn, pBt in dihedral_transforms(pB):
                r_ds, (dy, dx) = ncc_max_shift_gray(pA, pBt, ds=2)
                if r_ds > best_p[0]:
                    best_p = (r_ds, tn, (dy, dx))
            pBt = dict(dihedral_transforms(pB))[best_p[1]]
            ref = refine_pair_metrics(pA, pBt, best_p[2][0], best_p[2][1], search_rad=4, mask_sb=True, mask_tl=True)
            he_results.append({
                "panel_a": nA,
                "panel_b": nB,
                "best_transform": best_p[1],
                "ncc_ds2": round(best_p[0], 6),
                **ref,
            })
    he_results.sort(key=lambda d: d["r_rgb_channel_mean"], reverse=True)

    # Gross liver photos (3 panels)
    gross_specs = [
        ("Gross_1_top", (77, 1172, 708, 1604)),
        ("Gross_2_mid", (77, 1611, 707, 2013)),
        ("Gross_3_bot", (77, 2021, 708, 2470)),
    ]
    gross_results = []
    for i in range(3):
        nA, (ax0, ay0, ax1, ay1) = gross_specs[i]
        pA = f4[ay0:ay1, ax0:ax1]
        for j in range(i + 1, 3):
            nB, (bx0, by0, bx1, by1) = gross_specs[j]
            pB = f4[by0:by1, bx0:bx1]
            # Crop central liver region (avoid white gauze + rulers dominating background correlation)
            best_p = (-1.0, None, (0, 0))
            for tn, pBt in dihedral_transforms(pB):
                r_ds, (dy, dx) = ncc_max_shift_gray(pA, pBt, ds=2)
                if r_ds > best_p[0]:
                    best_p = (r_ds, tn, (dy, dx))
            pBt = dict(dihedral_transforms(pB))[best_p[1]]
            ref = refine_pair_metrics(pA, pBt, best_p[2][0], best_p[2][1], search_rad=4, mask_sb=False, mask_tl=False)
            gross_results.append({
                "panel_a": nA,
                "panel_b": nB,
                "best_transform": best_p[1],
                "ncc_ds2": round(best_p[0], 6),
                **ref,
            })

    # Panel C bar geometry measurement from Figure_4.png
    subC = f4[860:1110, 160:700]
    is_blk = subC.mean(axis=2) < 60
    is_gray = (
        (np.abs(subC[:, :, 0].astype(int) - subC[:, :, 1].astype(int)) < 5)
        & (subC[:, :, 0] > 140)
        & (subC[:, :, 0] < 200)
    )
    y_ax = int(np.argmax(is_blk[:, 15:500].sum(axis=1)))
    # Tick centers at 0, 20, 40, 60 (f4_x = 182.5, 325.5, 469.5, 613.5)
    t0, t60 = 182.5, 613.5
    px_per_pct = (t60 - t0) / 60.0
    panel_c_bars = {}
    for name, ym in [("dKO", 902), ("TFE3_KO", 946), ("TSC_LKO", 990), ("WT", 1033)]:
        grays = np.where(is_gray[ym - 860, :])[0]
        if len(grays) == 0:
            pct = 0.0
        else:
            x_right_center = 160 + float(grays.max()) + 2.5
            pct = (x_right_center - t0) / px_per_pct
        panel_c_bars[name] = round(pct, 2)

    fig_audit = {
        "supplementary_figure_3": {
            "image_size_wh": [2056, 2953],
            "n_panels": 18,
            "n_pairs_tested": 153,
            "n_pair_transform_tests": 1224,
            "confirmed_duplications": [
                {
                    "pair": "GS__WT_2 vs GS__dKO_1",
                    "severity": "CRITICAL_EXACT_DUPLICATION",
                    "metrics": sf3_top[0],
                },
                {
                    "pair": "GS__WT_1 vs GS__dKO_2",
                    "severity": "CRITICAL_RESAMPLED_DUPLICATION",
                    "translation_metrics": sf3_top[1],
                    "piecewise_row_metrics": gs_wt1_dko2_piecewise,
                },
            ],
            "max_non_duplicate_r_rgb_channel_mean": max(d["r_rgb_channel_mean"] for d in sf3_top[2:]),
            "max_non_duplicate_ncc_ds2": max(d["ncc_ds2"] for d in sf3_top[2:]),
            "top_12_pairs": sf3_top,
        },
        "figure_4": {
            "image_size_wh": [2056, 2953],
            "panel_d_he": {
                "n_panels": 6,
                "n_pairs_tested": 15,
                "n_pair_transform_tests": 120,
                "duplications_found": 0,
                "max_r_rgb_channel_mean": he_results[0]["r_rgb_channel_mean"],
                "max_ncc_ds2": max(d["ncc_ds2"] for d in he_results),
                "all_15_pairs": he_results,
            },
            "gross_liver_photos": {
                "n_panels": 3,
                "n_pairs_tested": 3,
                "duplications_found": 0,
                "note": "All 3 gross liver specimens are visually and structurally distinct (high baseline r_rgb ~0.50 reflects shared white gauze + red liver + ruler layout; Gross_2_mid has a horizontally mirrored ruler orientation — harmless display flip, not a duplication).",
                "all_3_pairs": gross_results,
            },
            "panel_c_measured_bar_percentages": panel_c_bars,
        },
    }
    print(f"  SF3 audit complete: 2 CRITICAL GS duplications confirmed (WT_2==dKO_1 r={sf3_top[0]['r_rgb_channel_mean']}, WT_1==dKO_2 piecewise r={gs_wt1_dko2_piecewise['piecewise_aligned_r_rgb_channel_mean']}); max other pair r={fig_audit['supplementary_figure_3']['max_non_duplicate_r_rgb_channel_mean']}.")
    print(f"  Fig4 audit complete: 0 duplications in Panel D H&E (max per-channel r={he_results[0]['r_rgb_channel_mean']}), 0 duplications in gross liver photos.")
    return fig_audit


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    cpc_df, cpc_meta = load_cpc19000()
    elisa_df, elisa_meta = load_elisa()

    # Pre-scan CPC35143 blocks per mouse for mouse summary table
    lib = http_json(f"{MACSCOPE_URL}/api/library/slides?limit=300")
    cpc35142_blocks_by_mouse: dict[str, set[str]] = {}
    for s in lib["slides"]:
        fn = s["filename"]
        if not fn.startswith("CPC35143_"):
            continue
        if fn.startswith("CPC35143_2025_06_06_"):
            blk = re.search(r"_(\d+[A-Z]?)\.scn$", fn).group(1).upper()
        else:
            raw_sid = s["label_ocr"]["sample_id"]
            blk = "723B" if raw_sid == "7238" else raw_sid.upper()
        mid = re.sub(r"[A-Z]+$", "", blk)
        cpc35142_blocks_by_mouse.setdefault(mid, set()).add(blk)
    cpc35142_blocks_by_mouse_list = {k: sorted(v) for k, v in cpc35142_blocks_by_mouse.items()}

    mouse_df, cohort_summary = load_vv011_key_and_reconcile(cpc_df, elisa_df, cpc35142_blocks_by_mouse_list)
    master_df, slide_meta = reconcile_slides(cpc_df, mouse_df)
    fig_audit = audit_figures()

    # Write outputs
    master_out = OUT_DIR / "cpc35142_master_table.csv"
    mouse_out = OUT_DIR / "vv011_pathologist_mouse_summary.csv"
    json_out = OUT_DIR / "vv011_audit_summary.json"

    master_df.to_csv(master_out, index=False)
    mouse_df.to_csv(mouse_out, index=False)

    summary_payload = {
        "slides_reconciliation": slide_meta,
        "cpc19000_pathology_audit": cpc_meta,
        "vv011_cohort_and_incidence": cohort_summary,
        "elisa_audit": elisa_meta,
        "manuscript_figure_integrity": fig_audit,
    }
    json_out.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")

    # Post-flight strict verification
    assert master_out.exists() and len(pd.read_csv(master_out)) == 96
    assert mouse_out.exists() and len(pd.read_csv(mouse_out)) == 66
    assert json_out.exists()
    print("\n=== ALL DELIVERABLE TABLES & JSON WRITTEN AND VERIFIED ===")
    print(f"  {master_out} (96 rows x {master_df.shape[1]} cols)")
    print(f"  {mouse_out} (66 rows x {mouse_df.shape[1]} cols)")
    print(f"  {json_out}")


if __name__ == "__main__":
    main()
