#!/usr/bin/env python3
"""
Fetch clean whole-slide overview PNGs for all 95 CPC35143 slides (vv011 cohort:
H&E, Arginase1, GS, Keratin19, Ki67) via MacScope, build serial-section
multi-stain contact sheets, fetch targeted 20x full-resolution (0.27 um/px)
ROI crops, and assemble publication-grade 20x comparative figures.

Usage:
  python3 02_fetch_and_survey_cpc35142.py --fetch-overviews
  python3 02_fetch_and_survey_cpc35142.py --contact-sheets
  python3 02_fetch_and_survey_cpc35142.py --highres-crops --crops-config outputs/crops_20x_spec.json
  python3 02_fetch_and_survey_cpc35142.py --build-20x-figures --crops-config outputs/crops_20x_spec.json
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import io
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(os.environ.get("TSC_PAPER_ROOT", Path(__file__).resolve().parent.parent))
ANALYSIS_DIR = REPO_ROOT / "analysis" / "vv011-ihc-he-cpc35142"
OUTPUTS_DIR = ANALYSIS_DIR / "outputs"
OVERVIEWS_DIR = OUTPUTS_DIR / "overviews"
OVERVIEWS_INDEX_CSV = OVERVIEWS_DIR / "overviews_index.csv"
CROPS_DIR = OUTPUTS_DIR / "crops_20x"
CROPS_INDEX_CSV = CROPS_DIR / "crops_20x_index.csv"
FIGURES_DIR = ANALYSIS_DIR / "figures"
PATHOLOGIST_CSV = REPO_ROOT / "Histology" / "CPC17100" / "CPC19000_Arany-Li_ER_04-23-2024.csv"

MACSCOPE_BASE = os.environ.get("MACSCOPE_BASE", "http://127.0.0.1:8767")
EXPECTED_SLIDE_COUNT = 95
OVERVIEW_MAX_DIM = 1400
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"

STAINS_ORDER = ["HE", "Arginase1", "GS", "Keratin19", "Ki67"]
STAIN_DISPLAY = {
    "HE": "H&E",
    "Arginase1": "Arginase-1",
    "GS": "Glutamine Synthetase (GS)",
    "Keratin19": "Keratin19 (CK19)",
    "Ki67": "Ki67",
}
STAIN_SHORT = {
    "HE": "H&E",
    "Arginase1": "Arginase-1",
    "GS": "GS",
    "Keratin19": "CK19",
    "Ki67": "Ki67",
}

WT_BLOCKS = ["644", "645", "660", "667", "668"]
DKO_NONTUMOR_BLOCKS = ["652", "653", "656", "657", "658"]
TSCKO_BLOCKS = ["659A", "659B", "659D", "720", "723B", "723C", "737A", "737B"]
DKO_ESCAPER_BLOCKS = ["726A", "726C"]
ALL_BLOCKS = WT_BLOCKS + DKO_NONTUMOR_BLOCKS + TSCKO_BLOCKS + DKO_ESCAPER_BLOCKS

BLOCK_TO_GROUP = {
    **{b: "WT" for b in WT_BLOCKS},
    **{b: "dKO_nontumor" for b in DKO_NONTUMOR_BLOCKS},
    **{b: "Tsc1_LKO" for b in TSCKO_BLOCKS},
    **{b: "dKO_escaper_HCC" for b in DKO_ESCAPER_BLOCKS},
}

GROUP_LABELS = {
    "WT": "WT",
    "dKO_nontumor": "dKO (non-tumor)",
    "Tsc1_LKO": "Tsc1^LKO",
    "dKO_escaper_HCC": "dKO escaper HCC",
}

GROUP_COLORS = {
    "WT": "#2B6CB0",
    "dKO_nontumor": "#2F855A",
    "Tsc1_LKO": "#C53030",
    "dKO_escaper_HCC": "#B7791F",
}


def http_get_json(url: str, timeout: int = 60) -> Any:
    req = urllib.request.Request(url, method="GET")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        if resp.status != 200:
            raise RuntimeError(f"GET {url} returned HTTP {resp.status}")
        return json.loads(resp.read().decode("utf-8"))


def fetch_snapshot_png(
    slide_id: str,
    x: int,
    y: int,
    w: int,
    h: int,
    max_dim: int,
    burn_scale_bar: bool = False,
    burn_annotations: bool = False,
    retries: int = 4,
    timeout: int = 120,
) -> bytes:
    """POST to MacScope snapshot endpoint and verify valid PNG response."""
    url = f"{MACSCOPE_BASE}/api/slides/{slide_id}/snapshot"
    payload = json.dumps({
        "x": int(x),
        "y": int(y),
        "w": int(w),
        "h": int(h),
        "max_dim": int(max_dim),
        "format": "png",
        "burn_scale_bar": bool(burn_scale_bar),
        "burn_annotations": bool(burn_annotations),
    }).encode("utf-8")

    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                data=payload,
                headers={"Content-Type": "application/json"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                if resp.status != 200:
                    raise RuntimeError(f"HTTP {resp.status} for slide {slide_id}")
                ct = (resp.headers.get("Content-Type") or "").lower()
                if "png" not in ct:
                    raise RuntimeError(f"Unexpected Content-Type '{ct}' for slide {slide_id}")
                body = resp.read()
                if len(body) < 5_000 or not body.startswith(PNG_MAGIC):
                    raise RuntimeError(
                        f"Invalid PNG payload for slide {slide_id}: len={len(body)}, magic={body[:8]!r}"
                    )
                with Image.open(io.BytesIO(body)) as im:
                    im.verify()
                return body
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                sleep_s = min(15.0, 2.5 * attempt)
                print(
                    f"  [retry {attempt}/{retries}] slide={slide_id} failed ({exc}); sleeping {sleep_s:.1f}s",
                    file=sys.stderr,
                    flush=True,
                )
                time.sleep(sleep_s)
    raise RuntimeError(f"Failed snapshot for slide {slide_id} after {retries} attempts: {last_err}")


def validate_existing_png(path: Path) -> tuple[int, int, int, str] | None:
    if not path.exists():
        return None
    size = path.stat().st_size
    if size < 5_000:
        return None
    try:
        data = path.read_bytes()
        if not data.startswith(PNG_MAGIC):
            return None
        with Image.open(io.BytesIO(data)) as im:
            im.load()
            w, h = im.size
        if w < 64 or h < 64:
            return None
        sha = hashlib.sha256(data).hexdigest()[:12]
        return w, h, size, sha
    except Exception:
        return None


def parse_stain_and_block(slide: dict[str, Any]) -> tuple[str, str, str, str]:
    """Return (stain, block_id, mouse_id, raw_sample_id) strictly verified."""
    fn = str(slide.get("filename") or "")
    raw_sid = str(slide.get("sample_id") or "").strip()
    if "_Arginase1_" in fn:
        stain = "Arginase1"
    elif "_GS_" in fn:
        stain = "GS"
    elif "_Keratin19_" in fn:
        stain = "Keratin19"
    elif "_Ki67_" in fn:
        stain = "Ki67"
    elif re.match(r"^CPC35143_2025_06_06_[0-9A-Z]+\.scn$", fn):
        stain = "HE"
    else:
        raise ValueError(f"Unrecognized CPC35143 filename pattern: {fn}")

    if stain == "HE":
        m = re.search(r"_2025_06_06_([0-9A-Z]+)\.scn$", fn)
        assert m is not None, f"Could not parse block_id from H&E filename: {fn}"
        block_id = m.group(1)
    else:
        block_id = raw_sid.replace(" ", "")
        # Verified OCR typo: Ki67_Slide14 label '723B' read by Apple Vision as '7238'
        if block_id == "7238" and fn == "CPC35143_2025_06_20_Ki67_Slide14.scn":
            block_id = "723B"

    assert block_id in BLOCK_TO_GROUP, f"Unexpected block_id '{block_id}' from {fn} (raw_sid='{raw_sid}')"
    m_mouse = re.match(r"^(\d+)[A-Z]?$", block_id)
    assert m_mouse is not None, f"Cannot extract numeric mouse_id from {block_id}"
    mouse_id = m_mouse.group(1)
    return stain, block_id, mouse_id, raw_sid


def get_cpc35143_slides() -> list[dict[str, Any]]:
    """Fetch all 95 CPC35143 slides from MacScope and initialize any unindexed slide."""
    data = http_get_json(f"{MACSCOPE_BASE}/api/library/slides?limit=200", timeout=30)
    all_slides = list(data.get("slides", []))
    total = int(data.get("total", len(all_slides)))
    offset = len(all_slides)
    while offset < total:
        page = http_get_json(f"{MACSCOPE_BASE}/api/library/slides?limit=200&offset={offset}", timeout=30)
        batch = page.get("slides", [])
        if not batch:
            break
        all_slides.extend(batch)
        offset += len(batch)

    # Strictly include CPC35143 and exclude unrelated CPC18885/557 and CPC59402
    cpc = [s for s in all_slides if str(s.get("filename") or "").startswith("CPC35143_")]
    assert len(cpc) == EXPECTED_SLIDE_COUNT, (
        f"Expected {EXPECTED_SLIDE_COUNT} CPC35143 slides, got {len(cpc)}"
    )

    # Ensure every slide is indexed with valid level-0 dimensions
    refreshed: list[dict[str, Any]] = []
    for s in cpc:
        if not s.get("indexed") or not s.get("width") or not s.get("height"):
            print(f"  Initializing unindexed slide {s['id']} ({s['filename']})...", flush=True)
            info = http_get_json(f"{MACSCOPE_BASE}/api/slides/{s['id']}/info", timeout=90)
            s_upd = info.get("slide", info)
            assert s_upd.get("indexed") and s_upd.get("width") and s_upd.get("height"), (
                f"Failed to index slide {s['id']}: {s_upd}"
            )
            refreshed.append(s_upd)
        else:
            refreshed.append(s)

    # Verify uniqueness of (block_id, stain)
    seen: set[tuple[str, str]] = set()
    for s in refreshed:
        stain, block_id, _, _ = parse_stain_and_block(s)
        key = (block_id, stain)
        assert key not in seen, f"Duplicate slide for {key}: {s['filename']}"
        seen.add(key)

    return refreshed


def fetch_one_overview(slide: dict[str, Any], force: bool = False) -> dict[str, Any]:
    stain, block_id, mouse_id, raw_sid = parse_stain_and_block(slide)
    slide_id = slide["id"]
    fn = slide["filename"]
    w0 = int(slide["width"])
    h0 = int(slide["height"])
    mpp_x = float(slide.get("mpp_x") or 0.27)
    mpp_y = float(slide.get("mpp_y") or mpp_x)

    out_dir = OVERVIEWS_DIR / stain
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{block_id}_{stain}_{slide_id}.png"

    cached = None if force else validate_existing_png(out_path)
    if cached is not None:
        ov_w, ov_h, fsize, sha = cached
        status = "cached"
    else:
        body = fetch_snapshot_png(
            slide_id=slide_id,
            x=0,
            y=0,
            w=w0,
            h=h0,
            max_dim=OVERVIEW_MAX_DIM,
            burn_scale_bar=False,
            burn_annotations=False,
        )
        tmp_path = out_path.with_suffix(".png.tmp")
        tmp_path.write_bytes(body)
        os.replace(tmp_path, out_path)
        checked = validate_existing_png(out_path)
        assert checked is not None, f"Post-write validation failed for {out_path}"
        ov_w, ov_h, fsize, sha = checked
        status = "fetched"

    scale_x = w0 / ov_w
    scale_y = h0 / ov_h
    assert abs(scale_x - scale_y) / max(scale_x, scale_y) < 0.02, (
        f"Aspect mismatch on {fn}: level0={w0}x{h0}, overview={ov_w}x{ov_h}"
    )
    scale_factor = 0.5 * (scale_x + scale_y)
    mpp_ov = mpp_x * scale_factor

    return {
        "slide_id": slide_id,
        "filename": fn,
        "block_id": block_id,
        "mouse_id": mouse_id,
        "genotype_group": BLOCK_TO_GROUP[block_id],
        "stain": stain,
        "stain_display": STAIN_DISPLAY[stain],
        "raw_sample_id": raw_sid,
        "level0_w": w0,
        "level0_h": h0,
        "mpp_x": round(mpp_x, 6),
        "mpp_y": round(mpp_y, 6),
        "width_mm": round(w0 * mpp_x / 1000.0, 3),
        "height_mm": round(h0 * mpp_y / 1000.0, 3),
        "overview_w": ov_w,
        "overview_h": ov_h,
        "mpp_overview": round(mpp_ov, 6),
        "scale_factor": round(scale_factor, 4),
        "overview_relpath": str(out_path.relative_to(ANALYSIS_DIR)),
        "overview_path": str(out_path),
        "file_size_bytes": fsize,
        "sha256_12": sha,
        "fetch_status": status,
    }


def run_fetch_overviews(max_workers: int = 2, force: bool = False) -> pd.DataFrame:
    OVERVIEWS_DIR.mkdir(parents=True, exist_ok=True)
    slides = get_cpc35143_slides()
    # Deterministic order: group -> block -> stain
    block_rank = {b: i for i, b in enumerate(ALL_BLOCKS)}
    stain_rank = {st: i for i, st in enumerate(STAINS_ORDER)}
    slides.sort(key=lambda s: (
        block_rank[parse_stain_and_block(s)[1]],
        stain_rank[parse_stain_and_block(s)[0]],
    ))

    print(f"Fetching/verifying {len(slides)} CPC35143 overviews (max_dim={OVERVIEW_MAX_DIM}, workers={max_workers})...", flush=True)
    rows: list[dict[str, Any]] = []
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        fut_map = {ex.submit(fetch_one_overview, s, force): s for s in slides}
        done_n = 0
        for fut in concurrent.futures.as_completed(fut_map):
            rec = fut.result()
            rows.append(rec)
            done_n += 1
            if done_n % 10 == 0 or done_n == len(slides):
                elapsed = time.time() - t0
                print(
                    f"  [{done_n:2d}/{len(slides)}] {rec['block_id']:4s} {rec['stain']:9s} "
                    f"({rec['overview_w']}x{rec['overview_h']}, mpp={rec['mpp_overview']:.2f}) "
                    f"[{rec['fetch_status']}] ({elapsed:.1f}s)",
                    flush=True,
                )

    df = pd.DataFrame(rows)
    df["_br"] = df["block_id"].map(block_rank)
    df["_sr"] = df["stain"].map(stain_rank)
    df = df.sort_values(["_br", "_sr"]).drop(columns=["_br", "_sr"]).reset_index(drop=True)
    assert len(df) == EXPECTED_SLIDE_COUNT, f"Expected {EXPECTED_SLIDE_COUNT} rows, got {len(df)}"
    df.to_csv(OVERVIEWS_INDEX_CSV, index=False)
    print(f"Wrote {OVERVIEWS_INDEX_CSV} ({len(df)} rows).", flush=True)
    return df


def load_pathologist_summaries() -> dict[str, str]:
    """Read blinded pathologist % tumor summaries per block from CPC17100 CSV."""
    if not PATHOLOGIST_CSV.exists():
        return {}
    raw = pd.read_csv(PATHOLOGIST_CSV, header=None)
    hdr_idx = None
    for idx, row in raw.iterrows():
        if str(row.iloc[0]).strip() == "Mouse ID#":
            hdr_idx = int(idx)
            break
    if hdr_idx is None:
        return {}
    df = raw.iloc[hdr_idx + 1:].reset_index(drop=True)
    out: dict[str, str] = {}
    for _, r in df.iterrows():
        bid = str(r.iloc[0] or "").strip()
        if not bid or bid.lower() == "nan":
            continue
        def _num(col_idx: int) -> float:
            v = r.iloc[col_idx]
            try:
                f = float(v)
                return 0.0 if math.isnan(f) else f
            except Exception:
                return 0.0
        pct_norm = _num(1)
        pct_adap = _num(3)
        pct_dysp = _num(5)
        pct_aden = _num(7)
        pct_hcc = _num(9)
        adap_txt = str(r.iloc[4] or "")
        hcc_txt = str(r.iloc[10] or "")
        parts: list[str] = []
        if pct_hcc > 0:
            s = f"{int(pct_hcc)}% HCC"
            if "necrosis" in hcc_txt.lower():
                s += " (nec)"
            parts.append(s)
        if pct_aden > 0:
            parts.append(f"{int(pct_aden)}% aden")
        if pct_dysp > 0:
            parts.append(f"{int(pct_dysp)}% FCA")
        if not parts:
            if "fatty" in adap_txt.lower():
                parts.append(f"{int(pct_adap)}% steatosis")
            elif pct_adap >= 5:
                parts.append(f"{int(pct_norm)}% norm, {int(pct_adap)}% adap")
            else:
                parts.append(f"{int(pct_norm)}% normal")
        out[bid] = "; ".join(parts)
    return out


def trim_outer_glass(im: Image.Image, thresh: int = 244, pad: int = 16) -> tuple[Image.Image, float]:
    """Gently trim pure white outer scanner margin while preserving full tissue shape.
    Returns (cropped_image, kept_fraction_of_max_dim) - note scale per pixel is UNCHANGED!"""
    arr = np.asarray(im.convert("RGB"))
    nonwhite = np.any(arr < thresh, axis=2)
    if nonwhite.sum() < 100:
        return im, 1.0
    ys, xs = np.where(nonwhite)
    y0 = max(0, int(ys.min()) - pad)
    y1 = min(arr.shape[0], int(ys.max()) + pad + 1)
    x0 = max(0, int(xs.min()) - pad)
    x1 = min(arr.shape[1], int(xs.max()) + pad + 1)
    return im.crop((x0, y0, x1, y1)), 1.0


def load_font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidates = (
        [
            "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
            "/System/Library/Fonts/Helvetica.ttc",
            "/Library/Fonts/Arial Bold.ttf",
        ]
        if bold
        else [
            "/System/Library/Fonts/Supplemental/Arial.ttf",
            "/System/Library/Fonts/Helvetica.ttc",
            "/Library/Fonts/Arial.ttf",
        ]
    )
    for p in candidates:
        if Path(p).exists():
            try:
                return ImageFont.truetype(p, size=size)
            except Exception:
                pass
    return ImageFont.load_default()


def build_serial_contact_sheet(
    df: pd.DataFrame,
    sections: list[tuple[str, str, list[str]]],
    title: str,
    subtitle: str,
    out_path: Path,
    cell_w: int = 440,
    cell_h: int = 340,
) -> None:
    """Build a crisp serial-section multi-stain contact sheet (rows=blocks, cols=5 stains)."""
    path_notes = load_pathologist_summaries()
    lookup: dict[tuple[str, str], dict[str, Any]] = {}
    for _, row in df.iterrows():
        lookup[(row["block_id"], row["stain"])] = row.to_dict()

    font_title = load_font(30, bold=True)
    font_sub = load_font(18, bold=False)
    font_col = load_font(22, bold=True)
    font_sec = load_font(20, bold=True)
    font_row = load_font(20, bold=True)
    font_row_sub = load_font(14, bold=False)
    font_tiny = load_font(13, bold=False)
    font_miss = load_font(18, bold=True)

    left_w = 230
    header_h = 128
    sec_h = 40
    pad_x = 12
    pad_y = 10
    margin = 20

    total_rows = sum(len(blks) for _, _, blks in sections)
    total_w = margin * 2 + left_w + len(STAINS_ORDER) * (cell_w + pad_x)
    total_h = (
        margin * 2
        + header_h
        + len(sections) * (sec_h + pad_y)
        + total_rows * (cell_h + pad_y)
    )

    canvas = Image.new("RGB", (total_w, total_h), (255, 255, 255))
    draw = ImageDraw.Draw(canvas)

    # Title block
    draw.text((margin, margin), title, fill=(15, 23, 42), font=font_title)
    draw.text((margin, margin + 38), subtitle, fill=(71, 85, 105), font=font_sub)

    # Column headers
    col_y = margin + 78
    draw.rectangle([margin, col_y, total_w - margin, col_y + 40], fill=(241, 245, 249))
    draw.text((margin + 12, col_y + 8), "Block / Pathologist Dx", fill=(30, 41, 59), font=font_col)
    for ci, st in enumerate(STAINS_ORDER):
        cx = margin + left_w + ci * (cell_w + pad_x)
        label = STAIN_DISPLAY[st]
        bbox = draw.textbbox((0, 0), label, font=font_col)
        tw = bbox[2] - bbox[0]
        draw.text((cx + (cell_w - tw) // 2, col_y + 8), label, fill=(15, 23, 42), font=font_col)

    cur_y = margin + header_h
    for sec_title, sec_hex, block_list in sections:
        # Section banner
        rgb_sec = tuple(int(sec_hex.lstrip("#")[i:i+2], 16) for i in (0, 2, 4))
        tint = tuple(int(0.15 * c + 0.85 * 255) for c in rgb_sec)
        draw.rectangle([margin, cur_y, total_w - margin, cur_y + sec_h], fill=tint)
        draw.rectangle([margin, cur_y, margin + 8, cur_y + sec_h], fill=rgb_sec)
        draw.text((margin + 18, cur_y + 8), sec_title, fill=rgb_sec, font=font_sec)
        cur_y += sec_h + pad_y

        for block_id in block_list:
            # Left row label card
            draw.rectangle(
                [margin, cur_y, margin + left_w - 8, cur_y + cell_h],
                fill=(248, 250, 252),
                outline=(203, 213, 225),
                width=1,
            )
            draw.rectangle([margin, cur_y, margin + 6, cur_y + cell_h], fill=rgb_sec)
            grp = GROUP_LABELS[BLOCK_TO_GROUP[block_id]]
            draw.text((margin + 16, cur_y + 16), f"Block {block_id}", fill=(15, 23, 42), font=font_row)
            draw.text((margin + 16, cur_y + 44), grp, fill=rgb_sec, font=font_row_sub)
            pnote = path_notes.get(block_id, "")
            # Wrap pathologist summary onto multiple lines
            if pnote:
                words = pnote.split()
                lines: list[str] = []
                cur = ""
                for w in words:
                    test = (cur + " " + w).strip()
                    if len(test) > 26 and cur:
                        lines.append(cur)
                        cur = w
                    else:
                        cur = test
                if cur:
                    lines.append(cur)
                for li, ln in enumerate(lines[:5]):
                    draw.text((margin + 16, cur_y + 74 + li * 20), ln, fill=(51, 65, 85), font=font_row_sub)

            # 5 stain tiles
            for ci, st in enumerate(STAINS_ORDER):
                cx = margin + left_w + ci * (cell_w + pad_x)
                cy = cur_y
                rec = lookup.get((block_id, st))
                if rec is None:
                    draw.rectangle(
                        [cx, cy, cx + cell_w, cy + cell_h],
                        fill=(235, 238, 242),
                        outline=(190, 198, 210),
                        width=1,
                    )
                    msg = "NOT AVAILABLE"
                    bb = draw.textbbox((0, 0), msg, font=font_miss)
                    draw.text(
                        (cx + (cell_w - (bb[2] - bb[0])) // 2, cy + cell_h // 2 - 12),
                        msg,
                        fill=(100, 116, 139),
                        font=font_miss,
                    )
                    continue

                draw.rectangle(
                    [cx, cy, cx + cell_w, cy + cell_h],
                    fill=(255, 255, 255),
                    outline=(203, 213, 225),
                    width=1,
                )
                with Image.open(rec["overview_path"]) as im_raw:
                    im_trim, _ = trim_outer_glass(im_raw, thresh=244, pad=18)
                    tw, th = im_trim.size
                    avail_w = cell_w - 14
                    avail_h = cell_h - 32
                    scale = min(avail_w / tw, avail_h / th)
                    new_w = max(1, int(round(tw * scale)))
                    new_h = max(1, int(round(th * scale)))
                    im_res = im_trim.resize((new_w, new_h), Image.Resampling.LANCZOS)
                    px = cx + (cell_w - new_w) // 2
                    py = cy + 6 + (avail_h - new_h) // 2
                    canvas.paste(im_res, (px, py))

                    # Accurate 2 mm scale bar from exact mpp_overview / scale
                    eff_mpp = float(rec["mpp_overview"]) / scale  # um per displayed pixel
                    bar_mm = 2.0
                    bar_px = int(round((bar_mm * 1000.0) / eff_mpp))
                    if bar_px > cell_w * 0.45:
                        bar_mm = 1.0
                        bar_px = int(round((bar_mm * 1000.0) / eff_mpp))
                    if bar_px >= 14:
                        bx1 = cx + cell_w - 12
                        bx0 = bx1 - bar_px
                        by = cy + cell_h - 14
                        draw.rectangle([bx0 - 2, by - 4, bx1 + 2, by + 4], fill=(255, 255, 255))
                        draw.rectangle([bx0, by - 2, bx1, by + 2], fill=(15, 23, 42))
                        draw.text((bx0 - 38, by - 9), f"{int(bar_mm)}mm", fill=(15, 23, 42), font=font_tiny)

                # Bottom-left subtle metadata tag
                tag = f"{rec['width_mm']:.1f}×{rec['height_mm']:.1f}mm | {rec['slide_id'][:6]}"
                draw.text((cx + 8, cy + cell_h - 21), tag, fill=(71, 85, 105), font=font_tiny)

            cur_y += cell_h + pad_y

    out_path.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_path, format="PNG", optimize=True)
    print(f"Saved contact sheet: {out_path} ({canvas.size[0]}x{canvas.size[1]})", flush=True)


def run_contact_sheets() -> None:
    assert OVERVIEWS_INDEX_CSV.exists(), f"Missing {OVERVIEWS_INDEX_CSV}; run --fetch-overviews first"
    df = pd.read_csv(OVERVIEWS_INDEX_CSV)
    assert len(df) == EXPECTED_SLIDE_COUNT, f"Expected {EXPECTED_SLIDE_COUNT} rows in {OVERVIEWS_INDEX_CSV}"

    build_serial_contact_sheet(
        df=df,
        sections=[
            ("WT Control Livers (5 blocks, 5 mice: 644, 645, 660 [steatotic], 667, 668)", GROUP_COLORS["WT"], WT_BLOCKS),
            ("dKO Non-Tumor Livers (5 blocks, 5 mice: 652, 653 [H&E only], 656, 657, 658)", GROUP_COLORS["dKO_nontumor"], DKO_NONTUMOR_BLOCKS),
        ],
        title="CPC35143 (vv011) Serial-Section Multi-Stain Survey: WT vs dKO Non-Tumor Livers",
        subtitle="5 serial stains (H&E, Arginase-1, GS, Keratin19, Ki67) | Unannotated whole-slide overviews (trimmed outer glass only; exact mm scale bars)",
        out_path=FIGURES_DIR / "serial_grid_wt_dko.png",
    )

    build_serial_contact_sheet(
        df=df,
        sections=[
            ("Tsc1^LKO Livers (8 blocks, 4 mice: 659A/B/D, 720, 723B/C, 737A/B — all tumor-bearing)", GROUP_COLORS["Tsc1_LKO"], TSCKO_BLOCKS),
            ("dKO Escaper HCC Liver (2 blocks, 1 mouse: 726A, 726C — rare dKO tumor escaper)", GROUP_COLORS["dKO_escaper_HCC"], DKO_ESCAPER_BLOCKS),
        ],
        title="CPC35143 (vv011) Serial-Section Multi-Stain Survey: Tsc1^LKO & dKO Escaper HCC (726)",
        subtitle="5 serial stains (H&E, Arginase-1, GS, Keratin19, Ki67) | Unannotated whole-slide overviews (trimmed outer glass only; exact mm scale bars)",
        out_path=FIGURES_DIR / "serial_grid_tscko_and_726.png",
    )


def run_highres_crops(config_path: Path, force: bool = False) -> pd.DataFrame:
    assert OVERVIEWS_INDEX_CSV.exists(), f"Missing {OVERVIEWS_INDEX_CSV}"
    assert config_path.exists(), f"Missing crops config: {config_path}"
    ov_df = pd.read_csv(OVERVIEWS_INDEX_CSV)
    ov_lookup = {(r["block_id"], r["stain"]): r.to_dict() for _, r in ov_df.iterrows()}

    cfg = json.loads(config_path.read_text())
    crops = cfg["crops"]
    CROPS_DIR.mkdir(parents=True, exist_ok=True)

    rows: list[dict[str, Any]] = []
    for i, spec in enumerate(crops, 1):
        crop_id = spec["crop_id"]
        block_id = spec["block_id"]
        stain = spec["stain"]
        rec = ov_lookup[(block_id, stain)]
        slide_id = rec["slide_id"]
        w0_slide = int(rec["level0_w"])
        h0_slide = int(rec["level0_h"])
        mpp_x = float(rec["mpp_x"])

        # Accept either direct level-0 coords (x0, y0, w0, h0) or normalized overview coords (cx_frac, cy_frac, w0, h0)
        w0 = int(spec.get("w0", 1111))  # 1111 px * 0.27 um/px = 300 um
        h0 = int(spec.get("h0", 1111))
        if "x0" in spec and "y0" in spec:
            x0 = int(spec["x0"])
            y0 = int(spec["y0"])
        else:
            cx_px = int(round(float(spec["cx_frac"]) * w0_slide))
            cy_px = int(round(float(spec["cy_frac"]) * h0_slide))
            x0 = cx_px - w0 // 2
            y0 = cy_px - h0 // 2

        x0 = max(0, min(w0_slide - w0, x0))
        y0 = max(0, min(h0_slide - h0, y0))
        max_dim = int(spec.get("max_dim", max(w0, h0)))

        out_path = CROPS_DIR / f"{crop_id}.png"
        cached = None if force else validate_existing_png(out_path)
        if cached is not None:
            cw, ch, fsize, sha = cached
            status = "cached"
        else:
            body = fetch_snapshot_png(
                slide_id=slide_id,
                x=x0,
                y=y0,
                w=w0,
                h=h0,
                max_dim=max_dim,
                burn_scale_bar=False,
                burn_annotations=False,
            )
            tmp = out_path.with_suffix(".png.tmp")
            tmp.write_bytes(body)
            os.replace(tmp, out_path)
            checked = validate_existing_png(out_path)
            assert checked is not None, f"Failed validation for crop {crop_id}"
            cw, ch, fsize, sha = checked
            status = "fetched"

        mpp_crop = mpp_x * (w0 / cw)
        rows.append({
            "crop_id": crop_id,
            "panel_group": spec.get("panel_group", ""),
            "block_id": block_id,
            "mouse_id": rec["mouse_id"],
            "genotype_group": rec["genotype_group"],
            "stain": stain,
            "slide_id": slide_id,
            "x0": x0,
            "y0": y0,
            "w0": w0,
            "h0": h0,
            "crop_w": cw,
            "crop_h": ch,
            "mpp_crop": round(mpp_crop, 5),
            "fov_um_w": round(w0 * mpp_x, 1),
            "fov_um_h": round(h0 * mpp_x, 1),
            "region_label": spec.get("region_label", ""),
            "notes": spec.get("notes", ""),
            "crop_relpath": str(out_path.relative_to(ANALYSIS_DIR)),
            "crop_path": str(out_path),
            "file_size_bytes": fsize,
            "sha256_12": sha,
            "fetch_status": status,
        })
        print(
            f"  [{i:2d}/{len(crops)}] {crop_id:38s} ({block_id} {stain}) "
            f"{cw}x{ch} mpp={mpp_crop:.3f} [{status}]",
            flush=True,
        )

    out_df = pd.DataFrame(rows)
    out_df.to_csv(CROPS_INDEX_CSV, index=False)
    print(f"Wrote {CROPS_INDEX_CSV} ({len(out_df)} rows).", flush=True)
    return out_df


def add_scale_bar_ax(ax: plt.Axes, img_w: int, img_h: int, mpp: float, bar_um: float = 100.0) -> None:
    bar_px = bar_um / mpp
    x1 = img_w - max(18, int(img_w * 0.04))
    x0 = x1 - bar_px
    y0 = img_h - max(22, int(img_h * 0.055))
    bh = max(6, int(img_h * 0.015))
    # White halo backing for clean contrast on dark DAB or pale H&E
    rect_bg = patches.FancyBboxPatch(
        (x0 - 8, y0 - 24),
        bar_px + 16,
        bh + 32,
        boxstyle="round,pad=2",
        facecolor=(1, 1, 1, 0.82),
        edgecolor="none",
        zorder=4,
    )
    ax.add_patch(rect_bg)
    ax.add_patch(patches.Rectangle((x0, y0), bar_px, bh, facecolor="#0F172A", edgecolor="none", zorder=5))
    ax.text(
        0.5 * (x0 + x1),
        y0 - 5,
        f"{int(bar_um)} µm",
        color="#0F172A",
        fontsize=8.5,
        fontweight="bold",
        ha="center",
        va="bottom",
        zorder=6,
    )


def run_build_20x_figures(config_path: Path) -> None:
    assert CROPS_INDEX_CSV.exists(), f"Missing {CROPS_INDEX_CSV}; run --highres-crops first"
    cdf = pd.read_csv(CROPS_INDEX_CSV).set_index("crop_id")
    cfg = json.loads(config_path.read_text())

    # 1) Priority 1 figure: CK19 Zhang et al. (JCI 2026) test
    if "ck19_figure" in cfg:
        fig_spec = cfg["ck19_figure"]
        rows_spec = fig_spec["rows"]
        nrows = len(rows_spec)
        ncols = max(len(r["items"]) for r in rows_spec)
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(ncols * 3.85 + 1.4, nrows * 3.95 + 1.5),
            dpi=200,
            gridspec_kw={"wspace": 0.08, "hspace": 0.24},
        )
        if nrows == 1:
            axes = np.expand_dims(axes, 0)

        fig.suptitle(
            fig_spec["title"],
            fontsize=13.5,
            fontweight="bold",
            color="#0F172A",
            y=0.985,
        )
        fig.text(
            0.5, 0.946,
            fig_spec["subtitle"],
            ha="center", va="top",
            fontsize=9.8, color="#475569",
        )

        for ri, rspec in enumerate(rows_spec):
            grp_color = rspec.get("color", "#1E293B")
            for ci in range(ncols):
                ax = axes[ri, ci]
                if ci >= len(rspec["items"]):
                    ax.axis("off")
                    continue
                item = rspec["items"][ci]
                rec = cdf.loc[item["crop_id"]]
                im = np.asarray(Image.open(rec["crop_path"]).convert("RGB"))
                ax.imshow(im)
                ax.set_xticks([])
                ax.set_yticks([])
                for sp in ax.spines.values():
                    sp.set_edgecolor(grp_color)
                    sp.set_linewidth(1.8)
                add_scale_bar_ax(ax, im.shape[1], im.shape[0], float(rec["mpp_crop"]), bar_um=float(item.get("bar_um", 100)))
                ax.set_title(
                    item["title"],
                    fontsize=9.5,
                    fontweight="bold",
                    color="#0F172A",
                    pad=5,
                )
                if item.get("caption"):
                    ax.set_xlabel(item["caption"], fontsize=8.2, color="#334155", labelpad=4)
                if ci == 0:
                    ax.set_ylabel(
                        rspec["row_label"],
                        fontsize=10.5,
                        fontweight="bold",
                        color=grp_color,
                        labelpad=10,
                    )

        fig.subplots_adjust(left=0.075, right=0.985, top=0.900, bottom=0.04)
        out_p = FIGURES_DIR / "highres_20x_ck19_zhang_test.png"
        fig.savefig(out_p, dpi=200, facecolor="white")
        plt.close(fig)
        print(f"Saved {out_p}", flush=True)

    # 2) Priority 2 figure: Multi-stain matched 20x comparison (H&E, Arg1, GS, Ki67)
    if "multistain_figure" in cfg:
        fig_spec = cfg["multistain_figure"]
        rows_spec = fig_spec["rows"]
        col_headers = fig_spec["col_headers"]
        nrows = len(rows_spec)
        ncols = len(col_headers)
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(ncols * 3.8 + 1.5, nrows * 3.6 + 1.5),
            dpi=200,
            gridspec_kw={"wspace": 0.06, "hspace": 0.16},
        )
        fig.suptitle(
            fig_spec["title"],
            fontsize=15.5,
            fontweight="bold",
            color="#0F172A",
            y=0.988,
        )
        fig.text(
            0.5, 0.962,
            fig_spec["subtitle"],
            ha="center", va="top",
            fontsize=10.2, color="#475569",
        )

        for ri, rspec in enumerate(rows_spec):
            grp_color = rspec.get("color", "#1E293B")
            for ci, item in enumerate(rspec["items"]):
                ax = axes[ri, ci]
                rec = cdf.loc[item["crop_id"]]
                im = np.asarray(Image.open(rec["crop_path"]).convert("RGB"))
                ax.imshow(im)
                ax.set_xticks([])
                ax.set_yticks([])
                for sp in ax.spines.values():
                    sp.set_edgecolor(grp_color)
                    sp.set_linewidth(1.8)
                add_scale_bar_ax(ax, im.shape[1], im.shape[0], float(rec["mpp_crop"]), bar_um=float(item.get("bar_um", 100)))
                if ri == 0:
                    ax.set_title(col_headers[ci], fontsize=12, fontweight="bold", color="#0F172A", pad=10)
                if item.get("sublabel"):
                    ax.text(
                        0.03, 0.96,
                        item["sublabel"],
                        transform=ax.transAxes,
                        ha="left", va="top",
                        fontsize=8.2, fontweight="bold", color="#0F172A",
                        bbox=dict(boxstyle="round,pad=0.25", facecolor=(1, 1, 1, 0.86), edgecolor=grp_color, linewidth=0.9),
                    )
                if ci == 0:
                    ax.set_ylabel(
                        rspec["row_label"],
                        fontsize=10.2,
                        fontweight="bold",
                        color=grp_color,
                        labelpad=10,
                    )

        fig.subplots_adjust(left=0.085, right=0.985, top=0.925, bottom=0.025)
        out_p = FIGURES_DIR / "highres_20x_multistain_comparison.png"
        fig.savefig(out_p, dpi=200, facecolor="white")
        plt.close(fig)
        print(f"Saved {out_p}", flush=True)

    # 3) Optional Priority 3 replacement candidate figure for Supplementary Figure 3
    if "suppfig3_candidates_figure" in cfg:
        fig_spec = cfg["suppfig3_candidates_figure"]
        rows_spec = fig_spec["rows"]
        col_headers = fig_spec["col_headers"]
        nrows = len(rows_spec)
        ncols = len(col_headers)
        fig, axes = plt.subplots(
            nrows, ncols,
            figsize=(ncols * 4.2 + 1.5, nrows * 3.1 + 1.4),
            dpi=180,
            gridspec_kw={"wspace": 0.05, "hspace": 0.14},
        )
        fig.suptitle(fig_spec["title"], fontsize=13.2, fontweight="bold", color="#0F172A", y=0.988)
        fig.text(0.5, 0.962, fig_spec["subtitle"], ha="center", va="top", fontsize=9.0, color="#475569")
        for ri, rspec in enumerate(rows_spec):
            grp_color = rspec.get("color", "#1E293B")
            for ci, item in enumerate(rspec["items"]):
                ax = axes[ri, ci]
                rec = cdf.loc[item["crop_id"]]
                im = np.asarray(Image.open(rec["crop_path"]).convert("RGB"))
                ax.imshow(im)
                ax.set_xticks([])
                ax.set_yticks([])
                for sp in ax.spines.values():
                    sp.set_edgecolor(grp_color)
                    sp.set_linewidth(1.5)
                add_scale_bar_ax(ax, im.shape[1], im.shape[0], float(rec["mpp_crop"]), bar_um=float(item.get("bar_um", 200)))
                if ri == 0:
                    ax.set_title(col_headers[ci], fontsize=12, fontweight="bold", color="#0F172A", pad=8)
                if item.get("sublabel"):
                    ax.text(
                        0.025, 0.96,
                        item["sublabel"],
                        transform=ax.transAxes,
                        ha="left", va="top",
                        fontsize=8.0, fontweight="bold", color="#0F172A",
                        bbox=dict(boxstyle="round,pad=0.22", facecolor=(1, 1, 1, 0.85), edgecolor=grp_color, linewidth=0.8),
                    )
                if ci == 0:
                    ax.set_ylabel(rspec["row_label"], fontsize=9.5, fontweight="bold", color=grp_color, labelpad=8)
        fig.subplots_adjust(left=0.095, right=0.988, top=0.925, bottom=0.025)
        out_p = FIGURES_DIR / "suppfig3_authentic_replacement_candidates.png"
        fig.savefig(out_p, dpi=180, facecolor="white")
        plt.close(fig)
        print(f"Saved {out_p}", flush=True)


VISUAL_QC_CSV = OUTPUTS_DIR / "cpc35142_visual_qc.csv"
MASTER_TABLE_CSV = OUTPUTS_DIR / "cpc35142_master_table.csv"

BLOCK_VISUAL_QC: dict[str, dict[str, Any]] = {
    "644": dict(
        tissue_pathology_visual="Normal liver parenchyma (no tumor, no steatosis)",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="NA_slide_missing",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="not_recommended_missing_arg1",
        qc_notes="Clean normal WT liver; mid-lobe fissure/tear on H&E; Arginase-1 slide absent from CPC35143 (Ki67 matched original SF3 WT_2).",
    ),
    "645": dict(
        tissue_pathology_visual="Normal liver parenchyma (cleanest WT lobe, no tumor, no steatosis)",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=False, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="recommended_WT_1",
        qc_notes="Spotless large WT lobe across all 5 serial stains; crisp 1-2 cell pericentral GS rings; top Supp Fig 3 WT #1 replacement candidate.",
    ),
    "660": dict(
        tissue_pathology_visual="WT liver with marked centrilobular/midzonal microvesicular steatosis (60% per pathologist) and karyomegaly",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive_vacuolated",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=True, mineralization_flag=False,
        fold_tear_flag=False, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="avoid_steatosis",
        qc_notes="20x H&E confirms prominent diffuse microvesicular steatosis; avoid as WT representative in Supp Fig 3; sensitivity-check in WT stats.",
    ),
    "667": dict(
        tissue_pathology_visual="Normal liver parenchyma with scattered mild karyomegaly",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=True, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="backup_WT",
        qc_notes="Clean normal WT parenchyma with upper-right circular hole, lower horizontal cut crack, small left folded flap, and darker left-edge Arg1 intensity.",
    ),
    "668": dict(
        tissue_pathology_visual="Normal liver parenchyma with scattered mild karyomegaly",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=False, edge_artifact_flag=False, stain_smudge_flag=True,
        serial_rotation_flag=False, suppfig3_suitability="recommended_WT_2",
        qc_notes="Large clean WT lobe + small detached lower-left fragment; faint drying smudge restricted to lower-right GS; upper-mid interior is top Supp Fig 3 WT #2 replacement.",
    ),
    "652": dict(
        tissue_pathology_visual="Non-tumor dKO liver with preserved lobular architecture and hepatocyte hypertrophy/karyomegaly",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=True,
        serial_rotation_flag=False, suppfig3_suitability="recommended_dKO_1",
        qc_notes="20x confirms preserved 1-2 cell pericentral GS rings, quiescent Ki67, normal CK19 ducts, and karyomegalic hepatocytes; minor upper-left neck fold and faint far-right GS smudge; spotless center is Supp Fig 3 dKO #1 candidate.",
    ),
    "653": dict(
        tissue_pathology_visual="Non-tumor dKO liver (H&E only; mild multifocal infiltrate and focal dilated vascular/biliary cyst)",
        ck19_intratumoral_call="NA_HE_only",
        ck19_ductular_call="NA_HE_only",
        gs_pattern_call="NA_HE_only",
        arg1_tumor_call="NA_HE_only",
        ki67_visual_call="NA_HE_only",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="not_available_HE_only",
        qc_notes="H&E only (no IHC slides in CPC35143); clean parenchyma with single benign cyst near bottom-center and minor fold at left tip.",
    ),
    "656": dict(
        tissue_pathology_visual="Non-tumor dKO liver with preserved lobular architecture and hepatocyte hypertrophy/karyomegaly (spotless IHC)",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=False, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="recommended_dKO_2",
        qc_notes="Spotless dKO lobe across all 5 stains with zero smudges/folds; 20x confirms sharp 1-2 cell pericentral GS rings, quiescent Ki67, and hepatocyte karyomegaly; top Supp Fig 3 dKO #2 replacement.",
    ),
    "657": dict(
        tissue_pathology_visual="Non-tumor dKO liver with scattered karyomegaly/cytomegaly",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=True,
        serial_rotation_flag=False, suppfig3_suitability="backup_dKO_previously_duplicated_in_SF3",
        qc_notes="Normal pericentral GS rings and quiescent Ki67; transverse cracks in lower curve and faint mid-right diagonal GS smudge; upper-left 657 GS was duplicated into BOTH WT_1 and dKO_2 in original SF3.",
    ),
    "658": dict(
        tissue_pathology_visual="Non-tumor dKO liver with scattered karyomegaly/cytomegaly",
        ck19_intratumoral_call="NA_nontumor",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="normal_pericentral_rings",
        arg1_tumor_call="normal_diffuse_positive",
        ki67_visual_call="quiescent_baseline",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=True,
        serial_rotation_flag=False, suppfig3_suitability="backup_dKO_previously_duplicated_in_SF3",
        qc_notes="Normal pericentral GS rings and quiescent Ki67; minor drying blotch + hole in lower-right GS and transverse cut near tail; upper-mid 658 GS was duplicated into BOTH WT_2 and dKO_1 in original SF3.",
    ),
    "659A": dict(
        tissue_pathology_visual="Tsc1^LKO liver with protruding 8mm solid HCC (20% section), amphophilic FCA (5%), and adjacent normal parenchyma (70%)",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="tumor_loss_with_adj_normal_rings",
        arg1_tumor_call="positive_viable_HCC",
        ki67_visual_call="elevated_in_HCC",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="backup_Tsc1_LKO",
        qc_notes="20x confirms 659A HCC core is CK19-negative; overview #1 CK19 hotspot (0.16%) is a single normal large hilar/portal bile duct in non-tumor liver; minor fold at top of upper detached lobe.",
    ),
    "659B": dict(
        tissue_pathology_visual="Tsc1^LKO massive 25mm invasive HCC (90% section) with extensive central coagulative necrosis (~70%) and dystrophic mineralization",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="none_mineralization_false_pos",
        gs_pattern_call="tumor_complete_loss_and_necrosis",
        arg1_tumor_call="positive_viable_rim_necrotic_dropout",
        ki67_visual_call="elevated_in_viable_rim",
        necrosis_flag=True, steatosis_flag=False, mineralization_flag=True,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=True, suppfig3_suitability="avoid_massive_necrosis",
        qc_notes="CRITICAL QC: Massive central necrosis causes Arg1 dropout (<0.10 OD = 30%) and purple mineralized debris mimics CK19 overview DAB (0.22%) — 20x proves ZERO CK19+ biliary ducts; H&E rotated ~45-60 deg vs IHC serial cuts.",
    ),
    "659D": dict(
        tissue_pathology_visual="Tsc1^LKO multinodular solid/trabecular HCC (65% section, 3-15mm masses) + tiny detached lymph node on far-left",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="minimal_normal_portal",
        gs_pattern_call="tumor_loss_thin_compressed_rim",
        arg1_tumor_call="positive_viable_HCC",
        ki67_visual_call="brisk_in_HCC",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="backup_Tsc1_LKO",
        qc_notes="Clean solid HCC lobes strongly Arg1+, GS-negative (zonation loss), 100% CK19-negative at 20x (0.01% slide-wide), brisk Ki67+; tiny lymphoid nodule detached on far-left (exclude if quantifying).",
    ),
    "720": dict(
        tissue_pathology_visual="Tsc1^LKO liver with 3 distinct HCC nodules (40% section, 3-6mm; main middle nodule has fibrous central scar) and upper normal parenchyma (49%)",
        ck19_intratumoral_call="negative_viable_HCC_focal_central_scar_strands",
        ck19_ductular_call="normal_portal_plus_focal_scar_ductules",
        gs_pattern_call="tumor_loss_compressed_rim_adj_normal_rings",
        arg1_tumor_call="positive_viable_HCC_pale_central_scar",
        ki67_visual_call="brisk_in_HCC",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="recommended_Tsc1_LKO_1",
        qc_notes="Viable HCC nodules are Arg1+, GS-negative with compressed GS+ rim, brisk Ki67+, and CK19-negative; honest caveat: tiny focal CK19+ entrapped/reactive ductular strands restricted solely to fibrous central radial scar of main middle nodule (0.05% total slide CK19); top Supp Fig 3 Tsc1^LKO #1 candidate.",
    ),
    "723B": dict(
        tissue_pathology_visual="Tsc1^LKO 25mm invasive multinodular HCC (70% section) with multifocal central necrosis + 3mm adenoma (10%) + upper-right residual liver",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="tumor_loss_adj_rim_normal",
        arg1_tumor_call="positive_viable_HCC_focal_necrotic_dropout",
        ki67_visual_call="elevated_in_HCC",
        necrosis_flag=True, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=False, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="backup_Tsc1_LKO",
        qc_notes="Viable HCC is Arg1+, GS-negative, 100% CK19-negative at 20x (0.01% slide-wide), Ki67-elevated; focal central necrosis causes partial Arg1 dropout (<0.10 OD = 14%); Ki67_Slide14 OCR typo 7238->723B.",
    ),
    "723C": dict(
        tissue_pathology_visual="Tsc1^LKO mixed multiple hepatocellular adenomas (45%, 3 nodules 3-6mm) + 5mm solid HCC (10%) + FCA (5%) + normal parenchyma (30%)",
        ck19_intratumoral_call="negative_pure_HCC_and_adenoma",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="tumor_loss_patchy_faint_adj_normal_rings",
        arg1_tumor_call="positive_HCC_and_adenoma",
        ki67_visual_call="moderate_focal_in_tumors",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="backup_Tsc1_LKO_mixed_adenoma",
        qc_notes="Distinct adenomas and solid HCC nodules retain Arg1+, lose normal pericentral GS rings (weak/patchy blush), and are 100% CK19-negative at 20x (0.03% slide-wide); minor fold near central sinus.",
    ),
    "737A": dict(
        tissue_pathology_visual="Tsc1^LKO liver with 2 small 1-2mm invasive HCC nodules (10% section; iconic round center-right nodule) in 85% normal parenchyma",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="normal_portal_ducts_only",
        gs_pattern_call="focal_tumor_loss_crisp_rim_predom_normal_rings",
        arg1_tumor_call="positive_viable_HCC",
        ki67_visual_call="elevated_in_HCC_nodule",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="recommended_Tsc1_LKO_2",
        qc_notes="Iconic ~1.3mm invasive HCC nodule is Arg1+, GS-negative/faint with razor-sharp compressed crescentic GS+ rim, 100% CK19-negative at 20x (0.01%), elevated Ki67+; source of original SF3 Row 4 GS; top Supp Fig 3 Tsc1^LKO #2 candidate.",
    ),
    "737B": dict(
        tissue_pathology_visual="Tsc1^LKO massive 30mm solid HCC (90% section) with thin residual normal liver strip on far-right",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="minimal_normal_portal_in_rim",
        gs_pattern_call="tumor_complete_loss_faint_blush",
        arg1_tumor_call="positive_viable_HCC_focal_vacuoles",
        ki67_visual_call="brisk_in_HCC",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="backup_Tsc1_LKO_solid_HCC",
        qc_notes="Pure solid HCC diffusely Arg1+ (with focal clear/lipid vacuoles), GS-negative/faint blush (NO diffuse beta-catenin-like GS), 100% CK19-negative at 20x (0.01%), brisk Ki67+; minor lower cleft/tear.",
    ),
    "726A": dict(
        tissue_pathology_visual="dKO escaper HCC (mouse 726, TFE3-/Y): massive 15mm round solid HCC (70% section) encircled by severely compressed atrophic rim (20%)",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="peritumoral_compressed_reactive_rim_only",
        gs_pattern_call="tumor_complete_loss_sharp_compressed_rim",
        arg1_tumor_call="positive_viable_HCC",
        ki67_visual_call="brisk_in_HCC",
        necrosis_flag=False, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="exclude_from_Tsc1_LKO_is_dKO_escaper",
        qc_notes="CRITICAL: Phenocopies Tsc1^LKO HCC (Arg1+, GS-negative core + compressed GS+ rim, brisk Ki67+, 100% CK19-negative HCC core); ALL 0.18% CK19+ signal is strictly extratumoral compressed ductules in atrophic rim; upper-right 726A GS was mislabeled as Tsc1^LKO Row 3 in original SF3!",
    ),
    "726C": dict(
        tissue_pathology_visual="dKO escaper HCC (mouse 726, TFE3-/Y): massive 25mm multinodular solid/trabecular HCC fragments (90% section) with extensive central necrosis",
        ck19_intratumoral_call="negative_pure_HCC",
        ck19_ductular_call="absent_or_minimal_capsule",
        gs_pattern_call="tumor_complete_loss_faint_blush",
        arg1_tumor_call="positive_viable_HCC_focal_necrotic_dropout",
        ki67_visual_call="brisk_in_viable_HCC",
        necrosis_flag=True, steatosis_flag=False, mineralization_flag=False,
        fold_tear_flag=True, edge_artifact_flag=False, stain_smudge_flag=False,
        serial_rotation_flag=False, suppfig3_suitability="exclude_from_SF3_dKO_escaper_multifrag",
        qc_notes="Largest slide (27.6x22.5mm); viable HCC phenocopies Tsc1^LKO HCC (Arg1+, GS-negative/faint blush, 100% CK19-negative [0.00%], brisk Ki67+); focal necrosis/cystic degeneration in upper-left/lower-left fragments; off-tissue coverslip bubble at bottom-left of H&E.",
    ),
}


def run_write_visual_qc() -> pd.DataFrame:
    """Write 95-row per-slide visual QC CSV strictly joined with overviews_index and master_table."""
    assert OVERVIEWS_INDEX_CSV.exists(), f"Missing {OVERVIEWS_INDEX_CSV}"
    ov = pd.read_csv(OVERVIEWS_INDEX_CSV)
    assert len(ov) == EXPECTED_SLIDE_COUNT, f"Expected {EXPECTED_SLIDE_COUNT} rows in overviews_index"

    master_map: dict[str, dict[str, Any]] = {}
    if MASTER_TABLE_CSV.exists():
        mdf = pd.read_csv(MASTER_TABLE_CSV)
        mdf = mdf[~mdf["exclude_flag"].astype(bool)].copy()
        assert len(mdf) == EXPECTED_SLIDE_COUNT, f"Expected {EXPECTED_SLIDE_COUNT} active rows in master_table"
        master_map = mdf.set_index("slide_id").to_dict(orient="index")

    stain_to_master = {"HE": "H&E", "Arginase1": "Arginase1", "GS": "GS", "Keratin19": "Keratin19", "Ki67": "Ki67"}
    rows: list[dict[str, Any]] = []
    for _, r in ov.iterrows():
        bid = str(r["block_id"])
        sid = str(r["slide_id"])
        st_dir = str(r["stain"])
        st_canon = stain_to_master[st_dir]
        bqc = BLOCK_VISUAL_QC[bid]
        mrec = master_map.get(sid, {})

        # Slide-specific stain quality and artifact refinements
        stain_quality = "pass"
        slide_artifact = "none"
        if bid == "659B" and st_dir == "HE":
            slide_artifact = "rotated_vs_IHC; massive_central_necrosis; upper_left_shatter"
            stain_quality = "pass_with_caveat"
        elif bid == "659B":
            slide_artifact = "massive_central_necrosis_and_mineralization"
            stain_quality = "pass_with_caveat"
        elif bid == "726C" and st_dir == "HE":
            slide_artifact = "focal_necrosis; off_tissue_coverslip_bubble_bottom_left"
            stain_quality = "pass_with_caveat"
        elif bid == "726C":
            slide_artifact = "multifragment_with_focal_necrosis"
            stain_quality = "pass_with_caveat"
        elif bid == "660":
            slide_artifact = "marked_microvesicular_steatosis"
            stain_quality = "pass_with_caveat"
        elif bid in {"652", "657", "658", "668"} and st_dir == "GS":
            slide_artifact = "minor_focal_drying_smudge_periphery"
            stain_quality = "pass"
        elif bid == "667" and st_dir == "Arginase1":
            slide_artifact = "left_edge_darker_gradient; upper_right_hole; lower_crack"
            stain_quality = "pass_with_caveat"
        elif bid == "667":
            slide_artifact = "upper_right_hole; lower_horizontal_crack; left_folded_flap"
            stain_quality = "pass"
        elif bid == "659D":
            slide_artifact = "detached_lymph_node_far_left"
            stain_quality = "pass"
        elif bid == "723B":
            slide_artifact = "focal_central_necrosis"
            stain_quality = "pass_with_caveat"

        rows.append({
            "slide_id": sid,
            "filename": r["filename"],
            "block_id": bid,
            "mouse_id": int(r["mouse_id"]),
            "genotype_group": r["genotype_group"],
            "genotype_master": mrec.get("genotype", ""),
            "dko_tumor_escaper": bool(mrec.get("dko_tumor_escaper", bid in {"726A", "726C"})),
            "stain": st_canon,
            "stain_dir": st_dir,
            "tray": mrec.get("tray", ""),
            "stain_date": mrec.get("stain_date", ""),
            "visual_qc_status": stain_quality,
            "tissue_pathology_visual": bqc["tissue_pathology_visual"],
            "ck19_intratumoral_call": bqc["ck19_intratumoral_call"],
            "ck19_ductular_call": bqc["ck19_ductular_call"],
            "gs_pattern_call": bqc["gs_pattern_call"],
            "arg1_tumor_call": bqc["arg1_tumor_call"],
            "ki67_visual_call": bqc["ki67_visual_call"],
            "necrosis_flag": bqc["necrosis_flag"],
            "steatosis_flag": bqc["steatosis_flag"],
            "mineralization_flag": bqc["mineralization_flag"],
            "fold_tear_flag": bqc["fold_tear_flag"],
            "edge_artifact_flag": bqc["edge_artifact_flag"],
            "stain_smudge_flag": bqc["stain_smudge_flag"],
            "serial_rotation_flag": bqc["serial_rotation_flag"],
            "slide_specific_artifact": slide_artifact,
            "suppfig3_suitability": bqc["suppfig3_suitability"],
            "visual_qc_notes": bqc["qc_notes"],
        })

    qdf = pd.DataFrame(rows)
    assert len(qdf) == EXPECTED_SLIDE_COUNT, f"Expected {EXPECTED_SLIDE_COUNT} rows, got {len(qdf)}"
    assert qdf["slide_id"].nunique() == EXPECTED_SLIDE_COUNT
    qdf.to_csv(VISUAL_QC_CSV, index=False)
    print(f"Wrote {VISUAL_QC_CSV} ({len(qdf)} rows).", flush=True)
    return qdf


def main() -> None:
    parser = argparse.ArgumentParser(description="CPC35143 (vv011) multi-stain overview fetcher & 20x survey.")
    parser.add_argument("--fetch-overviews", action="store_true")
    parser.add_argument("--contact-sheets", action="store_true")
    parser.add_argument("--highres-crops", action="store_true")
    parser.add_argument("--build-20x-figures", action="store_true")
    parser.add_argument("--write-visual-qc", action="store_true")
    parser.add_argument("--crops-config", type=Path, default=OUTPUTS_DIR / "crops_20x_spec.json")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    if not any([args.fetch_overviews, args.contact_sheets, args.highres_crops, args.build_20x_figures, args.write_visual_qc]):
        parser.print_help()
        sys.exit(1)

    if args.fetch_overviews:
        run_fetch_overviews(max_workers=args.workers, force=args.force)
    if args.contact_sheets:
        run_contact_sheets()
    if args.highres_crops:
        run_highres_crops(args.crops_config, force=args.force)
    if args.build_20x_figures:
        run_build_20x_figures(args.crops_config)
    if args.write_visual_qc:
        run_write_visual_qc()


if __name__ == "__main__":
    main()
