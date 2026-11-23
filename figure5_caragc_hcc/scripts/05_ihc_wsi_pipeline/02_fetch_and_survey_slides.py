#!/usr/bin/env python3
"""
Fetch clean whole-slide overview PNGs for all 39 CPC59402 pS6 IHC slides via MacScope,
generate labeled contact sheets (by treatment and by staining batch), and fetch targeted
20x full-resolution ROI crops for visual morphological survey.

Usage:
  python3 02_fetch_and_survey_slides.py --fetch-overviews
  python3 02_fetch_and_survey_slides.py --contact-sheets
  python3 02_fetch_and_survey_slides.py --highres-crops --crops-config outputs/crops_20x_spec.json
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import io
import json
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
from PIL import Image, ImageDraw, ImageFont, ImageOps

REPO_ROOT = Path(os.environ.get("TSC_PAPER_ROOT", str(Path(__file__).resolve().parents[2])))
ANALYSIS_DIR = REPO_ROOT / "analysis" / "ps6-ihc-caragc-cpc59402"
OUTPUTS_DIR = ANALYSIS_DIR / "outputs"
OVERVIEWS_DIR = OUTPUTS_DIR / "overviews"
CROPS_DIR = OUTPUTS_DIR / "crops_20x"
FIGURES_DIR = ANALYSIS_DIR / "figures"
MASTER_TABLE_CSV = OUTPUTS_DIR / "cpc59402_master_table.csv"
MAPPING_CSV = REPO_ROOT / "Histology" / "CPC59402_mapping.csv"

MACSCOPE_BASE = os.environ.get("MACSCOPE_BASE", "http://127.0.0.1:8767")
EXPECTED_SLIDE_COUNT = 39
OVERVIEW_MAX_DIM = 1600
PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def parse_slide_num(filename: str) -> tuple[str, tuple[int, int]]:
    """Extract normalized slide label (e.g. 'Slide04', 'Slide04-001') and numeric sort key."""
    m = re.search(r"_Slide(\d+)(?:-(\d+))?\.scn$", filename)
    if not m:
        raise ValueError(f"Could not parse slide number from filename: {filename}")
    main_num = int(m.group(1))
    sub_num = int(m.group(2)) if m.group(2) else 0
    if m.group(2):
        label = f"Slide{main_num:02d}-{m.group(2)}"
    else:
        label = f"Slide{main_num:02d}"
    return label, (main_num, sub_num)


def http_get_json(url: str, timeout: int = 30) -> Any:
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
                if len(body) < 10_000 or not body.startswith(PNG_MAGIC):
                    raise RuntimeError(
                        f"Invalid PNG payload for slide {slide_id}: len={len(body)}, magic={body[:8]!r}"
                    )
                # Verify decodability via PIL
                with Image.open(io.BytesIO(body)) as im:
                    im.verify()
                return body
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                sleep_s = min(15.0, 2.0 * attempt)
                print(
                    f"  [retry {attempt}/{retries}] slide={slide_id} failed ({exc}); sleeping {sleep_s:.1f}s",
                    file=sys.stderr,
                    flush=True,
                )
                time.sleep(sleep_s)
    raise RuntimeError(f"Failed snapshot for slide {slide_id} after {retries} attempts: {last_err}")


def validate_existing_png(path: Path) -> tuple[int, int, int] | None:
    if not path.exists():
        return None
    size = path.stat().st_size
    if size < 10_000:
        return None
    try:
        with open(path, "rb") as f:
            head = f.read(8)
        if head != PNG_MAGIC:
            return None
        with Image.open(path) as im:
            im.load()
            w, h = im.size
        if w < 100 or h < 100:
            return None
        return w, h, size
    except Exception:
        return None


def get_cpc59402_slides() -> list[dict[str, Any]]:
    data = http_get_json(f"{MACSCOPE_BASE}/api/library/slides?limit=200", timeout=30)
    all_slides = data.get("slides", [])
    total = data.get("total", len(all_slides))
    if len(all_slides) < total:
        # Fetch remaining pages if total ever exceeds 200
        offset = len(all_slides)
        while offset < total:
            page = http_get_json(
                f"{MACSCOPE_BASE}/api/library/slides?limit=200&offset={offset}", timeout=30
            )
            batch = page.get("slides", [])
            if not batch:
                break
            all_slides.extend(batch)
            offset += len(batch)

    cpc = [
        s for s in all_slides
        if re.match(r"^CPC59402_2026_11_12_pS6_Slide.+\.scn$", s.get("filename") or "")
    ]
    assert len(cpc) == EXPECTED_SLIDE_COUNT, (
        f"Expected {EXPECTED_SLIDE_COUNT} CPC59402 pS6 slides, got {len(cpc)}"
    )

    # Cross-check against CPC59402_mapping.csv
    if MAPPING_CSV.exists():
        mdf = pd.read_csv(MAPPING_CSV)
        assert len(mdf) == EXPECTED_SLIDE_COUNT, f"Mapping CSV row count={len(mdf)}"
        map_by_fn = {row["Filename"]: str(row["SampleID"]).strip() for _, row in mdf.iterrows()}
        api_fns = {s["filename"] for s in cpc}
        assert api_fns == set(map_by_fn.keys()), (
            f"Filename mismatch between API and mapping CSV: "
            f"api_only={api_fns - set(map_by_fn.keys())}, csv_only={set(map_by_fn.keys()) - api_fns}"
        )
        for s in cpc:
            csv_sid = map_by_fn[s["filename"]]
            api_sid = str(s.get("sample_id") or "").strip()
            if api_sid != csv_sid:
                print(
                    f"  [note] sample_id diff for {s['filename']}: api={api_sid!r}, csv={csv_sid!r}",
                    flush=True,
                )
            if not api_sid:
                s["sample_id"] = csv_sid

    for s in cpc:
        slide_num, sort_key = parse_slide_num(s["filename"])
        s["slide_num"] = slide_num
        s["sort_key"] = sort_key
        assert s.get("width") and s.get("height"), f"Missing dimensions on {s['filename']}"
        assert s.get("mpp_x") and s.get("mpp_y"), f"Missing MPP on {s['filename']}"

    cpc.sort(key=lambda s: s["sort_key"])
    return cpc


def fetch_one_overview(slide: dict[str, Any], force: bool = False) -> dict[str, Any]:
    slide_id = slide["id"]
    slide_num = slide["slide_num"]
    sample_id = re.sub(r"[^A-Za-z0-9_-]+", "", str(slide["sample_id"]).strip())
    level0_w = int(slide["width"])
    level0_h = int(slide["height"])
    mpp_x = float(slide["mpp_x"])
    mpp_y = float(slide["mpp_y"])

    out_name = f"{slide_num}_{sample_id}_{slide_id}.png"
    out_path = OVERVIEWS_DIR / out_name

    cached = None if force else validate_existing_png(out_path)
    t0 = time.time()
    if cached is not None:
        ov_w, ov_h, file_bytes = cached
        status = "cached"
    else:
        raw = fetch_snapshot_png(
            slide_id=slide_id,
            x=0,
            y=0,
            w=level0_w,
            h=level0_h,
            max_dim=OVERVIEW_MAX_DIM,
            burn_scale_bar=False,
            burn_annotations=False,
        )
        tmp_path = out_path.with_suffix(".png.tmp")
        tmp_path.write_bytes(raw)
        os.replace(tmp_path, out_path)
        with Image.open(out_path) as im:
            ov_w, ov_h = im.size
        file_bytes = out_path.stat().st_size
        status = f"fetched ({time.time() - t0:.1f}s)"

    assert max(ov_w, ov_h) <= OVERVIEW_MAX_DIM + 2, (
        f"Overview dim unexpectedly large: {ov_w}x{ov_h} for {out_name}"
    )

    scale_x = level0_w / ov_w
    scale_y = level0_h / ov_h
    scale_factor = 0.5 * (scale_x + scale_y)
    mpp_ov_x = mpp_x * scale_x
    mpp_ov_y = mpp_y * scale_y
    mpp_overview = 0.5 * (mpp_ov_x + mpp_ov_y)
    sha256 = hashlib.sha256(out_path.read_bytes()).hexdigest()[:16]

    print(
        f"  [{slide_num}] sample={sample_id:>4s} id={slide_id} "
        f"L0={level0_w}x{level0_h} -> OV={ov_w}x{ov_h} "
        f"(mpp_ov={mpp_overview:.3f} um/px, {file_bytes/1e6:.2f} MB) {status}",
        flush=True,
    )

    return {
        "slide_id": slide_id,
        "slide_num": slide_num,
        "slide_order": slide["sort_key"][0] + (0.5 if slide["sort_key"][1] else 0.0),
        "filename": slide["filename"],
        "sample_id": sample_id,
        "overview_filename": out_name,
        "overview_path": str(out_path),
        "overview_w": ov_w,
        "overview_h": ov_h,
        "level0_w": level0_w,
        "level0_h": level0_h,
        "mpp_x": mpp_x,
        "mpp_y": mpp_y,
        "scale_factor_x": round(scale_x, 6),
        "scale_factor_y": round(scale_y, 6),
        "scale_factor": round(scale_factor, 6),
        "mpp_overview_x": round(mpp_ov_x, 6),
        "mpp_overview_y": round(mpp_ov_y, 6),
        "mpp_overview": round(mpp_overview, 6),
        "file_bytes": file_bytes,
        "sha256_16": sha256,
    }


def run_fetch_overviews(max_workers: int = 2, force: bool = False) -> pd.DataFrame:
    OVERVIEWS_DIR.mkdir(parents=True, exist_ok=True)
    slides = get_cpc59402_slides()
    print(f"Fetching/verifying {len(slides)} CPC59402 overview PNGs (max_workers={max_workers})...", flush=True)

    rows: list[dict[str, Any]] = []
    if max_workers <= 1:
        for s in slides:
            rows.append(fetch_one_overview(s, force=force))
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
            futs = [ex.submit(fetch_one_overview, s, force) for s in slides]
            for fut in futs:
                rows.append(fut.result())

    df = pd.DataFrame(rows)
    assert len(df) == EXPECTED_SLIDE_COUNT, f"Expected {EXPECTED_SLIDE_COUNT} rows, got {len(df)}"
    assert df["slide_id"].nunique() == EXPECTED_SLIDE_COUNT
    assert df["overview_filename"].nunique() == EXPECTED_SLIDE_COUNT

    # Sort deterministically by slide_order
    df = df.sort_values("slide_order").reset_index(drop=True)
    idx_csv = OVERVIEWS_DIR / "overviews_index.csv"
    idx_json = OVERVIEWS_DIR / "overviews_index.json"
    df.to_csv(idx_csv, index=False)
    idx_json.write_text(json.dumps(df.to_dict(orient="records"), indent=2) + "\n")
    print(f"Wrote {idx_csv} ({len(df)} rows) and {idx_json}", flush=True)
    return df


def _load_merged_metadata() -> pd.DataFrame:
    idx_csv = OVERVIEWS_DIR / "overviews_index.csv"
    if not idx_csv.exists():
        raise FileNotFoundError(f"Missing {idx_csv}; run --fetch-overviews first.")
    if not MASTER_TABLE_CSV.exists():
        raise FileNotFoundError(f"Missing {MASTER_TABLE_CSV}; wait for @metadata-auditor.")
    ov = pd.read_csv(idx_csv, dtype={"sample_id": str, "slide_id": str})
    mt = pd.read_csv(MASTER_TABLE_CSV, dtype={"sample_id": str, "slide_id": str})
    assert len(ov) == EXPECTED_SLIDE_COUNT, f"overviews_index rows={len(ov)}"
    assert len(mt) == EXPECTED_SLIDE_COUNT, f"master_table rows={len(mt)}"

    merged = ov.merge(
        mt,
        on="slide_id",
        how="inner",
        suffixes=("_ov", ""),
        validate="one_to_one",
    )
    assert len(merged) == EXPECTED_SLIDE_COUNT, f"Merged row count={len(merged)} != {EXPECTED_SLIDE_COUNT}"
    # Normalize slide_num from ov (zero-padded Slide01..Slide39)
    merged["slide_label"] = merged["slide_num_ov"]
    merged["sample_id"] = merged["sample_id"].fillna(merged["sample_id_ov"]).astype(str)
    merged["treatment"] = merged["treatment"].fillna("UNKNOWN").astype(str)
    merged["tumor"] = merged["tumor"].fillna("NA").astype(str)
    merged["stain_date"] = merged["stain_date"].fillna("NA").astype(str)
    merged["tray"] = merged["tray"].fillna("NA").astype(str)
    return merged.sort_values("slide_order").reset_index(drop=True)


def _format_afp(val: Any) -> str:
    if pd.isna(val):
        return "AFP: NA"
    v = float(val)
    if v >= 1000:
        return f"AFP: {v:,.0f}"
    if v >= 10:
        return f"AFP: {v:.1f}"
    return f"AFP: {v:.2f}"


def _format_liver_pct(val: Any) -> str:
    if pd.isna(val):
        return "L/B: NA"
    return f"L/B: {float(val):.1f}%"


def _badge_color(treatment: str, tumor: str) -> tuple[str, str]:
    """Return (header_bg_hex, border_hex) encoding treatment + tumor status."""
    t_low = treatment.lower()
    tum_low = tumor.lower()
    if "w34" in t_low or "unmatched" in t_low or "unknown" in t_low or "wt" in t_low or "control" in t_low:
        return ("#6A1B9A", "#6A1B9A")  # Purple for W34 / non-vv061 reference
    if tum_low in ("yes", "y", "true", "1"):
        return ("#B71C1C", "#C62828")  # Dark red for Tumor+
    if tum_low in ("no", "n", "false", "0"):
        return ("#1B5E20", "#2E7D32")  # Dark green for Tumor-
    return ("#37474F", "#455A64")


def _draw_contact_sheet(
    df_sub: pd.DataFrame,
    title: str,
    subtitle: str,
    out_path: Path,
    ncols: int = 4,
    tile_w: int = 560,
    tile_h: int = 460,
) -> None:
    n = len(df_sub)
    if n == 0:
        raise ValueError(f"Empty dataframe for contact sheet {out_path}")
    nrows = int(np.ceil(n / ncols))

    header_h = 72  # per-tile label header height
    pad = 16
    top_banner_h = 95
    canvas_w = ncols * tile_w + (ncols + 1) * pad
    canvas_h = top_banner_h + nrows * (tile_h + header_h) + (nrows + 1) * pad

    canvas = Image.new("RGB", (canvas_w, canvas_h), (245, 246, 248))
    draw = ImageDraw.Draw(canvas)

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
            if os.path.exists(p):
                try:
                    return ImageFont.truetype(p, size=size)
                except Exception:
                    pass
        return ImageFont.load_default()

    f_title = load_font(30, bold=True)
    f_sub = load_font(18, bold=False)
    f_card_top = load_font(19, bold=True)
    f_card_bot = load_font(16, bold=False)

    # Top banner
    draw.rectangle([0, 0, canvas_w, top_banner_h], fill=(24, 32, 44))
    draw.text((pad, 14), title, fill=(255, 255, 255), font=f_title)
    draw.text((pad, 54), subtitle, fill=(205, 214, 224), font=f_sub)

    for idx, (_, row) in enumerate(df_sub.iterrows()):
        r = idx // ncols
        c = idx % ncols
        x0 = pad + c * (tile_w + pad)
        y0 = top_banner_h + pad + r * (tile_h + header_h + pad)

        bg_hex, border_hex = _badge_color(str(row["treatment"]), str(row["tumor"]))
        # Card background & border
        draw.rectangle(
            [x0 - 2, y0 - 2, x0 + tile_w + 2, y0 + header_h + tile_h + 2],
            fill=(255, 255, 255),
            outline=border_hex,
            width=3,
        )
        # Card header bar
        draw.rectangle([x0, y0, x0 + tile_w, y0 + header_h], fill=bg_hex)

        line1 = f"{row['slide_label']} | ID {row['sample_id']} | {row['treatment']}"
        tum_str = f"Tumor: {row['tumor']}"
        afp_str = _format_afp(row.get("afp_ng_ml"))
        lb_str = _format_liver_pct(row.get("liver_pct"))
        batch_str = f"{row['stain_date']} {row['tray']}"
        line2 = f"{tum_str} | {afp_str} | {lb_str}"
        line3 = f"Stain: {batch_str} | {int(row['level0_w'])}x{int(row['level0_h'])} px"

        draw.text((x0 + 10, y0 + 5), line1, fill=(255, 255, 255), font=f_card_top)
        draw.text((x0 + 10, y0 + 29), line2, fill=(245, 245, 245), font=f_card_bot)
        draw.text((x0 + 10, y0 + 49), line3, fill=(225, 232, 240), font=f_card_bot)

        # Load overview and letterbox cleanly onto white glass background
        ov_path = Path(row["overview_path"])
        with Image.open(ov_path) as im:
            im = im.convert("RGB")
            contained = ImageOps.contain(im, (tile_w - 8, tile_h - 8), method=Image.Resampling.LANCZOS)
        px = x0 + (tile_w - contained.width) // 2
        py = y0 + header_h + (tile_h - contained.height) // 2
        canvas.paste(contained, (px, py))

    out_path.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_path, format="PNG", optimize=True)
    print(f"Wrote contact sheet: {out_path} ({canvas_w}x{canvas_h}, {n} slides)", flush=True)


def _draw_batch_contact_sheet(df: pd.DataFrame, out_path: Path) -> None:
    """Grouped contact sheet: 10/29/26 (T-15, T-14) vs 10/30/26 (T-1, T-2, T-3) for verified slides."""
    tray_order = ["T-15", "T-14", "T-1", "T-2", "T-3"]
    df = df.copy()
    df["tray_rank"] = df["tray"].apply(lambda t: tray_order.index(t) if t in tray_order else 99)

    b1 = df[df["stain_date"].str.contains("10/29|10-29", na=False, regex=True)].sort_values(["tray_rank", "slide_order"])
    b2 = df[df["stain_date"].str.contains("10/30|10-30", na=False, regex=True)].sort_values(["tray_rank", "slide_order"])
    other = df[~df.index.isin(b1.index) & ~df.index.isin(b2.index)]
    assert len(b1) + len(b2) + len(other) == len(df)
    assert len(other) == 0, f"Unexpected stain dates: {other['stain_date'].unique()}"

    groups = [
        (f"BATCH 1 — Stain Date 10/29/26 (Trays T-15 & T-14, n={len(b1)})", b1),
        (f"BATCH 2 — Stain Date 10/30/26 (Trays T-1, T-2 & T-3, n={len(b2)})", b2),
    ]
    if len(other) > 0:
        groups.append((f"OTHER / UNKNOWN DATE (n={len(other)})", other))

    ncols = 6
    tile_w = 380
    tile_h = 310
    header_h = 62
    pad = 12
    top_banner_h = 90
    sec_banner_h = 46

    total_h = top_banner_h + pad
    for _, gdf in groups:
        nrows = int(np.ceil(len(gdf) / ncols))
        total_h += sec_banner_h + pad + nrows * (tile_h + header_h + pad) + pad

    canvas_w = ncols * tile_w + (ncols + 1) * pad
    canvas = Image.new("RGB", (canvas_w, total_h), (242, 244, 247))
    draw = ImageDraw.Draw(canvas)

    def load_font(size: int, bold: bool = False):
        paths = (
            ["/System/Library/Fonts/Supplemental/Arial Bold.ttf", "/System/Library/Fonts/Helvetica.ttc"]
            if bold
            else ["/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Helvetica.ttc"]
        )
        for p in paths:
            if os.path.exists(p):
                try:
                    return ImageFont.truetype(p, size=size)
                except Exception:
                    pass
        return ImageFont.load_default()

    f_title = load_font(28, bold=True)
    f_sub = load_font(17, bold=False)
    f_sec = load_font(21, bold=True)
    f_c1 = load_font(15, bold=True)
    f_c2 = load_font(13, bold=False)

    draw.rectangle([0, 0, canvas_w, top_banner_h], fill=(24, 32, 44))
    draw.text((pad, 12), f"CPC59402 pS6 IHC — All {len(df)} Verified vv061 Slides Grouped by Staining Batch & Tray", fill=(255, 255, 255), font=f_title)
    draw.text(
        (pad, 50),
        "Header color: Red = Tumor+, Green = Tumor-. Slide33 (W34, unknown) excluded from primary plots. Ordered by Tray & Slide#.",
        fill=(205, 214, 224),
        font=f_sub,
    )

    cur_y = top_banner_h + pad
    for sec_title, gdf in groups:
        draw.rectangle([pad, cur_y, canvas_w - pad, cur_y + sec_banner_h], fill=(52, 73, 94))
        draw.text((pad + 14, cur_y + 10), sec_title, fill=(255, 255, 255), font=f_sec)
        cur_y += sec_banner_h + pad

        for idx, (_, row) in enumerate(gdf.iterrows()):
            r = idx // ncols
            c = idx % ncols
            x0 = pad + c * (tile_w + pad)
            y0 = cur_y + r * (tile_h + header_h + pad)

            bg_hex, border_hex = _badge_color(str(row["treatment"]), str(row["tumor"]))
            draw.rectangle(
                [x0 - 1, y0 - 1, x0 + tile_w + 1, y0 + header_h + tile_h + 1],
                fill=(255, 255, 255),
                outline=border_hex,
                width=2,
            )
            draw.rectangle([x0, y0, x0 + tile_w, y0 + header_h], fill=bg_hex)
            l1 = f"{row['tray']} | {row['slide_label']} | ID {row['sample_id']}"
            l2 = f"{row['treatment']} | Tum:{row['tumor']}"
            l3 = f"{_format_afp(row.get('afp_ng_ml'))} | {_format_liver_pct(row.get('liver_pct'))}"
            draw.text((x0 + 7, y0 + 4), l1, fill=(255, 255, 255), font=f_c1)
            draw.text((x0 + 7, y0 + 24), l2, fill=(242, 244, 246), font=f_c2)
            draw.text((x0 + 7, y0 + 41), l3, fill=(224, 232, 240), font=f_c2)

            with Image.open(row["overview_path"]) as im:
                im = im.convert("RGB")
                contained = ImageOps.contain(im, (tile_w - 6, tile_h - 6), method=Image.Resampling.LANCZOS)
            px = x0 + (tile_w - contained.width) // 2
            py = y0 + header_h + (tile_h - contained.height) // 2
            canvas.paste(contained, (px, py))

        nrows = int(np.ceil(len(gdf) / ncols))
        cur_y += nrows * (tile_h + header_h + pad) + pad

    out_path.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(out_path, format="PNG", optimize=True)
    print(f"Wrote batch contact sheet: {out_path} ({canvas_w}x{total_h})", flush=True)


def run_contact_sheets() -> None:
    df = _load_merged_metadata()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    # Exclude Slide33 (W34 / unknown_excluded) per user decision; assert 38 verified vv061 slides
    if "exclude_flag" in df.columns:
        is_excl = df["exclude_flag"].astype(str).str.lower().isin(["true", "1", "yes"])
    else:
        is_excl = df["sample_id"].str.upper().eq("W34")
    df_valid = df[~is_excl].copy()
    assert len(df_valid) == 38, f"Expected 38 verified vv061 slides, got {len(df_valid)}"

    df_cre = df_valid[df_valid["treatment"].eq("cre")].copy()
    df_caragc = df_valid[df_valid["treatment"].eq("cre+caRagC")].copy()

    assert len(df_cre) + len(df_caragc) == 38, (
        f"Group partition mismatch: cre={len(df_cre)}, cre+caRagC={len(df_caragc)}"
    )

    # Sort within treatment by tumor (YES first, then no) and AFP descending
    def sort_group(g: pd.DataFrame) -> pd.DataFrame:
        g = g.copy()
        g["tum_rank"] = g["tumor"].astype(str).str.lower().map({"yes": 0, "true": 0, "no": 1, "false": 1}).fillna(2)
        g["afp_sort"] = pd.to_numeric(g["afp_ng_ml"], errors="coerce").fillna(-1.0)
        return g.sort_values(["tum_rank", "afp_sort", "slide_order"], ascending=[True, False, True])

    _draw_contact_sheet(
        sort_group(df_cre),
        title=f"CPC59402 pS6 IHC — AAV-Cre Control (n={len(df_cre)} verified vv061 slides)",
        subtitle="Sorted by Tumor status (Red=Tumor+, Green=Tumor-) then AFP descending. Slide33 (W34, unknown) excluded.",
        out_path=FIGURES_DIR / "contact_sheet_cre.png",
        ncols=4,
    )

    caragc_sorted = sort_group(df_caragc).reset_index(drop=True)
    mid = int(np.ceil(len(caragc_sorted) / 2))
    _draw_contact_sheet(
        caragc_sorted.iloc[:mid],
        title=f"CPC59402 pS6 IHC — AAV-Cre + caRagC (Part 1 of 2: slides 1–{mid} of {len(caragc_sorted)})",
        subtitle="Sorted by Tumor status (Red=Tumor+, Green=Tumor-) then AFP descending. Slide33 (W34, unknown) excluded.",
        out_path=FIGURES_DIR / "contact_sheet_cre_caRagC_part1.png",
        ncols=4,
    )
    _draw_contact_sheet(
        caragc_sorted.iloc[mid:],
        title=f"CPC59402 pS6 IHC — AAV-Cre + caRagC (Part 2 of 2: slides {mid+1}–{len(caragc_sorted)} of {len(caragc_sorted)})",
        subtitle="Sorted by Tumor status (Red=Tumor+, Green=Tumor-) then AFP descending. Slide33 (W34, unknown) excluded.",
        out_path=FIGURES_DIR / "contact_sheet_cre_caRagC_part2.png",
        ncols=4,
    )

    _draw_batch_contact_sheet(df_valid, FIGURES_DIR / "contact_sheet_by_stain_batch.png")


def run_highres_crops(
    spec_path: Path,
    out_fig: Path | None = None,
    montage_title: str | None = None,
    montage_subtitle: str | None = None,
    index_name: str = "crops_20x_index.csv",
    ncols: int = 4,
    force: bool = False,
) -> None:
    """
    Fetch 20x full-res 1024x1024 px (~276x276 um) crops from a JSON specification list,
    cache both raw (no scale bar) and annotated (with scale bar) PNGs, and build
    a labeled high-res montage PNG. Optionally supports panel_type="overview_annotated"
    to include an overview with drawn ROI boxes for locator panels!
    """
    df = _load_merged_metadata().set_index("sample_id", drop=False)
    specs = json.loads(spec_path.read_text())
    CROPS_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    records = []
    panel_imgs: list[tuple[dict[str, Any], Image.Image]] = []

    for i, sp in enumerate(specs, start=1):
        sid = str(sp["sample_id"])
        assert sid in df.index, f"sample_id {sid!r} not in merged metadata"
        row = df.loc[sid]
        slide_id = str(row["slide_id"])
        l0_w = int(row["level0_w"])
        l0_h = int(row["level0_h"])
        panel_type = sp.get("panel_type", "crop_20x")

        if panel_type == "overview_annotated":
            with Image.open(row["overview_path"]) as im:
                ov_im = im.convert("RGB")
            ow, oh = ov_im.size
            odraw = ImageDraw.Draw(ov_im)
            # Draw labeled ROI locator rectangles
            for box in sp.get("boxes", []):
                bx = int(round(box["x_l0"] / l0_w * ow))
                by = int(round(box["y_l0"] / l0_h * oh))
                bw = max(14, int(round(box.get("w_l0", 1024) / l0_w * ow)))
                bh = max(14, int(round(box.get("h_l0", 1024) / l0_h * oh)))
                col = box.get("color", "#FF1744")
                odraw.rectangle([bx, by, bx + bw, by + bh], outline=col, width=5)
                lbl = box.get("label", "")
                if lbl:
                    odraw.rectangle([bx, max(0, by - 26), bx + 28 + 10 * len(lbl), by], fill=col)
                    odraw.text((bx + 6, max(0, by - 22)), lbl, fill=(255, 255, 255))
            panel_im = ImageOps.pad(ov_im, (1024, 1024), color=(255, 255, 255), method=Image.Resampling.LANCZOS)
            rec = {
                "panel_idx": i,
                "panel_type": panel_type,
                "tag": sp["tag"],
                "title": sp["title"],
                "subtitle": sp.get("subtitle", ""),
                "sample_id": sid,
                "slide_label": row["slide_label"],
                "slide_id": slide_id,
                "treatment": row["treatment"],
                "tumor": row["tumor"],
                "afp_ng_ml": row.get("afp_ng_ml"),
                "stain_date": row["stain_date"],
                "tray": row["tray"],
                "x_l0": 0,
                "y_l0": 0,
                "w_l0": l0_w,
                "h_l0": l0_h,
                "fov_um_x": round(l0_w * float(row["mpp_x"]), 1),
                "fov_um_y": round(l0_h * float(row["mpp_y"]), 1),
                "raw_path": str(row["overview_path"]),
                "scalebar_path": "",
            }
            records.append(rec)
            panel_imgs.append((rec, panel_im))
            continue

        crop_w = int(sp.get("w", 1024))
        crop_h = int(sp.get("h", 1024))

        if "x" in sp and "y" in sp:
            x = int(sp["x"])
            y = int(sp["y"])
        else:
            cx = int(round(float(sp["fx"]) * l0_w))
            cy = int(round(float(sp["fy"]) * l0_h))
            x = max(0, min(l0_w - crop_w, cx - crop_w // 2))
            y = max(0, min(l0_h - crop_h, cy - crop_h // 2))

        tag = re.sub(r"[^A-Za-z0-9_-]+", "_", sp["tag"])
        raw_path = CROPS_DIR / f"{i:02d}_{row['slide_label']}_{sid}_{tag}_raw.png"
        bar_path = CROPS_DIR / f"{i:02d}_{row['slide_label']}_{sid}_{tag}_scalebar.png"

        for burn, out_p in [(False, raw_path), (True, bar_path)]:
            if force or validate_existing_png(out_p) is None:
                raw = fetch_snapshot_png(
                    slide_id=slide_id,
                    x=x,
                    y=y,
                    w=crop_w,
                    h=crop_h,
                    max_dim=max(crop_w, crop_h),
                    burn_scale_bar=burn,
                    burn_annotations=False,
                )
                tmp = out_p.with_suffix(".png.tmp")
                tmp.write_bytes(raw)
                os.replace(tmp, out_p)

        with Image.open(bar_path) as im:
            panel_im = im.convert("RGB")
        rec = {
            "panel_idx": i,
            "panel_type": panel_type,
            "tag": sp["tag"],
            "title": sp["title"],
            "subtitle": sp.get("subtitle", ""),
            "sample_id": sid,
            "slide_label": row["slide_label"],
            "slide_id": slide_id,
            "treatment": row["treatment"],
            "tumor": row["tumor"],
            "afp_ng_ml": row.get("afp_ng_ml"),
            "stain_date": row["stain_date"],
            "tray": row["tray"],
            "x_l0": x,
            "y_l0": y,
            "w_l0": crop_w,
            "h_l0": crop_h,
            "fov_um_x": round(crop_w * float(row["mpp_x"]), 1),
            "fov_um_y": round(crop_h * float(row["mpp_y"]), 1),
            "raw_path": str(raw_path),
            "scalebar_path": str(bar_path),
        }
        records.append(rec)
        panel_imgs.append((rec, panel_im))
        print(
            f"  [20x {i:02d}/{len(specs)}] {row['slide_label']} ID {sid} ({sp['tag']}) "
            f"@ L0=({x},{y}) {crop_w}x{crop_h} -> {bar_path.name}",
            flush=True,
        )

    pd.DataFrame(records).to_csv(CROPS_DIR / index_name, index=False)

    # Assemble clean high-res montage
    use_ncols = min(ncols, len(panel_imgs))
    nrows = int(np.ceil(len(panel_imgs) / use_ncols))
    tile_sz = 560
    header_h = 78
    pad = 16
    top_h = 88
    cw = use_ncols * tile_sz + (use_ncols + 1) * pad
    ch = top_h + nrows * (tile_sz + header_h) + (nrows + 1) * pad
    canvas = Image.new("RGB", (cw, ch), (245, 246, 248))
    draw = ImageDraw.Draw(canvas)

    def load_font(size: int, bold: bool = False):
        paths = (
            ["/System/Library/Fonts/Supplemental/Arial Bold.ttf", "/System/Library/Fonts/Helvetica.ttc"]
            if bold
            else ["/System/Library/Fonts/Supplemental/Arial.ttf", "/System/Library/Fonts/Helvetica.ttc"]
        )
        for p in paths:
            if os.path.exists(p):
                try:
                    return ImageFont.truetype(p, size=size)
                except Exception:
                    pass
        return ImageFont.load_default()

    f_t = load_font(28, bold=True)
    f_s = load_font(17, bold=False)
    f_p1 = load_font(18, bold=True)
    f_p2 = load_font(15, bold=False)

    t_text = montage_title or "CPC59402 pS6 IHC — Representative 20x Full-Resolution Crops (1024x1024 px = 276x276 um)"
    s_text = montage_subtitle or "Native 20x scan resolution (0.27 um/px) with MacScope scale bars. Compare cellular pS6 pattern, nodules, edge rim, and stain dates."
    draw.rectangle([0, 0, cw, top_h], fill=(24, 32, 44))
    draw.text((pad, 12), t_text, fill=(255, 255, 255), font=f_t)
    draw.text((pad, 49), s_text, fill=(205, 214, 224), font=f_s)

    for idx, (rec, im) in enumerate(panel_imgs):
        r = idx // use_ncols
        c = idx % use_ncols
        x0 = pad + c * (tile_sz + pad)
        y0 = top_h + pad + r * (tile_sz + header_h + pad)
        bg_hex, border_hex = _badge_color(str(rec["treatment"]), str(rec["tumor"]))

        draw.rectangle([x0 - 2, y0 - 2, x0 + tile_sz + 2, y0 + header_h + tile_sz + 2], fill=(255, 255, 255), outline=border_hex, width=3)
        draw.rectangle([x0, y0, x0 + tile_sz, y0 + header_h], fill=bg_hex)

        p_letter = chr(ord("A") + idx)
        l1 = f"{p_letter}. {rec['title']}"
        l2 = f"{rec['slide_label']} | ID {rec['sample_id']} | {rec['treatment']} | Tum:{rec['tumor']} | {_format_afp(rec['afp_ng_ml'])}"
        l3 = f"{rec['stain_date']} {rec['tray']} | {rec['subtitle']}"
        draw.text((x0 + 9, y0 + 5), l1, fill=(255, 255, 255), font=f_p1)
        draw.text((x0 + 9, y0 + 29), l2, fill=(242, 245, 248), font=f_p2)
        draw.text((x0 + 9, y0 + 51), l3, fill=(224, 232, 240), font=f_p2)

        resized = im.resize((tile_sz, tile_sz), Image.Resampling.LANCZOS)
        canvas.paste(resized, (x0, y0 + header_h))

    montage_path = out_fig or (FIGURES_DIR / "highres_20x_montage.png")
    canvas.save(montage_path, format="PNG", optimize=True)
    print(f"Wrote 20x montage: {montage_path} ({cw}x{ch}, {len(panel_imgs)} panels)", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch-overviews", action="store_true")
    parser.add_argument("--contact-sheets", action="store_true")
    parser.add_argument("--highres-crops", action="store_true")
    parser.add_argument("--crops-config", type=Path, default=OUTPUTS_DIR / "crops_20x_spec.json")
    parser.add_argument("--out-fig", type=Path, default=None)
    parser.add_argument("--montage-title", type=str, default=None)
    parser.add_argument("--montage-subtitle", type=str, default=None)
    parser.add_argument("--index-name", type=str, default="crops_20x_index.csv")
    parser.add_argument("--ncols", type=int, default=4)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    if not (args.fetch_overviews or args.contact_sheets or args.highres_crops):
        parser.error("Specify at least one of --fetch-overviews, --contact-sheets, --highres-crops")

    if args.fetch_overviews:
        run_fetch_overviews(max_workers=args.workers, force=args.force)
    if args.contact_sheets:
        run_contact_sheets()
    if args.highres_crops:
        run_highres_crops(
            args.crops_config,
            out_fig=args.out_fig,
            montage_title=args.montage_title,
            montage_subtitle=args.montage_subtitle,
            index_name=args.index_name,
            ncols=args.ncols,
            force=args.force,
        )


if __name__ == "__main__":
    main()
