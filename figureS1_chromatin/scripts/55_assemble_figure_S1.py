#!/usr/bin/env python3
"""Assemble Figure S1 (9 panels, A-I; panel D combines H3K27ac and H3K4me3 heatmaps).

TWO CONSTRAINTS DRIVE THE DESIGN, and together they rule out the obvious approach.
  1. Everything fits one page.
  2. Every panel carries the same type size.
A packer that scales panels to fit satisfies (1) and breaks (2): a panel placed at 0.7x has 70% the
type size of one placed at 1.0x, and the difference is glaring once they sit side by side. So there
is no scaling here at all. Each panel is rendered by its R script at exactly the box it occupies -
the boxes live in scripts/_theme_S1.R, which the R side reads too, so a panel and its slot cannot
drift apart - and this script only translates them into place. If a panel does not fit its box,
change the box in _theme_S1.R and re-run that panel's script; do not scale it here.

TILING.
    +--------------+----------------------------+
    | A            |                            |
    +------+-------+   D    H3K27ac heatmap     |
    | B    | C     |        (500 regions)       |
    | K27  | K4me3 |                            |
    +------+-------+----------------------------+
    | F  region    |   E    H3K4me3 heatmap     |
    |    character |        (212 regions)       |
    +--------------+----------------------------+
D and E share one colour scale, and E's height is 212/500 of D's so a row is the same height in both.
    | G     |                                 |
    +-------+   I   loci (69% of width,       |
    | H     |       right-aligned)            |
    +-------+---------------------------------+
    | I  co-repressor axis   | J  ATAC        |
    +------------------------+----------------+
The two stacked panels on the left of each block sum to the height of the tall panel on its right,
so block edges line up across the page.
"""
import os, sys, re
from pypdf import PdfReader, PdfWriter, Transformation
from pypdf.generic import RectangleObject
from reportlab.pdfgen import canvas
from reportlab.lib.colors import black, white

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIG = os.path.join(ROOT, "figures")
SCRIPTS = os.path.join(ROOT, "scripts")
THEME = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_theme_S1.R")
OUTPDF = os.path.join(FIG, "Figure_S1_assembled.pdf")
PT = 72.0
MM = 25.4
# Artboard: 170 x 250 mm. Panels are placed at scale 1.0, so the page is a fixed target that the
# boxes in _theme_S1.R must add up to, not a value derived from whatever the panels happen to be.
import os, re as _re

def _check_fresh(fig_dir, script_dir):
    """Fail if any panel PDF predates the script that draws it - a failed panel run must not be
    papered over with the previous render."""
    stale = []
    for sc in os.listdir(script_dir):
        if not sc.endswith(".R"): continue
        body = open(os.path.join(script_dir, sc), errors="ignore").read()
        for pdf in _re.findall(r's1_save\([^)]*?"([^"]+\.pdf)"', body, _re.S):
            p = os.path.join(fig_dir, pdf)
            if os.path.exists(p) and os.path.getmtime(p) < os.path.getmtime(os.path.join(script_dir, sc)):
                stale.append(f"{pdf} is older than {sc}")
    if stale:
        raise SystemExit("STALE PANELS - the drawing script ran later than the PDF, so it failed:\n  "
                         + "\n  ".join(stale))

PAGE_W = 170.0 / MM
PAGE_H = 250.0 / MM
RIGHT_MARGIN = 0.22
LETTER_PT = 9
GAP = 0.10          # between stacked panels inside a block
BLOCK_GAP = 0.15    # between blocks
TOP = 0.22
LEFT_X, RIGHT_X = 0.28, 3.83
LETTER_DX = -0.17   # J sits right of I, so its gutter is checked by the overlap guard below   # letter sits in the gutter to the left of its panel

FILES = {
    "A": "S1A_gained_unchanged_ratio.pdf",   "B": "S1B_profile_h3k27ac.pdf",
    "C": "S1C_profile_h3k4me3.pdf",          "D": "S1D_heatmap_h3k27ac.pdf",
    "E": "S1E_heatmap_h3k4me3.pdf",          "F": "S1F_regions_by_contrast.pdf",
    "G": "S1G_rna_concordance.pdf",          "H": "S1H_tracks_clear.pdf",
    "I": "S1I_usf2_hdac_axis.pdf",           "J": "S1J_atac_identifiability.pdf",
}

# Final manuscript 9-panel lettering (S1A-I): slots D and E are the stacked H3K27ac + H3K4me3
# heatmaps sharing a single Panel D label, shifting downstream panel letters F-J -> E-I.
DISPLAY_LETTER = {
    "A": "A", "B": "B", "C": "C",
    "D": "D", "E": None,
    "F": "E", "G": "F", "H": "G", "I": "H", "J": "I",
}

def read_boxes():
    """Parse S1_BOX out of _theme_S1.R so R and Python cannot disagree about panel geometry."""
    txt = open(THEME).read()
    m = re.search(r"S1_BOX <- list\((.*?)\n\)", txt, re.S)
    if not m:
        print("FAIL: S1_BOX not found in", THEME); sys.exit(1)
    return {k: (float(w), float(h)) for k, w, h in
            re.findall(r"(\w+)\s*=\s*c\(w\s*=\s*([\d.]+),\s*h\s*=\s*([\d.]+)\)", m.group(1))}

def main():
    _check_fresh(FIG, SCRIPTS)
    B = read_boxes()
    for k in FILES:
        if k not in B:
            print(f"FAIL: no box for panel {k}"); sys.exit(1)

    # Explicit placement, in inches from the top-left. Each entry is (x, y, panel); the width and
    # height come from S1_BOX so this table and the R side cannot disagree.
    yA  = TOP                              # left column: A, then B and C side by side
    yBC = yA + B["A"][1] + GAP
    yD  = TOP                              # right column: D over E
    yE  = yD + B["D"][1] + GAP
    left_bottom  = yBC + B["B"][1]
    right_bottom = yE + B["E"][1]
    if abs(left_bottom - right_bottom) > 0.02:
        print(f"  note: left column ends at {left_bottom:.2f} in, right at {right_bottom:.2f} in")
    y2 = max(left_bottom, right_bottom) + BLOCK_GAP
    y3 = y2 + max(B["F"][1] + GAP + B["G"][1], B["H"][1]) + BLOCK_GAP

    # I and J share the last row: I left, J right-aligned
    coords = {
        "A": (LEFT_X, yA),
        "B": (LEFT_X, yBC),
        "C": (LEFT_X + B["B"][0] + 0.24, yBC),
        "D": (RIGHT_X, yD),
        "E": (RIGHT_X, yE),
        "F": (LEFT_X, y2),
        "G": (LEFT_X, y2 + B["F"][1] + GAP),
        "H": (PAGE_W - RIGHT_MARGIN - B["H"][0], y2),
        "I": (LEFT_X, y3),
        "J": (PAGE_W - RIGHT_MARGIN - B["J"][0] + 0.06, y3),
    }
    place = {k: (x, y, *B[k]) for k, (x, y) in coords.items()}
    content_h = y3 + max(B["I"][1], B["J"][1]) + TOP
    page_h = PAGE_H
    print(f"artboard: {PAGE_W*MM:.0f} x {PAGE_H*MM:.0f} mm  ({PAGE_W:.3f} x {PAGE_H:.3f} in)")
    print(f"content:  {content_h:.3f} in, leaving {(PAGE_H - content_h):.3f} in")
    if content_h > PAGE_H + 0.01:
        print(f"FAIL: content is {content_h - PAGE_H:.3f} in taller than the artboard. "
              f"Shrink a box in _theme_S1.R and re-run that panel.")
        sys.exit(1)
    widest = max(x + w for x, y, w, h in place.values())
    if widest > PAGE_W - 0.02:
        print(f"FAIL: content reaches {widest:.3f} in, past the {PAGE_W:.3f} in artboard width.")
        sys.exit(1)

    for k, (x, yt, w, h) in place.items():
        lbl = DISPLAY_LETTER[k]
        if not lbl:
            continue
        lx = x + LETTER_DX
        for k2, (x2, yt2, w2, h2) in place.items():
            if k2 != k and x2 <= lx <= x2 + w2 and yt2 - 0.02 <= yt <= yt2 + h2:
                print(f"  note: letter {lbl} sits over panel {k2}; widen its gutter in _theme_S1.R")

    ground = os.path.join(FIG, ".s1_ground.pdf")
    c = canvas.Canvas(ground, pagesize=(PAGE_W * PT, page_h * PT))
    c.setFillColor(white); c.rect(0, 0, PAGE_W * PT, page_h * PT, stroke=0, fill=1)
    c.showPage(); c.save()

    lay = os.path.join(FIG, ".s1_letters.pdf")
    c = canvas.Canvas(lay, pagesize=(PAGE_W * PT, page_h * PT))
    c.setFillColor(black); c.setFont("Helvetica-Bold", LETTER_PT)
    for k, (x, yt, w, h) in place.items():
        lbl = DISPLAY_LETTER[k]
        if lbl:
            c.drawString((x + LETTER_DX) * PT, (page_h - yt) * PT - LETTER_PT, lbl)
    c.showPage(); c.save()

    body = PdfWriter()
    page = body.add_blank_page(width=PAGE_W * PT, height=page_h * PT)
    for k, (x, yt, w, h) in place.items():
        path = os.path.join(FIG, FILES[k])
        if not os.path.exists(path):
            print(f"FAIL: missing {FILES[k]}"); sys.exit(1)
        src = PdfReader(path).pages[0]
        sw, sh = float(src.mediabox.width) / PT, float(src.mediabox.height) / PT
        if abs(sw - w) > 0.02 or abs(sh - h) > 0.02:
            print(f"FAIL: panel {k} is {sw:.2f}x{sh:.2f} in but its box is {w:.2f}x{h:.2f} in.\n"
                  f"      Re-run the script that draws it - do not scale it here, that would make "
                  f"its type size differ from every other panel.")
            sys.exit(1)
        ox, oy = float(src.mediabox.left), float(src.mediabox.bottom)
        t = Transformation().translate(-ox, -oy).translate(x * PT, (page_h - yt - h) * PT)
        page.merge_transformed_page(src, t, expand=False)
    tmp = os.path.join(FIG, ".s1_body.pdf")
    with open(tmp, "wb") as fh:
        body.write(fh)

    pg = PdfReader(ground).pages[0]
    pg.merge_page(PdfReader(tmp).pages[0])     # panels over the white ground
    pg.merge_page(PdfReader(lay).pages[0])     # letters last, so nothing can cover them
    out = PdfWriter(); out.add_page(pg)
    out.pages[0].mediabox = RectangleObject([0, 0, PAGE_W * PT, page_h * PT])
    with open(OUTPDF, "wb") as fh:
        out.write(fh)
    for f in (tmp, lay, ground):
        try:
            os.remove(f)
        except OSError:  # ANALYSIS_OK[best-effort-fan-out]: scratch PDFs already merged into OUTPDF; a failed unlink leaves a stray temp file and changes no figure content, so it must not abort an assembly that already succeeded; correctness is enforced upstream by _check_fresh() and the box/artboard assertions
            pass
    print("wrote", OUTPDF)
    print("panels:", " ".join(lbl for lbl in (DISPLAY_LETTER[k] for k in sorted(place)) if lbl))

if __name__ == "__main__":
    main()
