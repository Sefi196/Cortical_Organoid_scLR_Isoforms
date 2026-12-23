# Fig S4 = our Affinity page with panel B swapped for our new
# IsoVis exports on the 9 broad cell types (GLIPR1L2 = IsoVis PDF; WDR83OS = IsoVis screenshot, the only copy we have).
# Panels A and C, the letters and everything outside the B band are left untouched (checked below: every word outside the band
# within 0.05 pt of its original position).
# Run from the project root:  ./py_env_pdf/bin/python -I analysis/figures/figS4_isovis/user_page_2026-12-23/swap_panelB_isovis_broad.py
import os, sys
import pymupdf

D = "analysis/figures/figS4_isovis/user_page_2026-12-23"
PAGE = f"{D}/inputs/user_FigS4_page_2026-12-22.pdf"
GLIPR = f"{D}/inputs/IsoVis_GLIPR1L2_broad.pdf"
WDR = f"{D}/inputs/IsoVis_WDR83OS_broad_screenshot.png"
OUT = f"{D}/FigS4_user_page_isovis_broad.pdf"

# B band on our page: below panel A's x-axis title (ends y 273.6), above the C letter (y 562.6); right of the B letter.
BAND = pymupdf.Rect(45, 279, 590, 562.3)

doc = pymupdf.open(PAGE); pg = doc[0]
words_before = [w for w in pg.get_text("words") if not pymupdf.Rect(w[:4]).intersects(BAND)]

# 1. remove the old IsoVis panels (old lineage groups): text, vector art fully inside the band; nothing outside is touched
pg.add_redact_annot(BAND, fill=(1, 1, 1))
pg.apply_redactions(images=pymupdf.PDF_REDACT_IMAGE_NONE,
                    graphics=pymupdf.PDF_REDACT_LINE_ART_REMOVE_IF_COVERED,
                    text=pymupdf.PDF_REDACT_TEXT_REMOVE)
left = [w for w in pg.get_text("words") if pymupdf.Rect(w[:4]).intersects(BAND)]
assert not left, f"old panel B text left: {left[:5]}"

# 2. place the new panels: same scale for both (full IsoVis width -> W), so their text sizes match; centred like the old ones
W, X0, TOP, GAP = 474.0, 61.0, 285.0, 4.0
g_clip = pymupdf.Rect(0, 10.75, 2263, 693.8)              # IsoVis PDF content rows (page 2263 x 709 pt)
g_h = g_clip.height * W / 2263
pg.show_pdf_page(pymupdf.Rect(X0, TOP, X0 + W, TOP + g_h), pymupdf.open(GLIPR), 0, clip=g_clip)

from PIL import Image
im = Image.open(WDR); w_px, h_px = im.size                 # 2000 x 581 screenshot; content rows 17-564
crop = (0, 17, w_px, 564); tmp = f"{D}/inputs/_wdr_cropped.png"; im.crop(crop).save(tmp)
w_h = (crop[3] - crop[1]) * W / w_px
y2 = TOP + g_h + GAP
pg.insert_image(pymupdf.Rect(X0, y2, X0 + W, y2 + w_h), filename=tmp)
os.remove(tmp)
assert y2 + w_h <= BAND.y1 + 0.01, f"panel B overflows into C: {y2 + w_h:.1f}"

# 3. check nothing outside the band moved
words_after = [w for w in pg.get_text("words") if not pymupdf.Rect(w[:4]).intersects(BAND)]
assert len(words_after) == len(words_before), (len(words_before), len(words_after))
for a, b in zip(sorted(words_before, key=lambda w: (w[4], w[1], w[0])), sorted(words_after, key=lambda w: (w[4], w[1], w[0]))):
    assert a[4] == b[4] and max(abs(a[i] - b[i]) for i in range(4)) < 0.05, (a, b)

doc.save(OUT, garbage=4, deflate=True)
print(f"wrote {OUT}: GLIPR1L2 {X0:.0f},{TOP:.0f} {W:.0f}x{g_h:.1f} pt; WDR83OS y {y2:.1f}-{y2 + w_h:.1f} pt "
      f"(screenshot at {w_px / W * 72:.0f} dpi); {len(words_after)} words outside B unchanged")
