#!/usr/bin/env python3
"""Figure 1: DEM map of the study area (A) on top, field photographs in one row below:
(B) summer brine pool, (C) winter pool, (D) sampling pit.
180 mm wide, 450 dpi, RGB (Frontiers double column).

The map and photographs are not part of the repository. By default they are read from
../../Figure1_QaidamMapandFigures (the folder next to GitHub_repository); pass another
folder with --panels.

Outputs figures/main/Figure1.tiff and figures/main/Figure1.jpg
Run:  python scripts/00_Figure1_assemble.py  (from any folder)
      python scripts/00_Figure1_assemble.py --panels /path/to/folder
      python scripts/00_Figure1_assemble.py --photos QB_Photo3.jpg QB_Photo1.jpg   (A-C only)
"""
import argparse, os
from PIL import Image, ImageDraw, ImageFont
Image.MAX_IMAGE_PIXELS = None

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--panels", default=os.path.join(REPO, "..", "..", "Figure1_QaidamMapandFigures"),
                help="folder holding QB-dem-2.tif and the photographs")
ap.add_argument("--map", default="QB-dem-2.tif")
ap.add_argument("--photos", nargs="+",
                default=["QB_Photo3.jpg", "QB_Photo1.jpg", "QB_photo_sampledig.jpg"],
                help="photographs for panels B, C, D ... in order")
ap.add_argument("--out", default=os.path.join(REPO, "figures", "main", "Figure1"),
                help="output path without extension")
a = ap.parse_args()
src = os.path.abspath(a.panels)
for f in [a.map] + a.photos:
    if not os.path.exists(os.path.join(src, f)):
        raise SystemExit(f"Not found: {os.path.join(src, f)}\nUse --panels to point to the folder with the map and photographs.")

DPI = 450; MM = DPI / 25.4
W = round(180 * MM); G = round(1.5 * MM)
dem = Image.open(os.path.join(src, a.map)).convert("RGB")
dh = round(W * dem.height / dem.width); dem = dem.resize((W, dh), Image.LANCZOS)
n = len(a.photos); pw = (W - (n - 1) * G) // n; ph = round(pw * 2 / 3)
H = dh + G + ph
fig = Image.new("RGB", (W, H), "white"); fig.paste(dem, (0, 0))
pos = [(0, 0)]
for k, f in enumerate(a.photos):
    im = Image.open(os.path.join(src, f)).convert("RGB")
    r = im.width / im.height            # centre-crop every photograph to 3:2
    if r > 1.5:
        nw = round(im.height * 1.5); im = im.crop(((im.width - nw) // 2, 0, (im.width - nw) // 2 + nw, im.height))
    elif r < 1.5:
        nh = round(im.width / 1.5); im = im.crop((0, (im.height - nh) // 2, im.width, (im.height - nh) // 2 + nh))
    x = k * (pw + G) if k < n - 1 else W - pw
    fig.paste(im.resize((pw, ph), Image.LANCZOS), (x, dh + G)); pos.append((x, dh + G))

def bold_font(size):
    """Arial Bold (macOS/Windows), else Liberation Sans Bold (Linux), else DejaVu Sans Bold."""
    cands = ["/System/Library/Fonts/Supplemental/Arial Bold.ttf", "/Library/Fonts/Arial Bold.ttf",
             "C:/Windows/Fonts/arialbd.ttf",
             "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf"]
    try:
        import matplotlib.font_manager as fm
        cands.append(fm.findfont(fm.FontProperties(family="DejaVu Sans", weight="bold")))
    except Exception:
        pass
    for c in cands:
        if os.path.exists(c):
            return ImageFont.truetype(c, size)
    return ImageFont.load_default()

fnt = bold_font(round(10 / 72 * DPI))     # 10 pt panel letters
d = ImageDraw.Draw(fig)
for L, (px, py) in zip("ABCDEFG", pos):
    bx = d.textbbox((0, 0), L, font=fnt); w = bx[2] - bx[0]; h = bx[3] - bx[1]; pad = round(0.9 * MM)
    d.rectangle([px, py, px + w + 2 * pad, py + h + 2 * pad], fill="white")
    d.text((px + pad - bx[0], py + pad - bx[1]), L, font=fnt, fill="black")
os.makedirs(os.path.dirname(a.out), exist_ok=True)
fig.save(a.out + ".tiff", dpi=(DPI, DPI), compression="tiff_adobe_deflate")
fig.save(a.out + ".jpg", dpi=(DPI, DPI), quality=95)
print(f"saved -> {a.out}.tiff/.jpg  {W} x {H} px  ({W / MM:.1f} x {H / MM:.1f} mm, {DPI} dpi)")
