"""Set a rendered panel to an exact width without resampling (user 2026-10-20: B 102.5 mm, C 48.5 mm wide).

R sizes the file from the text boxes, which leaves 2-3 mm of white left and right of the ink. This finds the ink in
the 600-dpi PNG, centres it in the requested width, and applies the same horizontal window to the SVG (viewBox) and
the PDF (re-made from that SVG). The height is left alone, so files that line up top-aligned still do.
Stops if the ink is wider than the requested width.

usage: python fit_width.py <name without extension, in png/> <width mm> <new name> [left margin mm]
The optional left margin (2026-10-21) puts the ink that far from the left edge instead of centring it, so panels
padded to one width keep their y axes in line.
"""
import os
import re
import subprocess
import sys

import numpy as np
from PIL import Image

DPI = 600
# archive 2026-10-23: the R scripts in this archive render into <panel>/_rebuild, so that is where this
# post-processing step reads and writes too. OUTDIR overrides it.
ROOT = os.environ.get('OUTDIR',
                     os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '_rebuild'))
name, width, new = sys.argv[1], float(sys.argv[2]), sys.argv[3]
im = Image.open(os.path.join(ROOT, 'png', name + '.png')).convert('RGB')
ink = np.where((np.asarray(im.convert('L')) < 250).any(0))[0]
x0, x1 = int(ink.min()), int(ink.max()) + 1
W = int(round(width / 25.4 * DPI))
if x1 - x0 > W:
    raise SystemExit(f'{name}: ink is {(x1 - x0) / DPI * 25.4:.2f} mm, wider than {width} mm')
left = x0 - (W - (x1 - x0)) // 2                       # window start in the old pixels (may be < 0)
if len(sys.argv) > 4:                                   # left-aligned: ink starts LEFT_MM from the left edge
    left = x0 - int(round(float(sys.argv[4]) / 25.4 * DPI))
out = Image.new('RGB', (W, im.height), 'white')
out.paste(im.crop((max(left, 0), 0, min(left + W, im.width), im.height)), (max(-left, 0), 0))
out.save(os.path.join(ROOT, 'png', new + '.png'), dpi=(DPI, DPI))

svg = open(os.path.join(ROOT, 'svg', name + '.svg'), encoding='utf-8').read()
# viewBox may already start off 0 when the source was itself cut by this script (2026-10-21)
m = re.search(r"width='([\d.]+)pt' height='([\d.]+)pt' viewBox='([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)'", svg)
pt_w, pt_h = float(m.group(1)), float(m.group(2))
vx0, vy0 = float(m.group(3)), float(m.group(4))
s = pt_w / im.width                                     # pt per old pixel
nw, nx = W * s, vx0 + left * s
svg = svg.replace(m.group(0), f"width='{nw:.2f}pt' height='{pt_h:.2f}pt' viewBox='{nx:.2f} {vy0:.2f} {nw:.2f} {pt_h:.2f}'", 1)
# the white background rect is drawn at x = 0 with the old width; widen it over the new window
svg = re.sub(r"<rect (x='[-\d.]+' )?width='[^']*' height='100%'",
             f"<rect x='{min(nx, vx0):.2f}' width='{max(vx0 + pt_w, nx + nw) - min(nx, vx0):.2f}' height='100%'", svg, count=1)
open(os.path.join(ROOT, 'svg', new + '.svg'), 'w', encoding='utf-8').write(svg)
R = os.path.abspath(ROOT).replace(os.sep, '/')
r = subprocess.run(['Rscript', '-e',
                    f"rsvg::rsvg_pdf('{R}/svg/{new}.svg', '{R}/pdf/{new}.pdf')"], capture_output=True, text=True)
if r.returncode:
    raise SystemExit(r.stderr)
print(f'{new}: ink {(x1 - x0) / DPI * 25.4:.2f} mm {"centred" if len(sys.argv) <= 4 else "left-aligned"} in {width} mm, height {im.height / DPI * 25.4:.2f} mm')
