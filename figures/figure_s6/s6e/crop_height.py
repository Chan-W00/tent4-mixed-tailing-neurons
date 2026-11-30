"""Cut a rendered panel to its ink vertically, keeping MARGIN mm of white above and below, without resampling (2026-10-21).

Companion of fit_width.py (horizontal) and pad_top.py: the PNG is cropped, the SVG gets the same window through its
viewBox (y offset and height), and the PDF is re-made from that SVG. The width is left alone.

usage: python crop_height.py <name without extension, in png/> <margin mm> <new name>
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
name, margin, new = sys.argv[1], float(sys.argv[2]), sys.argv[3]
im = Image.open(os.path.join(ROOT, 'png', name + '.png')).convert('RGB')
rows = np.where((np.asarray(im.convert('L')) < 250).any(1))[0]
M = int(round(margin / 25.4 * DPI))
top, bot = int(rows.min()) - M, int(rows.max()) + 1 + M
out = Image.new('RGB', (im.width, bot - top), 'white')
out.paste(im.crop((0, max(top, 0), im.width, min(bot, im.height))), (0, max(-top, 0)))
out.save(os.path.join(ROOT, 'png', new + '.png'), dpi=(DPI, DPI))

svg = open(os.path.join(ROOT, 'svg', name + '.svg'), encoding='utf-8').read()
m = re.search(r"width='([\d.]+)pt' height='([\d.]+)pt' viewBox='([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)'", svg)
pt_w, pt_h = float(m.group(1)), float(m.group(2))
vx, vy, vw, vh = (float(m.group(i)) for i in range(3, 7))
s = pt_h / im.height                                    # pt per old pixel (vertical)
ny, nh = vy + top * s, (bot - top) * s
svg = svg.replace(m.group(0), f"width='{pt_w:.2f}pt' height='{nh:.2f}pt' viewBox='{vx:.2f} {ny:.2f} {vw:.2f} {nh:.2f}'", 1)
open(os.path.join(ROOT, 'svg', new + '.svg'), 'w', encoding='utf-8').write(svg)
R = os.path.abspath(ROOT).replace(os.sep, '/')
r = subprocess.run(['Rscript', '-e',
                    f"rsvg::rsvg_pdf('{R}/svg/{new}.svg', '{R}/pdf/{new}.pdf')"], capture_output=True, text=True)
if r.returncode:
    raise SystemExit(r.stderr)
print(f'{new}: {out.width / DPI * 25.4:.2f} x {out.height / DPI * 25.4:.2f} mm (ink + {margin} mm above and below)')
