"""Add white space above a rendered panel without resampling (user 2026-10-21: S6H 'move it down a bit').

The 600-dpi PNG gets PAD mm of white on top; the SVG gets the same space by extending its viewBox upwards (the white
background rect is widened over it), and the PDF is re-made from that SVG. Width and drawing are unchanged.

usage: python pad_top.py <name without extension, in png/> <pad mm> <new name>
"""
import os
import re
import subprocess
import sys

from PIL import Image

DPI = 600
# archive 2026-10-23: the R scripts in this archive render into <panel>/_rebuild, so that is where this
# post-processing step reads and writes too. OUTDIR overrides it.
ROOT = os.environ.get('OUTDIR',
                     os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '_rebuild'))
name, pad, new = sys.argv[1], float(sys.argv[2]), sys.argv[3]
im = Image.open(os.path.join(ROOT, 'png', name + '.png')).convert('RGB')
P = int(round(pad / 25.4 * DPI))
out = Image.new('RGB', (im.width, im.height + P), 'white')
out.paste(im, (0, P))
out.save(os.path.join(ROOT, 'png', new + '.png'), dpi=(DPI, DPI))

svg = open(os.path.join(ROOT, 'svg', name + '.svg'), encoding='utf-8').read()
m = re.search(r"width='([\d.]+)pt' height='([\d.]+)pt' viewBox='([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)'", svg)
pt_w, pt_h = float(m.group(1)), float(m.group(2))
vx, vy, vw, vh = (float(m.group(i)) for i in range(3, 7))
pp = pad / 25.4 * 72                                    # pad in pt (= SVG user units here)
svg = svg.replace(m.group(0), f"width='{pt_w:.2f}pt' height='{pt_h + pp:.2f}pt' viewBox='{vx:.2f} {vy - pp:.2f} {vw:.2f} {vh + pp:.2f}'", 1)
svg = re.sub(r"<rect (x='[-\d.]+' )?width=", lambda r: f"<rect {r.group(1) or ''}y='{vy - pp:.2f}' width=", svg, count=1)
svg = svg.replace("height='100%'", f"height='{vh + pp:.2f}'", 1)
open(os.path.join(ROOT, 'svg', new + '.svg'), 'w', encoding='utf-8').write(svg)
R = os.path.abspath(ROOT).replace(os.sep, '/')
r = subprocess.run(['Rscript', '-e',
                    f"rsvg::rsvg_pdf('{R}/svg/{new}.svg', '{R}/pdf/{new}.pdf')"], capture_output=True, text=True)
if r.returncode:
    raise SystemExit(r.stderr)
print(f'{new}: {pad} mm added on top, now {out.width / DPI * 25.4:.2f} x {out.height / DPI * 25.4:.2f} mm')
