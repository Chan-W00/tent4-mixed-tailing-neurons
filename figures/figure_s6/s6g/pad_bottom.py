"""Add white rows at the BOTTOM of a render, without resampling (2026-11-03).

Companion to pad_top.py. Used to equalise the space below the x axis across panels of one row, so
their axis lines sit at the same height when the files are the same height.

usage: python pad_bottom.py <name in png/> <mm> <new name>
"""
import os
import subprocess
import sys

from PIL import Image

DPI = 600
# archive 2026-11-03: a re-run reads and writes <panel>/_rebuild, never the panel folder, matching
# fit_width.py and crop_height.py here. OUT_BASE (or OUTDIR) overrides it.
ROOT = os.environ.get('OUT_BASE', os.environ.get('OUTDIR',
                     os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '_rebuild')))
name, mm, new = sys.argv[1], float(sys.argv[2]), sys.argv[3]
im = Image.open(os.path.join(ROOT, 'png', name + '.png')).convert('RGB')
add = round(mm / 25.4 * DPI)
out = Image.new('RGB', (im.width, im.height + add), 'white')
out.paste(im, (0, 0))
out.save(os.path.join(ROOT, 'png', new + '.png'), dpi=(DPI, DPI))
print(f'{new}: {out.width / DPI * 25.4:.2f} x {out.height / DPI * 25.4:.2f} mm (+{mm} mm below)')

svg_in = os.path.join(ROOT, 'svg', name + '.svg')
if os.path.exists(svg_in):
    import re
    svg = open(svg_in, encoding='utf-8').read()
    m = re.search(r"width='([\d.]+)pt' height='([\d.]+)pt' viewBox='([-\d.]+) ([-\d.]+) ([\d.]+) ([\d.]+)'", svg)
    if m:
        pt_h = float(m.group(2)); vh = float(m.group(6)); nh = pt_h + mm * 72 / 25.4
        svg = svg.replace(m.group(0), "width='%s pt' height='%.2fpt' viewBox='%s %s %s %.2f'" % (
            m.group(1), nh, m.group(3), m.group(4), m.group(5), vh + mm * 72 / 25.4), 1).replace(' pt', 'pt')
        open(os.path.join(ROOT, 'svg', new + '.svg'), 'w', encoding='utf-8').write(svg)
        R = ROOT.replace(chr(92), '/')
        subprocess.run(['Rscript', '-e', f"rsvg::rsvg_pdf('{R}/svg/{new}.svg', '{R}/pdf/{new}.pdf')"],
                       capture_output=True, text=True)
