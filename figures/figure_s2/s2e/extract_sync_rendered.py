"""Recover the two synchrony curves from a merged synchrony SVG this folder already rendered
(mea_pair_panels.py syncmerge), for when the Axion source SVGs (drive E:) are not attached.
2026-10-12: E: was not connected and the user asked for the DMSO/RG7834 synchrony at 21.8 x 20.

The box is the axes clip rectangle; x maps to lag -0.3..0.3 s, y to the SYNC_YLIM range plus the
script's 6 % pad. The two grey vertical lines are the synchrony window, the bar value is the
0.005 of the original. Curves are told apart by MERGE_COLS colour.
usage: SYNC_YLIM=lo,hi python extract_sync_rendered.py RENDERED.svg OUT_DIR LABEL1=#col1 LABEL2=#col2
Writes OUT_DIR/<label>.csv (lag_s,value) with '# window=a,b' and '# bar=0.005' header lines;
mea_pair_panels.py reads such a .csv in place of an Axion SVG.
"""
import os, re, sys
src, out = sys.argv[1], sys.argv[2]
pairs = [a.split("=") for a in sys.argv[3:]]
lo, hi = (float(v) for v in os.environ["SYNC_YLIM"].split(","))
pad = 0.06 * (hi - lo); ymin, ymax = lo - pad, hi + pad
s = open(src, encoding="utf-8").read()
r = re.search(r'<clipPath id="[^"]*">\s*<rect x="([\d.]+)" y="([\d.]+)" width="([\d.]+)" height="([\d.]+)"/>', s)
x0, y0, w, h = (float(v) for v in r.groups())
to_lag = lambda x: -0.3 + (x - x0) / w * 0.6
to_val = lambda y: ymin + (y0 + h - y) / h * (ymax - ymin)
paths = re.findall(r'<path d="([^"]*)"[^>]*style="([^"]*)"', s)
win = sorted(to_lag(float(d.split()[1])) for d, st in paths
             if "#b3b3b3" in st and abs(float(d.split()[1]) - float(d.split()[4])) < 1e-6)
os.makedirs(out, exist_ok=True)
for lab, col in pairs:
    d = max((d for d, st in paths if f"stroke: {col.lower()}" in st and "stroke-width: 0.35" in st), key=len)
    n = [float(v) for v in re.findall(r"-?[\d.]+", d)]
    xs, ys = n[0::2], n[1::2]
    with open(os.path.join(out, f"{lab}.csv"), "w", encoding="utf-8") as f:
        f.write(f"# recovered from {os.path.basename(src)}\n# window={win[0]:.6f},{win[1]:.6f}\n# bar=0.005\nlag_s,value\n")
        for x, y in zip(xs, ys):
            f.write(f"{to_lag(x):.7f},{to_val(y):.9f}\n")
    print(lab, len(xs), "points; window", [round(v, 4) for v in win])
