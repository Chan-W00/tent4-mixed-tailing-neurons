"""Assert that the four Fig 4 row readouts share one panel rectangle (user, 2026-10-29).

The panels are separate files placed side by side, so nothing in the rendering stops them drifting
apart; this reads the axis spines out of the SVGs and fails if they do. 0.0035 mm is the SVG's own
rounding step (coordinates are written to 0.01 pt), so that is the tightest any check can be.

    python -X utf8 -I check_row_geometry.py [svg_dir]
"""
import glob
import os
import re
import sys

PT_MM = 25.4 / 72
TOL = 0.004                       # one SVG rounding step
KEYS = ["G_frequency", "Tail_length", "Half_life", "RNA_level"]
d = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "svg")


def spines(path):
    s = open(path, encoding="utf-8").read()
    pl = [tuple(map(float, t)) for t in
          re.findall(r"<polyline points='([-\d.]+),([-\d.]+) ([-\d.]+),([-\d.]+) '", s)]
    v = [q for q in pl if abs(q[0] - q[2]) < 0.01 and abs(q[1] - q[3]) > 20][0]
    h = [q for q in pl if abs(q[1] - q[3]) < 0.01 and abs(q[0] - q[2]) > 20][0]
    return v[0] * PT_MM, min(v[1], v[3]) * PT_MM, h[1] * PT_MM


rows = []
for k in KEYS:
    f = glob.glob(os.path.join(d, "*%s*24x35mm.svg" % k))
    if not f:
        sys.exit("missing SVG for %s in %s" % (k, d))
    rows.append((k,) + spines(f[0]))

bad = []
for i, name in enumerate(("left", "top", "bottom"), start=1):
    spread = max(r[i] for r in rows) - min(r[i] for r in rows)
    print("%-7s spread %.4f mm" % (name, spread))
    if spread > TOL:
        bad.append("%s %.4f mm" % (name, spread))
for r in rows:
    print("   %-12s left %.3f  top %.3f  bottom %.3f" % r)
if bad:
    sys.exit("ROW BROKEN: " + ", ".join(bad))
print("row OK (every spread within %.4f mm)" % TOL)
