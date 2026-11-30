"""2D layout of a 35-nt EternaFold stem-loop for Fig 6E (user 2026-10-20).

The fold is the master table's EternaFold struct35 (server results/02_master/sites.parquet); ViennaRNA is used ONLY for
the drawing coordinates (RNA.get_xy_coordinates, naview), never to fold. The layout is rotated so the stem runs left to
right with the loop on the right. Writes ../data/stemloop/<name>_xy.csv (i, nt, x, y, pair) in arbitrary units.
usage: python stemloop_coords.py NAME SEQ DOTBRACKET
"""
import math
import sys

import RNA

name, seq, db = sys.argv[1], sys.argv[2].upper().replace("T", "U"), sys.argv[3]
assert len(seq) == len(db)
import os
# LAYOUT (2026-10-21): 0 simple (radiate), 1 naview, 3 RNAturtle, 4 RNApuzzler - the reference figure draws loops as
# circles with straight stems, i.e. the radiate / turtle style
RNA.cvar.rna_plot_type = int(os.environ.get("LAYOUT", 1))
c = RNA.get_xy_coordinates(db)
xy = [(c.get(i).X, c.get(i).Y) for i in range(len(seq))]
pt = RNA.ptable(db)
pair = [pt[i + 1] - 1 for i in range(len(seq))]
# stem axis: midpoint of the outermost pair -> centre of the hairpin loop
first = next(i for i, ch in enumerate(db) if ch == "(")
i0 = db.rfind("(", 0, db.find(")"))           # innermost opening base before the first closing one
lp = list(range(i0 + 1, pair[i0]))              # the hairpin loop
a = ((xy[first][0] + xy[pair[first]][0]) / 2, (xy[first][1] + xy[pair[first]][1]) / 2)
b = (sum(xy[i][0] for i in lp) / len(lp), sum(xy[i][1] for i in lp) / len(lp))
ang = -math.atan2(b[1] - a[1], b[0] - a[0]) + (math.pi / 2 if os.environ.get("UP") == "1" else 0)   # UP=1: loop points up
rot = [((x - a[0]) * math.cos(ang) - (y - a[1]) * math.sin(ang), (x - a[0]) * math.sin(ang) + (y - a[1]) * math.cos(ang)) for x, y in xy]
out = f"../data/stemloop/{name}_xy.csv"
scale = 15 / sum(math.dist(rot[i], rot[i + 1]) for i in range(len(rot) - 1)) * (len(rot) - 1)   # mean backbone step = 15
rot = [(x * scale, y * scale) for x, y in rot]
with open(out, "w") as f:
    f.write("i,nt,x,y,pair\n")
    for i, (x, y) in enumerate(rot):
        f.write(f"{i},{seq[i]},{x:.3f},{y:.3f},{pair[i]}\n")
print("hairpin loop positions", lp, "->", out)
