"""Radiate layout of a given dot-bracket in the geometry of the user's reference stem-loop figure (2026-10-21).

The reference draws helices as straight ladders whose paired bases sit CLOSER than consecutive bases (pair distance
~1.15 circle diameters, backbone step ~1.3) and every loop (hairpin, bulge, internal) as a circle through its bases.
ViennaRNA's layouts space pairs ~1.8 steps apart, so the look differs; this script builds the layout directly:
  - each loop is a circle whose chords are P (a closing / child pair) or S (backbone step), radius solved so they close;
  - each helix leaves its loop along the line from the loop centre to the pair midpoint, one S per stacked pair;
  - 5' strand on the left looking along a helix; unpaired 5'/3' ends hang straight down from the outermost pair.
Nothing is folded here - the dot-bracket comes from EternaFold (server scripts/18_fold56_reference_style.py).
usage: python stemloop_radiate.py NAME SEQ DOTBRACKET [S P]  ->  ../data/stemloop/<NAME>_xy.csv (i, nt, x, y, pair)
"""
import math
import sys

name, seq, db = sys.argv[1], sys.argv[2].upper().replace("T", "U"), sys.argv[3]
S = float(sys.argv[4]) if len(sys.argv) > 4 else 1.3
P = float(sys.argv[5]) if len(sys.argv) > 5 else 1.15
n = len(db)
pair = [-1] * n
st = []
for k, ch in enumerate(db):
    if ch == "(":
        st.append(k)
    elif ch == ")":
        o = st.pop(); pair[o] = k; pair[k] = o
pos = [None] * n


def radius(chords):
    lo, hi = max(chords) / 2 + 1e-9, 1e4
    for _ in range(200):
        r = (lo + hi) / 2
        tot = sum(2 * math.asin(min(1, c / (2 * r))) for c in chords)
        lo, hi = (r, hi) if tot > 2 * math.pi else (lo, r)
    return (lo + hi) / 2


def helix(i, j, d):
    """pos[i], pos[j] set; walk the stacked pairs along unit direction d, then lay out the loop they close."""
    while pair[i + 1] == j - 1 and i + 1 < j - 1:
        pos[i + 1] = (pos[i][0] + S * d[0], pos[i][1] + S * d[1])
        pos[j - 1] = (pos[j][0] + S * d[0], pos[j][1] + S * d[1])
        i, j = i + 1, j - 1
    loop(i, j, d)


def loop(i, j, d):
    # loop members in 5'->3' order between i and j; chord after each member
    pts, chords, kids = [i], [], []
    k = i + 1
    while k < j:
        chords.append(S); pts.append(k)
        if pair[k] > k:
            chords.append(P); pts.append(pair[k]); kids.append(k); k = pair[k] + 1
        else:
            k += 1
    chords.append(S); pts.append(j); chords.append(P)          # last step to j, then the closing pair j -> i
    R = radius(chords)
    mid = ((pos[i][0] + pos[j][0]) / 2, (pos[i][1] + pos[j][1]) / 2)
    h = math.sqrt(max(R * R - (P / 2) ** 2, 0))
    c = (mid[0] + h * d[0], mid[1] + h * d[1])
    a = math.atan2(pos[i][1] - c[1], pos[i][0] - c[0])
    for m in range(1, len(pts) - 1):                            # clockwise from i
        a -= 2 * math.asin(min(1, chords[m - 1] / (2 * R)))
        pos[pts[m]] = (c[0] + R * math.cos(a), c[1] + R * math.sin(a))
    for k in kids:
        l = pair[k]
        mx, my = (pos[k][0] + pos[l][0]) / 2 - c[0], (pos[k][1] + pos[l][1]) / 2 - c[1]
        L = math.hypot(mx, my)
        helix(k, l, (mx / L, my / L))


# exterior loop: outermost helices side by side along x, each pointing up; unpaired ends hang down / continue along x
x = 0.0
k = 0
while k < n:
    if pair[k] > k:
        pos[k] = (x, 0.0); pos[pair[k]] = (x + P, 0.0)
        helix(k, pair[k], (0.0, 1.0))
        x += P + S; k = pair[k] + 1
    else:
        k += 1
# 5' end: walk backwards from the first placed base; 3' end: forwards from the last
fp = next(k for k in range(n) if pos[k] is not None)
for k in range(fp - 1, -1, -1):
    pos[k] = (pos[k + 1][0], pos[k + 1][1] - S)
lp = max(k for k in range(n) if pos[k] is not None)
for k in range(lp + 1, n):
    pos[k] = (pos[k - 1][0], pos[k - 1][1] - S)
assert all(p is not None for p in pos), [k for k in range(n) if pos[k] is None]
out = f"../data/stemloop/{name}_xy.csv"
with open(out, "w") as f:
    f.write("i,nt,x,y,pair\n")
    for k, (px, py) in enumerate(pos):
        f.write(f"{k},{seq[k]},{px * 15:.3f},{py * 15:.3f},{pair[k]}\n")    # same units as stemloop_coords.py (step ~15)
print("->", out)
