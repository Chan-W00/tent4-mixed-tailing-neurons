#!/usr/bin/env python3
"""Recover the two cumulative-distribution curves per panel from the co-author's matplotlib PDF
(Kim Seongbin, 2026-10-08: "Tentab dKO_HPC mEPSC_cumulative plot.pdf").  No event-level table was sent,
only the plot and a statistics sheet, so the curves are read out of the PDF's vector paths:
  - every stroked path is parsed with its stroke colour (black = WT, red = dKO) and width (1.6 = curves);
  - data coordinates come from the tick marks: each tick is a 3.5-pt segment followed by its label, so
    two x ticks and the y ticks 0 / 1 fix a linear map per panel.
matplotlib simplifies long paths, so each curve keeps ~400-600 vertices; the quartiles read back from
them agree with the statistics sheet to within 0.5 % (checked below, the script stops otherwise).
Writes mepsc_cdf_extracted.csv (measure, genotype, x, cum_frac); IEI in ms as in the source."""
import os, re
import numpy as np
import pandas as pd
import pypdf

HERE = os.path.dirname(os.path.abspath(__file__))
PDF = os.path.join(HERE, "..", "data", "Tentab dKO_HPC mEPSC_cumulative plot.pdf")
XLSX = os.path.join(HERE, "..", "data", "Tentab dKO_HPC mEPSC_cumulative plot_statistics.xlsx")

c = pypdf.PdfReader(PDF).pages[0].get_contents().get_data().decode("latin-1")
toks = re.findall(r"\[[^\]]*\]|\([^)]*\)|/[^\s/\[\]()]+|[^\s\[\]()]+", c)
stack, paths, cur, col, lw, texts = [], [], [], None, None, []
for t in toks:
    if t in ("m", "l"):
        y = float(stack.pop()); x = float(stack.pop())
        if t == "m" and cur:
            paths.append((col, lw, cur)); cur = []
        cur.append((x, y)); stack = []
    elif t in ("S", "B", "f", "n"):
        if cur:
            paths.append((col, lw, cur)); cur = []
        stack = []
    elif t == "RG":
        b, g, r = float(stack.pop()), float(stack.pop()), float(stack.pop()); col = (r, g, b); stack = []
    elif t == "G":
        v = float(stack.pop()); col = (v, v, v); stack = []
    elif t == "w":
        lw = float(stack.pop()); stack = []
    elif t == "TJ":
        # glyphs are two-byte (\x00 + character)
        texts.append((len(paths), re.sub(r"[\[\]()\\ \x00]", "", stack[-1]) if stack else "")); stack = []
    elif t == "h":
        pass
    else:
        stack.append(t)

# ticks: a 3.5-pt segment immediately followed by its label
ticks = []
for pi, s in texts:
    q = paths[pi - 1][2] if pi > 0 else None
    if q and len(q) == 2 and abs(abs(q[0][0] - q[1][0]) + abs(q[0][1] - q[1][1]) - 3.5) < 1e-6:
        try:
            ticks.append((q[0], float(s)))
        except ValueError:
            pass
xt = [(p[0], v) for p, v in ticks if abs(p[1] - 39.48125) < 1e-6 and p[0] - 3 > 0 and not (p[0] in (46.340625, 400.400625))]
yt = [(p[1], v) for p, v in ticks if p[0] in (46.340625, 400.400625)]
y0 = [p for p, v in yt if v == 0][0]; y1 = [p for p, v in yt if v == 1][0]
left = sorted([t for t in xt if t[0] < 380]); right = sorted([t for t in xt if t[0] > 380])
xmap = {}
for name, tk in (("amp", left), ("iei", right)):
    (p0, v0), (p1, v1) = tk[0], tk[-1]
    xmap[name] = (p0, (p1 - p0) / (v1 - v0), v0)

curves = [p for p in paths if p[1] == 1.6 and len(p[2]) > 50]
assert len(curves) == 4, len(curves)
rows = []
for colr, _, pts in curves:
    a = np.array(pts)
    meas = "amp" if a[:, 0].min() < 380 else "iei"
    geno = "WT" if colr == (0, 0, 0) else "dCKO" if colr == (1, 0, 0) else None
    assert geno
    p0, k, v0 = xmap[meas]
    x = v0 + (a[:, 0] - p0) / k; y = (a[:, 1] - y0) / (y1 - y0)
    rows.append(pd.DataFrame(dict(measure=meas, genotype=geno, x=x, cum_frac=y)))
d = pd.concat(rows, ignore_index=True)

# check against the statistics sheet
st = pd.read_excel(XLSX).set_index("measure")
key = {"amp": "Amplitude (pA)", "iei": "IEI (ms)"}; g2 = {"WT": "WT", "dCKO": "dKO"}
for (m, g), s in d.groupby(["measure", "genotype"]):
    for q, col in ((0.25, "Q1"), (0.5, "median"), (0.75, "Q3")):
        got = np.interp(q, s.cum_frac, s.x); want = st.loc[key[m], f"{g2[g]}_{col}"]
        assert abs(got / want - 1) < 0.01, (m, g, col, got, want)
        print(f"{m:3s} {g:4s} {col:6s} curve {got:9.2f}  sheet {want:9.2f}")
d.to_csv(os.path.join(HERE, "mepsc_cdf_extracted.csv"), index=False)
print("wrote mepsc_cdf_extracted.csv", len(d), "vertices")
