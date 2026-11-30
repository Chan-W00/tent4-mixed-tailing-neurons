"""Step 7. Representative glia columns, same layout as the layer panel (18_panel_images_um.py of the layer
archive): 5 channel pairs (Merged, Hoechst, OLIG2, S100B, IBA1), WT | dCKO, 150 um wide, pia -> 780 um,
0.857 um/px in x and y, rigid crop (rotation only; rigid.py). Display "C": radial shading not corrected here (fields differ in
position); per image and channel a linear range - lower end 5th percentile (Hoechst) or 85th (markers),
upper end so that the median visible positive cell sits at 55 %. Hoechst (HOECHST=cells, default, user
2026-09-29: the Hoechst strips looked different) the same way on its nuclei, lower end 30th percentile, which
equalises nuclear brightness and suppresses the haze that differs between mice; HOECHST=pct = 5-99.7 %.
Usage: python 07_panel_images.py <WT_row> <dCKO_row> [NAME]   (rows of tables/rep_crops.csv)"""
import os, sys, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import rcParams
from gliolib import *
rcParams.update({"font.family": "Arial", "font.size": 7, "svg.fonttype": "none", "pdf.fonttype": 42})
T = os.path.join(ROOT, "tables"); OUT = os.path.join(ROOT, "panels"); rc = pd.read_csv(os.path.join(T, "rep_crops.csv"))
idx = [int(sys.argv[1]), int(sys.argv[2])]; NAME = sys.argv[3] if len(sys.argv) > 3 else "glia_images"
W = int(round(150 / PX)); NZ = int(round(780 / PX))

from rigid import rigid_frame, rigid_sample
def crop(r):
    """rigid crop (rotation + translation only, see rigid.py); SHEAR=1 gives the old column-shifted crop"""
    u = np.array([r.u_row, r.u_col]); v = np.array([-u[1], u[0]])
    if os.environ.get("SHEAR") == "1":
        s = np.arange(W) - (W - 1) / 2; D = (r.pia_b + r.pia_a * s)[None, :] + np.arange(NZ)[:, None]
        P = D[..., None] * u + (r.l0 + s)[None, :, None] * v
        return np.stack([ndi.map_coordinates(c, [P[..., 0], P[..., 1]], order=1) for c in load(r.image)])
    C, u2, v2 = rigid_frame(u, v, r.l0, r.pia_a, r.pia_b)
    return rigid_sample(load(r.image), C, u2, v2, W, NZ)[0]

HMODE = os.environ.get("HOECHST", "cells")   # cells (default): Hoechst set like the markers, on its nuclei
def rng(x, c):
    if c == 0 and HMODE != "cells": return np.percentile(x, [5, 99.7])
    # markers: lower end 85th percentile; Hoechst (dense nuclei, haze differs between mice): 30th percentile
    lo = np.percentile(x, 85 if c else 30); sm = ndi.gaussian_filter(x, 1.5)
    pk = np.argwhere((sm == ndi.maximum_filter(sm, size=11)) & (sm > np.percentile(sm, 99)))
    med = np.median(sm[pk[:, 0], pk[:, 1]]) if len(pk) >= 5 else np.percentile(x, 99.7)
    return np.array([lo, lo + (med - lo) / 0.55])

cols = [crop(rc.loc[i]) for i in idx]; lims = [[rng(col[c], c) for c in range(4)] for col in cols]
RGB = {0: (0.1, 0.35, 1.0), 1: (0.0, 1.0, 0.0), 2: (1.0, 0.0, 0.0), 3: (0.75, 0.75, 0.75)}
def render(x, lim, what):
    nrm = lambda c: np.clip((x[c] - lim[c][0]) / (lim[c][1] - lim[c][0]), 0, 1)[..., None] * np.array(RGB[c])
    out = sum(nrm(c) for c in range(4)) if what == "Merged" else nrm(["Hoechst", "OLIG2", "S100B", "IBA1"].index(what))
    return np.clip(out, 0, 1)
STRIP_W, GAP_IN, GAP_OUT, LEFT, TOP, BOTTOM = 6.5, 0.6, 1.8, 9.5, 7.0, 5.0
umpmm = W * PX / STRIP_W; H = NZ * PX / umpmm; FW = LEFT + 10 * STRIP_W + 5 * GAP_IN + 4 * GAP_OUT + 3; FH = TOP + H + BOTTOM
fig = plt.figure(figsize=(FW / 25.4, FH / 25.4)); x = LEFT
for what in ["Merged", "Hoechst", "OLIG2", "S100B", "IBA1"]:
    for k in range(2):
        a = fig.add_axes([x / FW, 1 - (TOP + H) / FH, STRIP_W / FW, H / FH]); a.imshow(render(cols[k], lims[k], what), aspect="auto", interpolation="lanczos"); a.set_axis_off()
        fig.text((x + STRIP_W / 2) / FW, 1 - (TOP - 0.6) / FH, ("WT", "dCKO")[k], ha="center", va="bottom", fontsize=6)
        x += STRIP_W + (GAP_IN if k == 0 else 0)
    fig.text((x - STRIP_W - GAP_IN / 2) / FW, 1 - (TOP - 3.3) / FH, what, ha="center", va="bottom", fontsize=7); x += GAP_OUT
xa = LEFT - 0.4
fig.add_artist(plt.Line2D([xa / FW] * 2, [1 - TOP / FH, 1 - (TOP + H) / FH], lw=0.5, color="black"))
for zt in (0, 250, 500, 750):
    yt = TOP + zt / umpmm; fig.add_artist(plt.Line2D([(xa - 0.8) / FW, xa / FW], [1 - yt / FH] * 2, lw=0.5, color="black"))
    fig.text((xa - 1.1) / FW, 1 - yt / FH, str(zt), ha="right", va="center", fontsize=6)
fig.text(1.2 / FW, 1 - (TOP + H / 2) / FH, "Distance from pia (µm)", ha="center", va="center", rotation=90, fontsize=7)
sb = 100 / umpmm; xe = x - GAP_OUT; yb = TOP + H + 1.5
fig.add_artist(plt.Line2D([(xe - sb) / FW, xe / FW], [1 - yb / FH] * 2, lw=1.0, color="black", solid_capstyle="butt"))
fig.text(xe / FW, 1 - (yb + 0.5) / FH, "100 µm", ha="right", va="top", fontsize=6)
for ext in ("png", "svg", "pdf"):
    os.makedirs(os.path.join(OUT, ext), exist_ok=True); fig.savefig(os.path.join(OUT, ext, f"{NAME}.{ext}"), dpi=600)
json.dump({rc.image[i]: {["Hoechst", "OLIG2", "S100B", "IBA1"][c]: [float(v) for v in lims[k][c]] for c in range(4)} for k, i in enumerate(idx)},
          open(os.path.join(OUT, f"{NAME}_display_ranges.json"), "w"), indent=1)
print(NAME, [rc.image[i] for i in idx], f"{FW:.1f} x {FH:.1f} mm")
