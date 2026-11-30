"""Step 18. Representative column images at TRUE SCALE (adopted 2026-09-28): one row of 5 channel
pairs (Merged, Hoechst, TBR1, CTIP2, SATB2), WT and dCKO side by side. Each strip is 150 um wide and
runs from the pia (top, following the fitted pia line) to 780 um below it, at 0.857 um/px in both
directions, so the depth ticks on the left (um below the pia) match the depth-profile panels.
Display: radial shading correction, then a linear min/max per channel. CONTRAST=per_image (default,
allowed by the user 2026-09-28): each image gets its own range, the 5th-99.7th percentile of its own
crop (lower percentile per channel: see PCT_LO), so the two images are matched in contrast;
CONTRAST=shared uses one range for both. Linear only, no gamma. Scale bar 100 um.
Usage: python 18_panel_images_um.py [WT l0 KO l0]   env NAME"""
import os, sys, json, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import rcParams
from layerlib import *
import importlib.util
spec = importlib.util.spec_from_file_location("p17", os.path.join(os.path.dirname(os.path.abspath(__file__)), "17_pick_crops_um.py"))
p17 = importlib.util.module_from_spec(spec); spec.loader.exec_module(p17)
rcParams.update({"font.family": "Arial", "font.size": 7, "svg.fonttype": "none", "pdf.fonttype": 42})
T = os.path.join(ROOT, "tables"); OUT = os.path.join(ROOT, "panels")
rep = json.load(open(os.path.join(T, "representative_crops_um.json")))
pick = [(sys.argv[1], float(sys.argv[2])), (sys.argv[3], float(sys.argv[4]))] if len(sys.argv) >= 5 \
    else [(rep["WT"], rep["WT_l0"]), (rep["dCKO"], rep["dCKO_l0"])]
NAME = os.environ.get("NAME", "cortex_layer_images")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
S = json.load(open(os.path.join(ROOT, "qc", "edge_stability.json")))
V = vignette(); WPX = int(rep["width_px"]); CROP_UM = float(rep["crop_um"]); NZ = int(round(CROP_UM / PX))
STRIP_W, GAP_IN, GAP_OUT = 6.5, 0.6, 1.8        # mm
LEFT, TOP, BOTTOM = 9.5, 7.0, 5.0
ROT = os.environ.get("ROT_PAIR")     # "i,j": rows of tables/rotated_crops.csv (21_search_rotated.py)
if ROT:
    sp21 = importlib.util.spec_from_file_location("p21", os.path.join(os.path.dirname(os.path.abspath(__file__)), "21_search_rotated.py"))
    p21 = importlib.util.module_from_spec(sp21); sp21.loader.exec_module(p21)
    import pandas as pd
    rc = pd.read_csv(os.path.join(T, os.environ.get("ROT_TABLE", "rotated_crops.csv"))); idx = [int(v) for v in ROT.split(",")]
    pick = [(rc.image[i], rc.l0[i]) for i in idx]
    cols = [p21.crop(rc.image[i], rc.phi[i], rc.l0[i], (rc.pia_a[i], rc.pia_b[i]), [0, 1, 2, 3]) for i in idx]
elif "WT_phi" in rep:      # the final crops (23_search_outside_band.py): rotated, pia line per crop
    sp21 = importlib.util.spec_from_file_location("p21", os.path.join(os.path.dirname(os.path.abspath(__file__)), "21_search_rotated.py"))
    p21 = importlib.util.module_from_spec(sp21); sp21.loader.exec_module(p21)
    cols = [p21.crop(rep[g], rep[g + "_phi"], rep[g + "_l0"], tuple(rep[g + "_pia"]), [0, 1, 2, 3]) for g in ("WT", "dCKO")]
else:
    cols = [p17.um_column(load(n) / V[None], R[n]["phi"], l0, WPX, fit_edge_lines(S[n])[0], nz=NZ) for n, l0 in pick]
PER_IMAGE = os.environ.get("CONTRAST", "per_image") == "per_image"
# Lower / upper percentile per channel. TBR1 and CTIP2 are sparse nuclear markers: most pixels are
# negative neuropil, whose level differs between sections. Anchoring the lower end at the median puts
# that background at black in both images, so the positive nuclei are compared on the same footing.
# Hoechst and SATB2 label most nuclei, so their lower end stays low. Default 70th for TBR1 and CTIP2 (chosen by eye with the user, 2026-09-28: at 5th the dCKO TBR1
# neuropil looked brighter). Override: PCT_LO="5,70,70,5".
PCT_LO = [float(v) for v in os.environ.get("PCT_LO", "5,85,85,5").split(",")]
PCT_HI = [float(v) for v in os.environ.get("PCT_HI", "99.7,99.7,99.7,99.7").split(",")]
lims = []
for col in cols:
    src = [col] if PER_IMAGE else cols
    lims.append([])
    for c in range(4):
        v = np.concatenate([np.ravel(x[c]) for x in src]); v = v[np.isfinite(v)]
        lims[-1].append(np.percentile(v, [PCT_LO[c], PCT_HI[c]]))
json.dump({n: {CH[c]: [float(v) for v in lims[i][c]] for c in range(4)} for i, (n, _) in enumerate(pick)},
          open(os.path.join(OUT, f"{NAME}_display_ranges.json"), "w"), indent=1)
# CONTRAST=cells (default, user 2026-09-28: positive cells must look equally bright in both groups):
# for TBR1, CTIP2 and SATB2 the lower end stays the percentile above, and the upper end is set so that
# the MEDIAN brightness of the visible positive nuclei of that image (local maxima as in
# 20_match_cells.py) lands at CELL_LEVEL of the display range. Hoechst keeps the percentile range.
if os.environ.get("CONTRAST", "cells") == "cells":
    sp20 = importlib.util.spec_from_file_location("p20", os.path.join(os.path.dirname(os.path.abspath(__file__)), "20_match_cells.py"))
    p20 = importlib.util.module_from_spec(sp20); sp20.loader.exec_module(p20)
    from scipy import ndimage as ndi
    CELL_LEVEL = float(os.environ.get("CELL_LEVEL", 0.55))
    for i, col in enumerate(cols):
        for c in (1, 2, 3):
            x = col[c]; lo = lims[i][c][0]
            pk = p20.cells(x, PCT_LO[c]); sm = ndi.gaussian_filter(x, 1.5)
            med = np.median(sm[pk[:, 0], pk[:, 1]]) if len(pk) >= 5 else lims[i][c][1]
            lims[i][c] = np.array([lo, lo + (med - lo) / CELL_LEVEL])
    json.dump({n: {CH[c]: [float(v) for v in lims[i][c]] for c in range(4)} for i, (n, _) in enumerate(pick)},
              open(os.path.join(OUT, f"{NAME}_display_ranges.json"), "w"), indent=1)
lim = None
def norm(x, c): return np.clip((np.nan_to_num(x, nan=lim[c][0]) - lim[c][0]) / (lim[c][1] - lim[c][0]), 0, 1)
RGB = {0: (0.1, 0.35, 1.0), 1: (0.0, 1.0, 0.0), 2: (1.0, 0.0, 0.0), 3: (0.75, 0.75, 0.75)}
def render(x, what):
    if what == "Merged": out = sum(norm(x[c], c)[..., None] * np.array(RGB[c]) for c in range(4))
    else: c = CH.index(what); out = norm(x[c], c)[..., None] * np.array(RGB[c])
    return np.clip(out, 0, 1)
umpmm = WPX * PX / STRIP_W                 # same um per mm horizontally and vertically
H = NZ * PX / umpmm
W = LEFT + 5 * 2 * STRIP_W + 5 * GAP_IN + 4 * GAP_OUT + 3.0
FH = TOP + H + BOTTOM
fig = plt.figure(figsize=(W / 25.4, FH / 25.4))
def ax_at(x, y, w, h): return fig.add_axes([x / W, 1 - (y + h) / FH, w / W, h / FH])
x = LEFT
for what in ["Merged", "Hoechst", "TBR1", "CTIP2", "SATB2"]:
    for k in range(2):
        lim = lims[k]
        a = ax_at(x, TOP, STRIP_W, H); a.imshow(render(cols[k], what), aspect="auto", interpolation="lanczos"); a.set_axis_off()
        fig.text((x + STRIP_W / 2) / W, 1 - (TOP - 0.6) / FH, ("WT", "dCKO")[k], ha="center", va="bottom", fontsize=6)
        x += STRIP_W + (GAP_IN if k == 0 else 0)
    fig.text((x - STRIP_W - GAP_IN / 2) / W, 1 - (TOP - 3.3) / FH, what, ha="center", va="bottom", fontsize=7)
    x += GAP_OUT
# depth axis (um below the pia), true scale
xa = LEFT - 0.4
fig.add_artist(plt.Line2D([xa / W] * 2, [1 - TOP / FH, 1 - (TOP + H) / FH], lw=0.5, color="black"))
BIN_UM = float(os.environ.get("BIN_UM", 78))      # minor ticks at the 78 um bin boundaries; 0 = none
if BIN_UM > 0:
    for zb in np.arange(0, CROP_UM + 1e-6, BIN_UM):
        yb_ = TOP + zb / umpmm
        fig.add_artist(plt.Line2D([(xa - 0.45) / W, xa / W], [1 - yb_ / FH] * 2, lw=0.35, color="black"))
for zt in range(0, int(CROP_UM) + 1, 200):
    yt = TOP + zt / umpmm
    fig.add_artist(plt.Line2D([(xa - 0.8) / W, xa / W], [1 - yt / FH] * 2, lw=0.5, color="black"))
    fig.text((xa - 1.1) / W, 1 - yt / FH, str(zt), ha="right", va="center", fontsize=6)
fig.text(1.2 / W, 1 - (TOP + H / 2) / FH, "Distance from pia (µm)", ha="center", va="center", rotation=90, fontsize=7)
sb = 100 / umpmm; xe = x - GAP_OUT; yb = TOP + H + 1.5
fig.add_artist(plt.Line2D([(xe - sb) / W, xe / W], [1 - yb / FH] * 2, lw=1.0, color="black", solid_capstyle="butt"))
fig.text(xe / W, 1 - (yb + 0.5) / FH, "100 µm", ha="right", va="top", fontsize=6)
for ext in ("png", "svg", "pdf"):
    fig.savefig(os.path.join(OUT, ext, f"{NAME}.{ext}"), dpi=600)
# geometry of the depth axis, so the depth-profile panels (16_depth_panels.R) can use the same one
json.dump(dict(fig_h_mm=FH, depth_top_mm=TOP, depth_len_mm=H, crop_um=CROP_UM, um_per_mm=umpmm,
               ticks_um=list(range(0, int(CROP_UM) + 1, 200)), minor_um=BIN_UM),
          open(os.path.join(OUT, f"{NAME}_geometry.json"), "w"), indent=1)
print(pick, f"{W:.1f} x {FH:.1f} mm, {umpmm:.2f} um/mm both axes")
