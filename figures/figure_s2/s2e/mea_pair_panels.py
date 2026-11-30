"""Axion AvgNetBurst_Record and Synchrony SVG exports, redrawn as a two-well pair in the style of
raster_pair.py (framed box per well, condition written vertically on the left, shared x axis).

record : the embedded 501 x 16 heat map (1-ms bins x 16 electrodes, colour = spikes per 1-ms bin,
         0-0.5 in every export) is decoded back to values through the export's own colour bar and
         redrawn white -> navy on the same fixed 0-0.5 scale; one tick per electrode.
sync   : the cross-correlogram curve (lag -0.3..0.3 s), the grey synchrony-window lines and the
         baseline; no y axis in the export, only a 0.005 scale bar - kept, drawn once.

histmerge: AvgNetBurst_Histo of both wells in ONE box, y = spikes per ms (HIST_YLIM "top,step"),
         colours/legend as syncmerge.
syncmerge: both correlograms in ONE box, told apart by colour (MERGE_COLS, default black / navy)
         with a legend top right.

usage: python mea_pair_panels.py record|sync|syncmerge|histmerge OUT_STEM W_MM H_MM LABEL1 SVG1 LABEL2 SVG2
Labels: gene names in *...* are italic (sh*Zcchc14*).
env:   FONT_PT (7), LABEL_PT (6), LEFT_MM, TOP_MM, NAVY (#1F3F99), LABEL_POS (side | top),
       SYNC_YLIM ("lo,hi" data range shared by several synchrony files), LABEL_EVERY (1), REC_TICKS ("0,0.1,...,0.5"), MERGE_COLS ("black,#1F3F99"),
       ROW=1 (record/sync pairs side by side instead of stacked: each box keeps its own label on the
       left and its own time axis, one colour bar at the far right; ROW_GAP_MM 1.5), CB_LABEL
"""
import base64
import io
import os
import re
import sys
import xml.etree.ElementTree as ET

import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

NS = "{http://www.w3.org/2000/svg}"
XL = "{http://www.w3.org/1999/xlink}href"
MM = 1 / 25.4
PT_MM = 25.4 / 72
env = lambda k, d: float(os.environ.get(k, d))

FONT_PT = env("FONT_PT", 7)
LABEL_PT = env("LABEL_PT", 6)
NAVY = os.environ.get("NAVY", "#1F3F99")
FRAME_LW, ETICK_LW, CURVE_LW, GUIDE_LW = 0.35, 0.25, 0.35, 0.25
CORNER_MM = env("CORNER_MM", 0.8)  # scale bar / legend distance from the box corner
GREY = "#B3B3B3"                   # the export's own guide-line grey
XTICK_MM, ETICK_MM, PAD_MM, GAP_MM = 0.8, 0.5, 0.4, 1.6

kind, stem, W, H = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
wells = list(zip(sys.argv[5::2], sys.argv[6::2]))

plt.rcParams.update({"font.family": "Arial", "font.size": FONT_PT, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "text.color": "black"})


def floats(s):
    return [float(v) for v in re.findall(r"-?\d+\.?\d*", s)]


def read_record(path):
    """-> (values 16 x 501, t_extent (t0, t1) s)"""
    root = ET.parse(path).getroot()
    groups = [g for g in root.iter(NS + "g") if g.find(NS + "image") is not None]
    heat_g = next(g for g in groups if int(g.find(NS + "image").get("height")) == 16)
    cbar_g = next(g for g in groups if int(g.find(NS + "image").get("height")) > 100)
    png = lambda g: np.asarray(Image.open(io.BytesIO(base64.b64decode(
        g.find(NS + "image").get(XL).split(",", 1)[1]))).convert("RGB")).astype(int)
    heat, cbar = png(heat_g), png(cbar_g)
    # MATLAB 64-level white -> blue map (R = G, B = 255): level k has R = 255 * (1 - k/63),
    # rounded in the colour bar and floored in the heat map, so snap back to the nearest k.
    # The colour bar confirms 64 levels over 0-0.5; level k is drawn as k/63 * 0.5 (0 stays white).
    assert (heat[..., 0] == heat[..., 1]).all() and (heat[..., 2] == 255).all()
    assert len(np.unique(cbar[:, cbar.shape[1] // 2], axis=0)) == 64
    k = np.rint((255 - heat[..., 0]) * 63 / 255)
    a, _, _, _, e, _ = floats(heat_g.get("transform"))  # matrix(a,0,0,d,e,f)
    n = heat.shape[1]
    # plot axis: x 63 px = 0 s, 438 px = 0.5 s
    t0, t1 = (e - 63) / 750, (e + a * n - 63) / 750
    return k / 63 * 0.5, (t0, t1)


def read_sync(path):
    """-> (lag s, value relative to baseline, window lags, scale-bar value/px)"""
    if path.lower().endswith(".csv"):        # curve recovered by extract_sync_rendered.py (Axion SVG not at hand)
        head = [l[2:].strip() for l in open(path, encoding="utf-8") if l.startswith("# ")]
        kv = dict(l.split("=", 1) for l in head if "=" in l)
        t = np.genfromtxt(path, delimiter=",", skip_header=len(head), names=True)
        return t["lag_s"], t["value"], [float(v) for v in kv["window"].split(",")], float(kv["bar"])
    root = ET.parse(path).getroot()
    g = next(g for g in root.iter(NS + "g") if len(g.findall(NS + "path")) > 3)
    pts = []
    for p in g.findall(NS + "path"):
        n = floats(p.get("d"))
        seg = list(zip(n[0::2], n[1::2]))
        if pts and abs(pts[-1][0] - seg[0][0]) < 1e-3:
            seg = seg[1:]
        pts += seg
    coords = lambda l: tuple(float(l.get(k)) for k in ("x1", "y1", "x2", "y2"))
    grey = [coords(l) for l in g.findall(NS + "line") if "stroke:black" not in l.get("style", "")]
    bar = [coords(l) for l in g.findall(NS + "line") if "stroke:black" in l.get("style", "")]
    assert len(bar) == 1
    base = next(l for l in grey if l[1] == l[3])[1]         # horizontal grey line
    window = sorted(l[0] for l in grey if l[0] == l[2])     # vertical grey lines
    # the scale-bar label is the one number that is not in the tick row (y ~ 379 px)
    bar_val = [float(t.text) for tg in root.iter(NS + "g") if tg.get("transform", "").startswith("translate")
               for t in tg.findall(NS + "text")
               if re.fullmatch(r"0\.\d+", t.text or "") and floats(tg.get("transform"))[1] < 360]
    assert len(bar_val) == 1, bar_val
    bar_val = bar_val[0]
    per_px = bar_val / abs(bar[0][1] - bar[0][3])
    xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
    to_lag = lambda x: (x - 290) / 723.3333              # x ticks: 0 at 290 px, 0.1 s per 72.333
    return to_lag(xs), (base - ys) * per_px, [to_lag(x) for x in window], bar_val


def read_histo(path):
    """AvgNetBurst_Histo: average spikes per 1-ms bin across the well's network bursts.
    -> (time s, spikes per ms). Axion's own axis: x 73 px = 0 s, 507 px = 0.5 s;
    y 374 px = 0, 31 px = 8 (fixed 0-8 in every export)."""
    root = ET.parse(path).getroot()
    g = next(g for g in root.iter(NS + "g") if len(g.findall(NS + "path")) > 3)
    pts = []
    for p in g.findall(NS + "path"):
        n = floats(p.get("d"))
        seg = list(zip(n[0::2], n[1::2]))
        if pts and abs(pts[-1][0] - seg[0][0]) < 1e-3:
            seg = seg[1:]
        pts += seg
    xs = np.array([p[0] for p in pts]); ys = np.array([p[1] for p in pts])
    return (xs - 73) / 868, (374 - ys) / 42.875


fig = plt.figure(figsize=(W * MM, H * MM), dpi=600)   # 600: text sizes are measured at this dpi
r = fig.canvas.get_renderer()


def size_mm(s, **kw):
    t = fig.text(0, 0, s, **kw)
    bb = t.get_window_extent(r)
    t.remove()
    return bb.width / fig.dpi * 25.4, bb.height / fig.dpi * 25.4


def parts(lab):
    return [(p, "italic" if i % 2 else "normal") for i, p in enumerate(lab.split("*")) if p]


def label_len(lab, fs):
    return sum(size_mm(p, fontsize=fs, style=st)[0] for p, st in parts(lab))


def draw_label_top(x, y, lab, fs):
    """Horizontal label, bottom-left corner at (x, y) mm."""
    for p, st in parts(lab):
        fig.text(x / W, y / H, p, ha="left", va="bottom", fontsize=fs, style=st)
        x += size_mm(p, fontsize=fs, style=st)[0]


def draw_label(xc, yc, lab, fs):
    y = yc - label_len(lab, fs) / 2
    texts = []
    for p, st in parts(lab):
        texts.append(fig.text(xc / W, y / H, p, rotation=90, rotation_mode="anchor",
                              ha="left", va="baseline", fontsize=fs, style=st))
        y += size_mm(p, fontsize=fs, style=st)[0]
    bbs = [t.get_window_extent(r) for t in texts]
    cx = (min(b.x0 for b in bbs) + max(b.x1 for b in bbs)) / 2 / fig.dpi * 25.4
    for t in texts:
        x0, y0 = t.get_position()
        t.set_position((x0 + (xc - cx) / W, y0))


if kind == "record":
    data = [(lab, *read_record(p)) for lab, p in wells]
    ticks = [float(v) for v in os.environ.get("REC_TICKS", "0,0.1,0.2,0.3,0.4,0.5").split(",")]
    xlim, tick_lab = (0, 0.5), [f"{v:g}" for v in ticks]
    xtitle = "Time (s)"
elif kind == "histmerge":
    data = [(lab, *read_histo(p)) for lab, p in wells]
    xlim, ticks = (0, 0.5), [0, 0.1, 0.2, 0.3, 0.4, 0.5]
    tick_lab = [f"{v:g}" for v in ticks]
    xtitle = "Time (s)"
else:                                                     # sync, syncmerge
    data = [(lab, *read_sync(p)) for lab, p in wells]
    xlim, ticks = (-0.3, 0.3), [-0.2, -0.1, 0, 0.1, 0.2]
    tick_lab = ["−0.2", "−0.1", "0", "0.1", "0.2"]
    xtitle = "Lag (s)"
# LABEL_EVERY=n: numbers on every n-th tick only, counted from the tick at 0 (small panels)
EVERY = int(os.environ.get("LABEL_EVERY", 1))
i0 = min(range(len(ticks)), key=lambda i: abs(ticks[i]))
tick_lab = [t if (i - i0) % EVERY == 0 else "" for i, t in enumerate(tick_lab)]

w_last, _ = size_mm(tick_lab[-1] or "0")
# heights from fixed reference strings so every panel type gets the same bottom margin
_, h_tick = size_mm("0.2")
_, h_title = size_mm("Ag (s)")
h_cond = max(size_mm(lab.replace("*", ""), rotation=90, fontsize=LABEL_PT)[0] for lab, *_ in data)
# LABEL_POS=top: condition written horizontally above each box (small panels)
LABEL_TOP = os.environ.get("LABEL_POS", "side") == "top"
LAB_GAP_MM = 0.25
h_lab = size_mm("shRNA-ctrl", fontsize=LABEL_PT)[1]
w_first, _ = size_mm(tick_lab[0] or "0")
if LABEL_TOP:
    GAP_MM = XTICK_MM + 0.25 + h_lab + LAB_GAP_MM
    left_auto = max(ETICK_MM + ETICK_LW * PT_MM + 0.05, w_first / 2 + 0.05)
    top_auto = h_lab + LAB_GAP_MM + 0.1
else:
    left_auto = h_cond + PAD_MM + ETICK_MM + ETICK_LW * PT_MM
    top_auto = 0.4 if kind == "record" else FRAME_LW * PT_MM / 2   # air above the box
left = float(os.environ.get("LEFT_MM", left_auto))
top = float(os.environ.get("TOP_MM", top_auto))
bottom = 0.15 + h_title + PAD_MM + h_tick + PAD_MM + XTICK_MM

if kind == "record":
    CB_W = 1.3                                            # colour-bar width, mm
    cb_lab = os.environ.get("CB_LABEL", "Spikes per ms")   # = spikes per 1-ms bin; CB_LABEL=Spikes/ms matches the single-well maps
    w_cbt, _ = size_mm("0.25")
    _, h_cbl = size_mm(cb_lab)
    right = CORNER_MM + CB_W + 0.5 + PAD_MM + w_cbt + PAD_MM + h_cbl + 0.25
    right = max(right, w_last / 2 + 0.05)
else:
    right = w_last / 2 + 0.05 if xlim[1] == ticks[-1] else 0.3

MERGE = kind in ("syncmerge", "histmerge")
HIST = kind == "histmerge"
if HIST:
    # HIST_YLIM "top,step": y 0..top with ticks every step, shared across separately saved files
    y_top, y_step = (float(v) for v in os.environ.get("HIST_YLIM", "6.5,3").split(","))
    y_ticks = list(np.arange(0, y_top + 1e-9, y_step))
    y_title = "Spikes/ms"
    w_ytl = max(size_mm(f"{v:g}")[0] for v in y_ticks)
    _, h_yt = size_mm("Ag (s)")                           # rotated title: its height is its width
    left_hist = 0.15 + h_yt + PAD_MM + w_ytl + PAD_MM + XTICK_MM
if MERGE:                                  # one box, conditions told apart by colour + legend
    left = float(os.environ.get("LEFT_MM", left_hist if HIST else 0.3))
    top = float(os.environ.get("TOP_MM", 0.4))   # a little air above the box
n_box = 1 if MERGE else len(data)
ROW = bool(os.environ.get("ROW")) and not MERGE and not LABEL_TOP
# ROW_GAP_MM: extra air between a box and the next box's label (at 0 the label touches the box)
ROW_GAP = env("ROW_GAP_MM", 1.5)
if ROW:        # side by side: every box is preceded by the same label strip as the first one
    box_w = (W - right - left * n_box - ROW_GAP * (n_box - 1)) / n_box
    box_h = H - bottom - top
else:
    box_w = W - left - right
    box_h = (H - bottom - top - GAP_MM * (n_box - 1)) / n_box
if not LABEL_TOP and not MERGE and max(label_len(lab, LABEL_PT) for lab, *_ in data) > box_h + 0.6:
    print("WARNING: a condition label is longer than its box")

axes = []
box_x = []
for i, (lab, *rest) in enumerate(data[:n_box]):
    if ROW:
        x_box, y0 = left + i * (left + box_w + ROW_GAP), bottom
    else:
        x_box, y0 = left, H - top - (i + 1) * box_h - i * GAP_MM
    box_x.append(x_box)
    ax = fig.add_axes([x_box / W, y0 / H, box_w / W, box_h / H])
    axes.append(ax)
    for sp in ax.spines.values():
        sp.set_linewidth(FRAME_LW)
        sp.set_color("black")
    ax.set_xlim(*xlim)
    last = ROW or i == n_box - 1
    ax.set_xticks(ticks, tick_lab if last else [])
    ax.tick_params(axis="x", length=XTICK_MM / PT_MM, width=FRAME_LW, pad=PAD_MM / PT_MM,
                   colors="black", labelsize=FONT_PT)
    if MERGE:
        pass
    elif LABEL_TOP:
        draw_label_top(left, y0 + box_h + LAB_GAP_MM, lab, LABEL_PT)
    else:
        draw_label(x_box - ETICK_MM - ETICK_LW * PT_MM - PAD_MM - h_cond / 2, y0 + box_h / 2,
                   lab, LABEL_PT)

if kind == "record":
    cmap = LinearSegmentedColormap.from_list("white_navy", ["#FFFFFF", NAVY])
    for ax, (lab, vals, (t0, t1)) in zip(axes, data):
        im = ax.imshow(vals, cmap=cmap, vmin=0, vmax=0.5, aspect="auto", interpolation="none",
                       extent=(t0, t1, 16.5, 0.5))
        ax.set_ylim(16.5, 0.5)
        ax.set_yticks(range(1, 17), [])
        ax.tick_params(axis="y", length=ETICK_MM / PT_MM, width=ETICK_LW, colors="black")
    y_bot = bottom if ROW else H - top - len(data) * box_h - (len(data) - 1) * GAP_MM
    # inset by half a tick label so "0" and "0.5" stay inside the figure
    # colour bar CORNER_MM right of the box, inset top and bottom by the same amount - enough
    # for half a tick label so "0.5" stays inside the figure
    inset = max(h_tick / 2 + 0.1 - top, 0)
    cb_y0, cb_y1 = y_bot + inset, H - top - inset
    cax = fig.add_axes([(box_x[-1] + box_w + CORNER_MM) / W, cb_y0 / H, CB_W / W, (cb_y1 - cb_y0) / H])
    if size_mm(cb_lab)[0] > cb_y1 - cb_y0 + 1.0:          # small panels: shorter title
        cb_lab = "Spikes/ms"
    cb = fig.colorbar(im, cax=cax, ticks=[0, 0.25, 0.5])
    cb.ax.set_yticklabels(["0", "0.25", "0.5"])
    cb.outline.set_linewidth(FRAME_LW)
    cb.ax.tick_params(length=0.5 / PT_MM, width=FRAME_LW, pad=PAD_MM / PT_MM, labelsize=FONT_PT,
                      colors="black")
    cb.set_label(cb_lab, fontsize=FONT_PT, labelpad=PAD_MM / PT_MM)
    summary = ", ".join(f"{lab.replace('*', '')}: mean {v.mean():.4f}, max {v.max():.3f}"
                        for lab, v, _ in data)
elif HIST:
    cols = os.environ.get("MERGE_COLS", "black," + NAVY).split(",")
    ax = axes[0]
    ax.set_ylim(0, y_top)
    ax.set_yticks(y_ticks, [f"{v:g}" for v in y_ticks])
    ax.tick_params(axis="y", length=XTICK_MM / PT_MM, width=FRAME_LW, pad=PAD_MM / PT_MM,
                   colors="black", labelsize=FONT_PT)
    for i, (lab, t, v) in enumerate(data):
        ax.plot(t, v, color=cols[i], lw=CURVE_LW, solid_joinstyle="round",
                zorder=2 + len(data) - i)
    fig.text(0.15 / W, (H - top - box_h / 2) / H, y_title, rotation=90, ha="left",
             va="center", fontsize=FONT_PT)
    _, h_bl = size_mm("Ag", fontsize=LABEL_PT)
    KEY, ROW = 2.0, h_bl + 0.15
    w_txt = max(label_len(lab, LABEL_PT) for lab, *_ in data)
    x_key = left + box_w - CORNER_MM - w_txt - 0.5 - KEY
    y_row = H - top - CORNER_MM - h_bl / 2
    for i, (lab, *_) in enumerate(data):
        yy = y_row - i * ROW
        fig.add_artist(plt.Line2D([x_key / W, (x_key + KEY) / W], [yy / H, yy / H],
                                  lw=CURVE_LW * 2, color=cols[i], solid_capstyle="butt"))
        h_part = size_mm(lab.replace("*", ""), fontsize=LABEL_PT)[1]
        draw_label_top(x_key + KEY + 0.5, yy - h_part / 2, lab, LABEL_PT)
    summary = ", ".join(f"{lab.replace('*', '')}: peak {v.max():.2f} spikes/ms at "
                        f"{t[v.argmax()] * 1000:.0f} ms, mean {v.mean():.2f}" for lab, t, v in data)
else:
    lo = min(v.min() for _, _, v, _, _ in data)
    hi = max(v.max() for _, _, v, _, _ in data)
    print(f"data y range {lo:.6f} {hi:.6f}")
    if "SYNC_YLIM" in os.environ:          # common y scale across separately saved panels
        lo, hi = (float(v) for v in os.environ["SYNC_YLIM"].split(","))
    pad = 0.06 * (hi - lo)
    cols = os.environ.get("MERGE_COLS", "black," + NAVY).split(",")
    for i, (lab, lag, val, win, bar_val) in enumerate(data):
        ax = axes[0] if MERGE else axes[i]
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_yticks([])
        if i == 0 or not MERGE:
            ax.axhline(0, color=GREY, lw=GUIDE_LW, zorder=1)
            for w in win:
                ax.axvline(w, color=GREY, lw=GUIDE_LW, zorder=1)
        ax.plot(lag, val, color=cols[i] if MERGE else "black", lw=CURVE_LW,
                solid_joinstyle="round", zorder=2 + (len(data) - i if MERGE else 0))
    # one scale bar (same scale in every panel), top left of the first box, centred on its
    # label so the label never leaves the box however short the box is
    ax = axes[0]
    bar_val = data[0][4]
    per_mm = (hi - lo + 2 * pad) / box_h
    bar_mm = bar_val / per_mm
    _, h_bl = size_mm(f"{bar_val:g}", fontsize=LABEL_PT)
    y_mid = hi + pad - (max(h_bl, bar_mm) / 2 + CORNER_MM) * per_mm
    x_bar = xlim[0] + CORNER_MM * (xlim[1] - xlim[0]) / box_w
    # SYNC_SWAP=1: scale bar top RIGHT, legend top LEFT - at 21.8 mm the right-hand legend sat on the
    # DMSO peak (user asked for 21.8 x 20, 2026-10-12)
    SWAP = os.environ.get("SYNC_SWAP") == "1"
    if SWAP:
        w_bl = size_mm(f"{bar_val:g}", fontsize=LABEL_PT)[0]
        x_bar = xlim[1] - (CORNER_MM + w_bl) * (xlim[1] - xlim[0]) / box_w - 0.012
    ax.plot([x_bar, x_bar], [y_mid - bar_val / 2, y_mid + bar_val / 2], color="black", lw=0.5,
            solid_capstyle="butt", zorder=10)
    ax.text(x_bar + 0.012, y_mid, f"{bar_val:g}", fontsize=LABEL_PT, va="center", ha="left")
    if MERGE and os.environ.get("SYNC_LEG") == "top2":
        # two rows above the box, block centred on the figure (long labels such as shRNA-ctrl / shZcchc14 at 21.8 mm)
        KEY, GAP_K = 2.0, 0.5
        ws = [label_len(lab, LABEL_PT) for lab, *_ in data]
        x = (W - (KEY + GAP_K + max(ws))) / 2
        ROW = h_bl + 0.25
        for i, (lab, *_) in enumerate(data):
            yy = H - 0.3 - h_bl / 2 - i * ROW
            fig.add_artist(plt.Line2D([x / W, (x + KEY) / W], [yy / H, yy / H],
                                      lw=CURVE_LW * 2, color=cols[i], solid_capstyle="butt"))
            h_part = size_mm(lab.replace("*", ""), fontsize=LABEL_PT)[1]
            draw_label_top(x + KEY + GAP_K, yy - h_part / 2, lab, LABEL_PT)
    elif MERGE and os.environ.get("SYNC_LEG") == "top":
        # one line ABOVE the box, centred on the figure (as the AE panel's legend); give it room
        # with TOP_MM. For narrow panels where an inside legend would sit on the peak (21.8 mm).
        KEY, GAP_K, GAP_E = 2.0, 0.5, 1.2
        ws = [label_len(lab, LABEL_PT) for lab, *_ in data]
        total = sum(KEY + GAP_K + w for w in ws) + GAP_E * (len(ws) - 1)
        x = (W - total) / 2
        yy = H - top / 2
        for i, (lab, *_) in enumerate(data):
            fig.add_artist(plt.Line2D([x / W, (x + KEY) / W], [yy / H, yy / H],
                                      lw=CURVE_LW * 2, color=cols[i], solid_capstyle="butt"))
            h_part = size_mm(lab.replace("*", ""), fontsize=LABEL_PT)[1]
            draw_label_top(x + KEY + GAP_K, yy - h_part / 2, lab, LABEL_PT)
            x += KEY + GAP_K + ws[i] + GAP_E
    elif MERGE:                                # legend, top right inside the box
        KEY, ROW = 2.0, h_bl + 0.15
        w_txt = max(label_len(lab, LABEL_PT) for lab, *_ in data)
        x_key = left + CORNER_MM if SWAP else left + box_w - CORNER_MM - w_txt - 0.5 - KEY
        y_row = H - top - CORNER_MM - h_bl / 2
        for i, (lab, *_) in enumerate(data):
            yy = y_row - i * ROW
            fig.add_artist(plt.Line2D([x_key / W, (x_key + KEY) / W], [yy / H, yy / H],
                                      lw=CURVE_LW * 2, color=cols[i], solid_capstyle="butt"))
            h_part = size_mm(lab.replace("*", ""), fontsize=LABEL_PT)[1]
            draw_label_top(x_key + KEY + 0.5, yy - h_part / 2, lab, LABEL_PT)
    summary = ", ".join(f"{lab.replace('*', '')}: peak {v.max():.4f} at {l[v.argmax()] * 1000:+.0f} ms, "
                        f"window {[round(w, 4) for w in win]}" for lab, l, v, win, _ in data)

for x_box in (box_x if ROW else box_x[:1]):
    fig.text((x_box + box_w / 2) / W, 0.15 / H, xtitle, ha="center", va="bottom", fontsize=FONT_PT)
for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
    fig.savefig(f"{stem}.{ext}", facecolor="white", **kw)
print(f"{kind}: {W} x {H} mm; boxes {box_w:.2f} x {box_h:.2f} mm at x {left:.2f}; {summary}")
