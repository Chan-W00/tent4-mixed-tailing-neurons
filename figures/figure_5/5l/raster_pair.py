"""Two Axion 'Bursting' rasters (Batik SVG exports, 560 x 420 px) stacked in one framed figure.

Each well is a box: array-wide spike histogram on top (peaks = network bursts), the 16-electrode
spike raster below (black = spike outside a burst, blue = spike inside a burst; in the export every
blue tick sits on a black one). One tick per electrode on the left edge, the condition written
vertically to its left, a shared time axis under the lower box (the upper box gets unlabelled ticks).
Everything, text included, fits in WIDTH x HEIGHT mm.

Gene names are italic: mark them with asterisks in a label, e.g. "sh*Zcchc14*" (the parts are
written as separate text objects, roman and italic, laid end to end).

usage: python raster_pair.py OUT_STEM WIDTH_MM HEIGHT_MM LABEL1 SVG1 LABEL2 SVG2
env:   T_END (180), TICK_STEP (30), FONT_PT (7), RASTER_LW (0.12), TRACE_LW (0.20),
       FRAME_LW (0.35), ETICK_LW (0.25),
       BURST_COLS ("#1F3F99" or one colour per well, comma-separated), SPIKE_COL ("#595959"),
       TRACE_COL ("black"), LABEL_POS (side | top), GROUP_LABEL ("" - if set, written once down the far left with a
       line spanning both boxes, e.g. GROUP_LABEL=shRNA with LABEL1=Ctrl LABEL2=Zcchc14)
"""
import os
import re
import sys
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

NS = "{http://www.w3.org/2000/svg}"
MM = 1 / 25.4
PT_MM = 25.4 / 72
env = lambda k, d: float(os.environ.get(k, d))

T_END = env("T_END", 180)
TICK_STEP = env("TICK_STEP", 30)
FONT_PT = env("FONT_PT", 7)
LABEL_PT = env("LABEL_PT", FONT_PT)   # condition labels only
RASTER_LW = env("RASTER_LW", 0.12)
TRACE_LW = env("TRACE_LW", 0.20)
FRAME_LW = env("FRAME_LW", 0.35)
ETICK_LW = env("ETICK_LW", 0.25)
SPIKE_COL = os.environ.get("SPIKE_COL", "#595959")      # spikes outside bursts
TRACE_COL = os.environ.get("TRACE_COL", "black")
TRACE_COLS = os.environ.get("TRACE_COLS", TRACE_COL).split(",")   # one per well, comma-separated (default: TRACE_COL for all)
BURST_COLS = os.environ.get("BURST_COLS", "#1F3F99").split(",")   # spikes inside bursts
XTICK_MM, ETICK_MM = 0.8, 0.5      # time tick / electrode tick length
PAD_MM = 0.4                       # tick-to-label and label-to-label gaps
GAP_MM = 1.6                       # between the two boxes
IN_TOP_MM, IN_BOT_MM = 0.25, 0.45  # data-to-frame padding inside a box

stem, W, H = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
wells = list(zip(sys.argv[4::2], sys.argv[5::2]))

plt.rcParams.update({"font.family": "Arial", "font.size": FONT_PT, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "text.color": "black"})

# Batik export: x 73 px = 0 s, 507 px = 180 s (the plot's own axis)
X0, X1, T_REC = 73.0, 507.0, 180.0
sec = lambda x: (x - X0) / (X1 - X0) * T_REC


def read_well(path):
    if path.lower().endswith(".json"):     # recovered by extract_raster_rendered.py (Axion SVG not at hand)
        import json
        w = json.load(open(path))
        ticks = [[tuple(p) for p in t] for t in w["ticks"]]
        rows = ([tuple(r) for r in w["rows"]] if "rows" in w     # all 16 rows, also a silent electrode's
                else sorted({(t[0][1], t[1][1]) for t in ticks}))
        return ticks, w["colours"], [[tuple(p) for p in t] for t in w["traces"]], rows
    root = ET.parse(path).getroot()
    data = [g for g in root.find(NS + "g")
            if g.tag == NS + "g" and len(g.findall(NS + "line")) > 1000]
    assert len(data) == 1, f"raster group not found in {path}"
    ticks, colours, traces = [], [], []
    for el in data[0]:
        if el.tag == NS + "line":
            x1, y1, x2, y2 = (float(el.get(k)) for k in ("x1", "y1", "x2", "y2"))
            ticks.append([(sec(x1), y1), (sec(x2), y2)])
            m = re.search(r"stroke:([^;]+)", el.get("style", ""))
            colours.append(m.group(1).strip() if m else "black")
        elif el.tag == NS + "path":
            nums = [float(v) for v in re.findall(r"-?\d+\.?\d*", el.get("d"))]
            traces.append([(sec(x), y) for x, y in zip(nums[0::2], nums[1::2])])
    rows = sorted({(s[0][1], s[1][1]) for s in ticks})
    return ticks, colours, traces, rows


data = [(lab, *read_well(p)) for lab, p in wells]
# TRACE_FRAC < 1 shortens the array-wide spike histogram on top: each trace point is pulled toward the
# trace's own baseline (its lowest point on screen = the flat line) by that factor; the raster then
# takes the freed height (user, 2026-10-12: "히스토를 좀 짧게")
TRACE_FRAC = env("TRACE_FRAC", 1)
if TRACE_FRAC != 1:
    for d in data:
        base = max(p[1] for t in d[3] for p in t)
        d[3][:] = [[(x, base - (base - y) * TRACE_FRAC) for x, y in t] for t in d[3]]
rows = data[0][4]
assert all(d[4] == rows for d in data), "wells have different electrode rows"
ys = [p[1] for d in data for s in d[1] for p in s] + [p[1] for d in data for t in d[3] for p in t]
y_top, y_bot = min(ys), max(ys)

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
    """Horizontal label, bottom-left corner at (x, y) mm, italic parts in *...*."""
    for p, st in parts(lab):
        fig.text(x / W, y / H, p, ha="left", va="bottom", fontsize=fs, style=st)
        x += size_mm(p, fontsize=fs, style=st)[0]

def draw_label(xc, yc, lab, fs):
    """Rotated label reading bottom-to-top, centred on (xc, yc) mm, italic parts in *...*."""
    y = yc - label_len(lab, fs) / 2
    texts = []
    for p, st in parts(lab):
        texts.append(fig.text(xc / W, y / H, p, rotation=90, rotation_mode="anchor",
                              ha="left", va="baseline", fontsize=fs, style=st))
        y += size_mm(p, fontsize=fs, style=st)[0]
    # shift the shared baseline so the union of the parts is centred on xc
    bbs = [t.get_window_extent(r) for t in texts]
    cx = (min(b.x0 for b in bbs) + max(b.x1 for b in bbs)) / 2 / fig.dpi * 25.4
    for t in texts:
        x0, y0 = t.get_position()
        t.set_position((x0 + (xc - cx) / W, y0))

tick_vals = [i * TICK_STEP for i in range(int(T_END // TICK_STEP) + 1)]
tick_lab = [f"{v:g}" for v in tick_vals]
EVERY = int(os.environ.get("LABEL_EVERY", 1))      # numbers on every n-th tick only
tick_lab = [t if i % EVERY == 0 else "" for i, t in enumerate(tick_lab)]
xtitle = "Recording time (s)"
w_last, h_tick = size_mm(tick_lab[-1] or "0")
w_first, _ = size_mm(tick_lab[0])
_, h_title = size_mm(xtitle)
h_cond = max(size_mm(lab.replace("*", ""), rotation=90, fontsize=LABEL_PT)[0]
             for lab, *_ in data)   # rotated: width = text height
GROUP = os.environ.get("GROUP_LABEL", "")
h_group = size_mm(GROUP, rotation=90)[0] + PAD_MM + FRAME_LW * PT_MM + PAD_MM if GROUP else 0

# LABEL_POS=side: condition written vertically left of each box (default)
# LABEL_POS=top : written horizontally above the top-left corner of each box (small panels)
LABEL_TOP = os.environ.get("LABEL_POS", "side") == "top"
LAB_GAP_MM = 0.25                          # label to frame
h_lab = size_mm("shRNA-ctrl", fontsize=LABEL_PT)[1]
if LABEL_TOP:
    h_cond = h_group = 0
    GAP_MM = XTICK_MM + 0.25 + h_lab + LAB_GAP_MM
left = h_group + h_cond + PAD_MM + ETICK_MM + ETICK_LW * PT_MM
if LABEL_TOP:
    left = ETICK_MM + ETICK_LW * PT_MM + 0.05
left = max(left, w_first / 2 + 0.05)
if "LEFT_MM" in os.environ:          # force a common box position across figures
    left = float(os.environ["LEFT_MM"])
right = w_last / 2 + 0.05
bottom = 0.15 + h_title + PAD_MM + h_tick + PAD_MM + XTICK_MM
top = h_lab + LAB_GAP_MM + 0.1 if LABEL_TOP else FRAME_LW * PT_MM / 2
box_w = W - left - right
box_h = (H - bottom - top - GAP_MM * (len(data) - 1)) / len(data)
# a label a hair longer than its box may overhang it; lower the top so it stays in the figure
len_lab = max(label_len(lab, LABEL_PT) for lab, *_ in data)
if len_lab > box_h and not LABEL_TOP:
    top = max(top, (len_lab - box_h) / 2 + 0.05)
    box_h = (H - bottom - top - GAP_MM * (len(data) - 1)) / len(data)
if "TOP_MM" in os.environ:
    top = float(os.environ["TOP_MM"])
    box_h = (H - bottom - top - GAP_MM * (len(data) - 1)) / len(data)
if len_lab > box_h and not LABEL_TOP:
    if (len_lab - box_h) / 2 > 0.3:
        print(f"WARNING: labels ({len_lab:.2f} mm) overhang the boxes ({box_h:.2f} mm) by "
              f"{(len_lab - box_h) / 2:.2f} mm at each end")

# y: raster+trace span fills the box minus the inner padding
px_per_mm = (y_bot - y_top) / (box_h - IN_TOP_MM - IN_BOT_MM)
ylim = (y_bot + IN_BOT_MM * px_per_mm, y_top - IN_TOP_MM * px_per_mm)
row_mid = [(a + b) / 2 for a, b in rows]

for i, (lab, ticks, colours, traces, _) in enumerate(data):
    burst = BURST_COLS[i % len(BURST_COLS)]
    colours = [burst if c == "blue" else SPIKE_COL for c in colours]
    y0 = H - top - (i + 1) * box_h - i * GAP_MM
    ax = fig.add_axes([left / W, y0 / H, box_w / W, box_h / H])
    ax.set_xlim(0, T_END)
    ax.set_ylim(*ylim)
    ax.add_collection(LineCollection(ticks, colors=colours, linewidths=RASTER_LW,
                                     capstyle="butt"))
    ax.add_collection(LineCollection(traces, colors=TRACE_COLS[i % len(TRACE_COLS)], linewidths=TRACE_LW,
                                     joinstyle="round", capstyle="butt"))
    for sp in ax.spines.values():
        sp.set_linewidth(FRAME_LW)
        sp.set_color("black")
    last = i == len(data) - 1
    ax.set_xticks(tick_vals, tick_lab if last else [])
    ax.tick_params(axis="x", length=XTICK_MM / PT_MM, width=FRAME_LW, pad=PAD_MM / PT_MM,
                   colors="black", labelsize=FONT_PT)
    ax.set_yticks(row_mid, [])
    ax.tick_params(axis="y", length=ETICK_MM / PT_MM, width=ETICK_LW, colors="black")
    if LABEL_TOP:
        draw_label_top(left, y0 + box_h + LAB_GAP_MM, lab, LABEL_PT)
    else:
        draw_label(left - ETICK_MM - ETICK_LW * PT_MM - PAD_MM - h_cond / 2, y0 + box_h / 2,
                   lab, LABEL_PT)

if GROUP:
    g_top, g_bot = H - top, H - top - len(data) * box_h - (len(data) - 1) * GAP_MM
    h_g = size_mm(GROUP, rotation=90)[0]
    fig.text(h_g / 2 / W, (g_top + g_bot) / 2 / H, GROUP, rotation=90,
             ha="center", va="center", fontsize=FONT_PT)
    x_line = (h_g + PAD_MM + FRAME_LW * PT_MM / 2) / W
    fig.add_artist(plt.Line2D([x_line, x_line], [g_bot / H, g_top / H], lw=FRAME_LW,
                              color="black", solid_capstyle="butt"))

# axis title placed by hand so its descenders stay inside the figure
fig.text((left + box_w / 2) / W, 0.15 / H, xtitle, ha="center", va="bottom", fontsize=FONT_PT)

for ext, kw in (("svg", {}), ("pdf", {}), ("png", {"dpi": 600})):
    fig.savefig(f"{stem}.{ext}", facecolor="white", **kw)
print(f"left {left:.4f} mm; labels {LABEL_PT:g} pt, {len_lab:.2f} mm long; top margin {top:.4f} mm")
print(f"{W} x {H} mm; boxes {box_w:.2f} x {box_h:.2f} mm at x {left:.2f}; "
      f"{len(rows)} electrodes; spikes " + ", ".join(f"{d[0].replace('*', '')} {len(d[1])}" for d in data))
