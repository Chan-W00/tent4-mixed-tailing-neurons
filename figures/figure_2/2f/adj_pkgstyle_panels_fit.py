"""Main MEA panels in the package style, one file per panel (user, 2026-10-16: "this style, individually, same
row, similar size"): WMFR / NBF / SI, baseline-adjusted LMM values, 6 SD.
INH: baseline DIV11, 2/4/6 dpt; Z14: baseline DIV9, 2/4/6/8 dpt (final packages on the Desktop).
Box = IQR, whiskers min-max, black median, wells as small black dots, ns shown (mea_bn.draw_box); brackets = LMM
per-day contrasts (Kenward-Roger, Sidak across the days drawn). Every panel: 30 mm square plot region + a legend band
on top; the six panels share one plot-area geometry so they line up in a row; the legend (one line) is drawn in
the band of each set's first panel (WMFR) only - one line at 6 pt (at 7 pt the Z14 labels need 36 mm).
"""
import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import Patch

sys.path.insert(0, r"DATA_ROOT\inputs\Desktop\MEA_Z14KD_package_claude\final_DIV9base_2-4-6-8dpt\code")
import mea_two_group as m2      # noqa: E402  (has plain() / rich_legend())
import mea_bn as mb             # noqa: E402

HERE = os.environ.get("OUT_DIR") or os.path.dirname(os.path.abspath(__file__))
P = 30.0                                                   # plot region, mm (square)
MM = 1 / 25.4
SETS = {
    "INH": dict(dir=os.environ.get("INH_DIR", r"DATA_ROOT\inputs\Desktop\MEA_inhibitor_package_claude\final_0-2-4-6dpt"),
                groups=[("DMSO", "DMSO", "#E0E0E0"), ("RG7834", "RG7834", "#7B2CBF")]),
    "Z14KD": dict(dir=os.environ.get("Z14_DIR", r"DATA_ROOT\inputs\Desktop\MEA_Z14KD_package_claude\final_DIV9base_2-4-6-8dpt"),
                  groups=[("Z14 Ctrl", "shRNA-ctrl", "#E0E0E0"), ("Z14 KD", "sh*Zcchc14*", "#1F8A70")]),
}
PANELS = [("WMFR", "Weighted Mean Firing Rate (Hz)", "WMFR"),
          ("NetworkBurstFrequency", "Network Burst Frequency (Hz)", "NBF"),
          ("SynchronyIndex", "Synchrony Index", "SI")]


def load(cfg):
    st = os.path.join(cfg["dir"], "timecourse", "bn_AE75", "stats")
    v = pd.read_csv(os.path.join(st, "BN_AE75_adjusted_values.csv"))
    lmm = pd.read_csv(os.path.join(st, "BN_AE75_lmm.csv")).set_index("metric")
    items = []
    for tag, full, title in PANELS:
        x = v[v.metric == tag]
        days = sorted(x.dpt.unique())
        series = [[list(x[(x.dpt == d) & (x.group == g)]["adjusted (1 = average baseline)"]) for g, _, _ in cfg["groups"]]
                  for d in days]
        pv = [lmm.loc[full, f"p_sidak_{d}dpt"] for d in days]
        items.append((title, [str(d) for d in days], series, pv))
    return items


LEG_PT = 6.0          # one line must fit the 30 mm panel (the old paper panels' legend is 5.5 pt)
LEG_KW = dict(ncol=2, frameon=False, handlelength=1.0, handleheight=0.9, handletextpad=0.3, columnspacing=0.8)


def legend_band(groups, fontsize=LEG_PT):
    probe = plt.figure(figsize=(P * MM, 10 * MM))
    h = [Patch(facecolor=c, edgecolor="black", lw=0.5) for _, _, c in groups]
    lg = probe.legend(h, [m2.plain(l) for _, l, _ in groups], fontsize=fontsize, **LEG_KW)
    e = lg.get_window_extent(probe.canvas.get_renderer())
    plt.close(probe)
    return e.height / probe.dpi * 25.4 + 0.6, e.width / probe.dpi * 25.4


def draw(name, title, xl, series, pv, margins, band, legend_groups=None):
    W, H = P, P + band
    fig = plt.figure(figsize=(W * MM, H * MM))
    l, b, r, t = margins
    side = min(P - l - r, P - b - t)
    ax = fig.add_axes([l / W, b / H, side / W, side / H])
    mb.draw_box(fig, ax, W, H, title, xl, series, pv, 1)
    for t in ax.texts:                 # stars as in the paper panels: U+2731 in Segoe UI Symbol, 6 pt (user)
        if t.get_text() and set(t.get_text()) == {"*"}:
            t.set_text("✱" * len(t.get_text()))
            t.set_fontfamily("Segoe UI Symbol")
            t.set_fontsize(6)
    need = mb.fit_axes(fig, ax, None)
    if legend_groups:
        h = [Patch(facecolor=c, edgecolor="black", lw=0.5) for _, _, c in legend_groups]
        raw = [l for _, l, _ in legend_groups]
        lg = fig.legend(h, [m2.plain(x) for x in raw], loc="upper center", bbox_to_anchor=(0.5, 1.0),
                        fontsize=LEG_PT, borderaxespad=0.2, **LEG_KW)
        m2.rich_legend(fig, lg, raw)
    if name:
        mb.save(fig, HERE, name)
    plt.close(fig)
    return need


data = {}
for s, cfg in SETS.items():
    m2.GROUPS = cfg["groups"]
    data[s] = load(cfg)
band = max(legend_band(cfg["groups"])[0] for cfg in SETS.values())
for s, cfg in SETS.items():
    print(s, "legend width %.1f mm" % legend_band(cfg["groups"])[1])
# pass 1: margins every panel needs; pass 2: draw all six with the common margins
need = []
for s, cfg in SETS.items():
    m2.GROUPS = cfg["groups"]
    for title, xl, series, pv in data[s]:
        need.append(draw(None, title, xl, series, pv, (8, 7, 1, 2), band))
margins = tuple(max(n[j] for n in need) for j in range(4))
mb.ensure(HERE)
# final geometry (user, 2026-10-16: legend centred on the x axis and close to the panel): plot square = the
# width left by the margins; the legend sits GAP above the axes, centred on the plot area, and the figure ends
# just above it - every panel gets the same height so the six still line up in a row
l, b, r, t = margins
# Figure 2 row geometry (user, 2026-10-16: the MEA panels share a row with the behaviour panels J, K): the row's
# panels are 30 mm tall with the y axis 8.90 mm from the left, the x axis 8.66 mm from the bottom and the plot
# top 1.50 mm below the top (Prism_claude/row_align_row2.R: ALIGN_LEFT / ALIGN_BOTTOM / ALIGN_TOP). Same here,
# plot square 19.84 mm; only the legend line sits above the 30 mm (bottom-align the files with J, K).
ROW_L, ROW_B, ROW_T, ROW_H = 8.90, 8.66, 1.50, 30.0
assert l <= ROW_L and b <= ROW_B, (l, b)
l, b = ROW_L, ROW_B
side = ROW_H - ROW_B - ROW_T
# legend drawn by hand on ONE line (user: "레전드는 한줄"): swatch + label per group, the line centred on the plot
# area and GAP above the axes; drawn by hand so the italic gene part keeps the roman baseline. A one-line legend
# centred on the plot centre (l + side/2 = 18.6 mm) needs more than the 30 mm width on the right, so every panel
# gets the same extra right margin (WF) - plot size and position unchanged, the six still line up in a row.
EM = LEG_PT / 72 * 25.4                                    # mm
SW_W, SW_H, PAD, COLSP, ROW = 1.0 * EM, 0.72 * EM, 0.35 * EM, 0.9 * EM, 1.3 * EM
GAP = max(t, 0.5) + 0.3
H = b + side + GAP + ROW + 0.2
# FIT_W / FIT_H (2026-10-23): render at an exact deck frame size; the plot square shrinks, text stays full size
FIT_W = float(os.environ.get("FIT_W", 0)); FIT_H = float(os.environ.get("FIT_H", 0))
ONLY = os.environ.get("ONLY_SET", "")
if FIT_H:
    side = FIT_H - b - GAP - ROW - 0.2
    H = FIT_H


def text_width_mm(fig, txt, it):
    u = fig.text(0, 0, txt, fontsize=LEG_PT, style="italic" if it else "normal")
    w = u.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi * 25.4
    u.remove()
    return w


def legend_items(groups):
    return [(c, [(x, k % 2 == 1) for k, x in enumerate(lab.split("*")) if x]) for _, lab, c in groups]


def legend_width(groups):
    fig = plt.figure(figsize=(P * MM, P * MM)); fig.canvas.draw()
    w = sum(SW_W + PAD + sum(text_width_mm(fig, x, it) for x, it in pc) for _, pc in legend_items(groups))
    plt.close(fig)
    return w + COLSP * (len(groups) - 1)


# Plot width per set (user, 2026-10-16: "Z14 has one day more - widen it in proportion"): the x axis spans
# n_days + 0.1 units (xlim -0.55 .. n - 0.45), so the width scales by (n + 0.1) / (3 + 0.1) from the 3-day INH
# square -> the same mm per day and the same box width in both sets; the height (row alignment) is unchanged.
def geometry(n_days, groups):
    sw = side * (n_days + 0.1) / 3.1
    cx = l + sw / 2
    wf = max(P, l + sw + r, cx + legend_width(groups) / 2 + 0.3)
    if FIT_W:
        need = max(l + sw + r, cx + legend_width(groups) / 2 + 0.3)
        print(f"fit: plot {sw:.2f} x {side:.2f} mm; content needs {need:.2f} of {FIT_W} mm; legend {cx - legend_width(groups)/2:.2f}-{cx + legend_width(groups)/2:.2f} mm")
        assert need <= FIT_W, "does not fit"
        return sw, cx, FIT_W
    return sw, cx, math.ceil(wf * 2) / 2                    # file width rounded up to 0.5 mm


def hand_legend(fig, groups, cx, wf):
    x = cx - legend_width(groups) / 2
    yc = b + side + GAP + ROW / 2
    r_ = fig.canvas.get_renderer()
    for c, pieces in legend_items(groups):
        fig.add_artist(matplotlib.patches.Rectangle((x / wf, (yc - SW_H / 2) / H), SW_W / wf, SW_H / H,
                                                    transform=fig.transFigure, facecolor=c, edgecolor="black",
                                                    lw=0.5))
        x += SW_W + PAD
        for txt, it in pieces:
            u = fig.text(x / wf, yc / H, txt, fontsize=LEG_PT, style="italic" if it else "normal",
                         ha="left", va="center_baseline", color="black")
            x += u.get_window_extent(r_).width / fig.dpi * 25.4
        x += COLSP


def draw_final(name, title, xl, series, pv, geo, legend_groups=None):
    sw, cx, wf = geo
    fig = plt.figure(figsize=(wf * MM, H * MM))
    ax = fig.add_axes([l / wf, b / H, sw / wf, side / H])
    mb.draw_box(fig, ax, wf, H, title, xl, series, pv, 1)
    for tx in ax.texts:                # stars as in the paper panels: U+2731 in Segoe UI Symbol, 6 pt (user)
        if tx.get_text() and set(tx.get_text()) == {"*"}:
            tx.set_text("✱" * len(tx.get_text()))
            tx.set_fontfamily("Segoe UI Symbol")
            tx.set_fontsize(6)
    if legend_groups:
        fig.canvas.draw()
        hand_legend(fig, legend_groups, cx, wf)
    mb.save(fig, HERE, name)
    plt.close(fig)


for s_, cfg in SETS.items():
    if ONLY and s_ != ONLY:
        continue
    m2.GROUPS = cfg["groups"]
    geo = geometry(len(data[s_][0][1]), cfg["groups"])
    for k, (title, xl, series, pv) in enumerate(data[s_]):
        draw_final(f"MEA_{s_}_ADJ_{title}_pkgstyle_{geo[2]:g}x{H:.1f}mm", title, xl, series, pv, geo,
                   legend_groups=cfg["groups"] if k == 0 else None)
    print(s_, "days", len(data[s_][0][1]), "plot", round(geo[0], 2), "x", round(side, 2), "file", geo[2], "x", round(H, 2))
print("y axis", l, "x axis", b, "plot top at", round(b + side, 2), "mm from the bottom")
