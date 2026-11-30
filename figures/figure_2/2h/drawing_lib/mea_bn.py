"""MEA baseline normalisation (b.n.) over days - Cre vs mCherry, same plate, same wells.

Every day's recordings ((000)-(003) = technical replicates) are averaged per well by
mea_two_group.combine (frequency = 0 when there was no burst; groups from the .platemap when a file
has none). The FIRST day (lowest DIV) is the baseline: b.n. = well value on day d / the same well's
baseline value (baseline 0 or missing -> that well drops out of that metric). n = wells.

Output: timecourse/<raw|bn>_<allwells|AE75|AE75-alldays>/ (the AE tag follows AE_MIN_FRAC: AE80, AE50 ...) - the four versions the user asked for
(raw or b.n. x all wells or AE cut) plus the all-days AE rule as a check. Raw = day means (tested on
every day, Sidak over all days); b.n. tested on post-baseline days only.
Well filters:
  allwells  - no filter
  baseline  - active electrodes >= AE_MIN (12 of 16) in EVERY baseline recording
  alldays   - active electrodes >= AE_MIN in EVERY recording of EVERY day (user's original rule)
  + for both AE rules: baseline-activity QC - drop a well whose baseline log10 MFR is > 2 SD below the
    median of the AE wells (Negri et al. 2020 eNeuro; user, 2026-10-15; removes D5)

Statistics (user, 2026-10-15): the only statistic drawn is the per-day bracket = Welch t on the plotted
values (b.n. within each day), Sidak over the tested days. The baseline-adjusted mixed model (lmm_core.py,
R lmerTest, Kenward-Roger) is written to <tag>_lmm.csv as a table only. Raw figures and the
<tag>_stats.csv table keep Welch t + Sidak, Mann-Whitney and the pingouin mixed ANOVA.

Panels per filter: box plots by day (30 x 30, box = IQR, whiskers min-max, green median, black outline),
b.n. dot panels for each post-baseline day (20 x 30, dashed line at 1), and once for all wells: the
active-electrode time course (raw counts, a thin line per well + group mean +- SEM, 30 x 30) with the
per-day count of wells passing AE_MIN.

usage: python mea_bn.py <all AxIS csv files of all days>
env:   PLATEMAP (required when a file has no plate map), AE_MIN (12), TD_DIV (transduction DIV, read from
       a file name like ..._DIV7TD_... if not given) - x axis in days post-transduction (dpt)
"""
import csv
import math
import os
import re
import sys

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mea_two_group as m2                                   # noqa: E402

MM = 1 / 25.4
ELECTRODES = 16
AE_FRAC = float(os.environ.get("AE_MIN_FRAC", 0.75))   # 0.75 -> AE >= 12 of 16; 0.8 -> >= 12.8 (= 13); 0.5 -> 8
AE_MIN = AE_FRAC * ELECTRODES
AE_TAG = f"AE{round(AE_FRAC * 100)}"
AE_ROW = "Number of Active Electrodes"
# which AE rule the package (bn_AE75 / support / extra) uses: "baseline" (Ythdf2 default) or "alldays"
AE_PRIMARY = os.environ.get("AE_PRIMARY", "baseline")
BASE_OUT = os.path.join(os.path.dirname(HERE), "timecourse")
GREEN = "#00FF00"


def div_of(name):
    return int(re.search(r"DIV(\d+)(?!TD)", name).group(1))


def bn_title(yt):
    """b.n. is a unitless ratio: 'MFR (Hz)' -> 'MFR (b.n.)'."""
    return re.sub(r"\s*\([^)]*\)\s*$", "", yt) + " (b.n.)"


def sidak(p, k):
    return 1 - (1 - p) ** k if not math.isnan(p) else math.nan


LOW_SD = 2.0                       # baseline-activity QC (user, 2026-10-15; Negri et al. 2020 eNeuro)
MFR_ROW = "Mean Firing Rate (Hz)"


def drop_low_baseline(cands, base):
    """Among the AE wells (both groups pooled) drop a well whose baseline log10 MFR is more than LOW_SD SD
    below the median: its b.n. denominators are near zero (D5: network bursts 1/10 of the others)."""
    lv = {i: math.log10(base[MFR_ROW][i]) for i in cands
          if not math.isnan(base[MFR_ROW][i]) and base[MFR_ROW][i] > 0}
    if len(lv) < 3:
        return list(cands)
    cut = np.median(list(lv.values())) - LOW_SD * np.std(list(lv.values()), ddof=1)
    return [i for i in cands if i in lv and lv[i] >= cut]


def qc_keep(idx, ok, base):
    """idx = {group: wells}; ok(i) = AE rule -> {group: wells passing AE and the baseline-activity QC}"""
    passed = drop_low_baseline([i for v in idx.values() for i in v if ok(i)], base)
    return {g: [i for i in v if i in passed] for g, v in idx.items()}


def ensure(out):
    for sub in ("png", "svg", "pdf", "stats"):
        os.makedirs(os.path.join(out, sub), exist_ok=True)


def save(fig, out, name):
    for ext, kw in (("png", {"dpi": 600}), ("svg", {}), ("pdf", {})):
        fig.savefig(os.path.join(out, ext, f"{name}.{ext}"), facecolor="white", **kw)
    plt.close(fig)


def fit_axes(fig, ax, margins=None, pad_mm=0.4):
    """Return the margins (mm) the text needs, or apply given margins."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    tight = ax.get_tightbbox(r)
    fw, fh = fig.get_size_inches() * fig.dpi
    pos = ax.get_position()
    pad = pad_mm / 25.4 * fig.dpi
    need = ((pos.x0 * fw - tight.x0) + pad, (pos.y0 * fh - tight.y0) + pad,
            max(tight.x1 - pos.x1 * fw, 0) + pad, max(tight.y1 - pos.y1 * fh, 0) + pad)
    need = tuple(v / fig.dpi * 25.4 for v in need)
    if margins is not None:
        l, b, rr, t = (v / 25.4 * fig.dpi for v in margins)
        ax.set_position([l / fw, b / fh, 1 - (l + rr) / fw, 1 - (b + t) / fh])
    return need


def style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3, min_n_ticks=3))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))


def y_ticks(ax, ymax):
    """Three nice ticks, decimals allowed (the whole-number rule was tried and dropped, 2026-10-14)."""
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3, min_n_ticks=3))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))


def centred_legend(fig, handles, W, **kw):
    """Full group names, one per row, centred above the panel, largest size <= 7 pt that fits the width.
    Returns the height it takes (mm), to be added to the top margin."""
    names = [full for full, _, _ in m2.GROUPS]                # full names from the plate map
    r = fig.canvas.get_renderer()
    for fs in (7, 6.5, 6, 5.5):
        lg = fig.legend(handles, names, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=1,
                        frameon=False, fontsize=fs, handletextpad=0.4, borderaxespad=0.15,
                        labelspacing=0.25, borderpad=0.1, **kw)
        if lg.get_window_extent(r).width / fig.dpi * 25.4 <= W - 0.6:
            break
        lg.remove()
    return lg.get_window_extent(r).height / fig.dpi * 25.4 + 0.3


def dot_time_panel(out, name, ytitle, xlabels, series, pvals, legend, margins=None, hline=1):
    """Dot version of the by-dpt panel: one dot per well, green mean line, black SEM, both groups side by
    side at each dpt. Legend (full group names, as in the plate map) centred above the plot, one per row,
    in the largest size up to 7 pt that fits the panel width."""
    W, H = 30, 30
    DOT, OFF, HALF = 0.85, 0.22, 0.16                 # dot mm; group offset and swarm half-width (x units)
    fig = plt.figure(figsize=(W * MM, H * MM))
    if margins is not None:
        l, b, r, t = margins
        ax = fig.add_axes([l / W, b / H, 1 - (l + r) / W, 1 - (b + t) / H])
    else:
        ax = fig.add_axes([0.3, 0.25, 0.65, 0.5])
    top = max((max(v) for day in series for v in day if len(v)), default=1)
    ymax = top * 1.32
    ax.set_xlim(-0.55, len(series) - 0.45)
    ax.set_ylim(0, ymax)
    bb = ax.get_position()
    y_to_mm = bb.height * H / ymax
    x_to_mm = bb.width * W / (len(series) - 0.45 + 0.55)
    for d, day in enumerate(series):
        for g, (vals, (_, lab, col)) in enumerate(zip(day, m2.GROUPS)):
            if not len(vals):
                continue
            x0 = d + (-1 if g == 0 else 1) * OFF
            v = np.asarray(vals, float)
            dx = m2.swarm(v, y_to_mm, DOT, HALF * x_to_mm) / x_to_mm
            ax.scatter(x0 + dx, v, s=(DOT / 25.4 * 72) ** 2, facecolor=col, edgecolor="black",
                       linewidths=0.35, zorder=3, clip_on=False)
            m, se = v.mean(), (stats.sem(v) if len(v) > 1 else 0)
            ax.plot([x0 - 0.13, x0 + 0.13], [m, m], color=GREEN, lw=1.0, zorder=4, solid_capstyle="butt")
            ax.errorbar(x0, m, yerr=se, color="black", lw=0.5, capsize=1.3, capthick=0.5, zorder=5)
        p = pvals[d]
        if p is not None and not math.isnan(p):
            yb = top * 1.12
            ax.plot([d - OFF, d - OFF, d + OFF, d + OFF], [yb - top * 0.03, yb, yb, yb - top * 0.03],
                    color="black", lw=0.5)
            ax.text(d, yb + top * 0.01, m2.stars(p), ha="center", va="bottom", fontsize=6)
    if hline is not None:
        ax.axhline(hline, color="#B3B3B3", lw=0.35, ls=(0, (2, 2)), zorder=1)
    ax.set_xticks(range(len(series)), xlabels)
    ax.set_xlabel("dpt", labelpad=1)
    ax.set_ylabel(ytitle, labelpad=1.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    y_ticks(ax, ymax)
    ax.tick_params(axis="x", length=2)
    leg_h = 0
    if legend:
        handles = [plt.Line2D([], [], ls="", marker="o", markersize=DOT / 25.4 * 72 * 1.4,
                              markerfacecolor=col, markeredgecolor="black", markeredgewidth=0.35)
                   for _, _, col in m2.GROUPS]
        names = [full for full, _, _ in m2.GROUPS]            # full names from the plate map
        r = fig.canvas.get_renderer()
        for fs in (7, 6.5, 6, 5.5):
            lg = fig.legend(handles, names, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=1,
                            frameon=False, fontsize=fs, handletextpad=0.3, borderaxespad=0.15,
                            labelspacing=0.25, borderpad=0.1)
            wb = lg.get_window_extent(r)
            if wb.width / fig.dpi * 25.4 <= W - 0.6:
                break
            lg.remove()
        leg_h = lg.get_window_extent(r).height / fig.dpi * 25.4 + 0.3
    need = list(fit_axes(fig, ax, None))
    need[3] = max(need[3], leg_h)
    if margins is None:
        plt.close(fig)
        return tuple(need)
    save(fig, out, name)
    return tuple(need)


PANEL_MM = float(os.environ.get("PANEL_MM", 25))        # single panel = PANEL_MM x PANEL_MM (user: smaller)


def draw_box(fig, ax, Wfig, Hfig, ytitle, xlabels, series, pvals, hline, note=None):
    """Box = IQR, whiskers min-max, BLACK median, the wells as small solid BLACK dots on top, both groups
    side by side (centres 0.44 apart, 0.14 gap). series[day][group] = values; pvals[day] = Sidak p."""
    WIDTH, DODGE, DOT = 0.30, 0.44, 0.35               # box width, box centres, dot diameter (mm)
    top = max((max(v) for day in series for v in day if len(v)), default=1)
    lo = 0
    if ytitle.startswith("SI"):   # SI sits in a narrow band near 1: zoom the axis to the data (user, 2026-10-15)
        bot = min((min(v) for day in series for v in day if len(v)), default=0)
        lo = max(0, bot - 0.25 * (top - bot))
    rng = top - lo
    ymax = top + 0.32 * rng
    ax.set_xlim(-0.55, len(series) - 0.45)
    ax.set_ylim(lo, ymax)
    bb = ax.get_position()
    y_to_mm = bb.height * Hfig / (ymax - lo)
    x_to_mm = bb.width * Wfig / (len(series) - 0.45 + 0.55)
    for d, day in enumerate(series):
        for g, (vals, (_, lab, col)) in enumerate(zip(day, m2.GROUPS)):
            if not len(vals):
                continue
            x = d + (-1 if g == 0 else 1) * DODGE / 2
            v = np.asarray(vals, float)
            q1, med, q3 = np.percentile(v, [25, 50, 75])
            ax.plot([x, x], [v.min(), q1], color="black", lw=0.5, zorder=2)
            ax.plot([x, x], [q3, v.max()], color="black", lw=0.5, zorder=2)
            ax.add_patch(Rectangle((x - WIDTH / 2, q1), WIDTH, max(q3 - q1, 1e-12), facecolor=col,
                                   edgecolor="black", lw=0.5, zorder=3))
            ax.plot([x - WIDTH / 2, x + WIDTH / 2], [med, med], color="black", lw=0.8, zorder=4,
                    solid_capstyle="butt")
            dx = m2.swarm(v, y_to_mm, DOT * 1.15, 0.11 * x_to_mm) / x_to_mm
            ax.scatter(x + dx, v, s=(DOT / 25.4 * 72) ** 2, color="black", linewidths=0, zorder=5,
                       clip_on=False)
        p = pvals[d]
        if p is not None and not math.isnan(p):
            yb = top + 0.10 * rng
            ax.plot([d - DODGE / 2, d + DODGE / 2], [yb, yb], color="black", lw=0.5)
            ax.text(d, yb + 0.01 * rng, m2.stars(p), ha="center", va="bottom", fontsize=6)
    if hline is not None:
        ax.axhline(hline, color="#B3B3B3", lw=0.35, ls=(0, (2, 2)), zorder=1)
    ax.set_xticks(range(len(series)), xlabels)
    ax.set_xlabel("dpt", labelpad=1)
    ax.set_ylabel(ytitle, labelpad=1.5)
    style(ax)
    if ytitle.startswith("SI"):   # ticks on multiples of 0.05 (user, 2026-10-15: 0.88 / 0.96 are not round)
        for step in (0.05, 0.1, 0.2, 0.25, 0.5):
            if math.floor(ymax / step + 1e-9) - math.ceil(lo / step - 1e-9) + 1 <= 4:
                break
        ax.yaxis.set_major_locator(matplotlib.ticker.MultipleLocator(step))
        nd = 2 if step < 0.1 else 1
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:.{nd}f}"))
    ax.tick_params(axis="x", length=2)
    if note:                       # mixed-ANOVA result, one line just above the plot area (inside, it
        ax.text(0.5, 1.03, note, transform=ax.transAxes, ha="center", va="bottom", fontsize=6)  # hit the stars)


def box_panel(out, name, ytitle, xlabels, series, pvals, legend=False, margins=None, hline=1, note=None):
    """One PANEL_MM x PANEL_MM panel, square plot area, no legend (the legend lives on the assembled
    figure). Pass 1 (margins None) returns the margins its text needs; pass 2 draws with shared margins."""
    W = H = PANEL_MM
    fig = plt.figure(figsize=(W * MM, H * MM))
    if margins is not None:
        l, b, r, t = margins
        side = min(W - l - r, H - b - t)
        ax = fig.add_axes([l / W, b / H, side / W, side / H])
    else:
        ax = fig.add_axes([0.3, 0.25, 0.5, 0.5])
    draw_box(fig, ax, W, H, ytitle, xlabels, series, pvals, hline, note)
    need = fit_axes(fig, ax, None)
    if margins is None:
        plt.close(fig)
        return need
    save(fig, out, name)
    return need


GRID_GAP_X = float(os.environ.get("GRID_GAP_X", 2.5))   # extra mm between columns (user: too tight side by side)


def box_grid(out, name, panels, xlabels, margins, hline, ncols=4):
    """The panels assembled as one figure (ncols x rows, each cell = PANEL_MM square, same geometry as the
    single files) with ONE one-line legend centred above the whole set (user, 2026-10-14).
    panels = [(ytitle, series, pvals), ...]."""
    P = PANEL_MM
    nrows = math.ceil(len(panels) / ncols)
    from matplotlib.patches import Patch
    handles = [Patch(facecolor=col, edgecolor="black", lw=0.5) for _, _, col in m2.GROUPS]
    raw_names = [short for _, short, _ in m2.GROUPS]
    names = [m2.plain(n) for n in raw_names]
    # measure the legend band first
    probe = plt.figure(figsize=(ncols * P * MM, 10 * MM))
    lg = probe.legend(handles, names, ncol=len(names), frameon=False, fontsize=7, handlelength=1.2,
                      handleheight=0.9, handletextpad=0.4, columnspacing=1.2)
    band = lg.get_window_extent(probe.canvas.get_renderer()).height / probe.dpi * 25.4 + 0.6
    plt.close(probe)
    W, H = ncols * P + (ncols - 1) * GRID_GAP_X, nrows * P + band
    fig = plt.figure(figsize=(W * MM, H * MM))
    l, b, r, t = margins
    side = min(P - l - r, P - b - t)
    for k, item in enumerate(panels):
        if item is None:                    # an empty cell keeps a group together on its own row
            continue
        ytitle, series, pvals = item[:3]
        note = item[3] if len(item) > 3 else None
        c, rw = k % ncols, k // ncols
        x0 = c * (P + GRID_GAP_X) + l
        y0 = H - band - (rw + 1) * P + b
        ax = fig.add_axes([x0 / W, y0 / H, side / W, side / H])
        draw_box(fig, ax, W, H, ytitle, xlabels, series, pvals, hline, note)
    lg = fig.legend(handles, names, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=len(names),
                    frameon=False, fontsize=7, handlelength=1.2, handleheight=0.9, handletextpad=0.4,
                    columnspacing=1.2, borderaxespad=0.2)
    m2.rich_legend(fig, lg, raw_names)
    save(fig, out, f"{name}_{W:g}x{H:.1f}mm")


def ae_timecourse(out, name, xlabels, ae_by_day, idx):
    """ae_by_day[d][i] = day-mean active electrodes of well i."""
    fig = plt.figure(figsize=(30 * MM, 30 * MM))
    ax = fig.add_axes([0.3, 0.25, 0.65, 0.6])
    xs = np.arange(len(ae_by_day))
    line_col = {m2.GROUPS[0][0]: "#9E9E9E", m2.GROUPS[1][0]: m2.GROUPS[1][2]}
    for gname, lab, col in m2.GROUPS:
        for i in idx[gname]:
            ax.plot(xs + (-0.06 if gname == m2.GROUPS[0][0] else 0.06), [ae_by_day[d][i] for d in xs],
                    color=line_col[gname], lw=0.3, alpha=0.6, zorder=2)
    for k, (gname, lab, col) in enumerate(m2.GROUPS):
        vals = np.array([[ae_by_day[d][i] for i in idx[gname]] for d in xs])
        m, se = vals.mean(1), stats.sem(vals, axis=1)
        off = -0.06 if k == 0 else 0.06
        ax.errorbar(xs + off, m, yerr=se, color="black" if k == 0 else col, lw=0.6, capsize=1.2,
                    capthick=0.5, zorder=4)
        ax.scatter(xs + off, m, s=(1.1 / 25.4 * 72) ** 2, facecolor=col, edgecolor="black",
                   linewidths=0.35, zorder=5, label=m2.plain(lab))
    ax.axhline(AE_MIN, color="#B3B3B3", lw=0.35, ls=(0, (2, 2)), zorder=1)
    ax.set_ylim(0, 16.8)
    ax.set_yticks([0, 8, 16])
    ax.set_xlim(-0.4, len(xs) - 0.6)
    ax.set_xticks(xs, xlabels)
    ax.set_xlabel("dpt", labelpad=1)
    ax.set_ylabel("Active electrodes", labelpad=1.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.legend(loc="lower left", frameon=False, fontsize=5.5, handletextpad=0.2, borderaxespad=0.2,
              labelspacing=0.3)
    m = fit_axes(fig, ax)
    fit_axes(fig, ax, m)
    m2.rich_legend(fig, ax.get_legend(), [lab for _, lab, _ in m2.GROUPS])
    save(fig, out, name)


def main(paths):
    days = sorted(m2.combine(paths), key=lambda t: div_of(t[0]))
    names = " ".join(os.path.basename(p) for p in paths)
    td = os.environ.get("TD_DIV") or (re.search(r"DIV(\d+)TD", names) or [None, None])[1]
    assert td, "set TD_DIV (transduction DIV)"
    td = int(td)
    divs = [div_of(d[0]) for d in days]
    xlabels = [str(v - td) for v in divs]
    wells, group = days[0][2], days[0][3]
    for d in days[1:]:
        assert d[2] == wells and list(d[3]) == list(group), f"{d[0]}: wells/groups differ from {days[0][0]}"
    idx_all = {g[0]: [i for i, gg in enumerate(group) if gg == g[0]] for g in m2.GROUPS}
    base = days[0][4]
    post = list(range(1, len(days)))
    print(f"baseline {days[0][0]} (DIV{divs[0]}, {xlabels[0]} dpt); post: "
          + ", ".join(f"DIV{divs[k]} ({xlabels[k]} dpt)" for k in post))

    # AE minimum over every recording of a day, then of the baseline / of all days
    ae_min_day = [np.array([r[3][AE_ROW] for r in d[5]], float).min(0) for d in days]
    keep = {
        "allwells": {g: list(v) for g, v in idx_all.items()},
        "baseline": qc_keep(idx_all, (lambda i: min(a[i] for a in ae_min_day) >= AE_MIN)
                            if AE_PRIMARY == "alldays" else (lambda i: ae_min_day[0][i] >= AE_MIN), base),
        "alldays": qc_keep(idx_all, lambda i: min(a[i] for a in ae_min_day) >= AE_MIN, base),
    }

    # AE time course + per-day pass table, all wells
    out = os.path.join(BASE_OUT, "AE_timecourse"); ensure(out)
    ae_mean = [d[4][AE_ROW] for d in days]
    ae_timecourse(out, f"AE_timecourse_allwells_line{AE_TAG}_30x30mm", xlabels, ae_mean, idx_all)
    with open(os.path.join(out, "stats", f"AE_pass_by_day_{AE_TAG}.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["day", "dpt", "group", "wells", f"pass AE>={AE_MIN:g} in every recording", "fail",
                    "failing wells (lowest AE)", "fisher_p (pass vs fail, Cre vs mCherry)"])
        for k, d in enumerate(days):
            cnt = {}
            for gname, lab, _ in m2.GROUPS:
                ii = idx_all[gname]
                fail = [i for i in ii if ae_min_day[k][i] < AE_MIN]
                cnt[gname] = (len(ii) - len(fail), len(fail), fail)
            p = stats.fisher_exact([[cnt[g][0], cnt[g][1]] for g, _, _ in m2.GROUPS])[1]
            for gname, lab, _ in m2.GROUPS:
                ok, nf, fail = cnt[gname]
                w.writerow([d[0], xlabels[k], lab, ok + nf, ok, nf,
                            "; ".join(f"{wells[i]} ({ae_min_day[k][i]:g})" for i in fail), f"{p:.3g}"])
            print(f"  AE pass DIV{divs[k]}: " + ", ".join(f"{lab} {cnt[g][0]}/{cnt[g][0] + cnt[g][1]}"
                                                          for g, lab, _ in m2.GROUPS) + f"  Fisher p {p:.3g}")

    # four versions the user asked for: {raw, b.n.} x {all wells, AE cut}; the AE cut is the baseline rule.
    # "alldays" (AE >= 12 in every recording of every day) is written too, as a check.
    for mode in ("raw", "bn"):
        for filt, label in (("allwells", "allwells"), ("baseline", AE_TAG), ("alldays", f"{AE_TAG}-alldays")):
            run_version(mode, label, keep[filt], filt, days, divs, xlabels, wells, group, idx_all, base, post)


def adjusted_set(out, tag0, lmm, days, xlabels, tested, idx, base, wells):
    """The baseline-adjusted mixed model drawn as data, next to the b.n. set (user, 2026-10-15: "compare it
    always, as a graph, not only as stars"). b.n. divides by the baseline (slope fixed at 1); the model
    estimates the slope b from the data. Adjusted value of a well on day d =
        y_d / (GM * (y_baseline / GM) ** b),   GM = geometric mean baseline of the wells in the model,
    i.e. the value expected had the well started at the average baseline - so 1 = the average 4-dpt level,
    and a well's own start is taken out only as far as starts actually carry over. These are the values the
    model compares; brackets = the model's per-day Cre contrast (Kenward-Roger), Sidak over the tested days.
    Post-baseline days only (on the baseline day every well sits at the average by construction)."""
    items, rows = [], []
    for m, tag, yt in m2.PANELS:
        r = lmm.get(m)
        if not r:
            items.append(None)
            continue
        use = [i for g in idx for i in idx[g] if base[m][i] > 0 and not math.isnan(base[m][i])]
        gm = math.exp(np.mean([math.log(base[m][i]) for i in use]))
        series, pv = [], []
        for k in tested:
            day = []
            for g, _, _ in m2.GROUPS:
                vals = []
                for i in idx[g]:
                    y, b0 = days[k][4][m][i], base[m][i]
                    if y > 0 and b0 > 0 and not (math.isnan(y) or math.isnan(b0)):
                        a = y / (gm * (b0 / gm) ** r["slope"])
                        vals.append(a)
                        rows.append([tag, xlabels[k], wells[i], g, f"{a:.6g}"])
                day.append(vals)
            series.append(day)
            pv.append(sidak(r["per_day"][xlabels[k]][3], len(tested)))
        # y title = the parameter only, no "(adj.)" (user, 2026-10-15: adj version is the main figure)
        items.append((re.sub(r"\s*\([^)]*\)\s*$", "", yt), series, pv))
    xl = [xlabels[k] for k in tested]
    drawn = [it for it in items if it]
    need = [box_panel(out, None, yt, xl, s, p) for yt, s, p in drawn]
    margins = tuple(max(n[j] for n in need) for j in range(4))
    for (m, tag, _), it in zip(m2.PANELS, items):
        if it:
            box_panel(out, f"{tag0}_{tag}_adjusted_box_{PANEL_MM:g}x{PANEL_MM:g}mm", it[0], xl, it[1], it[2],
                      margins=margins)
    box_grid(out, f"{tag0}_ALL_adjusted_box", items, xl, margins, 1)
    # main figure: WMFR / NBF / SI only (user, 2026-10-15)
    main = [it for (m, tag, _), it in zip(m2.PANELS, items) if tag in ("WMFR", "NetworkBurstFrequency", "SynchronyIndex")]
    order = {"WMFR": 0, "NBF": 1, "SI": 2}
    main.sort(key=lambda it: order.get(it[0], 9))
    box_grid(out, f"{tag0}_MAIN_WMFR-NBF-SI_adjusted_box", main, xl, margins, 1, ncols=3)
    with open(os.path.join(out, "stats", f"{tag0}_adjusted_values.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "dpt", "well", "group", "adjusted (1 = average baseline)"])
        w.writerows(rows)


def run_version(mode, label, idx, filt, days, divs, xlabels, wells, group, idx_all, base, post):
    out = os.path.join(BASE_OUT, f"{mode}_{label}"); ensure(out)
    tag0 = f"{mode.upper()}_{label}"
    dropped = [wells[i] for g in idx_all for i in idx_all[g] if i not in idx[g]]
    print(f"\n== {tag0}: " + ", ".join(f"{lab} {len(idx[g])}" for g, lab, _ in m2.GROUPS)
          + (f"; dropped {', '.join(dropped)}" if dropped else ""))
    vals = []                          # vals[k][metric] = list over wells (raw day means or b.n.)
    for k, d in enumerate(days):
        blk = {}
        for m, v in d[4].items():
            if m.startswith("_") or not all(isinstance(x, float) for x in v) or m not in base:
                continue
            if mode == "bn":
                blk[m] = [x / b if (b and not math.isnan(b) and not math.isnan(x)) else math.nan
                          for x, b in zip(v, base[m])]
            else:
                blk[m] = list(v)
        vals.append(blk)
    # raw: every day is a test (the baseline has variance); b.n.: only post-baseline days (baseline = 1)
    tested = list(range(len(days))) if mode == "raw" else post
    title = (lambda yt: yt) if mode == "raw" else bn_title
    hline = None if mode == "raw" else 1

    def grp(k, m, g):
        return [vals[k][m][i] for i in idx[g] if not math.isnan(vals[k][m][i])]

    rows = []
    for m in vals[0]:
        for k in tested:
            r = m2.test(grp(k, m, m2.GROUPS[0][0]), grp(k, m, m2.GROUPS[1][0]))
            r.update(metric=m, day=days[k][0], dpt=xlabels[k],
                     welch_sidak=sidak(r["welch_p"], len(tested)),
                     mw_sidak=sidak(r["mannwhitney_p"], len(tested)))
            rows.append(r)
    anova = {}
    if len(tested) >= 2:
        try:
            import pandas as pd
            import pingouin as pg
            for m in vals[0]:
                recs_ = [(wells[i], lab, xlabels[k], vals[k][m][i]) for k in tested
                         for g, lab, _ in m2.GROUPS for i in idx[g] if not math.isnan(vals[k][m][i])]
                df = pd.DataFrame(recs_, columns=["well", "group", "dpt", "y"])
                df = df.groupby("well").filter(lambda x: len(x) == len(tested))
                try:                           # a metric with no within-well variance makes pingouin fail
                    t = pg.mixed_anova(df, dv="y", within="dpt", between="group", subject="well")
                except Exception:
                    continue
                pcol = next((c for c in t.columns if c.replace("_", "-").lower() == "p-unc"), None)
                if pcol is not None:
                    anova[m] = dict(zip(t["Source"], t[pcol]))
        except ImportError:
            print("  (pingouin not installed - mixed ANOVA skipped)")
    # b.n. figure stars = baseline-adjusted mixed model on log values (user, 2026-10-14; see lmm_core.py)
    lmm = {}
    if mode == "bn":
        import lmm_core
        lmm = lmm_core.fit_many({m: [(wells[i], int(g != m2.GROUPS[0][0]), xlabels[k], days[k][4][m][i], base[m][i])
                                     for k in tested for g, _, _ in m2.GROUPS for i in idx[g]
                                     if not (math.isnan(days[k][4][m][i]) or math.isnan(base[m][i]))]
                                 for m in vals[0]})
        with open(os.path.join(out, "stats", f"{tag0}_lmm.csv"), "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["metric", "fold_overall", "ci_lo", "ci_hi", "p_group", "p_group_x_dpt", "baseline_slope"]
                       + [f"{c}_{xlabels[k]}dpt" for k in tested for c in ("fold", "lo", "hi", "p", "p_sidak")])
            for m, r in lmm.items():
                if r:
                    w.writerow([m, r["fold"], r["lo"], r["hi"], r["p_group"], r["p_int"], r["slope"]]
                               + [x for k in tested for x in (*r["per_day"][xlabels[k]],
                                                              sidak(r["per_day"][xlabels[k]][3], len(tested)))])
    cols = ["metric", "dpt", "day", "n_ctrl", "n_cre", "mean_ctrl", "sem_ctrl", "mean_cre", "sem_cre",
            "ratio_cre_ctrl", "welch_p", "welch_sidak", "mannwhitney_p", "mw_sidak", "shapiro_ctrl", "shapiro_cre"]
    with open(os.path.join(out, "stats", f"{tag0}_stats.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols + ["anova_group_p", "anova_dpt_p", "anova_interaction_p"])
        w.writeheader()
        for r in rows:
            a = anova.get(r["metric"], {})
            w.writerow({**{c: r[c] for c in cols}, "anova_group_p": a.get("group", ""),
                        "anova_dpt_p": a.get("dpt", ""), "anova_interaction_p": a.get("Interaction", "")})
    with open(os.path.join(out, "stats", f"{tag0}_well_values.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        kept = [i for g in idx for i in idx[g]]
        w.writerow(["metric", "dpt"] + [f"{wells[i]} ({group[i]})" for i in kept])
        for m in vals[0]:
            for k in range(len(days)):
                w.writerow([m, xlabels[k]] + ["" if math.isnan(vals[k][m][i]) else f"{vals[k][m][i]:.6g}"
                                              for i in kept])
    with open(os.path.join(out, "stats", f"{tag0}_wells.txt"), "w", encoding="utf-8") as fh:
        rule = {"allwells": "no filter",
                "baseline": (f"AE >= {AE_MIN:g} in every recording of every day (AE_PRIMARY=alldays)"
                             if AE_PRIMARY == "alldays" else f"AE >= {AE_MIN:g} in every baseline recording ({days[0][0]})"),
                "alldays": f"AE >= {AE_MIN:g} in every recording of every day"}[filt]
        if filt != "allwells":
            rule += f"; baseline log10 MFR not > {LOW_SD:g} SD below the median of the AE wells"
        fh.write(("raw day means" if mode == "raw" else f"b.n. = day mean / {days[0][0]} mean") + "; " + rule + "\n")
        for g, lab, _ in m2.GROUPS:
            fh.write(f"{lab} ({len(idx[g])}): {', '.join(wells[i] for i in idx[g])}\n")
        fh.write(f"dropped ({len(dropped)}): {', '.join(dropped)}\n")

    # box panels by dpt (two passes -> one common geometry)
    def series_of(m):
        return [[grp(k, m, g) for g, _, _ in m2.GROUPS] for k in range(len(days))]

    def p_of(m):
        # per day: Welch t on the plotted values (b.n. or raw), Sidak over the tested days
        # (user, 2026-10-15: compare the b.n. values within each day; the mixed model stays a table only)
        return [next((r["welch_sidak"] for r in rows if r["metric"] == m and r["dpt"] == xlabels[k]), None)
                for k in range(len(days))]
    def note_of(m):
        """b.n.: Group (Cre effect over the post days) and Int. (group x dpt, LRT) from the mixed model;
        raw: mixed ANOVA. Only when >= 2 days are tested."""
        if len(tested) < 2:
            return None
        if mode == "bn":               # one statistic per panel (user, 2026-10-15): per-day brackets only;
            return None                # Group / Int. stay in <tag>_lmm.csv for the legend or text
        a = anova.get(m)
        if not a:
            return None
        return (f"Group {m2.stars(a.get('group', math.nan))} \u00b7 "
                f"Int. {m2.stars(a.get('Interaction', math.nan))}")      # Int. = group x dpt
    need = [box_panel(out, None, title(yt), xlabels, series_of(m), p_of(m), hline=hline, note=note_of(m))
            for m, tag, yt in m2.PANELS]
    margins = tuple(max(n[j] for n in need) for j in range(4))
    for m, tag, yt in m2.PANELS:
        box_panel(out, f"{tag0}_{tag}_box_{PANEL_MM:g}x{PANEL_MM:g}mm", title(yt), xlabels, series_of(m),
                  p_of(m), margins=margins, hline=hline, note=note_of(m))
    box_grid(out, f"{tag0}_ALL_box", [(title(yt), series_of(m), p_of(m), note_of(m))
                                      for m, tag, yt in m2.PANELS],
             xlabels, margins, hline)
    if mode == "bn" and lmm:
        adjusted_set(out, tag0, lmm, days, xlabels, tested, idx, base, wells)
    # dot panels per tested day
    m2.OUT = out
    for k in tested:
        rec = f"{tag0}_DIV{divs[k]}"
        rowsk = {r["metric"]: dict(r, welch_p=r["welch_sidak"]) for r in rows if r["dpt"] == xlabels[k]}

        def ab(m):
            return grp(k, m, m2.GROUPS[0][0]), grp(k, m, m2.GROUPS[1][0])
        need = [m2.panel(rec, tag, title(yt), *ab(m), rowsk[m], hline=hline) for m, tag, yt in m2.PANELS]
        mg = tuple(max(n[j] for n in need) for j in range(4))
        for m, tag, yt in m2.PANELS:
            m2.panel(rec, tag, title(yt), *ab(m), rowsk[m], mg, hline=hline)
    for r in rows:
        if any(r["metric"] == p[0] for p in m2.PANELS):
            tag = next(p[1] for p in m2.PANELS if p[0] == r["metric"])
            print(f"  {tag:22s} {r['dpt']} dpt  {m2.GROUPS[0][1]} {r['mean_ctrl']:.3g}+-{r['sem_ctrl']:.2g} "
                  f"(n {r['n_ctrl']})  {m2.GROUPS[1][1]} {r['mean_cre']:.3g}+-{r['sem_cre']:.2g} (n {r['n_cre']})"
                  f"  Welch {r['welch_p']:.3g} Sidak {r['welch_sidak']:.3g} {m2.stars(r['welch_sidak'])}"
                  f"  MW {r['mannwhitney_p']:.3g}")

if __name__ == "__main__":
    main(sys.argv[1:])
