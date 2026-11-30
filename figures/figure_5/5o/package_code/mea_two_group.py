"""MEA (Axion AxIS statistics CSV) - two-group comparison, Cre vs mCherry, well level.

Reads the "Well Averages" block of an AxIS Statistics Compiler CSV (one recording), assigns every
well to its group from the "Treatment/ID" row, and
  * tests EVERY well-level metric in the file: Welch t (the drawn test), Mann-Whitney, Shapiro per
    group -> stats/<recording>_well_stats.csv
  * writes the per-well values -> stats/<recording>_well_values.csv
  * draws the key metrics as two-group dot panels (one dot per well, green mean line, black SEM
    bar, Welch stars) -> png/svg/pdf/<recording>_<metric>_<W>x<H>mm.*

Design (user, 2026-10-14): ONE plate, the same wells followed over time. Recordings (000)-(003) of
one day are four repeated measurements of the same wells = technical replicates. So all csv files
given for the same day (name before the first "(", e.g. 261012_DIV13) are AVERAGED PER WELL first
(mean over the recordings that have a value), and the test runs on those well means: n = wells.

n is wells (all wells of one plate). Burst and network-burst FREQUENCY are set to 0 in a recording with
no (network) bursts (AxIS leaves them blank). A well with no value for an undefined metric (no bursts,
so no burst duration) is left out of that metric only; n per metric is in the stats table.
Metrics are separate readouts, so no correction across them.

usage: python mea_two_group.py <AxIS csv> [<AxIS csv> ...]      (output folder = parent of code/)
       e.g. all four of one day: source/261012_DIV13(00*)(000).csv
env:   PANEL_W (20), PANEL_H (30) mm
       AE_RULE      all (default): the well must pass in EVERY recording of the day (user's rule);
                    mean: the day mean of AE must pass
       PLATEMAP     path to the AxIS .platemap; its 24 group names (A1..D6 order) must match the groups used
       AE_MIN_FRAC  e.g. 0.75: keep only wells whose active-electrode count (day mean over the technical
                    replicates) is >= that fraction of ELECTRODES (16) -> 12; output names get _AE75.
                    Without it every well is used (the "all wells" version).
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

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.dirname(HERE)
MM = 1 / 25.4
PANEL_W = float(os.environ.get("PANEL_W", 20))
PANEL_H = float(os.environ.get("PANEL_H", 30))
ELECTRODES = int(os.environ.get("ELECTRODES", 16))
AE_MIN_FRAC = float(os.environ["AE_MIN_FRAC"]) if os.environ.get("AE_MIN_FRAC") else None

# group name in the file -> (label on the axis, fill colour); control first
# TENT4 Zcchc14 knockdown experiment (copied from the RG7834 package, 2026-10-15): plate 133-1848, CytoView
# MEA 48, row E = "Z14 Ctrl" (shRNA-ctrl), row F = "Z14 KD" (shZcchc14); other rows ignored. *...* = italic
# (gene symbol only, user rule) - drawn as a separate italic text, never mathtext.
GROUPS = [("Z14 Ctrl", "shRNA-ctrl", "#E0E0E0"),
          ("Z14 KD", "sh*Zcchc14*", "#1F8A70")]


def plain(label):
    return label.replace("*", "")


def rich_legend(fig, legend, raw_labels):
    """Legend labels with *italic* parts: the legend is laid out with the plain text, which is then made
    transparent and redrawn piece by piece (roman, italic) at the same baseline."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for t, raw in zip(legend.get_texts(), raw_labels):
        if "*" not in raw:
            continue
        x, y = t.get_transform().transform(t.get_position())
        t.set_alpha(0)
        for i, piece in enumerate(raw.split("*")):
            if not piece:
                continue
            fx, fy = fig.transFigure.inverted().transform((x, y))
            u = fig.text(fx, fy, piece, fontsize=t.get_fontsize(), ha="left", va=t.get_va(),
                         style="italic" if i % 2 else "normal", color="black")
            x += u.get_window_extent(r).width

# key metrics drawn as panels: (row name in the csv, file tag, y title)
PANELS = [   # one-line abbreviated titles - spell out in the legend. Order = 4 x 2 grid (user, 2026-10-14):
             # row 1 = how much / how often, row 2 = burst structure and timing. AE was dropped from the set
             # (it is the well filter, shown in its own AE-wells figure) and the within-burst ISI added.
    ("Mean Firing Rate (Hz)", "MFR", "MFR (Hz)"),
    ("Weighted Mean Firing Rate (Hz)", "WMFR", "WMFR (Hz)"),
    ("Burst Frequency - Avg (Hz)", "BurstFrequency", "BF (Hz)"),
    ("Network Burst Frequency (Hz)", "NetworkBurstFrequency", "NBF (Hz)"),
    ("Burst Duration - Avg (s)", "BurstDuration", "BD (s)"),
    ("Mean ISI within Burst - Avg", "BurstISI", "Burst ISI (s)"),
    ("Network Burst Duration - Avg (sec)", "NetworkBurstDuration", "NBD (s)"),
    ("Synchrony Index", "SynchronyIndex", "SI"),
]

ZERO_IF_NONE = {"Burst Frequency - Avg (Hz)": "Number of Bursts",
                "Network Burst Frequency (Hz)": "Number of Network Bursts"}

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "svg.fonttype": "none",
                     "pdf.fonttype": 42, "text.color": "black", "axes.labelcolor": "black",
                     "xtick.color": "black", "ytick.color": "black", "axes.linewidth": 0.5,
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "xtick.major.size": 2.0, "ytick.major.size": 2.0})


def read_axis_csv(path):
    rows = list(csv.reader(open(path, encoding="utf-8-sig", errors="replace")))
    start = next(k for k, r in enumerate(rows) if r and r[0] == "Well Averages")
    wells = [w for w in rows[start][1:] if w]
    block = {}
    for r in rows[start + 1:]:
        if not r or not r[0]:
            break
        vals = []
        for v in r[1:1 + len(wells)]:
            try:
                vals.append(float(v))
            except ValueError:
                vals.append(v.strip() if v.strip() else math.nan)
        block[r[0]] = vals
    group = block.pop("Treatment/ID")
    # AxIS leaves a FREQUENCY blank when there was no burst at all; no bursts is 0 Hz, not missing
    # (else a well that burst once in one of four recordings averages to that one recording's rate).
    # Durations etc. stay blank - they are undefined without bursts.
    for freq, count in ZERO_IF_NONE.items():
        if freq in block and count in block:
            block[freq] = [0.0 if (isinstance(f, float) and math.isnan(f) and c == 0) else f
                           for f, c in zip(block[freq], block[count])]
    rec = os.path.splitext(os.path.basename(path))[0]          # e.g. 261012_DIV13(000)(000)
    return rec, wells, group, block


def stars(p):
    if p is None or p != p:            # no test (e.g. no variance: every well has all 16 electrodes active)
        return "n/a"
    return ("ns" if p >= 0.05 else "*" if p >= 0.01 else "**" if p >= 1e-3
            else "***" if p >= 1e-4 else "****")


def swarm(values, y_to_mm, dot_mm, max_half):
    """x offsets (mm) for a simple beeswarm: each dot goes to the free spot nearest the centre."""
    placed, xs = [], np.zeros(len(values))
    order = np.argsort(values)
    for i in order:
        y = values[i] * y_to_mm
        for step in range(0, 200):
            for sgn in ((0,) if step == 0 else (1, -1)):
                x = sgn * step * dot_mm * 0.25
                if all((x - px) ** 2 + (y - py) ** 2 >= dot_mm ** 2 for px, py in placed):
                    break
            else:
                continue
            break
        x = max(-max_half, min(max_half, x))
        placed.append((x, y)); xs[i] = x
    return xs


def test(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    out = {"n_ctrl": len(a), "n_cre": len(b),
           "mean_ctrl": a.mean() if len(a) else math.nan, "sem_ctrl": stats.sem(a) if len(a) > 1 else math.nan,
           "mean_cre": b.mean() if len(b) else math.nan, "sem_cre": stats.sem(b) if len(b) > 1 else math.nan}
    out["ratio_cre_ctrl"] = out["mean_cre"] / out["mean_ctrl"] if out["mean_ctrl"] else math.nan
    if len(a) > 1 and len(b) > 1 and (a.std() > 0 or b.std() > 0):
        out["welch_p"] = stats.ttest_ind(b, a, equal_var=False).pvalue
        out["mannwhitney_p"] = stats.mannwhitneyu(b, a, alternative="two-sided").pvalue
    else:
        out["welch_p"] = out["mannwhitney_p"] = math.nan
    out["shapiro_ctrl"] = stats.shapiro(a).pvalue if len(a) >= 3 and a.std() > 0 else math.nan
    out["shapiro_cre"] = stats.shapiro(b).pvalue if len(b) >= 3 and b.std() > 0 else math.nan
    return out


def panel(rec, tag, ytitle, a, b, res, margins=None, hline=None):
    fig = plt.figure(figsize=(PANEL_W * MM, PANEL_H * MM))
    ax = fig.add_axes([0.42, 0.24, 0.52, 0.62])           # refined below from the text sizes
    data = [a, b]
    top = max(max(a, default=0), max(b, default=0))
    ymax = top * 1.28 if top > 0 else 1
    ax.set_ylim(0, ymax)
    ax.set_xlim(-0.6, 1.6)
    fig.canvas.draw()
    bb = ax.get_window_extent()
    y_to_mm = (bb.height / fig.dpi * 25.4) / ymax
    x_to_mm = (bb.width / fig.dpi * 25.4) / 2.2
    DOT = 0.85                                             # dot diameter, mm
    for k, (vals, (_, lab, col)) in enumerate(zip(data, GROUPS)):
        vals = np.asarray(vals, float)
        if len(vals):
            dx = swarm(vals, y_to_mm, DOT, 0.32 * x_to_mm) / x_to_mm
            ax.scatter(k + dx, vals, s=(DOT / 25.4 * 72) ** 2, facecolor=col, edgecolor="black",
                       linewidths=0.35, zorder=3, clip_on=False)
            m, se = vals.mean(), (stats.sem(vals) if len(vals) > 1 else 0)
            ax.plot([k - 0.28, k + 0.28], [m, m], color="#00FF00", lw=1.0, zorder=4,
                    solid_capstyle="butt")
            ax.errorbar(k, m, yerr=se, color="black", lw=0.5, capsize=1.5, capthick=0.5, zorder=5)
    if hline is not None:                                   # e.g. 1 for baseline-normalised values
        ax.axhline(hline, color="#B3B3B3", lw=0.35, ls=(0, (2, 2)), zorder=1)
    p = res["welch_p"]
    if not math.isnan(p):
        yb = top * 1.10
        ax.plot([0, 0, 1, 1], [yb - top * 0.025, yb, yb, yb - top * 0.025], color="black", lw=0.5)
        s = stars(p)
        ax.text(0.5, yb + top * 0.01, s, ha="center", va="bottom",
                fontsize=6, family="Arial" if s == "ns" else "Arial")
    ax.set_xticks([0, 1], [plain(g[1]) for g in GROUPS], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_ylabel(ytitle, labelpad=1.5)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(3, min_n_ticks=3))
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    # fit the axes inside the panel: measure the text and leave 0.4 mm. All panels of a run share
    # the largest margins (two passes in main), so the plot areas line up in a row.
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    tight = ax.get_tightbbox(r)
    fw, fh = fig.get_size_inches() * fig.dpi
    pos = ax.get_position()
    pad = 0.4 / 25.4 * fig.dpi
    need = ((pos.x0 * fw - tight.x0) + pad, (pos.y0 * fh - tight.y0) + pad,
            max(tight.x1 - pos.x1 * fw, 0) + pad, max(tight.y1 - pos.y1 * fh, 0) + pad)
    need = tuple(v / fig.dpi * 25.4 for v in need)              # mm: left, bottom, right, top
    if margins is None:
        plt.close(fig)
        return need
    l, bm, rm, t = (v / 25.4 * fig.dpi for v in margins)
    ax.set_position([l / fw, bm / fh, 1 - (l + rm) / fw, 1 - (bm + t) / fh])
    name = f"{rec}_{tag}_{PANEL_W:g}x{PANEL_H:g}mm"
    for ext, kw in (("png", {"dpi": 600}), ("svg", {}), ("pdf", {})):
        fig.savefig(os.path.join(OUT, ext, f"{name}.{ext}"), facecolor="white", **kw)
    plt.close(fig)
    return os.path.join(OUT, "png", f"{name}.png")


def combine(paths):
    """Group the files by day and average each well over that day's recordings."""
    days = {}
    for path in paths:
        rec, wells, group, block = read_axis_csv(path)
        day = rec.split("(")[0]
        days.setdefault(day, []).append((rec, wells, group, block))
    for day, recs in days.items():
        # a recording processed without the plate map has an empty Treatment row (seen for DIV13 (002),
        # (003) in the 2026-10-14 batch); same plate, same wells -> take the groups from a recording of
        # the same day that has them. Recordings that DO carry groups must all agree.
        has_groups = lambda g: any(isinstance(x, str) and x for x in g)   # empty cells read as NaN
        labelled = [r for r in recs if has_groups(r[2])]
        pm = os.environ.get("PLATEMAP")
        pm_names = None
        # local copy of the plate map's groups, for when the NAS is offline
        cache = os.path.join(os.path.dirname(HERE), "source", "platemap_groups.txt")
        if pm and os.path.exists(pm):
            raw = open(pm, "rb").read().decode("latin-1")
            pm_names = re.findall("|".join(sorted((re.escape(n) for n, _, _ in GROUPS), key=len, reverse=True)), raw)
        elif os.path.exists(cache):
            pm_names = [ln.rstrip("\n").split("\t")[1] for ln in open(cache, encoding="utf-8")
                        if ln.strip() and not ln.startswith("#")]
            pm = cache
            print(f"  plate map not reachable - using the local copy {os.path.basename(cache)}")
        if labelled:
            wells, group = labelled[0][1], labelled[0][2]
            src = labelled[0][0]
        else:
            # no recording of this day carries the plate map (DIV11, 2026-10-14 batch): use the .platemap
            assert pm_names, f"{day}: no recording carries the plate map and PLATEMAP is not set"
            wells = recs[0][1]
            assert len(pm_names) == len(wells), f"plate map has {len(pm_names)} wells, file {len(wells)}"
            group = pm_names
            src = os.path.basename(pm)
            labelled = [(src, wells, group, None)]
        for i, (rec, w, g, b) in enumerate(recs):
            assert w == wells, f"{rec}: well list differs from {labelled[0][0]}"
            if not has_groups(g):
                print(f"  NOTE {rec}: no plate map in the file - groups taken from {src}")
                recs[i] = (rec, w, group, b)
            else:
                assert g == group, f"{rec}: groups differ from {labelled[0][0]}"
        if pm_names is not None:
            assert pm_names == list(group), f"plate map order {pm_names} != groups {group}"
            print(f"  groups match the plate map {os.path.basename(pm)} (24 wells, A1..D6)")
        block = {}
        for m in recs[0][3]:
            cols = [r[3].get(m) for r in recs]
            if any(c is None for c in cols):
                continue
            if not all(isinstance(v, float) for c in cols for v in c):
                block[m] = cols[0]
                continue
            arr = np.array(cols, float)                       # recordings x wells
            with np.errstate(invalid="ignore"), __import__("warnings").catch_warnings():
                __import__("warnings").simplefilter("ignore", RuntimeWarning)   # all-NaN wells
                block[m] = list(np.where(np.isnan(arr).all(0), np.nan, np.nanmean(arr, 0)))
        ae_rows = np.array([r[3]["Number of Active Electrodes"] for r in recs], float)
        block["_AE_min_over_recordings"] = list(ae_rows.min(0))
        yield day, [r[0] for r in recs], wells, group, block, recs


def main(paths):
    for day, recnames, wells, group, block, recs in combine(paths):
        rec = re.sub(r"[^\w.-]+", "_", day)
        if len(recnames) == 1:
            rec = re.sub(r"[^\w.-]+", "_", recnames[0]).strip("_")
        print(f"{day}: {len(recnames)} recording(s) averaged per well: {', '.join(recnames)}")
        idx = {g[0]: [i for i, gg in enumerate(group) if gg == g[0]] for g in GROUPS}
        assert all(idx.values()), f"groups not found: {sorted(set(group))}"
        if AE_MIN_FRAC is not None:
            ae_min = AE_MIN_FRAC * ELECTRODES
            rule = os.environ.get("AE_RULE", "all")
            ae = block["_AE_min_over_recordings"] if rule == "all" else block["Number of Active Electrodes"]
            dropped = [wells[i] for g in idx for i in idx[g] if not ae[i] >= ae_min]
            idx = {g: [i for i in idx[g] if ae[i] >= ae_min] for g in idx}
            rec = f"{rec}_AE{round(AE_MIN_FRAC * 100)}"
            print(f"  well filter ({'every recording' if rule == 'all' else 'day mean'}): active electrodes >= {ae_min:g} of {ELECTRODES} "
                  f"({AE_MIN_FRAC:.0%}); dropped {len(dropped)}: {', '.join(dropped)}")
            with open(os.path.join(OUT, "stats", f"{rec}_well_filter.txt"), "w", encoding="utf-8") as fh:
                fh.write(f"Active electrodes >= {ae_min:g} of {ELECTRODES} ({AE_MIN_FRAC:.0%}), "
                         + ("in EVERY one of " if rule == "all" else "day mean over ")
                         + f"{len(recnames)} recording(s): {', '.join(recnames)}\n")
                for g, lab, _ in GROUPS:
                    fh.write(f"{lab} kept ({len(idx[g])}): {', '.join(wells[i] for i in idx[g])}\n")
                lowest = "lowest AE over the recordings" if rule == "all" else "day-mean AE"
                fh.write(f"dropped ({len(dropped)}; {lowest} in brackets): " + ", ".join(
                    f"{w} ({ae[wells.index(w)]:g})" for w in dropped) + "\n")
        # per-well values
        with open(os.path.join(OUT, "stats", f"{rec}_well_values.csv"), "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["metric", "recording"] + [f"{wl} ({group[i]})" for i, wl in enumerate(wells)])
            blank = lambda v: "" if (isinstance(v, float) and math.isnan(v)) else v
            for m, vals in block.items():
                w.writerow([m, "MEAN" if len(recs) > 1 else recnames[0]] + [blank(v) for v in vals])
                if len(recs) > 1:
                    for rn, _, _, b in recs:
                        if m in b:
                            w.writerow([m, rn] + [blank(v) for v in b[m]])
        # stats for every numeric metric
        table = []
        for m, vals in block.items():
            if m.startswith("_") or not all(isinstance(v, float) for v in vals):
                continue
            a = [vals[i] for i in idx[GROUPS[0][0]] if not math.isnan(vals[i])]
            b = [vals[i] for i in idx[GROUPS[1][0]] if not math.isnan(vals[i])]
            res = test(a, b)
            res["metric"] = m
            res["drawn"] = any(m == p[0] for p in PANELS)
            res["excluded_wells"] = ";".join(wells[i] for i in idx[GROUPS[0][0]] + idx[GROUPS[1][0]]
                                             if math.isnan(vals[i]))
            table.append(res)
        cols = ["metric", "drawn", "n_ctrl", "n_cre", "mean_ctrl", "sem_ctrl", "mean_cre", "sem_cre",
                "ratio_cre_ctrl", "welch_p", "mannwhitney_p", "shapiro_ctrl", "shapiro_cre",
                "excluded_wells"]
        with open(os.path.join(OUT, "stats", f"{rec}_well_stats.csv"), "w", newline="",
                  encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            for r in table:
                w.writerow({c: r[c] for c in cols})
        # panels
        print(f"  {len(idx[GROUPS[0][0]])} {GROUPS[0][1]} wells, {len(idx[GROUPS[1][0]])} "
              f"{GROUPS[1][1]} wells")
        def groups_of(m):
            vals = block[m]
            return ([vals[i] for i in idx[GROUPS[0][0]] if not math.isnan(vals[i])],
                    [vals[i] for i in idx[GROUPS[1][0]] if not math.isnan(vals[i])])
        rows = {t["metric"]: t for t in table}
        need = [panel(rec, tag, yt, *groups_of(m), rows[m]) for m, tag, yt in PANELS]
        margins = tuple(max(n[k] for n in need) for k in range(4))
        print("  common margins (mm) left %.2f bottom %.2f right %.2f top %.2f" % margins)
        for m, tag, yt in PANELS:
            r = rows[m]
            a, b = groups_of(m)
            panel(rec, tag, yt, a, b, r, margins)
            print(f"  {tag:22s} {GROUPS[0][1]} {r['mean_ctrl']:.4g}+-{r['sem_ctrl']:.2g} (n {r['n_ctrl']})"
                  f"  {GROUPS[1][1]} {r['mean_cre']:.4g}+-{r['sem_cre']:.2g} (n {r['n_cre']})"
                  f"  Welch p {r['welch_p']:.3g} {stars(r['welch_p'])}  MW p {r['mannwhitney_p']:.3g}"
                  f"  Shapiro {r['shapiro_ctrl']:.2g}/{r['shapiro_cre']:.2g}"
                  + (f"  excl {r['excluded_wells']}" if r['excluded_wells'] else ""))


if __name__ == "__main__":
    main(sys.argv[1:])
