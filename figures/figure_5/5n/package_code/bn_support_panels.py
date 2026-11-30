"""Two supporting figures for the b.n. analysis (user, 2026-10-14):

1. AE wells over time - an "AE well" = a well whose active-electrode count is >= AE_MIN_FRAC of 16
   (0.75 -> 12) in EVERY recording of that day. Count per group and dpt (bars = % of the 12 wells, the
   count written on top), Fisher exact per dpt.
2. The baseline day (first dpt) for the wells kept by the b.n. AE cut: the 8 key metrics, raw values,
   DMSO vs Cre(+), Welch (UNCORRECTED - the point is not to miss a starting difference).

Same look as the b.n. panels (mea_bn.draw_box: box IQR, whiskers min-max, black median, small black dots;
25 x 25 mm panels, square plot area, assembled figure with one centred one-line legend).

usage: python bn_support_panels.py <all AxIS csv files of all days>      env: AE_MIN_FRAC (0.75)
output: timecourse/bn_AE<n>/support/
"""
import csv
import math
import os
import sys

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mea_two_group as m2          # noqa: E402
import mea_bn as mb                 # noqa: E402

MM = 1 / 25.4


def main(paths):
    days = sorted(m2.combine(paths), key=lambda t: mb.div_of(t[0]))
    names = " ".join(os.path.basename(p) for p in paths)
    td = int(os.environ.get("TD_DIV") or __import__("re").search(r"DIV(\d+)TD", names).group(1))
    xlabels = [str(mb.div_of(d[0]) - td) for d in days]
    wells, group = days[0][2], days[0][3]
    idx = {g[0]: [i for i, gg in enumerate(group) if gg == g[0]] for g in m2.GROUPS}
    ae_min_day = [np.array([r[3][mb.AE_ROW] for r in d[5]], float).min(0) for d in days]
    out = os.path.join(mb.BASE_OUT, f"bn_{mb.AE_TAG}", "support"); mb.ensure(out)
    P = mb.PANEL_MM

    # ---- 1. AE wells over time ------------------------------------------------------------------
    counts = [{g: int(sum(ae_min_day[k][i] >= mb.AE_MIN for i in idx[g])) for g in idx} for k in range(len(days))]
    tot = {g: len(idx[g]) for g in idx}
    pf = [stats.fisher_exact([[c[g], tot[g] - c[g]] for g, _, _ in m2.GROUPS])[1] for c in counts]
    with open(os.path.join(out, "stats", f"AE_wells_by_dpt_{mb.AE_TAG}.csv"), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["dpt", "group", "AE wells", "wells", "percent", "fisher_p", "failing wells (lowest AE)"])
        for k, c in enumerate(counts):
            for g, lab, _ in m2.GROUPS:
                fail = [f"{wells[i]} ({ae_min_day[k][i]:g})" for i in idx[g] if ae_min_day[k][i] < mb.AE_MIN]
                w.writerow([xlabels[k], lab, c[g], tot[g], 100 * c[g] / tot[g], f"{pf[k]:.3g}", "; ".join(fail)])
    print("AE wells: " + "; ".join(f"{xlabels[k]} dpt " + ", ".join(f"{lab} {counts[k][g]}/{tot[g]}"
                                                                     for g, lab, _ in m2.GROUPS)
                                   + f" (Fisher p {pf[k]:.3g})" for k in range(len(days))))

    def ae_bar(margins=None, legend=False):
        band = 0
        handles = [Patch(facecolor=col, edgecolor="black", lw=0.5) for _, _, col in m2.GROUPS]
        raw_labels = [lab for _, lab, _ in m2.GROUPS]
        labels = [m2.plain(x) for x in raw_labels]
        if legend:
            probe = plt.figure(figsize=(P * MM, 10 * MM))
            lg = probe.legend(handles, labels, ncol=2, frameon=False, fontsize=7, handlelength=1.2,
                              handleheight=0.9, handletextpad=0.4, columnspacing=0.8)
            ext = lg.get_window_extent(probe.canvas.get_renderer())
            band = ext.height / probe.dpi * 25.4 + 0.6
            leg_w = ext.width / probe.dpi * 25.4 + 1.0    # "DMSO  RG7834" is wider than the 25 mm panel
            plt.close(probe)
        W, H = (max(P, leg_w) if legend else P), P + band
        fig = plt.figure(figsize=(W * MM, H * MM))
        if margins is not None:
            l, b, r, t = margins
            side = min(W - l - r, P - b - t)
            ax = fig.add_axes([l / W, b / H, side / W, side / H])
        else:
            ax = fig.add_axes([0.3, 0.25, 0.5, 0.5])
        WIDTH, DODGE = 0.30, 0.44
        top = max(100 * c[g] / tot[g] for c in counts for g in c)
        for k, c in enumerate(counts):
            for gi, (g, lab, col) in enumerate(m2.GROUPS):
                x = k + (-1 if gi == 0 else 1) * DODGE / 2
                pct = 100 * c[g] / tot[g]
                ax.bar(x, pct, width=WIDTH, color=col, edgecolor="black", lw=0.5, zorder=2)
                ax.text(x, pct + 2, f"{c[g]}", ha="center", va="bottom", fontsize=5.5)   # count; of 12 in the title
            yb = top + 18                  # above the count labels (bars can reach 100 %)
            ax.plot([k - DODGE / 2, k + DODGE / 2], [yb, yb], color="black", lw=0.5)
            ax.text(k, yb + 1, m2.stars(pf[k]), ha="center", va="bottom", fontsize=6)
        ax.set_xlim(-0.55, len(days) - 0.45)
        ax.set_ylim(0, top + 32)
        ax.set_yticks([0, 50, 100])
        ax.set_xticks(range(len(days)), xlabels)
        ax.set_xlabel("dpt", labelpad=1)
        n_tot = set(tot.values())
        ax.set_ylabel(f"AE wells (% of {n_tot.pop()})" if len(n_tot) == 1 else "AE wells (%)", labelpad=1.5)
        for side_ in ("top", "right"):
            ax.spines[side_].set_visible(False)
        ax.tick_params(axis="x", length=2)
        if legend:
            lg = fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False,
                       fontsize=7, handlelength=1.2, handleheight=0.9, handletextpad=0.4, columnspacing=0.8,
                       borderaxespad=0.2)
            m2.rich_legend(fig, lg, raw_labels)
        need = mb.fit_axes(fig, ax, None)
        if margins is None:
            plt.close(fig)
            return need
        name = f"AE_wells_by_dpt_{mb.AE_TAG}_{W:.1f}x{H:.1f}mm" if legend else f"AE_wells_by_dpt_{mb.AE_TAG}_{P:g}x{P:g}mm"
        mb.save(fig, out, name)
        return need

    # ---- 2. baseline day, 8 metrics, AE-cut wells -------------------------------------------------
    base = days[0][4]
    keep = mb.qc_keep(idx, (lambda i: min(a[i] for a in ae_min_day) >= mb.AE_MIN) if mb.AE_PRIMARY == "alldays"
                      else (lambda i: ae_min_day[0][i] >= mb.AE_MIN), base)
    panels, rows = [], []
    for m, tag, yt in m2.PANELS:
        a = [base[m][i] for i in keep[m2.GROUPS[0][0]] if not math.isnan(base[m][i])]
        b = [base[m][i] for i in keep[m2.GROUPS[1][0]] if not math.isnan(base[m][i])]
        r = m2.test(a, b)
        rows.append((tag, r))
        panels.append((tag, yt, [[a, b]], [r["welch_p"]]))
    with open(os.path.join(out, "stats", f"baseline_{xlabels[0]}dpt_{mb.AE_TAG}_stats.csv"), "w", newline="",
              encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "n_ctrl", "n_cre", "mean_ctrl", "sem_ctrl", "mean_cre", "sem_cre", "ratio",
                    "welch_p (uncorrected)", "mannwhitney_p", "shapiro_ctrl", "shapiro_cre"])
        for tag, r in rows:
            w.writerow([tag, r["n_ctrl"], r["n_cre"], r["mean_ctrl"], r["sem_ctrl"], r["mean_cre"], r["sem_cre"],
                        r["ratio_cre_ctrl"], r["welch_p"], r["mannwhitney_p"], r["shapiro_ctrl"], r["shapiro_cre"]])
    xl = [xlabels[0]]
    need = [mb.box_panel(out, None, yt, xl, s, p, hline=None) for tag, yt, s, p in panels]
    need.append(ae_bar())
    margins = tuple(max(n[j] for n in need) for j in range(4))
    for tag, yt, s, p in panels:
        mb.box_panel(out, f"baseline_{xlabels[0]}dpt_{mb.AE_TAG}_{tag}_box_{P:g}x{P:g}mm", yt, xl, s, p,
                     margins=margins, hline=None)
    mb.box_grid(out, f"baseline_{xlabels[0]}dpt_{mb.AE_TAG}_ALL_box", [(yt, s, p) for tag, yt, s, p in panels],
                xl, margins, None)
    ae_bar(margins)                 # single panel, no legend
    ae_bar(margins, legend=True)    # single panel with its own centred one-line legend
    for tag, r in rows:
        print(f"  baseline {tag:22s} DMSO {r['mean_ctrl']:.3g} (n {r['n_ctrl']})  RG7834 {r['mean_cre']:.3g} "
              f"(n {r['n_cre']})  Welch {r['welch_p']:.3g} {m2.stars(r['welch_p'])}")


if __name__ == "__main__":
    main(sys.argv[1:])
