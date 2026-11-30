"""The well-level AxIS metrics that are NOT in the main 8-panel set, drawn the same way (b.n., AE cut,
25 x 25 mm box panels) as one assembled figure, grouped by kind (user, 2026-10-14).
The within-well "- Std" rows are left out (spread of a well's own burst/ISI distribution).
usage: python extra_panels.py <all AxIS csv files of all days>     -> timecourse/bn_AE75/extra/
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mea_two_group as m2          # noqa: E402
import mea_bn as mb                 # noqa: E402

# (AxIS row, file tag, axis abbreviation, full name for the key); None = empty grid cell
EXTRA = [
    ("Number of Spikes", "Spikes", "Spikes", "number of spikes"),
    ("ISI Coefficient of Variation - Avg", "ISICV", "ISI CV", "ISI coefficient of variation"),
    ("Number of Active Electrodes", "AE", "AE", "active electrodes"),
    ("Number of Bursting Electrodes", "BurstingElec", "BE", "bursting electrodes"),
    ("Burst Percentage - Avg", "BurstPct", "Burst %", "spikes in bursts, %"),
    ("Number of Bursts", "Bursts", "Bursts", "number of bursts"),
    ("Number of Spikes per Burst - Avg", "SpikesPerBurst", "Spk/B", "spikes per burst"),
    ("Median ISI within Burst - Avg", "MedianISIBurst", "mISI-B", "median ISI within burst"),
    ("Inter-Burst Interval - Avg (s)", "IBI", "IBI", "inter-burst interval"),
    ("IBI Coefficient of Variation - Avg", "IBICV", "IBI CV", "IBI coefficient of variation"),
    ("Normalized Duration IQR - Avg", "BurstDurIQR", "BD IQR", "normalised burst-duration IQR"),
    None,
    ("Number of Network Bursts", "NetworkBursts", "NBs", "number of network bursts"),
    ("Network Burst Percentage", "NetworkBurstPct", "NB %", "spikes in network bursts, %"),
    ("Number of Spikes per Network Burst - Avg", "SpikesPerNB", "Spk/NB", "spikes per network burst"),
    ("Number of Elecs Participating in Burst - Avg", "ElecPerNB", "Elec/NB", "electrodes per network burst"),
    ("Number of Spikes per Network Burst per Channel - Avg", "SpikesPerNBperCh", "Spk/NB/ch",
     "spikes per network burst per electrode"),
    ("Network IBI Coefficient of Variation", "NetIBICV", "NIBI CV", "network IBI coefficient of variation"),
    ("Network ISI Coefficient of Variation", "NetISICV", "NISI CV", "network ISI coefficient of variation"),
    ("Network Normalized Duration IQR", "NBDurIQR", "NBD IQR", "normalised network-burst-duration IQR"),
    ("Area Under Normalized Cross-Correlation", "AUNCC", "AUNCC", "area under normalised cross-correlation"),
    ("Area Under Cross-Correlation", "AUCC", "AUCC", "area under cross-correlation"),
    ("Width at Half Height of Normalized Cross-Correlation", "HWNCC", "HW-NCC",
     "half-height width, normalised cross-correlation"),
    ("Width at Half Height of Cross-Correlation", "HWCC", "HW-CC", "half-height width, cross-correlation"),
]


def main(paths):
    days = sorted(m2.combine(paths), key=lambda t: mb.div_of(t[0]))
    names = " ".join(os.path.basename(p) for p in paths)
    td = int(os.environ.get("TD_DIV") or __import__("re").search(r"DIV(\d+)TD", names).group(1))
    xlabels = [str(mb.div_of(d[0]) - td) for d in days]
    wells, group = days[0][2], days[0][3]
    idx = {g[0]: [i for i, gg in enumerate(group) if gg == g[0]] for g in m2.GROUPS}
    ae0 = np.array([r[3][mb.AE_ROW] for r in days[0][5]], float).min(0)
    if mb.AE_PRIMARY == "alldays":
        ae0 = np.min([np.array([r[3][mb.AE_ROW] for r in d[5]], float).min(0) for d in days], axis=0)
    base = days[0][4]
    keep = mb.qc_keep(idx, lambda i: ae0[i] >= mb.AE_MIN, base)
    post = list(range(1, len(days)))
    out = os.path.join(mb.BASE_OUT, f"bn_{mb.AE_TAG}", "extra"); mb.ensure(out)
    from scipy import stats
    panels, need, key = [], [], []
    for e in EXTRA:
        if e is None:
            panels.append(None)
            continue
        m, tag, ab, full = e
        if m not in base:
            print("missing", m); continue
        bn = [[d[4][m][i] / base[m][i] if base[m][i] and not math.isnan(base[m][i])
               and not math.isnan(d[4][m][i]) else math.nan for i in range(len(wells))] for d in days]
        series = [[[bn[k][i] for i in keep[g] if not math.isnan(bn[k][i])] for g, _, _ in m2.GROUPS]
                  for k in range(len(days))]
        pv = [None]
        for k in post:
            a, b = series[k]
            p = stats.ttest_ind(b, a, equal_var=False).pvalue if len(a) > 1 and len(b) > 1 else math.nan
            pv.append(1 - (1 - p) ** len(post) if not math.isnan(p) else math.nan)
        title = f"{ab} (b.n.)"
        panels.append((title, series, pv))
        need.append(mb.box_panel(out, None, title, xlabels, series, pv, hline=1))
        key.append((ab, full, pv[1:], series[-1]))
    margins = tuple(max(n[j] for n in need) for j in range(4))
    mb.box_grid(out, f"BN_{mb.AE_TAG}_EXTRA_box", panels, xlabels, margins, 1, ncols=6)
    with open(os.path.join(out, "stats", "extra_key.txt"), "w", encoding="utf-8") as fh:
        for ab, full, pv, (a, b) in key:
            line = (f"{ab:10s} {full:44s} b.n. {xlabels[-1]} dpt DMSO {np.mean(a):.2f} (n {len(a)})  "
                    f"RG7834 {np.mean(b):.2f} (n {len(b)})  Welch(Sidak) p {pv[-1]:.3g} {m2.stars(pv[-1])}")
            fh.write(line + "\n")
            print(line)


if __name__ == "__main__":
    main(sys.argv[1:])
