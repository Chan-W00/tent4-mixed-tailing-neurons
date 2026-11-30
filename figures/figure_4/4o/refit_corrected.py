# -*- coding: utf-8 -*-
"""Re-fit the human neuron ActD chase on the corrected file (2026-10-18).

`261018_hN_ActD.xlsx` replaces `260820_hN_ActD.xlsx`, in which the GAPDH RG 12 h column was a copy of
RG 4 h in all twelve sheets. The new file has its own RG 12 h values and no duplicated columns.

Reports, for each gene: the published fit, the fit on the corrected data, and - because the old file
made it a live question - what happens if GAPDH is left out entirely. Model as before: value
normalised to its own condition's 0 h mean, Y0 = 1, plateau 0, one-phase decay, extra-sum-of-squares
F test for separate versus shared rate constants.

Usage: python refit_corrected.py  ->  ../code/hN_ActD_decay_stats_corrected.csv
"""
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit

HERE = Path(__file__).resolve().parent
NEW = r"DATA_ROOT/inputs/shared/261018_hN_ActD.xlsx"
OLD = r"DATA_ROOT/inputs/shared/260820_hN_ActD.xlsx"
T = np.array([0, 4, 8, 12])
mdl = lambda t, k: np.exp(-k * t)                                   # noqa: E731
star = lambda p: "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"  # noqa: E731


def pair_means(ws, row0):
    """3 biological replicates x 8 conditions, each the mean of its 2 technical wells"""
    return np.array([[(ws.cell(row0 + 2 * b, 2 + c).value + ws.cell(row0 + 1 + 2 * b, 2 + c).value) / 2
                      for c in range(8)] for b in range(3)])


def fit(ws, use_gapdh=True):
    G, X = pair_means(ws, 2), pair_means(ws, 9)
    lin = 2.0 ** (-(X - G if use_gapdh else X))
    ys = {}
    for arm, sl in (("DMSO", slice(0, 4)), ("RG", slice(4, 8))):
        y = lin[:, sl]
        ys[arm] = (y / y[:, 0].mean()).ravel()
    t = np.tile(T, 3)
    ks, ss = {}, {}
    for a, y in ys.items():
        ks[a] = curve_fit(mdl, t, y, p0=[0.05], maxfev=20000)[0][0]
        ss[a] = ((y - mdl(t, ks[a])) ** 2).sum()
    tb = np.concatenate([t, t]); yb = np.concatenate([ys["DMSO"], ys["RG"]])
    kb = curve_fit(mdl, tb, yb, p0=[0.05], maxfev=20000)[0][0]
    ssb = ((yb - mdl(tb, kb)) ** 2).sum(); ssa = ss["DMSO"] + ss["RG"]
    df2 = len(yb) - 2
    F = ((ssb - ssa) / 1) / (ssa / df2)
    p = 1 - stats.f.cdf(F, 1, df2)
    hl = lambda k: np.log(2) / k if k > 1e-9 else np.inf             # noqa: E731
    return hl(ks["DMSO"]), hl(ks["RG"]), p


new, old = openpyxl.load_workbook(NEW, data_only=True), openpyxl.load_workbook(OLD, data_only=True)
pub = pd.read_csv(HERE / "hN_ActD_decay_stats.csv").set_index("sheet")

rows = []
for s in new.sheetnames:
    o = fit(old[s]); n = fit(new[s]); nf = fit(new[s], use_gapdh=False)
    rows.append(dict(sheet=s, gene=pub.loc[s, "gene"],
                     published_p=pub.loc[s, "p"], published=pub.loc[s, "stars"],
                     old_refit_p=o[2], corrected_hl_DMSO=n[0], corrected_hl_RG=n[1],
                     corrected_p=n[2], corrected=star(n[2]),
                     nogapdh_p=nf[2], nogapdh=star(nf[2]),
                     changed=("YES" if star(n[2]) != pub.loc[s, "stars"] else "")))
R = pd.DataFrame(rows)
R.to_csv(HERE / "hN_ActD_decay_stats_corrected.csv", index=False)
pd.set_option("display.width", 220, "display.max_columns", 30)
print(R[["gene", "published", "corrected_hl_DMSO", "corrected_hl_RG", "corrected_p", "corrected",
         "nogapdh", "changed"]].round(3).to_string(index=False))

# did the corrected 12 h change the GAPDH picture?
print("\n== GAPDH mean Ct per condition, corrected file (NCDN sheet; the block is shared) ==")
ws = new["NCDN"]
hdr = [ws.cell(1, c).value for c in range(2, 10)]
g = pair_means(ws, 2)
for i, h in enumerate(hdr):
    print(f"   {h:9s} {g[:, i].mean():.3f}")
print(f"\nwrote {HERE / 'hN_ActD_decay_stats_corrected.csv'}")
