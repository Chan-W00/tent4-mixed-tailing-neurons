"""QC: straightened column per channel with Cellpose outlines; positive nuclei outlined in yellow."""
import os, sys, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from layerlib import *
thr = json.load(open(os.path.join(ROOT, "tables", "thresholds_k3.json")))
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
ns = sys.argv[1:]
fig, ax = plt.subplots(1, 4 * len(ns), figsize=(4 * len(ns) * 2.2, 14))
for k, n in enumerate(ns):
    s = np.load(os.path.join(ROOT, "cache", "seg", n + ".npz")); masks = s["masks"]; d = s["d"]
    r = R[n]; col, dd = straighten(load(n), r["phi"], l0=r["l0"], width=len(s["lat"]))
    col = col[:, (dd >= d[0] - 0.5) & (dd <= d[-1] + 0.5)]
    ves = np.load(os.path.join(ROOT, "cache", "seg", n + "_vessel.npy"))
    df = pd.read_csv(os.path.join(ROOT, "tables", f"nuclei_{n}.csv"))
    edge = masks != ndi.grey_erosion(masks, 3)
    for j, c in enumerate(CH):
        a = ax[4 * k + j]; x = np.nan_to_num(col[j]); lo, hi = np.percentile(x[x > 0], [1, 99.5])
        a.imshow(np.clip((x - lo) / (hi - lo), 0, 1), cmap="gray", aspect="auto")
        if c == "Hoechst":
            a.contour(edge & (masks > 0), [0.5], colors="cyan", linewidths=0.3)
        else:
            pos = df.id[(np.log2(df[c + "_mean"] / df[c + "_bg"]) > thr[c]["thr"]) & ~df.vessel].values
            pm = np.isin(masks, pos) & edge
            a.contour(pm, [0.5], colors="yellow", linewidths=0.4)
            if c == "CTIP2": a.contour(ves, [0.5], colors="red", linewidths=0.3)
        a.set_title(f"{n}\n{c}", fontsize=8); a.axis("off")
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", "calls_" + "_".join(ns) + ".png"), dpi=60)
