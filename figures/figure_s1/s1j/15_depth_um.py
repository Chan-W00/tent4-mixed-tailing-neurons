"""Step 15. Depth profiles in micrometres instead of relative bins.
Each column is cut into 50 um slices by distance below the pia (per lateral pixel, from the fitted
pia line), starting at 30 um (the pial surface zone above is excluded as everywhere else). Only
the cortex counts: pixels and nuclei below the lower edge of the TBR1 layer are left out, so a slice
that lies partly or wholly below a field's own lower edge uses only its cortical part, or is
missing for that field. Density = marker+ nuclei / in-field cortical area of the slice; slices with
< 50 % of their full area available are set missing. Mouse = mean of its fields; a slice is drawn
and tested only while every mouse still has at least one field there. Welch per slice, Holm across
the drawn slices of one marker.
Writes tables/depth_um_image.csv, depth_um_mouse.csv, stats_depth_um.csv."""
import os, json, numpy as np, pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
from layerlib import *
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
thr = json.load(open(os.path.join(T, "thresholds_k3.json")))
# Default: 50 um slices from 30 um. BINS78=1: ten 78 um bins over 0-780 um, the depth range of the
# representative images (the first bin counts only its part below the 30 um pial surface zone).
# BINS50=1 (adopted, user 2026-09-28): fifteen 50 um bins over 0-750 um - round numbers; 750-780 um of the
# image depth is left out because it is less than one bin.
BINS78 = os.environ.get("BINS78") == "1"; BINS50 = os.environ.get("BINS50") == "1"
START, STEP, STOP = (0.0, 78.0, 780.0) if BINS78 else (0.0, 50.0, 750.0) if BINS50 else (30.0, 50.0, 1130.0)
SUF = "_bins78" if BINS78 else "_bins50" if BINS50 else ""
FROM_PIA = BINS78 or BINS50
EDGES = np.arange(START, STOP + 1e-9, STEP); MID = (EDGES[:-1] + EDGES[1:]) / 2
MINCOV = 0.5
rows = []
np.seterr(invalid="ignore", divide="ignore")   # slices outside the straightened column: 0/0 -> NaN
for n in names():
    r = R[n]
    if r["l0"] is None: continue
    s = np.load(os.path.join(ROOT, "cache", "seg", n + ".npz")); d = s["d"]; lat = s["lat"]
    col, dd = straighten(load(n)[:1], r["phi"], l0=r["l0"], width=len(lat))
    infield = np.isfinite(col[0][(dd >= d[0] - 0.5) & (dd <= d[-1] + 0.5)])
    pia, wm = s["pia_l"], s["wm_l"]; inc = (np.abs(lat) <= r["width"] / 2)[None, :]
    zum = (d[:, None] - pia[None, :]) * PX
    cortex = (d[:, None] >= pia[None, :]) & (d[:, None] < wm[None, :])
    full = np.histogram(zum[inc & np.ones_like(cortex)], EDGES)[0] * PX * PX / 1e6      # whole slice
    area = np.histogram(zum[inc & cortex & infield], EDGES)[0] * PX * PX / 1e6
    nuc = pd.read_csv(os.path.join(T, f"nuclei_{n}.csv"))
    nuc = nuc[nuc.in_column & (nuc.reldepth >= 0) & (nuc.reldepth < 1)]
    z = ((nuc.depth_px - nuc.pia_px) * PX).values
    pos = {"nuclei": np.ones(len(nuc), bool)}
    for c in ("TBR1", "CTIP2", "SATB2"):
        pos[c] = ((np.log2(nuc[c + "_mean"] / nuc[c + "_bg"]) > thr[c]["thr"]) & ~nuc.vessel).values
    pos["CTIP2_SATB2"] = pos["CTIP2"] & pos["SATB2"]
    ok = area >= MINCOV * (full if not FROM_PIA else full * np.clip((EDGES[1:] - np.maximum(EDGES[:-1], 30)) / STEP, 0, 1))
    for k, m in enumerate(MID):
        row = dict(image=n, geno="WT" if n.startswith("WT") else "dCKO", mouse=n[:5], depth_um=m,
                   area_mm2=area[k], coverage=area[k] / full[k])
        for key, p in pos.items():
            cnt = np.histogram(z[p], EDGES)[0][k]
            row["dens_" + key] = cnt / area[k] if ok[k] else np.nan
        rows.append(row)
di = pd.DataFrame(rows); di.to_csv(os.path.join(T, f"depth_um{SUF}_image.csv"), index=False)
# % of Hoechst+ nuclei per image and bin: marker+ nuclei / all nuclei (same bin, same area)
for key in [c[5:] for c in di.columns if c.startswith("dens_") and c != "dens_nuclei"]:
    di["frac_" + key] = 100 * di["dens_" + key] / di["dens_nuclei"].where(di["dens_nuclei"] > 0)
di.to_csv(os.path.join(T, f"depth_um{SUF}_image.csv"), index=False)
RD = [c for c in di.columns if c.startswith(("dens_", "frac_"))]
dm = di.groupby(["geno", "mouse", "depth_um"])[RD].mean().reset_index()
dm.to_csv(os.path.join(T, f"depth_um{SUF}_mouse.csv"), index=False)
n_m = dm.groupby("depth_um")["dens_nuclei"].apply(lambda x: x.notna().sum())
drawn = n_m.index[n_m == dm.mouse.nunique()]
drawn = drawn[drawn <= drawn[np.argmax(np.diff(np.r_[drawn, np.inf]) > STEP)] if len(drawn) else drawn]
st = []
for rd in RD:
    ps = []
    for m in drawn:
        x = dm[dm.depth_um == m]; w, k = x[x.geno == "WT"][rd], x[x.geno == "dCKO"][rd]
        ps.append(dict(readout=rd, depth_um=m, WT_mean=w.mean(), WT_sd=w.std(), dCKO_mean=k.mean(),
                       dCKO_sd=k.std(), p_welch=ttest_ind(k, w, equal_var=False).pvalue))
    p = np.array([q["p_welch"] for q in ps]); g = np.isfinite(p)
    adj = np.full(len(p), np.nan); adj[g] = multipletests(p[g], method="holm")[1]
    for q, a in zip(ps, adj): q["p_holm_slices"] = a
    st += ps
st = pd.DataFrame(st); st.to_csv(os.path.join(T, f"stats_depth_um{SUF}.csv"), index=False)
print(f"slices drawn: {drawn.min():.0f}-{drawn.max():.0f} um centres ({len(drawn)} x {STEP:.0f} um)")
print(st.groupby("readout").agg(min_p=("p_welch", "min"), min_holm=("p_holm_slices", "min")).round(3))
