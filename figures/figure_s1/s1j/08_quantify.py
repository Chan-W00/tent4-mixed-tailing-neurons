"""Positivity calls, per-bin densities, mouse means and WT vs dCKO statistics.
Unit of analysis = mouse (3 vs 3). Image values -> mouse mean (bins with < 50 % of their area
inside the field are set missing for that image). Welch t per bin, Holm across the 10 bins of
one readout; whole-column readouts Welch."""
import os, glob, json, numpy as np, pandas as pd
from scipy.stats import gaussian_kde, ttest_ind
from statsmodels.stats.multitest import multipletests
from layerlib import ROOT, PX, CH
T = os.path.join(ROOT, "tables")
NBIN = 10; MINCOV = float(os.environ.get("MINCOV", 0.5)); K = float(os.environ.get("KSD", 3))
TAG = f"k{K:g}" + ("" if MINCOV == 0.5 else f"_cov{MINCOV:g}")
nuc = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(T, "nuclei_*.csv")))])
PIA_EXCL_UM = 30   # pial surface zone, see 07_area.py
nuc = nuc[nuc.in_column & (nuc.reldepth >= 0) & (nuc.reldepth < 1)
          & ((nuc.depth_px - nuc.pia_px) * PX >= PIA_EXCL_UM)].copy()
nuc["bin"] = np.floor(nuc.reldepth * NBIN).astype(int) + 1
for c in CH: nuc["lr_" + c] = np.log2(nuc[c + "_mean"] / nuc[c + "_bg"])

def neg_threshold(x, k=K):
    """mode of the lowest KDE peak (>= 30 % of max) + k * SD of the values left of it."""
    g = np.linspace(-1.5, 4, 1101); d = gaussian_kde(x, 0.05)(g)
    pk = [i for i in range(1, len(g) - 1) if d[i] > d[i - 1] and d[i] >= d[i + 1] and d[i] > 0.3 * d.max()]
    mu = g[pk[0]]; left = x[x < mu]
    return mu, np.sqrt(np.mean((left - mu) ** 2)), mu + k * np.sqrt(np.mean((left - mu) ** 2))
thr = {}
for c, sub in (("TBR1", nuc), ("CTIP2", nuc), ("SATB2", nuc[nuc.reldepth >= 0.85])):
    mu, sd, t = neg_threshold(sub["lr_" + c].values); thr[c] = dict(mu=mu, sd=sd, thr=t)
    nuc[c + "_pos"] = (nuc["lr_" + c] > t) & ~nuc.vessel
nuc["CTIP2_SATB2_pos"] = nuc.CTIP2_pos & nuc.SATB2_pos
json.dump(thr, open(os.path.join(T, f"thresholds_{TAG}.json"), "w"), indent=1)

area = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(T, "area_*.csv")))])
area["coverage"] = area.area_mm2 / area.full_mm2
POS = ["TBR1_pos", "CTIP2_pos", "SATB2_pos", "CTIP2_SATB2_pos"]
g = nuc.groupby(["image", "bin"])
ib = g.size().rename("n_nuclei").to_frame().join(g[POS].sum())
ib = ib.join(g[["lr_TBR1", "lr_CTIP2", "lr_SATB2"]].mean())
ib = area.set_index(["image", "bin"]).join(ib).fillna({"n_nuclei": 0, **{p: 0 for p in POS}})
ib = ib.reset_index()
ib["geno"] = ib.image.str[:2].map({"WT": "WT", "KO": "dCKO"})
ib["mouse"] = ib.image.str[:5]; ib["hemi"] = ib.image.str[-2:]
dens = {"nuclei": "n_nuclei", "TBR1": "TBR1_pos", "CTIP2": "CTIP2_pos", "SATB2": "SATB2_pos", "CTIP2_SATB2": "CTIP2_SATB2_pos"}
for k, v in dens.items(): ib["dens_" + k] = ib[v] / ib.area_mm2
for k in ("TBR1", "CTIP2", "SATB2"): ib["frac_" + k] = ib[k + "_pos"] / ib.n_nuclei
bad = ib.coverage < MINCOV
readouts = [c for c in ib.columns if c.startswith(("dens_", "frac_", "lr_"))]
ib.loc[bad, readouts] = np.nan
ib.to_csv(os.path.join(T, f"image_bin_{TAG}.csv"), index=False)

# per image whole-column values and thickness
rows = []
for n, sub in ib.groupby("image"):
    s = np.load(os.path.join(ROOT, "cache", "seg", n + ".npz"))
    c = np.argmin(np.abs(s["lat"]))
    ok = sub.coverage >= MINCOV; A = sub.area_mm2[ok].sum()
    r = dict(image=n, geno=sub.geno.iloc[0], mouse=sub.mouse.iloc[0],
             thickness_um=(s["wm_l"][c] - s["pia_l"][c]) * PX, bins_used=int(ok.sum()))
    for k, v in dens.items(): r["dens_" + k] = sub[v][ok].sum() / A
    for k in ("TBR1", "CTIP2", "SATB2"): r["frac_" + k] = sub[k + "_pos"][ok].sum() / sub.n_nuclei[ok].sum()
    r["frac_SATB2_of_CTIP2"] = sub.CTIP2_SATB2_pos[ok].sum() / sub.CTIP2_pos[ok].sum()
    rows.append(r)
im = pd.DataFrame(rows); im.to_csv(os.path.join(T, f"image_summary_{TAG}.csv"), index=False)

# mouse means
mb = ib.groupby(["geno", "mouse", "bin"])[readouts].mean().reset_index()
ms = im.groupby(["geno", "mouse"]).mean(numeric_only=True).reset_index()
mb.to_csv(os.path.join(T, f"mouse_bin_{TAG}.csv"), index=False); ms.to_csv(os.path.join(T, f"mouse_summary_{TAG}.csv"), index=False)

def welch(a, b):
    a = a.dropna(); b = b.dropna()
    return ttest_ind(b, a, equal_var=False).pvalue if len(a) > 1 and len(b) > 1 else np.nan
st = []
for rd in readouts:
    ps = []
    for b in range(1, NBIN + 1):
        x = mb[mb.bin == b]
        w, k = x[x.geno == "WT"][rd], x[x.geno == "dCKO"][rd]
        ps.append(dict(readout=rd, bin=b, WT_mean=w.mean(), WT_sd=w.std(), dCKO_mean=k.mean(), dCKO_sd=k.std(),
                       n_WT=w.notna().sum(), n_dCKO=k.notna().sum(), p_welch=welch(w, k)))
    p = np.array([q["p_welch"] for q in ps]); okp = np.isfinite(p)
    padj = np.full(len(p), np.nan); padj[okp] = multipletests(p[okp], method="holm")[1]
    for q, a in zip(ps, padj): q["p_holm_10bins"] = a
    st += ps
pd.DataFrame(st).to_csv(os.path.join(T, f"stats_bins_{TAG}.csv"), index=False)
ss = []
for rd in [c for c in ms.columns if c not in ("geno", "mouse", "bins_used")]:
    w, k = ms[ms.geno == "WT"][rd], ms[ms.geno == "dCKO"][rd]
    ss.append(dict(readout=rd, WT_mean=w.mean(), WT_sd=w.std(), dCKO_mean=k.mean(), dCKO_sd=k.std(),
                   ratio=k.mean() / w.mean(), p_welch=welch(w, k)))
pd.DataFrame(ss).to_csv(os.path.join(T, f"stats_summary_{TAG}.csv"), index=False)
print(json.dumps(thr, indent=None))
print(pd.DataFrame(ss).round(3).to_string(index=False))
