"""Step 13. Layers instead of bins. Per field, layer boundaries are read from the column's own
marker-density depth profiles (5 um slices, area-normalised, Gaussian-smoothed sigma 15 um):
  L1  : pia -> first depth where the Hoechst nucleus density reaches half its maximum
        (the cell-sparse marginal zone; the pial surface zone of 07_area.py is part of L1)
  L6  : upper half-maximum of the TBR1+ density (going up from its maximum in the deepest 40 %;
        half-maximum above the baseline = 20th percentile of the profile above it) -> lower edge
        of the TBR1 layer (the column's bottom)
  L5  : upper half-maximum (same baseline rule) of the CTIP2+ density peak within 350 um above
        the top of L6 - CTIP2 also marks scattered upper-layer and layer VI cells, so the search
        is confined to where layer V lies -> top of L6
  L2-4: bottom of L1 -> top of L5 (layer IV cannot be separated from II/III without a layer IV
        marker such as RORB)
Readouts per layer: thickness (um and % of the cortex) and density of each marker (cells mm-2).
NB: L5 and L6 are defined by CTIP2 and TBR1 themselves, so their thicknesses are the informative
readouts there; CTIP2 density in L5 and TBR1 density in L6 are high by construction.
Mouse = unit; Welch per readout; Holm across the layers of one readout (4 for thickness,
II-IV/V/VI for densities).
Writes tables/layers_image.csv, layers_mouse.csv, stats_layers.csv, qc/layer_profiles.png."""
import os, json, glob, numpy as np, pandas as pd
from scipy import ndimage as ndi
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from layerlib import *
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
thr = json.load(open(os.path.join(T, "thresholds_k3.json")))
SL = 5.0; SIG = 15.0; PIA_EXCL_UM = 30
LAYERS = ["L1", "L2-4", "L5", "L6"]

def half_cross_up(prof, z, start, level):
    """from index start go toward the pia until prof < level; return depth of the crossing."""
    i = start
    while i > 0 and prof[i] >= level: i -= 1
    return z[i]

rows, profs = [], {}
for n in names():
    r = R[n]
    if r["l0"] is None: continue
    s = np.load(os.path.join(ROOT, "cache", "seg", n + ".npz")); d = s["d"]; lat = s["lat"]
    col, dd = straighten(load(n)[:1], r["phi"], l0=r["l0"], width=len(lat))
    infield = np.isfinite(col[0][(dd >= d[0] - 0.5) & (dd <= d[-1] + 0.5)])
    pia, wm = s["pia_l"], s["wm_l"]; W = r["width"]
    inc = (np.abs(lat) <= W / 2)
    zum = (d[:, None] - pia[None, :]) * PX                  # depth below the pia, um
    rel = (d[:, None] - pia[None, :]) / (wm - pia)[None, :]
    thick = float(np.mean((wm - pia)[inc]) * PX)
    edges = np.arange(0, thick + SL, SL); z = (edges[:-1] + edges[1:]) / 2
    ok = inc[None, :] & infield & (rel >= 0) & (rel < 1) & (zum >= PIA_EXCL_UM)
    area = np.histogram(zum[ok], edges)[0] * PX * PX / 1e6
    nuc = pd.read_csv(os.path.join(T, f"nuclei_{n}.csv"))
    nuc = nuc[nuc.in_column & (nuc.reldepth >= 0) & (nuc.reldepth < 1)]
    nuc = nuc.assign(z=(nuc.depth_px - nuc.pia_px) * PX)
    nuc = nuc[nuc.z >= PIA_EXCL_UM]
    for c in ("TBR1", "CTIP2", "SATB2"):
        nuc[c + "_pos"] = (np.log2(nuc[c + "_mean"] / nuc[c + "_bg"]) > thr[c]["thr"]) & ~nuc.vessel
    P = {}
    valid = area > 0.2 * area.max()
    for k, sel in (("nuclei", slice(None)), ("TBR1", nuc.TBR1_pos), ("CTIP2", nuc.CTIP2_pos), ("SATB2", nuc.SATB2_pos)):
        cnt = np.histogram(nuc.z[sel] if k != "nuclei" else nuc.z, edges)[0].astype(float)
        dens = np.where(valid, cnt / np.maximum(area, 1e-12), np.nan)
        dens = pd.Series(dens).interpolate(limit_direction="both").values
        P[k] = ndi.gaussian_filter1d(dens, SIG / SL)
    # L1 bottom: Hoechst density reaches half its maximum (max taken over the upper half)
    up = z <= thick / 2
    h = P["nuclei"]; hmax = h[up].max(); i = np.argmax(z >= PIA_EXCL_UM)
    while i < len(z) - 1 and h[i] < 0.5 * hmax: i += 1
    b1 = z[i]
    # L6 top: from the TBR1 maximum in the deepest 40 %, go up to half maximum
    deep = z >= 0.6 * thick
    k6 = np.where(deep)[0][np.argmax(P["TBR1"][deep])]
    base = np.percentile(P["TBR1"][(z > b1) & (z < z[k6])], 20)
    b6 = half_cross_up(P["TBR1"], z, k6, base + 0.5 * (P["TBR1"][k6] - base))
    # L5 top: CTIP2 maximum within 350 um above the L6 top, then up to half maximum over baseline
    mid = (z > max(b1, b6 - 350)) & (z < b6)
    k5 = np.where(mid)[0][np.argmax(P["CTIP2"][mid])]
    base = np.percentile(P["CTIP2"][(z > b1) & (z < b6)], 20)
    b5 = max(half_cross_up(P["CTIP2"], z, k5, base + 0.5 * (P["CTIP2"][k5] - base)), b1)
    bounds = dict(L1=(0, b1), **{"L2-4": (b1, b5)}, L5=(b5, b6), L6=(b6, thick))
    profs[n] = (z, P, bounds)
    for L, (a, b) in bounds.items():
        m = (z >= max(a, PIA_EXCL_UM)) & (z < b) & valid
        A = area[m].sum()
        row = dict(image=n, geno="WT" if n.startswith("WT") else "dCKO", mouse=n[:5], layer=L,
                   top_um=a, bottom_um=b, thickness_um=b - a, thickness_pct=100 * (b - a) / thick)
        zz = nuc.z.values; sel = (zz >= max(a, PIA_EXCL_UM)) & (zz < b)
        row["dens_nuclei"] = sel.sum() / A if A > 0 else np.nan
        for c in ("TBR1", "CTIP2", "SATB2"):
            row["dens_" + c] = (sel & nuc[c + "_pos"].values).sum() / A if A > 0 else np.nan
            row["frac_" + c] = (sel & nuc[c + "_pos"].values).sum() / max(sel.sum(), 1)
        rows.append(row)
li = pd.DataFrame(rows); li.to_csv(os.path.join(T, "layers_image.csv"), index=False)
lm = li.groupby(["geno", "mouse", "layer"]).mean(numeric_only=True).reset_index()
lm.to_csv(os.path.join(T, "layers_mouse.csv"), index=False)
RD = ["thickness_um", "thickness_pct", "dens_nuclei", "dens_TBR1", "dens_CTIP2", "dens_SATB2",
      "frac_TBR1", "frac_CTIP2", "frac_SATB2"]
st = []
for rd in RD:
    ps = []
    # layer I is too thin for densities once the pial surface zone is removed: thickness only
    for L in (LAYERS if rd.startswith("thickness") else LAYERS[1:]):
        x = lm[lm.layer == L]; w, k = x[x.geno == "WT"][rd], x[x.geno == "dCKO"][rd]
        ps.append(dict(readout=rd, layer=L, WT_mean=w.mean(), WT_sd=w.std(), dCKO_mean=k.mean(), dCKO_sd=k.std(),
                       ratio=k.mean() / w.mean() if w.mean() else np.nan,
                       p_welch=ttest_ind(k, w, equal_var=False).pvalue))
    p = np.array([q["p_welch"] for q in ps]); good = np.isfinite(p)
    adj = np.full(len(p), np.nan); adj[good] = multipletests(p[good], method="holm")[1]
    for q, a_ in zip(ps, adj): q["p_holm_layers"] = a_
    st += ps
st = pd.DataFrame(st); st.to_csv(os.path.join(T, "stats_layers.csv"), index=False)
print(st[st.readout.isin(["thickness_um", "thickness_pct", "dens_TBR1", "dens_CTIP2", "dens_SATB2"])].round(3).to_string(index=False))
# QC: every field's straightened column (merged) with its layer boundaries
V = vignette(); fig, ax = plt.subplots(1, len(profs), figsize=(len(profs) * 0.8, 9))
for a, n in zip(ax, profs):
    r = R[n]; s_ = np.load(os.path.join(ROOT, "cache", "seg", n + ".npz")); c0 = np.argmin(np.abs(s_["lat"]))
    col, dd = straighten(load(n) / V[None], r["phi"], l0=r["l0"], width=r["width"])
    pia0 = s_["pia_l"][c0]; th = profs[n][2]["L6"][1]
    keep = (dd >= pia0) & (dd <= pia0 + th / PX)
    rgb = np.clip(np.stack([np.nan_to_num(col[c][keep]) / np.nanpercentile(col[c][keep], 99.5) for c in (2, 1, 0)], -1), 0, 1)
    a.imshow(rgb, aspect="auto", extent=(0, 1, th, 0))
    for L, (t, bb) in profs[n][2].items():
        a.axhline(t, color="w", lw=0.8)
        a.text(0.02, (t + bb) / 2, L, color="w", fontsize=6, va="center")
    a.set_title(n.replace("_", chr(10), 1), fontsize=7); a.set_xticks([]); a.set_yticks([])
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", "layer_columns.png"), dpi=70)
# and the curves
ns = list(profs); fig, ax = plt.subplots(3, 11, figsize=(33, 14)); ax = ax.ravel()
for a, n in zip(ax, ns):
    z, P, b = profs[n]
    for k, c in (("nuclei", "b"), ("TBR1", "g"), ("CTIP2", "r"), ("SATB2", "k")):
        a.plot(P[k] / np.nanmax(P[k]), z, c, lw=0.8)
    for L, (t, bb) in b.items(): a.axhline(bb, color="orange", lw=0.8)
    a.set_ylim(z[-1], 0); a.set_title(n, fontsize=8); a.set_xticks([])
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", "layer_profiles.png"), dpi=50)
