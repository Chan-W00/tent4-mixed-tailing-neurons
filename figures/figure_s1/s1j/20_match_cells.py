"""Step 20. Representative pair matched on the VISIBLE TBR1+ and CTIP2+ cells (user, 2026-09-28: below
~400 um the TBR1 distribution and number must be practically identical).
Candidates: crops of 19_match_landmarks.py (typical fields x 10 px offsets, pia -> 780 um, true
scale) that pass its landmark filter pairwise. Per crop, each channel is display-normalised exactly
as in 18_panel_images_um.py (own 70th-99.7th percentile), smoothed (sigma 1.5 px) and its local
maxima (min distance 5 px = 4.3 um) above DISP_T (0.35 of the display range) are the visible cells.
Counts per 20 um depth bin: TBR1 over 400-780 um, CTIP2 over 400-700 um.
Pair distance per marker = sum |WT - dCKO| / sum (WT + dCKO) over those bins (0 = identical counts in
every bin). Ranking: TBR1 distance first (the user's criterion), CTIP2 distance as a tie-breaker via
score = d_TBR1 + 0.5 d_CTIP2.
RANK=cum (default): with ~70 cells per crop the per-bin counts are noisy, so the distance is the mean
absolute difference of the CUMULATIVE count curves (cells from 400 um down to each depth), divided by
the mean total - it is 0 only if both number and position agree. Score = c_TBR1 + 0.5 c_CTIP2.
Vessels: in the CTIP2 channel (secondary antibody labels vessels) bright elongated components
(major axis >= 25 px, minor/major <= 0.35, display value > 0.4) are masked; cells on them are not
counted, and crops whose vessel area exceeds VES_MAX (0.3 %) are dropped - a vessel-crossed strip
cannot look identical. Writes tables/representative_cells.csv and qc/cells_<pair>.png."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from layerlib import *
import importlib.util
spec = importlib.util.spec_from_file_location("p17", os.path.join(os.path.dirname(os.path.abspath(__file__)), "17_pick_crops_um.py"))
p17 = importlib.util.module_from_spec(spec); spec.loader.exec_module(p17)
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json"))); S = json.load(open(os.path.join(ROOT, "qc", "edge_stability.json")))
V = vignette(); W = p17.W; NZ = p17.NZ
DISP_T = float(os.environ.get("DISP_T", 0.35)); TOL = float(os.environ.get("TOL", 20))
BIN = 20.0
ZT = np.arange(400, 780 + 1e-6, BIN); ZC = np.arange(400, 700 + 1e-6, BIN)
LM = ["SATB2_top", "CTIP2_top", "CTIP2_peak", "CTIP2_bottom", "TBR1_top"]

def cells(x, lo_pct):
    lo, hi = np.percentile(x, [lo_pct, 99.7])
    d = ndi.gaussian_filter(np.clip((x - lo) / (hi - lo), 0, 1), 1.5)
    pk = (d == ndi.maximum_filter(d, size=11)) & (d > DISP_T)
    return np.argwhere(pk)                                   # (row, col); row * PX = um below pia

VES_MAX = float(os.environ.get("VES_MAX", 0.003))
def vessels(x):
    lo, hi = np.percentile(x, [70, 99.7]); d = np.clip((x - lo) / (hi - lo), 0, 1)
    lab, nl = ndi.label(ndi.gaussian_filter(d, 1) > 0.4); keep = np.zeros(nl + 1, bool)
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        yy, xx = np.nonzero(lab[sl] == i)
        if len(yy) < 20: continue
        ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])) + 1e-6 * np.eye(2)))
        keep[i] = 4 * np.sqrt(ev[1]) >= 25 and np.sqrt(ev[0] / ev[1]) <= 0.35
    return ndi.binary_dilation(keep[lab], iterations=2)

def crop_cells(n, l0):
    col = p17.um_column((load(n) / V[None])[[1, 2]], R[n]["phi"], l0, W, fit_edge_lines(S[n])[0])
    ves = vessels(col[1])
    out = {"TBR1": cells(col[0], 70), "CTIP2": cells(col[1], 70), "vessel_frac": ves.mean()}
    for m in ("TBR1", "CTIP2"):
        p = out[m]; out[m] = p[~ves[p[:, 0], p[:, 1]]] if len(p) else p
    return out

def hist(pts, edges): return np.histogram(pts[:, 0] * PX, edges)[0]
def dist(a, b): return np.abs(a - b).sum() / max((a + b).sum(), 1)

if __name__ == "__main__":
    cd = pd.read_csv(os.path.join(T, "representative_landmark_crops.csv"))
    H, VF = [], []
    for i, r in cd.iterrows():
        c = crop_cells(r.image, r.l0)
        H.append((hist(c["TBR1"], ZT), hist(c["CTIP2"], ZC))); VF.append(c["vessel_frac"])
    cd["vessel_frac"] = VF
    print(f"crops dropped for vessels: {(cd.vessel_frac > VES_MAX).sum()} of {len(cd)}")
    HT = np.array([h[0] for h in H]); HC = np.array([h[1] for h in H])
    w = np.where(cd.geno == "WT")[0]; k = np.where(cd.geno == "dCKO")[0]
    A = cd[LM].values; dmax = np.abs(A[w][:, None] - A[k][None]).max(axis=2)
    num = lambda Hh: (np.abs(Hh[w][:, None] - Hh[k][None]).sum(axis=2), (Hh[w][:, None] + Hh[k][None]).sum(axis=2))
    a, b = num(HT); dT = a / np.maximum(b, 1); a, b = num(HC); dC = a / np.maximum(b, 1)
    clean = (cd.vessel_frac.values <= VES_MAX)
    ok = (dmax <= TOL) & clean[w][:, None] & clean[k][None]; ii, jj = np.where(ok)
    out = pd.DataFrame(dict(WT=cd.image.values[w[ii]], WT_l0=cd.l0.values[w[ii]], dCKO=cd.image.values[k[jj]],
                            dCKO_l0=cd.l0.values[k[jj]], max_landmark_diff_um=dmax[ii, jj],
                            d_TBR1=dT[ii, jj], d_CTIP2=dC[ii, jj],
                            n_TBR1_WT=HT[w[ii]].sum(1), n_TBR1_dCKO=HT[k[jj]].sum(1),
                            n_CTIP2_WT=HC[w[ii]].sum(1), n_CTIP2_dCKO=HC[k[jj]].sum(1)))
    def cumd(Hh):
        C = np.cumsum(Hh, axis=1).astype(float); a = np.abs(C[w][:, None] - C[k][None]).mean(axis=2)
        m = 0.5 * (C[w][:, None, -1] + C[k][None, :, -1]); return a / np.maximum(m, 1)
    cT, cC = cumd(HT), cumd(HC)
    out["c_TBR1"] = cT[ii, jj]; out["c_CTIP2"] = cC[ii, jj]
    out["score"] = (out.c_TBR1 + 0.5 * out.c_CTIP2) if os.environ.get("RANK", "cum") == "cum" else (out.d_TBR1 + 0.5 * out.d_CTIP2)
    print(f"median c_TBR1 over all pairs {np.median(cT):.3f}, c_CTIP2 {np.median(cC):.3f}")
    out = out.sort_values("score").drop_duplicates(["WT", "dCKO"]).reset_index(drop=True)
    out.to_csv(os.path.join(T, "representative_cells.csv"), index=False)
    print(f"{len(w)} WT x {len(k)} dCKO crops, {ok.sum()} pairs within {TOL:g} um; median d_TBR1 over all pairs {np.median(dT):.3f}")
    print(out.head(8).round(3).to_string(index=False))
    # evidence plots for the top 3
    for _, r in out.head(3).iterrows():
        fig, ax = plt.subplots(1, 2, figsize=(7, 4.5), sharey=True)
        for n, l0, colr in ((r.WT, r.WT_l0, "black"), (r.dCKO, r.dCKO_l0, "#7B2CBF")):
            c = crop_cells(n, l0)
            for a_, m, E in ((ax[0], "TBR1", ZT), (ax[1], "CTIP2", ZC)):
                h = hist(c[m], E); a_.step(np.r_[h, h[-1]], E, where="post", color=colr, lw=1.4, label=f"{n} {l0:+g} (n={h.sum()})")
                a_.set_title(f"visible {m}+ cells per 20 um"); a_.legend(fontsize=7)
        ax[0].invert_yaxis(); ax[0].set_ylabel("Depth below pia (um)")
        plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", f"cells_{r.WT}_{r.dCKO}.png"), dpi=90); plt.close()
