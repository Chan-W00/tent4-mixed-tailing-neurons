"""Step 22. Representative pair matched on the DEPTH DISTRIBUTION of visible TBR1+ and CTIP2+ cells,
from vessel-free crops (user, 2026-09-28: WT crops kept showing vessels; focus on the distribution).
Candidates as 21_search_rotated.py (typical fields x rotation -6..+6 deg x lateral 10 px steps, pia
found per crop, 0-780 um at 0.857 um/px, nothing rescaled).
Vessels: CTIP2 channel displayed from its 50th-99.7th percentile, smoothed (sigma 1 px), components
above 0.2 that are elongated (major axis >= 24 px = 21 um, minor/major <= 0.4 - touching nuclei pairs
are shorter) below 60 um (the pial surface is not a vessel). Crops with vessel area > VES_MAX
(0.1 %) are dropped.
Cells: visible TBR1+ / CTIP2+ nuclei as in 20_match_cells.py, not on vessels. Depth histograms in
5 um steps over 300-780 um, smoothed (sigma 10 um) = the depth density of cells.
Pair distance per marker = sum |density WT - density dCKO| / mean total: it is small only if the
cells sit at the same depths in the same numbers. Score = max(TBR1, CTIP2). SATB2 top within 15 um.
Output: tables/dist_crops.csv, tables/dist_pairs.csv, qc/dist_top8.png."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from layerlib import *
import importlib.util


def _load(name, f):
    sp = importlib.util.spec_from_file_location(name, os.path.join(os.path.dirname(os.path.abspath(__file__)), f))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


p20 = _load("p20", "20_match_cells.py"); p21 = _load("p21", "21_search_rotated.py")
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
V = vignette(); W = p20.W; NZ = p20.NZ
VES_MAX = float(os.environ.get("VES_MAX", 0.001))
E = np.arange(300, 780 + 1e-6, 5.0)


def vessels2(x, thr=0.2):
    lo, hi = np.percentile(x, [50, 99.7]); d = ndi.gaussian_filter(np.clip((x - lo) / (hi - lo), 0, 1), 1)
    lab, nl = ndi.label(d > thr); keep = np.zeros(nl + 1, bool)
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        yy, xx = np.nonzero(lab[sl] == i)
        if len(yy) < 15: continue
        ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])) + 1e-6 * np.eye(2)))
        keep[i] = 4 * np.sqrt(ev[1]) >= 24 and np.sqrt(ev[0] / ev[1]) <= 0.4
    m = keep[lab]; m[: int(60 / PX)] = False
    return ndi.binary_dilation(m, iterations=2)


if __name__ == "__main__":
    ib = pd.read_csv(os.path.join(T, "image_bin_k3.csv")); ims = pd.read_csv(os.path.join(T, "image_summary_k3.csv"))
    feat = ib.pivot_table(index="image", columns="bin", values=["dens_TBR1", "dens_CTIP2", "dens_SATB2"])
    feat["thick"] = ims.set_index("image").thickness_um
    zz_ = (feat - feat.mean()) / feat.std(); typical = []
    for pre in ("WT_", "KO_"):
        zz = zz_[zz_.index.str.startswith(pre)]; dd = np.sqrt(((zz - zz.mean()) ** 2).mean(axis=1))
        typical += list(dd[dd <= dd.quantile(p21.TYP_Q)].index)
    rows, HT, HC = [], [], []
    for n in names():
        if R[n]["l0"] is None or n not in typical: continue
        im = load(n); imc = im / V[None]; tis = tissue_mask(im); cnt = tot = 0
        for dl in p21.DELTAS:
            phi = R[n]["phi"] + dl
            for l0 in range(-450, 451, p21.STEP):
                pp = p21.find_pia(tis, phi, l0)
                if pp is None: continue
                pia = np.polyval(pp, np.arange(W)); D = pia[None, :] + np.arange(NZ)[:, None]
                col = p21.sample(imc[[1, 2, 3]], phi, l0, D)
                if not np.isfinite(col).all(): continue
                tot += 1
                ves = vessels2(col[1]); vf = ves.mean()
                if vf > VES_MAX: continue
                h = []
                for c in (0, 1):
                    pk = p20.cells(col[c], 70)
                    if len(pk): pk = pk[~ves[pk[:, 0], pk[:, 1]]]
                    h.append(np.histogram(pk[:, 0] * PX, E)[0])
                rows.append(dict(image=n, geno="WT" if n.startswith("WT") else "dCKO", delta=dl, l0=l0, phi=phi,
                                 pia_a=float(pp[0]), pia_b=float(pp[1]), vessel_frac=vf, satb2_top=p21.satb2_top(col[2]),
                                 n_TBR1=int(h[0].sum()), n_CTIP2=int(h[1][E[:-1] <= 700].sum())))
                HT.append(h[0]); HC.append(h[1]); cnt += 1
        print(f"{n}: {cnt} vessel-free crops of {tot}", flush=True)
    cd = pd.DataFrame(rows); cd.to_csv(os.path.join(T, "dist_crops.csv"), index=False)
    sm = lambda H: ndi.gaussian_filter1d(np.array(H, float), 10 / 5, axis=1)
    ST, SC = sm(HT), sm(HC); SC[:, E[:-1] > 700] = 0
    w = np.where(cd.geno == "WT")[0]; k = np.where(cd.geno == "dCKO")[0]
    print(f"vessel-free crops: WT {len(w)} ({cd[cd.geno == 'WT'].image.nunique()} fields), dCKO {len(k)} ({cd[cd.geno == 'dCKO'].image.nunique()} fields)")
    def dist(S):
        a = np.abs(S[w][:, None] - S[k][None]).sum(axis=2)
        return a / np.maximum(0.5 * (S[w].sum(1)[:, None] + S[k].sum(1)[None]), 1)
    dT, dC = dist(ST), dist(SC); sc = np.maximum(dT, dC)
    sc[np.abs(cd.satb2_top.values[w][:, None] - cd.satb2_top.values[k][None]) > 15] = np.inf
    order = np.dstack(np.unravel_index(np.argsort(sc, axis=None), sc.shape))[0][:3000]
    out = pd.DataFrame([dict(score=sc[i, j], d_TBR1=dT[i, j], d_CTIP2=dC[i, j], WT=cd.image[w[i]], WT_delta=cd.delta[w[i]],
                             WT_l0=cd.l0[w[i]], dCKO=cd.image[k[j]], dCKO_delta=cd.delta[k[j]], dCKO_l0=cd.l0[k[j]],
                             WT_i=w[i], dCKO_i=k[j], n_TBR1=f"{cd.n_TBR1[w[i]]}/{cd.n_TBR1[k[j]]}",
                             n_CTIP2=f"{cd.n_CTIP2[w[i]]}/{cd.n_CTIP2[k[j]]}") for i, j in order if np.isfinite(sc[i, j])])
    out = out.drop_duplicates(["WT", "dCKO"]).reset_index(drop=True)
    out.to_csv(os.path.join(T, "dist_pairs.csv"), index=False)
    print(f"median score over all pairs {np.median(sc[np.isfinite(sc)]):.3f}")
    print(out.drop(columns=["WT_i", "dCKO_i"]).head(10).round(3).to_string(index=False))
    np.save(os.path.join(T, "dist_hist_TBR1.npy"), np.array(HT)); np.save(os.path.join(T, "dist_hist_CTIP2.npy"), np.array(HC))
