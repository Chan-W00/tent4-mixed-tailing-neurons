"""Step 6. Representative WT / dCKO crops for the glia panel, chosen by rule (the criteria the user set for
the layer panel): true scale (0.857 um/px, rotation only), 150 um wide, from the pia to 780 um below it,
no vessels, and the depth distribution and number of visible OLIG2+, S100B+ and IBA1+ cells as alike as
possible. dCKO: only KO_M1 has all four channels.
Candidates: every complete field x rotation -9..+9 deg (3 deg) around its depth axis x lateral offset
(10 px). The pia line of a crop is a straight fit to the pial-edge pixels under the crop (>= 80 % of the
width must have edge pixels); the whole 150 x 780 um rectangle must lie inside the image.
Cells are the counted cells of 04_quantify.py (same rules), taken from the per-field candidate tables and
mapped into the crop. Vessels: elongated bright structures in the OLIG2 and S100B channels (both label
vessels); components > 2x local background, >= 40 px (34 um) long,
minor/major <= 0.3 - the obvious vessels; crops with > 0.3 % vessel area (VES_MAX) are dropped.
Score of a pair = max over the three markers of the L1 difference of the 5 um depth densities (Gaussian
sigma 10 um) divided by the mean count; pairs whose total counts differ by > 20 % in any marker are dropped.
Output: tables/rep_crops.csv, tables/rep_pairs.csv."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
from gliolib import *; from measure_lib import local_pct
T = os.path.join(ROOT, "tables"); W_UM, D_UM = 150.0, 780.0; W = int(round(W_UM / PX)); NZ = int(round(D_UM / PX))
RULE = {"OLIG2": (1.5, 12), "S100B": (2.0, 12), "IBA1": (1.5, 20)}
DELTAS = [-9, -6, -3, 0, 3, 6, 9]; VES_MAX = float(os.environ.get("VES_MAX", 0.003)); E = np.arange(0, D_UM + 1e-6, 5.0)
geo = pd.read_csv(os.path.join(T, "geometry.csv")).set_index("image")

def vessels(x, tis):
    bg = np.maximum(local_pct(x, tis), 1)
    lab, nl = ndi.label((ndi.gaussian_filter(x, 1) > 2 * bg) & tis); keep = np.zeros(nl + 1, bool)
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        yy, xx = np.nonzero(lab[sl] == i)
        if len(yy) < 25: continue
        ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])) + 1e-6 * np.eye(2)))
        keep[i] = 4 * np.sqrt(ev[1]) >= 40 and np.sqrt(ev[0] / ev[1]) <= 0.3
    return keep[lab]

if __name__ == "__main__":
    rows, H = [], []
    for n in names():
        im = load(n); tis = tissue_mask(im); out, e = pia_edge(im)
        if len(e) < 50: continue
        cells = {}
        for k, (t, amin) in RULE.items():
            s = pd.read_csv(os.path.join(T, f"cells_{n}_{k}.csv"))
            s = s[(s.dog > t) & (s.area >= amin) & (s.aspect >= 0.35)]
            if k == "OLIG2":
                vm = np.load(os.path.join(CACHE, f"ves_OLIG2_{n}.npy")); s = s[~vm[s.row.astype(int), s.col.astype(int)]]
            cells[k] = s[["row", "col"]].values.astype(float)
        vpix = np.argwhere(vessels(im[1], tis) | vessels(im[2], tis)).astype(float)
        g = geo.loc[n]; u0 = np.array([g.u_row, g.u_col]); phi0 = np.arctan2(u0[1], u0[0])
        for dl in DELTAS:
            a = phi0 + np.deg2rad(dl); u = np.array([np.cos(a), np.sin(a)]); v = np.array([-u[1], u[0]])
            eu, ev_ = e @ u, e @ v
            for l0 in np.arange(ev_.min() - 50, ev_.max() + 51, 10):
                sel = np.abs(ev_ - l0) <= W / 2
                if sel.sum() < 20 or np.ptp(ev_[sel]) < 0.8 * W: continue
                pa, pb = np.polyfit(ev_[sel] - l0, eu[sel], 1)            # pia depth (px) vs lateral offset
                corners = [(pb + pa * s_ + dz) * u + (l0 + s_) * v for s_ in (-W / 2, W / 2) for dz in (0, NZ)]
                C = np.array(corners)
                if (C.min() < 0) or (C.max() > 1023): continue
                def to_crop(P):
                    lat = P @ v - l0; dep = P @ u - (pb + pa * lat)
                    return lat, dep
                lat, dep = to_crop(vpix)   # the pial surface (first 60 um) is bright and elongated but is not a vessel
                vin = ((np.abs(lat) <= W / 2) & (dep * PX >= 60) & (dep < NZ)).sum() / (W * NZ)
                if vin > VES_MAX: continue
                h = []
                for k in RULE:
                    lat, dep = to_crop(cells[k]); ok = (np.abs(lat) <= W / 2) & (dep * PX >= 30) & (dep * PX < D_UM)
                    h.append(np.histogram(dep[ok] * PX, E)[0])
                rows.append(dict(image=n, geno="WT" if n.startswith("WT") else "dCKO", delta=dl, l0=float(l0),
                                 u_row=u[0], u_col=u[1], pia_a=pa, pia_b=pb, vessel_frac=vin,
                                 **{f"n_{k}": int(x.sum()) for k, x in zip(RULE, h)}))
                H.append(np.array(h))
        print(n, sum(r["image"] == n for r in rows), "vessel-free crops", flush=True)
    cd = pd.DataFrame(rows); cd.to_csv(os.path.join(T, "rep_crops.csv"), index=False)
    Hs = ndi.gaussian_filter1d(np.array(H, float), 2, axis=2)          # (crops, 3, bins)
    w = np.where(cd.geno == "WT")[0]; k = np.where(cd.geno == "dCKO")[0]
    D = np.zeros((len(w), len(k))); ratio_ok = np.ones_like(D, bool)
    for m in range(3):
        a = np.abs(Hs[w][:, None, m] - Hs[k][None, :, m]).sum(-1)
        tot = 0.5 * (Hs[w][:, None, m].sum(-1) + Hs[k][None, :, m].sum(-1))
        D = np.maximum(D, a / np.maximum(tot, 1))
        nw = cd[f"n_{list(RULE)[m]}"].values[w][:, None]; nk = cd[f"n_{list(RULE)[m]}"].values[k][None]
        ratio_ok &= np.abs(nw - nk) <= 0.2 * np.maximum((nw + nk) / 2, 1)
    D[~ratio_ok] = np.inf
    order = np.dstack(np.unravel_index(np.argsort(D, axis=None), D.shape))[0][:5000]
    pr = pd.DataFrame([dict(score=D[i, j], WT_i=w[i], dCKO_i=k[j], WT=cd.image[w[i]], WT_delta=cd.delta[w[i]], WT_l0=cd.l0[w[i]],
                            dCKO=cd.image[k[j]], dCKO_delta=cd.delta[k[j]], dCKO_l0=cd.l0[k[j]],
                            **{f"n_{m}": f"{cd[f'n_{m}'][w[i]]}/{cd[f'n_{m}'][k[j]]}" for m in RULE})
                       for i, j in order if np.isfinite(D[i, j])]).drop_duplicates(["WT", "dCKO"]).reset_index(drop=True)
    pr.to_csv(os.path.join(T, "rep_pairs.csv"), index=False)
    print(f"crops WT {len(w)}, dCKO {len(k)}; field pairs passing: {len(pr)}")
    print(pr.drop(columns=["WT_i", "dCKO_i"]).head(10).round(3).to_string(index=False))
