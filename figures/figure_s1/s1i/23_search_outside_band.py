"""Step 23. Representative pair search that also matches the cells OUTSIDE the dense bands (user,
2026-09-28: TBR1 and CTIP2 each have a dense band; scattered cells outside it are what catches the eye
when they differ between the groups - few, and alike in both, is best).
Candidates: typical fields x rotation -9..+9 deg (3 deg) x lateral 10 px; pia found per crop
(21_search_rotated.find_pia); 0-780 um at 0.857 um/px; nothing rescaled; crops with CTIP2 vessels
(22_search_distribution.vessels2) above VES_MAX are dropped.
Visible cells are detected as displayed in the adopted panel (display C of 18_panel_images_um.py):
lower end = 85th percentile, upper end so that the median bright nucleus lands at 0.55, then local
maxima of the smoothed raw signal (min distance 5 px) whose displayed value exceeds VIS_T (0.35),
not on vessels.
Bands per crop, from the cell depth density (5 um bins, Gaussian sigma 15 um):
  TBR1  band = the contiguous deep region (from 780 um upwards) where density >= 20 % of its maximum;
  CTIP2 band = the contiguous region around its maximum in 380-720 um where density >= 20 % of the max.
Outside cells: TBR1 from 60 um to 20 um above the band top; CTIP2 from 60 um to 20 um above the band
and from 20 um below it to 780 um.
Pair score = max(d_TBR1, d_CTIP2) (5 um density L1 over 300-780 um / mean count, as 22)
            + 0.05 * (|out_TBR1 WT - dCKO| + |out_CTIP2 WT - dCKO|) + 0.02 * (sum of the four out counts),
among pairs whose band edges (TBR1 top, CTIP2 top and bottom) agree within 20 um.
Output: tables/out_crops.csv, tables/out_pairs.csv, tables/out_hist_{TBR1,CTIP2}.npy and the FINAL
pair in tables/representative_crops_um.json (USER_PICK: the user compared the top four by eye on
2026-09-28 and chose rank 3, whose CTIP2 band shape matched best)."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
from layerlib import *
import importlib.util


def _load(name, f):
    sp = importlib.util.spec_from_file_location(name, os.path.join(os.path.dirname(os.path.abspath(__file__)), f))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


p20 = _load("p20", "20_match_cells.py"); p21 = _load("p21", "21_search_rotated.py"); p22 = _load("p22", "22_search_distribution.py")
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
V = vignette(); W = p20.W; NZ = p20.NZ
VES_MAX = float(os.environ.get("VES_MAX", 0.001)); VIS_T = float(os.environ.get("VIS_T", 0.35)); DELTAS = [-9, -6, -3, 0, 3, 6, 9]
E = np.arange(60, 780 + 1e-6, 5.0); Z = (E[:-1] + E[1:]) / 2


def visible_cells(x):
    lo = np.percentile(x, 85); sm = ndi.gaussian_filter(x, 1.5)
    pk0 = p20.cells(x, 70)
    med = np.median(sm[pk0[:, 0], pk0[:, 1]]) if len(pk0) >= 5 else np.percentile(x, 99.7)
    d = (sm - lo) / max((med - lo) / 0.55, 1e-6)          # displayed value, NOT clipped: maxima must be
    return np.argwhere((sm == ndi.maximum_filter(sm, size=11)) & (d > VIS_T))   # found before saturation


def bands(hT, hC):
    sT = ndi.gaussian_filter1d(hT.astype(float), 3); sC = ndi.gaussian_filter1d(hC.astype(float), 3)
    i = len(sT) - 1; thr = 0.2 * sT.max()
    while i > 0 and sT[i - 1] >= thr: i -= 1
    tT = E[i]
    win = (Z >= 380) & (Z <= 720); kp = np.where(win)[0][np.argmax(sC[win])]; thr = 0.2 * sC[kp]
    a = kp
    while a > 0 and sC[a - 1] >= thr: a -= 1
    b = kp
    while b < len(sC) - 1 and sC[b + 1] >= thr: b += 1
    return tT, E[a], E[b + 1]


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
        for dl in DELTAS:
            phi = R[n]["phi"] + dl
            for l0 in range(-450, 451, 10):
                pp = p21.find_pia(tis, phi, l0)
                if pp is None: continue
                pia = np.polyval(pp, np.arange(W)); D = pia[None, :] + np.arange(NZ)[:, None]
                col = p21.sample(imc[[1, 2, 3]], phi, l0, D)
                if not np.isfinite(col).all(): continue
                tot += 1
                ves = p22.vessels2(col[1]); vf = ves.mean()
                if vf > VES_MAX: continue
                h = []
                for c in (0, 1):
                    pk = visible_cells(col[c])
                    if len(pk): pk = pk[~ves[pk[:, 0], pk[:, 1]]]
                    h.append(np.histogram(pk[:, 0] * PX, E)[0])
                tT, cA, cB = bands(h[0], h[1])
                outT = int(h[0][Z < tT - 20].sum()); outC = int(h[1][(Z < cA - 20) | (Z > cB + 20)].sum())
                rows.append(dict(image=n, geno="WT" if n.startswith("WT") else "dCKO", delta=dl, l0=l0, phi=phi,
                                 pia_a=float(pp[0]), pia_b=float(pp[1]), vessel_frac=vf, satb2_top=p21.satb2_top(col[2]),
                                 TBR1_top=tT, CTIP2_top=cA, CTIP2_bottom=cB, out_TBR1=outT, out_CTIP2=outC,
                                 n_TBR1=int(h[0][Z >= 300].sum()), n_CTIP2=int(h[1][(Z >= 300) & (Z <= 700)].sum())))
                HT.append(h[0]); HC.append(h[1]); cnt += 1
        print(f"{n}: {cnt} vessel-free crops of {tot}", flush=True)
    cd = pd.DataFrame(rows); cd.to_csv(os.path.join(T, "out_crops.csv"), index=False)
    HT = np.array(HT); HC = np.array(HC)
    np.save(os.path.join(T, "out_hist_TBR1.npy"), HT); np.save(os.path.join(T, "out_hist_CTIP2.npy"), HC)
    sel = Z >= 300
    ST = ndi.gaussian_filter1d(HT.astype(float), 2, axis=1)[:, sel]
    SC = ndi.gaussian_filter1d(HC.astype(float), 2, axis=1)[:, sel]; SC[:, Z[sel] > 700] = 0
    w = np.where(cd.geno == "WT")[0]; k = np.where(cd.geno == "dCKO")[0]
    print(f"vessel-free crops: WT {len(w)} ({cd[cd.geno == 'WT'].image.nunique()} fields), "
          f"dCKO {len(k)} ({cd[cd.geno == 'dCKO'].image.nunique()} fields)")
    def dist(S):
        a = np.abs(S[w][:, None] - S[k][None]).sum(axis=2)
        return a / np.maximum(0.5 * (S[w].sum(1)[:, None] + S[k].sum(1)[None]), 1)
    dT, dC = dist(ST), dist(SC)
    g = lambda c: cd[c].values
    oTw, oTk, oCw, oCk = g("out_TBR1")[w][:, None], g("out_TBR1")[k][None], g("out_CTIP2")[w][:, None], g("out_CTIP2")[k][None]
    sc = np.maximum(dT, dC) + 0.05 * (np.abs(oTw - oTk) + np.abs(oCw - oCk)) + 0.02 * (oTw + oTk + oCw + oCk)
    for c in ("TBR1_top", "CTIP2_top", "CTIP2_bottom"):
        sc[np.abs(g(c)[w][:, None] - g(c)[k][None]) > 20] = np.inf
    sc[np.abs(g("satb2_top")[w][:, None] - g("satb2_top")[k][None]) > 15] = np.inf
    order = np.dstack(np.unravel_index(np.argsort(sc, axis=None), sc.shape))[0][:5000]
    out = pd.DataFrame([dict(score=sc[i, j], d_TBR1=dT[i, j], d_CTIP2=dC[i, j], WT=cd.image[w[i]], WT_delta=cd.delta[w[i]],
                             WT_l0=cd.l0[w[i]], dCKO=cd.image[k[j]], dCKO_delta=cd.delta[k[j]], dCKO_l0=cd.l0[k[j]],
                             WT_i=w[i], dCKO_i=k[j], out_TBR1=f"{cd.out_TBR1[w[i]]}/{cd.out_TBR1[k[j]]}",
                             out_CTIP2=f"{cd.out_CTIP2[w[i]]}/{cd.out_CTIP2[k[j]]}",
                             n_TBR1=f"{cd.n_TBR1[w[i]]}/{cd.n_TBR1[k[j]]}", n_CTIP2=f"{cd.n_CTIP2[w[i]]}/{cd.n_CTIP2[k[j]]}")
                        for i, j in order if np.isfinite(sc[i, j])])
    out = out.drop_duplicates(["WT", "dCKO"]).reset_index(drop=True)
    out.to_csv(os.path.join(T, "out_pairs.csv"), index=False)
    print(f"field pairs passing the band-edge filter: {len(out)}")
    print(out.drop(columns=["WT_i", "dCKO_i"]).head(12).round(3).to_string(index=False))
    USER_PICK = ("WT_M2_S2_R1", 6, -90, "KO_M2_S1_R1", -6, 80)
    sel = out[(out.WT == USER_PICK[0]) & (out.WT_delta == USER_PICK[1]) & (out.WT_l0 == USER_PICK[2])
              & (out.dCKO == USER_PICK[3]) & (out.dCKO_delta == USER_PICK[4]) & (out.dCKO_l0 == USER_PICK[5])]
    assert len(sel), "the chosen pair is no longer among the ranked pairs"
    b = sel.iloc[0]; rec = dict(width_px=int(W), crop_um=780.0, chosen_by="user among the top 4 of step 23",
                                rank=int(sel.index[0]) + 1, n_field_pairs=int(len(out)), score=float(b.score),
                                d_TBR1=float(b.d_TBR1), d_CTIP2=float(b.d_CTIP2), out_TBR1=b.out_TBR1,
                                out_CTIP2=b.out_CTIP2, n_TBR1=b.n_TBR1, n_CTIP2=b.n_CTIP2)
    for g, i in (("WT", int(b.WT_i)), ("dCKO", int(b.dCKO_i))):
        c = cd.loc[i]
        rec.update({g: c.image, g + "_phi": float(c.phi), g + "_delta": int(c.delta), g + "_l0": float(c.l0),
                    g + "_pia": [float(c.pia_a), float(c.pia_b)], g + "_TBR1_top": float(c.TBR1_top),
                    g + "_CTIP2_band": [float(c.CTIP2_top), float(c.CTIP2_bottom)]})
    json.dump(rec, open(os.path.join(T, "representative_crops_um.json"), "w"), indent=1)
    print("final:", {k: rec[k] for k in ("WT", "WT_delta", "WT_l0", "dCKO", "dCKO_delta", "dCKO_l0", "rank")})
