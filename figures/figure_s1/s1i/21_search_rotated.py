"""Step 21. Wider search for a representative pair whose TBR1+ AND CTIP2+ cells match (user, 2026-09-28).
Candidates: fields typical of their genotype (TYP_Q, as 17) x rotation delta (-6..+6 deg, 3 deg steps,
around the field's depth axis) x lateral offset (10 px steps). Rotation keeps the pixel size; nothing
is rescaled. For every crop the pia is found in the crop itself: per lateral pixel, the first tissue
pixel (layerlib.tissue_mask) below >= 20 px of in-field non-tissue, then a robust straight line; the
crop runs from that line to 780 um below it (0.857 um/px).
Per crop: visible TBR1+ / CTIP2+ cells as in 20_match_cells.py (display-normalised local maxima,
vessels masked; crops with vessel area > 0.3 % dropped), and the top of the SATB2 layer (first depth
where the display-normalised SATB2 profile reaches half its maximum).
Pair score = max(c_TBR1, c_CTIP2), where c = mean |difference of the cumulative cell-count curves|
(TBR1 350-780 um, CTIP2 350-700 um, 10 um steps) / mean total count - both markers must agree in
number and position. Pairs must have SATB2 tops within 15 um. Output: tables/rotated_crops.csv,
tables/rotated_pairs.csv, qc/rotated_top8.png (TBR1 and CTIP2 strips of the 8 best field pairs)."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from layerlib import *
import importlib.util


def _load(name, f):
    sp = importlib.util.spec_from_file_location(name, os.path.join(os.path.dirname(os.path.abspath(__file__)), f))
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


p20 = _load("p20", "20_match_cells.py")
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
V = vignette(); W = p20.W; NZ = p20.NZ
TYP_Q = float(os.environ.get("TYP_Q", 0.9)); DELTAS = [-6, -3, 0, 3, 6]; STEP = 10
ET = np.arange(350, 780 + 1e-6, 10); EC = np.arange(350, 700 + 1e-6, 10)


def sample(img, phi, l0, D, order=1):
    """img (C, Y, X); D (nz, W) depth in px along the depth axis per row / lateral px -> (C, nz, W)."""
    u, v = axes(phi); lat = np.arange(W) - (W - 1) / 2 + l0
    X = 511.5 + D * u[0] + lat[None, :] * v[0]; Y = 511.5 + D * u[1] + lat[None, :] * v[1]
    inside = (X >= 0) & (X <= 1023) & (Y >= 0) & (Y <= 1023)
    out = np.stack([ndi.map_coordinates(c, [Y, X], order=order, cval=np.nan) for c in img])
    out[:, ~inside] = np.nan
    return out


def find_pia(tis, phi, l0):
    d = np.arange(-700, 200, 1.0)
    t = sample(tis[None].astype(np.float32), phi, l0, np.repeat(d[:, None], W, 1), order=0)[0]
    pia = np.full(W, np.nan)
    for j in range(W):
        tt = np.where(np.isfinite(t[:, j]), t[:, j], -1)
        run = np.convolve((tt > 0.5).astype(int), np.ones(5, int), "valid") == 5
        idx = np.where(run)[0]
        if not len(idx): continue
        i = idx[0]
        if i >= 20 and (tt[i - 20:i] == 0).all(): pia[j] = d[i]
    ok = np.isfinite(pia)
    if ok.mean() < 0.8: return None
    lat = np.arange(W)[ok]; y = pia[ok]
    for _ in range(5):
        p = np.polyfit(lat, y, 1); r = y - np.polyval(p, lat)
        m = np.abs(r) <= max(3 * np.median(np.abs(r)), 3)
        lat, y = lat[m], y[m]
    return p


def satb2_top(x):
    lo, hi = np.percentile(x, [5, 99.7]); d = np.clip((x - lo) / (hi - lo), 0, 1).mean(axis=1)
    d = ndi.gaussian_filter1d(d, 12); z = np.arange(len(d)) * PX; b = z >= 30
    return z[b][np.argmax(d[b] >= 0.5 * d[b & (z < 500)].max())]


def rigid_points(phi, l0, pia_p):
    """RIGID crop (rotation + translation only; user 2026-09-29: straightening a parallelogram into a
    rectangle is manipulation). The depth axis is turned to be exactly perpendicular to the fitted pia line
    (pia depth = a*j + b over the crop columns j), the top edge lies on that line, and the crop is a true
    rectangle in the field. Returns sample points (NZ, W, 2) as (x, y) and the 4 corners (x, y)."""
    a, b = pia_p; u, v = axes(phi); u, v = np.asarray(u), np.asarray(v)
    pb = b + a * (W - 1) / 2                         # pia depth at the crop centre
    t = a * u + v; v2 = t / np.linalg.norm(t); u2 = u - a * v; u2 = u2 / np.linalg.norm(u2)
    C = np.array([511.5, 511.5]) + pb * u + l0 * v
    s = np.arange(W) - (W - 1) / 2; z = np.arange(NZ)
    P = C + z[:, None, None] * u2 + s[None, :, None] * v2
    h = (W - 1) / 2
    corners = np.array([C - h * v2, C + h * v2, C + h * v2 + (NZ - 1) * u2, C - h * v2 + (NZ - 1) * u2])
    return P, corners


def sample_points(img, P, order=1):
    X, Y = P[..., 0], P[..., 1]; inside = (X >= 0) & (X <= 1023) & (Y >= 0) & (Y <= 1023)
    out = np.stack([ndi.map_coordinates(c, [Y, X], order=order, cval=np.nan) for c in img]); out[:, ~inside] = np.nan
    return out


def crop(n, phi, l0, pia_p, chans):
    """the displayed / exported crop: rigid (see rigid_points). Before 2026-09-29 this sampled column by
    column from the pia line, i.e. a 3.4-3.8 deg shear for the final pair."""
    P, _ = rigid_points(phi, l0, pia_p)
    return sample_points((load(n) / V[None])[chans], P)


if __name__ == "__main__":
    ib = pd.read_csv(os.path.join(T, "image_bin_k3.csv")); ims = pd.read_csv(os.path.join(T, "image_summary_k3.csv"))
    feat = ib.pivot_table(index="image", columns="bin", values=["dens_TBR1", "dens_CTIP2", "dens_SATB2"])
    feat["thick"] = ims.set_index("image").thickness_um
    zz_ = (feat - feat.mean()) / feat.std(); typical = []
    for pre in ("WT_", "KO_"):
        zz = zz_[zz_.index.str.startswith(pre)]; dd = np.sqrt(((zz - zz.mean()) ** 2).mean(axis=1))
        typical += list(dd[dd <= dd.quantile(TYP_Q)].index)
    rows, cT, cC = [], [], []
    for n in names():
        if R[n]["l0"] is None or n not in typical: continue
        im = load(n); imc = im / V[None]; tis = tissue_mask(im); cnt = 0
        for dl in DELTAS:
            phi = R[n]["phi"] + dl
            for l0 in range(-450, 451, STEP):
                pp = find_pia(tis, phi, l0)
                if pp is None: continue
                pia = np.polyval(pp, np.arange(W)); D = pia[None, :] + np.arange(NZ)[:, None]
                col = sample(imc[[1, 2, 3]], phi, l0, D)
                if not np.isfinite(col).all(): continue
                ves = p20.vessels(col[1])
                if ves.mean() > p20.VES_MAX: continue
                ct = []
                for c in (0, 1):
                    pk = p20.cells(col[c], 70)
                    if len(pk): pk = pk[~ves[pk[:, 0], pk[:, 1]]]
                    ct.append(pk[:, 0] * PX)
                rows.append(dict(image=n, geno="WT" if n.startswith("WT") else "dCKO", delta=dl, l0=l0, phi=phi,
                                 pia_a=float(pp[0]), pia_b=float(pp[1]), satb2_top=satb2_top(col[2]),
                                 n_TBR1=int((ct[0] >= 350).sum()), n_CTIP2=int(((ct[1] >= 350) & (ct[1] <= 700)).sum())))
                cT.append(np.histogram(ct[0], ET)[0].cumsum()); cC.append(np.histogram(ct[1], EC)[0].cumsum())
                cnt += 1
        print(n, cnt, "crops", flush=True)
    cd = pd.DataFrame(rows); cd.to_csv(os.path.join(T, "rotated_crops.csv"), index=False)
    CT = np.array(cT, float); CC = np.array(cC, float)
    np.save(os.path.join(T, "rotated_cumT.npy"), CT); np.save(os.path.join(T, "rotated_cumC.npy"), CC)
    w = np.where(cd.geno == "WT")[0]; k = np.where(cd.geno == "dCKO")[0]
    best = []
    for s in range(0, len(w), 200):
        ws = w[s:s + 200]
        def cdist(Cm):
            a = np.abs(Cm[ws][:, None] - Cm[k][None]).mean(axis=2)
            return a / np.maximum(0.5 * (Cm[ws][:, None, -1] + Cm[k][None, :, -1]), 1)
        sc = np.maximum(cdist(CT), cdist(CC))
        sc[np.abs(cd.satb2_top.values[ws][:, None] - cd.satb2_top.values[k][None]) > 15] = np.inf
        ii, jj = np.where(sc < 0.08)
        best += [(sc[i, j], ws[i], k[j]) for i, j in zip(ii, jj)]
    best.sort()
    out = pd.DataFrame([dict(score=s_, WT=cd.image[i], WT_delta=cd.delta[i], WT_l0=cd.l0[i], dCKO=cd.image[j],
                             dCKO_delta=cd.delta[j], dCKO_l0=cd.l0[j], WT_i=i, dCKO_i=j,
                             n_TBR1=f"{cd.n_TBR1[i]}/{cd.n_TBR1[j]}", n_CTIP2=f"{cd.n_CTIP2[i]}/{cd.n_CTIP2[j]}",
                             satb2_top=f"{cd.satb2_top[i]:.0f}/{cd.satb2_top[j]:.0f}") for s_, i, j in best])
    out = out.drop_duplicates(["WT", "dCKO"]).reset_index(drop=True)
    out.to_csv(os.path.join(T, "rotated_pairs.csv"), index=False)
    print(f"{len(w)} WT x {len(k)} dCKO crops; field pairs with score < 0.08: {len(out)}")
    print(out.drop(columns=["WT_i", "dCKO_i"]).head(10).round(3).to_string(index=False))
    top = out.head(8)
    fig, ax = plt.subplots(1, len(top), figsize=(3.3 * len(top), 9))
    for a, (_, r) in zip(np.atleast_1d(ax), top.iterrows()):
        strips = []
        for i in (r.WT_i, r.dCKO_i):
            c = cd.loc[i]; col = crop(c.image, c.phi, c.l0, (c.pia_a, c.pia_b), [1, 2])
            for ch, rgbi in ((0, 1), (1, 0)):
                lo, hi = np.percentile(col[ch], [70, 99.7]); x = np.clip((col[ch] - lo) / (hi - lo), 0, 1)
                s3 = np.zeros(x.shape + (3,)); s3[..., rgbi] = x
                strips += [s3, np.ones((NZ, 8, 3))]
            strips[-1] = np.ones((NZ, 25, 3))
        a.imshow(np.hstack(strips[:-1]), aspect="auto", extent=(0, 1, 780, 0))
        a.set_title(f"{r.WT} {r.WT_delta:+d}deg {r.WT_l0:+d}\n{r.dCKO} {r.dCKO_delta:+d}deg {r.dCKO_l0:+d}\n"
                    f"score {r.score:.3f}  TBR1 {r.n_TBR1}  CTIP2 {r.n_CTIP2}", fontsize=7)
        a.set_xticks([0.12, 0.36, 0.64, 0.88]); a.set_xticklabels(["WT\nTBR1", "WT\nCTIP2", "dCKO\nTBR1", "dCKO\nCTIP2"], fontsize=6)
    plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", "rotated_top8.png"), dpi=80)
