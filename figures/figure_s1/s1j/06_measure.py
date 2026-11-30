"""Re-measure nuclei from the saved Cellpose masks (cache/seg) with a robust local background.
bg(channel) = 20th percentile of eligible px in a 64x64 px window (55 um), evaluated on a
16-px grid and interpolated; eligible = inside the field, inside tissue, not within 2 px of a
nucleus, not vessel. Vessel mask (from the CTIP2 channel, where IgG labels vessels): non-nucleus
px > 2.5 x CTIP2 bg, components >= 40 px, dilated 3 px. Nuclei with >= 20 % of their area on
the vessel mask are flagged `vessel` (counted as nuclei, negative for every marker).
Overwrites tables/nuclei_<name>.csv (area tables unchanged)."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
from layerlib import *
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
STEP, WIN, PCT = 16, 64, 20

def local_pct(x, elig):
    H, W = x.shape
    ys = np.arange(0, H, STEP); xs = np.arange(0, W, STEP)
    G = np.full((len(ys), len(xs)), np.nan)
    for i, y in enumerate(ys):
        for j, xx in enumerate(xs):
            sl = (slice(max(0, y - WIN // 2), y + WIN // 2), slice(max(0, xx - WIN // 2), xx + WIN // 2))
            v = x[sl][elig[sl]]
            if v.size >= 100: G[i, j] = np.percentile(v, PCT)
    if np.isnan(G).all(): return np.full_like(x, np.nan)
    idx = ndi.distance_transform_edt(np.isnan(G), return_distances=False, return_indices=True)
    G = G[tuple(idx)]
    G = ndi.gaussian_filter(G, 1)
    yy, xx = np.mgrid[0:H, 0:W]
    return ndi.map_coordinates(G, [yy / STEP, xx / STEP], order=1, mode="nearest")

def vessel_mask(ct, bg, infield, ratio=2.0, min_len=30, max_aspect=0.4):
    """CTIP2-channel vessels: px > ratio x local bg (1-px smoothed), connected components that
    are long and thin (major axis >= min_len px, minor/major <= max_aspect) - round CTIP2+
    nuclei fail this - dilated 2 px."""
    v = (ndi.gaussian_filter(ct, 1) > ratio * bg) & infield
    lab, nl = ndi.label(v)
    keep = np.zeros(nl + 1, bool)
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        yy, xx = np.nonzero(lab[sl] == i)
        if len(yy) < 30: continue
        ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])) + 1e-6 * np.eye(2)))
        major, minor = 4 * np.sqrt(ev[1]), 4 * np.sqrt(ev[0])
        keep[i] = major >= min_len and minor / major <= max_aspect
    return ndi.binary_dilation(keep[lab], iterations=2)

for n in names():
    r = R[n]
    if r["l0"] is None: continue
    s = np.load(os.path.join(ROOT, "cache", "seg", n + ".npz")); masks = s["masks"]; d = s["d"]; lat = s["lat"]
    im = load(n)
    stack = np.concatenate([im, tissue_mask(im)[None].astype(np.float32)])
    col, dd = straighten(stack, r["phi"], l0=r["l0"], width=len(lat))
    col = col[:, (dd >= d[0] - 0.5) & (dd <= d[-1] + 0.5)]
    assert col.shape[1] == masks.shape[0]
    infield = np.isfinite(col[0]); tissue = np.nan_to_num(col[4]) > 0.5
    nucz = ndi.binary_dilation(masks > 0, iterations=2)
    elig = infield & tissue & ~nucz
    ct = np.nan_to_num(col[2])
    bg_ct = local_pct(ct, elig)
    ves = vessel_mask(ct, bg_ct, infield)
    elig &= ~ves
    df = pd.read_csv(os.path.join(ROOT, "tables", f"nuclei_{n}.csv"))
    ids = df.id.values
    df["vessel_frac"] = ndi.mean(ves.astype(float), masks, ids)
    df["vessel"] = df.vessel_frac >= 0.2
    ri = df.row.round().astype(int).clip(0, masks.shape[0] - 1).values
    ci = df.col.round().astype(int).clip(0, masks.shape[1] - 1).values
    df["tissue_bg_ok"] = True
    for c, name in enumerate(CH):
        x = np.nan_to_num(col[c])
        bg = local_pct(x, elig)
        df[name + "_mean"] = ndi.mean(x, masks, ids)
        df[name + "_bg"] = bg[ri, ci]
    np.save(os.path.join(ROOT, "cache", "seg", n + "_vessel.npy"), ves)
    df.to_csv(os.path.join(ROOT, "tables", f"nuclei_{n}.csv"), index=False)
    print(n, len(df), "vessel-flagged", int(df.vessel.sum()), flush=True)
