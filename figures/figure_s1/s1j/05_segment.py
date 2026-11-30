"""Per image: edge lines, straightened column (+40 px margin each side), Cellpose nuclei on
Hoechst, per-nucleus measurements, and in-field area per relative-depth bin.
Writes tables/nuclei_<name>.csv, tables/area_<name>.csv, cache/seg/<name>.npz."""
import os, sys, json, time, numpy as np, pandas as pd
from scipy import ndimage as ndi
from cellpose import models
from layerlib import *
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
S = json.load(open(os.path.join(ROOT, "qc", "edge_stability.json")))
MARGIN = 40; NBIN = 10
model = models.CellposeModel(gpu=False)
edges_out = {}
for n in names():
    r = R[n]
    if r['l0'] is None: continue
    if os.path.exists(os.path.join(ROOT, "tables", f"nuclei_{n}.csv")): continue
    t0 = time.time()
    (sp, ip), (sw, iw) = fit_edge_lines(S[n])
    W = r['width']; l0 = r['l0']
    lat = np.arange(W + 2 * MARGIN) - (W + 2 * MARGIN - 1) / 2          # lateral offset from l0
    pia_l = sp * (l0 + lat) + ip; wm_l = sw * (l0 + lat) + iw          # edge depth per lateral px
    im = load(n)
    col, d = straighten(im, r['phi'], l0=l0, width=W + 2 * MARGIN)
    keep = (d >= pia_l.min() - 40) & (d <= wm_l.max() + 40)
    col = col[:, keep]; d = d[keep]
    infield = np.isfinite(col[0])
    h = np.nan_to_num(col[0])
    masks = model.eval(h, channel_axis=None, normalize=True)[0].astype(np.int32)
    masks[~infield] = 0
    # local background per channel: mean of non-nucleus in-field px, Gaussian sigma 15 px
    bgm = (ndi.binary_dilation(masks > 0, iterations=2) == 0) & infield
    G = lambda x: ndi.gaussian_filter(x, 15)
    wbg = G(bgm.astype(np.float32))
    ids = np.arange(1, masks.max() + 1)
    cnt = ndi.sum(np.ones_like(masks), masks, ids)
    cy, cx = np.array(ndi.center_of_mass(np.ones_like(masks), masks, ids)).T
    ok = cnt > 0
    df = pd.DataFrame(dict(id=ids[ok], area_px=cnt[ok], row=cy[ok], col=cx[ok]))
    for c, name in enumerate(CH):
        x = np.nan_to_num(col[c])
        bg = G(x * bgm) / np.maximum(wbg, 1e-3)
        df[name + "_mean"] = ndi.mean(x, masks, df.id.values)
        df[name + "_bg"] = bg[df.row.round().astype(int).clip(0, len(d) - 1), df.col.round().astype(int).clip(0, len(lat) - 1)]
    ri = df.row.round().astype(int).clip(0, len(d) - 1).values
    ci = df.col.round().astype(int).clip(0, len(lat) - 1).values
    df["depth_px"] = d[ri]; df["lat_px"] = lat[ci]
    df["pia_px"] = pia_l[ci]; df["wm_px"] = wm_l[ci]
    df["reldepth"] = (df.depth_px - df.pia_px) / (df.wm_px - df.pia_px)
    df["in_column"] = np.abs(df.lat_px) <= W / 2
    df.insert(0, "image", n)
    df.to_csv(os.path.join(ROOT, "tables", f"nuclei_{n}.csv"), index=False)
    # in-field area per bin inside the column (|lat| <= W/2)
    D = d[:, None]; rel = (D - pia_l[None, :]) / (wm_l - pia_l)[None, :]
    inc = (np.abs(lat) <= W / 2)[None, :] & infield
    b = np.floor(rel * NBIN).astype(int)
    full = (np.abs(lat) <= W / 2)[None, :] & (rel >= 0) & (rel < 1)
    rows = []
    for k in range(NBIN):
        sel = full & (b == k)
        rows.append(dict(image=n, bin=k + 1, area_mm2=(sel & inc).sum() * PX * PX / 1e6,
                         full_mm2=sel.sum() * PX * PX / 1e6))
    pd.DataFrame(rows).to_csv(os.path.join(ROOT, "tables", f"area_{n}.csv"), index=False)
    np.savez_compressed(os.path.join(ROOT, "cache", "seg", n + ".npz"), masks=masks, d=d, lat=lat,
                        pia_l=pia_l, wm_l=wm_l)
    edges_out[n] = dict(pia=(sp, ip), wm=(sw, iw))
    print(f"{n}: {len(df)} nuclei ({df.in_column.sum()} in column), {time.time() - t0:.0f} s", flush=True)
