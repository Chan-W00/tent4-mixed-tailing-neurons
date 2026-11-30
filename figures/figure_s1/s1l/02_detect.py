"""Step 2. Per field: tissue mask, analysed area, Cellpose nuclei (Hoechst), per-nucleus OLIG2, and soma
candidates for S100B and IBA1. Positivity thresholds are set later on pooled data (03).
Analysed area = tissue minus the first 30 um from the section edge (pial surface / meninges, as in the
layer analysis). KO_M2 (IBA1 only): soma candidates and area only.
Writes tables/nuclei_<name>.csv, tables/soma_<name>_<marker>.csv, tables/area.csv (appended per field),
cache/seg/<name>_masks.npy."""
import os, sys, time, numpy as np, pandas as pd
from scipy import ndimage as ndi
from gliolib import *; from measure_lib import measure; from soma_lib import soma_candidates
T = os.path.join(ROOT, "tables"); os.makedirs(os.path.join(CACHE, "seg"), exist_ok=True)
PIA_EXCL_UM = 30
model = None
for n in names(False):
    fa = os.path.join(T, f"area_{n}.csv")
    if os.path.exists(fa): continue
    t0 = time.time(); im = load(n); full = im.shape[0] == 4
    tis = tissue_mask(im)
    outside = ~tis
    dist = ndi.distance_transform_edt(~outside) * PX if outside.any() else np.full(tis.shape, 1e9)
    ana = tis & (dist >= PIA_EXCL_UM)
    iba = im[3] if full else im[0]
    somas = {"IBA1": soma_candidates(iba, tis)}
    if full:
        somas["S100B"] = soma_candidates(im[2], tis)
        if model is None:
            from cellpose import models; model = models.CellposeModel(gpu=False)
        masks = model.eval(im[0], channel_axis=None, normalize=True)[0].astype(np.int32)
        masks[~tis] = 0
        np.save(os.path.join(CACHE, "seg", n + "_masks.npy"), masks)
        m = measure({"OLIG2": im[1], "S100B": im[2], "IBA1": im[3]}, masks, tis)
        df = pd.DataFrame(m); df.insert(0, "image", n)
        df["in_area"] = ana[df.row.round().astype(int), df.col.round().astype(int)]
        df["dist_edge_um"] = dist[df.row.round().astype(int), df.col.round().astype(int)]
        df.to_csv(os.path.join(T, f"nuclei_{n}.csv"), index=False)
    for k, s in somas.items():
        d = pd.DataFrame(s, columns=["row", "col", "dog", "peak_bg", "area", "aspect"]); d.insert(0, "image", n)
        ri, ci = d.row.astype(int), d.col.astype(int)
        d["in_area"] = ana[ri, ci]; d["dist_edge_um"] = dist[ri, ci]
        if full:
            d["nucleus"] = masks[ri, ci]
        d.to_csv(os.path.join(T, f"soma_{n}_{k}.csv"), index=False)
    pd.DataFrame([dict(image=n, tissue_mm2=tis.sum() * PX * PX / 1e6, area_mm2=ana.sum() * PX * PX / 1e6,
                       edge_in_field=bool(outside.any()), channels=int(im.shape[0]))]).to_csv(fa, index=False)
    print(f"{n}: {time.time() - t0:.0f} s", flush=True)
