"""In-field column area per relative-depth bin, leaving out the pial surface zone
(first PIA_EXCL_UM below the pia: meninges/pia mater, non-specifically stained in all channels).
Overwrites tables/area_<name>.csv; 08_quantify drops nuclei in the same zone."""
import os, json, numpy as np, pandas as pd
from layerlib import *
PIA_EXCL_UM = 30; NBIN = 10
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
for n in names():
    r = R[n]
    if r["l0"] is None: continue
    s = np.load(os.path.join(ROOT, "cache", "seg", n + ".npz")); d = s["d"]; lat = s["lat"]
    col, dd = straighten(load(n)[:1], r["phi"], l0=r["l0"], width=len(lat))
    infield = np.isfinite(col[0][(dd >= d[0] - 0.5) & (dd <= d[-1] + 0.5)])
    pia, wm = s["pia_l"], s["wm_l"]; W = r["width"]
    rel = (d[:, None] - pia[None, :]) / (wm - pia)[None, :]
    keep = (np.abs(lat) <= W / 2)[None, :] & (rel >= 0) & (rel < 1) & ((d[:, None] - pia[None, :]) * PX >= PIA_EXCL_UM)
    b = np.floor(rel * NBIN).astype(int)
    rows = [dict(image=n, bin=k + 1, area_mm2=(keep & infield & (b == k)).sum() * PX * PX / 1e6,
                 full_mm2=(keep & (b == k)).sum() * PX * PX / 1e6) for k in range(NBIN)]
    pd.DataFrame(rows).to_csv(os.path.join(ROOT, "tables", f"area_{n}.csv"), index=False)
print("done")
