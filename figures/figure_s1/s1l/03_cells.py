"""Step 3. Per field: depth geometry and marker-cell candidates in each marker's own channel.
Geometry: depth axis angle from the image content (content_angle; agrees with the normal of the pial edge
within ~6 deg wherever >= 110 um of edge is visible), pointing away from the section edge; the pia line is
perpendicular to it through the median projection of the pial-edge pixels. Column: 400 um wide, centred on
the midpoint of the pial edge, 0-800 um deep, in original pixels (no resampling).
Candidates: soma_lib.soma_candidates in the OLIG2, S100B and IBA1 channels (IBA1 only for KO_M2); a
candidate is flagged `vessel` when it lies on an elongated bright structure of that channel (major axis
>= 30 px, minor/major <= 0.3, > 2x local background).
Writes tables/cells_<name>_<marker>.csv (row, col, dog, area, aspect, vessel, depth_um, lat_um, in_column)
and tables/geometry.csv, tables/colarea_<name>.csv (in-field tissue area per 10 um depth slice)."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
from gliolib import *; from soma_lib import soma_candidates; from measure_lib import local_pct
T = os.path.join(ROOT, "tables"); COL_W_UM = 400.0; MAXD = 800.0; PIA_EXCL_UM = 30

def vessel_mask(x, tis):
    bg = np.maximum(local_pct(x, tis), 1); v = (ndi.gaussian_filter(x, 1) > 2 * bg) & tis
    lab, nl = ndi.label(v); keep = np.zeros(nl + 1, bool)
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        yy, xx = np.nonzero(lab[sl] == i)
        if len(yy) < 30: continue
        ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])) + 1e-6 * np.eye(2)))
        keep[i] = 4 * np.sqrt(ev[1]) >= 30 and np.sqrt(ev[0] / ev[1]) <= 0.3
    return ndi.binary_dilation(keep[lab], iterations=2)

geo = []
for n in names(False):
    im = load(n); full = im.shape[0] == 4; tis = tissue_mask(im)
    out, e = pia_edge(im)
    phi = content_angle(im, [0, 1, 2, 3] if full else [0]); t = np.deg2rad(phi)
    u = np.array([np.sin(t), np.cos(t)])                 # (row, col) unit vector of the depth axis
    if len(e) and ((e - e.mean(0)) @ u).mean() is not None:
        # point u away from the outside region
        oc = np.argwhere(out).mean(0) if out.any() else e.mean(0)
        if (e.mean(0) - oc) @ u < 0: u = -u
    v = np.array([-u[1], u[0]])
    rr, cc = np.mgrid[0:1024, 0:1024]; P = np.stack([rr, cc], -1).astype(float)
    d0 = np.median(e @ u); l0 = np.median(e @ v)
    depth = (P @ u - d0) * PX; lat = (P @ v - l0) * PX
    incol = (np.abs(lat) <= COL_W_UM / 2) & (depth >= 0) & (depth < MAXD) & tis & ~out
    # area per 10 um slice (in column, in tissue), excluding nothing here; the pial zone is dropped later
    edges = np.arange(0, MAXD + 1, 10.0)
    a = np.histogram(depth[incol], edges)[0] * PX * PX / 1e6
    pd.DataFrame(dict(image=n, depth_lo=edges[:-1], area_mm2=a)).to_csv(os.path.join(T, f"colarea_{n}.csv"), index=False)
    chans = {"OLIG2": 1, "S100B": 2, "IBA1": 3} if full else {"IBA1": 0}
    for k, c in chans.items():
        s = soma_candidates(im[c], tis)
        d = pd.DataFrame(s, columns=["row", "col", "dog", "peak_bg", "area", "aspect"]); d.insert(0, "image", n)
        vm = vessel_mask(im[c], tis); ri, ci = d.row.astype(int).values, d.col.astype(int).values
        d["vessel"] = vm[ri, ci]; d["depth_um"] = depth[ri, ci]; d["lat_um"] = lat[ri, ci]; d["in_column"] = incol[ri, ci]
        d.to_csv(os.path.join(T, f"cells_{n}_{k}.csv"), index=False)
    geo.append(dict(image=n, phi=phi, u_row=u[0], u_col=u[1], d0=d0, l0=l0, edge_px=len(e),
                    col_area_mm2=a.sum(), max_depth_in_col=float(depth[incol].max())))
    print(n, round(phi, 1), f"column area {a.sum():.3f} mm2", flush=True)
pd.DataFrame(geo).to_csv(os.path.join(T, "geometry.csv"), index=False)
