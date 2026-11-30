"""Shared geometry for the cortical-column analysis.
Coordinates: x = column index, y = row index (full-res px, 0.857 um).
u = depth unit vector (pia -> white matter), v = lateral unit vector."""
import os, glob, numpy as np
from scipy import ndimage as ndi
PX = 0.857465230497065
ARCHIVE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
# Raw nd2 (archive 2026-10-23): env LAYER_RAW; default = where the input mirror is to hold a copy of
# the microscope acquisition directory (was a local copy of the .nd2 files).
RAW = os.environ.get("LAYER_RAW", os.path.join(r"DATA_ROOT\source",
                                               "_external_inputs", "F", "[2026.09.15]_TENT4_Cortical layer formation"))
# Everything the pipeline writes goes under ROOT (default code/rebuilt), never into the archived
# png/ svg/ pdf/ stats/ - so a re-run cannot overwrite the archived panels. LAYER_OUT=<dir> moves it.
# Archive 2026-10-23: default moved from code/rebuilt to <panel>/_rebuild.
ROOT = os.environ.get("LAYER_OUT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_rebuild"))
CACHE = os.path.join(ROOT, "cache")
for _d in ("cache", "cache/seg", "tables", "qc", "panels/png", "panels/svg", "panels/pdf"):
    os.makedirs(os.path.join(ROOT, _d), exist_ok=True)
CH = ["Hoechst", "TBR1", "CTIP2", "SATB2"]

def names():
    return [os.path.basename(f)[:-4] for f in sorted(glob.glob(os.path.join(CACHE, "*.npy"))) if os.path.basename(f)[:3] in ("WT_", "KO_")]

def load(name):
    return np.load(os.path.join(CACHE, name + ".npy")).astype(np.float32)

def depth_angle(im, step=1.0):
    """Angle phi (deg) of the depth axis: the projection direction along which the
    4-channel image, averaged within bins of d = x cos phi + y sin phi, varies most."""
    lo = im.reshape(4, 256, 4, 256, 4).mean(axis=(2, 4))
    lo = np.stack([ndi.gaussian_filter(c, 3) for c in lo])
    lo = (lo - lo.mean((1, 2), keepdims=True)) / lo.std((1, 2), keepdims=True)
    yy, xx = np.mgrid[0:256, 0:256] - 127.5
    best = (-1, 0)
    for phi in np.arange(0, 180, step):
        t = np.deg2rad(phi)
        d = np.round(xx * np.cos(t) + yy * np.sin(t)).astype(int).ravel()
        d -= d.min(); n = np.bincount(d)
        ok = n > 40
        s = sum((np.bincount(d, c.ravel())[ok] / n[ok]).std() for c in lo)
        if s > best[0]: best = (s, phi)
    phi = best[1]
    # depth points downward (dorsal pia at the top of every field)
    if np.sin(np.deg2rad(phi)) < 0 or (np.isclose(np.sin(np.deg2rad(phi)), 0) and np.cos(np.deg2rad(phi)) < 0):
        phi = (phi + 180) % 360
    return phi

def axes(phi):
    t = np.deg2rad(phi)
    u = np.array([np.cos(t), np.sin(t)])          # (x, y)
    v = np.array([-np.sin(t), np.cos(t)])
    return u, v

def straighten(im, phi, l0=0.0, width=350, center=(511.5, 511.5), order=1):
    """Resample a column of `width` px (lateral) along the depth axis through
    center + l0*v. Returns (C, depth, width) with NaN outside the field, and the depth axis (px)."""
    u, v = axes(phi)
    L = 1500
    d = np.arange(-L // 2, L // 2, 1.0)
    l = np.arange(width) - (width - 1) / 2 + l0
    D, Lg = np.meshgrid(d, l, indexing="ij")
    X = center[0] + D * u[0] + Lg * v[0]
    Y = center[1] + D * u[1] + Lg * v[1]
    inside = (X >= 0) & (X <= 1023) & (Y >= 0) & (Y <= 1023)
    out = np.stack([ndi.map_coordinates(c, [Y, X], order=order, cval=np.nan) for c in im])
    out[:, ~inside] = np.nan
    return out, d

def vignette():
    """Radial shading V(r) (1 at the centre), from the 80th-percentile TBR1 level per 25-px
    radius ring over all 34 fields (qc: cache/vignette_radial.npy). TBR1 is used because its
    ring profile is flat in the centre, i.e. not shaped by the layers."""
    prof = np.load(os.path.join(CACHE, "vignette_radial.npy"))[1]
    rc = (np.arange(len(prof)) + 0.5) * 25
    yy, xx = np.mgrid[0:1024, 0:1024] - 511.5
    return np.interp(np.hypot(xx, yy), rc, prof).astype(np.float32)

def tissue_mask(im, thr=0.3):
    """Inside tissue: the mean over the 4 channels of (smoothed, shading-corrected signal /
    its field median) exceeds thr. Outside the section this is 0.04-0.11 in every field,
    tissue - including the cell-poor layer I and dim corners - is >= 0.54."""
    V = vignette(); A = 0
    for c in im:
        h = ndi.gaussian_filter(c, 6) / V; A = A + h / np.median(h) / len(im)
    return A > thr

def spot_density(im, lo_res=4):
    """Vignetting-robust 'nuclear signal' per channel: band-pass (DoG 2-8 px) divided by the
    local background (sigma 40 px), clipped at 0, block-averaged by lo_res. Multiplicative
    shading cancels in the ratio."""
    out = []
    for c in im:
        g1 = ndi.gaussian_filter(c, 2); g2 = ndi.gaussian_filter(c, 8)
        bgd = ndi.gaussian_filter(c, 40) + 1e-3
        s = np.clip((g1 - g2) / bgd, 0, None)
        out.append(s.reshape(1024 // lo_res, lo_res, 1024 // lo_res, lo_res).mean(axis=(1, 3)))
    return np.stack(out)

def depth_angle2(im, step=1.0, sd=None):
    """Depth-axis angle from spot-density maps. Sign: depth points toward TBR1 (layer VI)."""
    if sd is None: sd = spot_density(im)
    n0 = sd.shape[1]
    lo = np.stack([ndi.gaussian_filter(c, 4) for c in sd])
    lo = (lo - lo.mean((1, 2), keepdims=True)) / lo.std((1, 2), keepdims=True)
    yy, xx = np.mgrid[0:n0, 0:n0] - (n0 - 1) / 2
    best = (-1, 0)
    for phi in np.arange(0, 180, step):
        t = np.deg2rad(phi)
        d = np.round(xx * np.cos(t) + yy * np.sin(t)).astype(int).ravel()
        d -= d.min(); n = np.bincount(d); ok = n > n0 // 6
        s = sum((np.bincount(d, c.ravel())[ok] / n[ok]).std() for c in lo[1:])
        if s > best[0]: best = (s, phi)
    phi = best[1]; t = np.deg2rad(phi)
    d = xx * np.cos(t) + yy * np.sin(t)
    if (d * lo[1]).sum() < 0: phi = (phi + 180) % 360
    return phi

def column_profiles(im, phi, l0, width, sd=None):
    """Straightened column + per-depth profiles (1 px = 0.857 um along depth).
    tissue: fraction of in-field px with smoothed Hoechst above the tissue threshold
    tbr1:   TBR1 spot density (vignetting-robust); cover: fraction of the width inside the field."""
    if sd is None: sd = spot_density(im, lo_res=1)
    stack = np.stack([tissue_mask(im).astype(np.float32), sd[1]])
    col, d = straighten(stack, phi, l0=l0, width=width, order=1)
    cover = np.isfinite(col[0]).mean(1)
    with np.errstate(invalid="ignore"):
        tissue = np.nanmean(col[0], 1); tbr1 = np.nanmean(col[1], 1)
    return d, cover, tissue, tbr1

def find_edges(d, cover, tissue, tbr1, min_cover=0.15, min_thick_um=600):
    """Half-maximum edges, read where >= min_cover of the column width is inside the field.
    Pia = first depth (from the top) where the tissue fraction crosses 0.5, with observed
          non-tissue (< 0.5) above it.
    WM  = lower half-maximum of the TBR1 (layer VI) band: below the TBR1 maximum of the deep
          half, the first depth where smoothed TBR1 density falls under half of that maximum."""
    ok = cover >= min_cover
    ts = ndi.uniform_filter1d(np.nan_to_num(tissue), 5)
    t1 = ndi.uniform_filter1d(np.nan_to_num(tbr1), 25)
    idx = np.where(ok)[0]
    if len(idx) < 50: return None, None
    i0, i1 = idx[0], idx[-1]
    pia = wm = None
    for i in range(i0 + 1, i1):
        if ts[i] >= 0.5 and ts[i - 1] < 0.5 and ts[i0:i].min() < 0.3:
            pia = i; break
    if pia is None: return None, None
    lo = pia + int(min_thick_um / PX) // 2
    if lo >= i1: return pia, None
    k = lo + int(np.argmax(t1[lo:i1 + 1])); half = 0.5 * t1[k]
    below = np.where(t1[k:i1 + 1] < half)[0]
    if len(below) and (k + below[0] - pia) * PX >= min_thick_um: wm = k + below[0]
    return pia, wm

def find_column(im, width_um=200, sd=None):
    """Depth angle, then the lateral offset l0 (step 20 px) whose column shows both the pia
    and the TBR1 lower edge; among those, the one closest to the field centre."""
    if sd is None: sd = spot_density(im, lo_res=1)
    phi = depth_angle2(im, sd=sd.reshape(4, 256, 4, 256, 4).mean(axis=(2, 4)))
    W = int(round(width_um / PX))
    cands = []
    for l0 in range(-400, 401, 20):
        d, cover, tissue, tbr1 = column_profiles(im, phi, l0, W, sd=sd)
        pia, wm = find_edges(d, cover, tissue, tbr1)
        if pia is not None and wm is not None:
            cands.append((abs(l0), l0, d[pia], d[wm]))
    if not cands:
        return dict(phi=phi, l0=None, pia=None, wm=None, width=W, n_ok=0)
    cands.sort()
    _, l0, p, w = cands[0]
    return dict(phi=float(phi), l0=float(l0), pia=float(p), wm=float(w), width=W, n_ok=len(cands),
                l0_range=[float(min(c[1] for c in cands)), float(max(c[1] for c in cands))])

def fit_edge_lines(rows, k=2.5):
    """rows: (l0 px, pia um, wm um, thick um) from 04_edge_stability. Robust straight lines
    pia(l), wm(l) in px (iterative rejection of |resid| > k * 1.4826 * MAD, floor 5 um).
    Returns two (slope, intercept) pairs; slope 0 if < 3 offsets."""
    a = np.array(rows, float); l = a[:, 0]
    res = []
    for col in (1, 2):
        y = a[:, col] / PX; m = np.ones(len(y), bool)
        if len(y) < 3:
            res.append((0.0, float(np.median(y)))); continue
        for _ in range(10):
            p = np.polyfit(l[m], y[m], 1); r = y - np.polyval(p, l)
            s = max(1.4826 * np.median(np.abs(r[m] - np.median(r[m]))), 5 / PX)
            m2 = np.abs(r) <= k * s
            if m2.sum() < 3 or (m2 == m).all(): break
            m = m2
        res.append((float(p[0]), float(p[1])))
    return res
