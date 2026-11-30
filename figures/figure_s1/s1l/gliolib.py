"""Shared helpers for the P5 glia analysis (Hoechst, OLIG2, S100B, IBA1).
Raw data: Desktop/[2026.09.28]_TENT4_Gliogenesis/*.nd2 (read only). KO_M2 files hold only AF647 (IBA1)."""
import os, glob, numpy as np
from scipy import ndimage as ndi
PX = 0.857465230497065
RAW = os.environ.get("GLIA_RAW", r"DATA_ROOT\inputs\Desktop\[2026.09.28]_TENT4_Gliogenesis")
ROOT = os.environ.get("GLIA_OUT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_rebuild"))   # archive 2026-10-23: default was the panel folder itself
CACHE = os.path.join(ROOT, "cache")
CH = ["Hoechst", "OLIG2", "S100B", "IBA1"]
NAMES = {"DAPI": "Hoechst", "AF488": "OLIG2", "TRITC": "S100B", "AF647": "IBA1"}

def names(complete_only=True):
    ns = sorted(os.path.basename(f)[:-4] for f in glob.glob(os.path.join(CACHE, "*.npy")) if os.path.basename(f)[:3] in ("WT_", "KO_"))
    return [n for n in ns if not complete_only or load(n).shape[0] == 4]

def load(name):
    return np.load(os.path.join(CACHE, name + ".npy"), mmap_mode="r").astype(np.float32)

def vignette_profile():
    """radial shading per channel from all complete fields (80th percentile per 25-px ring of the
    median-normalised signal), as in the layer analysis; cached in cache/vignette_radial.npy"""
    f = os.path.join(CACHE, "vignette_radial.npy")
    if os.path.exists(f): return np.load(f)
    yy, xx = np.mgrid[0:256, 0:256] * 4 + 1.5 - 511.5
    rb = (np.hypot(xx, yy) // 25).astype(int); nb = rb.max() + 1
    acc = [[[] for _ in range(nb)] for _ in range(4)]
    for n in names():
        im = load(n).reshape(4, 256, 4, 256, 4).mean(axis=(2, 4))
        for c in range(4):
            x = im[c] / np.median(im[c])
            for b in range(nb): acc[c][b].append(x[rb == b])
    prof = np.array([[np.percentile(np.concatenate(acc[c][b]), 80) for b in range(nb)] for c in range(4)])
    prof /= prof[:, :3].mean(1, keepdims=True); np.save(f, prof); return prof

def vignette(c):
    prof = vignette_profile()[c]; rc = (np.arange(len(prof)) + 0.5) * 25
    yy, xx = np.mgrid[0:1024, 0:1024] - 511.5
    return np.interp(np.hypot(xx, yy), rc, prof).astype(np.float32)

def tissue_mask(im, thr=0.12):
    """inside tissue: mean over the marker channels (OLIG2, S100B, IBA1; or IBA1 alone for KO_M2) of the
    smoothed signal / its field median > thr. Hoechst is left out: in this data set its background outside
    the section is ~0.5 of the tissue level. Outside tissue measures 0.03-0.07, tissue (incl. dim corners)
    >= 0.2 (checked on 6 fields, qc/tissue_A.png)."""
    chans = [1, 2, 3] if len(im) == 4 else [0]
    A = np.mean([ndi.gaussian_filter(im[c], 8) / np.median(ndi.gaussian_filter(im[c], 8)) for c in chans], 0)
    return A > thr

def pia_edge(im):
    """Pial edge pixels: boundary between tissue and the largest outside region that touches the image
    border. Returns (outside mask, edge pixel coordinates (row, col))."""
    tis = tissue_mask(im)
    lab, nl = ndi.label(~tis)
    if nl == 0: return np.zeros_like(tis), np.zeros((0, 2), int)
    border = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]])); border = border[border > 0]
    if not len(border): return np.zeros_like(tis), np.zeros((0, 2), int)
    sizes = ndi.sum(np.ones_like(lab), lab, border); out = lab == border[np.argmax(sizes)]
    edge = ndi.binary_dilation(out) & ~out
    edge[[0, -1], :] = False; edge[:, [0, -1]] = False
    return out, np.argwhere(edge)

def fit_pia(edge_rc):
    """Robust straight-line fit to the edge pixels (total least squares with iterative trimming).
    Returns (point on line (row, col), unit normal (row, col)) or None, plus the edge length in um."""
    if len(edge_rc) < 50: return None, len(edge_rc) * PX
    P = edge_rc.astype(float); keep = np.ones(len(P), bool)
    for _ in range(5):
        c = P[keep].mean(0); U, S, Vt = np.linalg.svd(P[keep] - c, full_matrices=False)
        nrm = Vt[1]; d = np.abs((P - c) @ nrm); s = max(np.median(d[keep]) * 3, 3); keep = d <= s
    length = np.ptp((P[keep] - c) @ Vt[0]) * PX
    return (c, nrm), length

def spot_density(x, lo_res=4):
    g1 = ndi.gaussian_filter(x, 2); g2 = ndi.gaussian_filter(x, 8); bg = ndi.gaussian_filter(x, 40) + 1e-3
    s = np.clip((g1 - g2) / bg, 0, None)
    return s.reshape(1024 // lo_res, lo_res, 1024 // lo_res, lo_res).mean(axis=(1, 3))

def content_angle(im, chans, step=1.0):
    """angle (deg, image coords: x = col, y = row) of the direction along which the channels' spot-density
    maps vary most (as layerlib.depth_angle2 in the layer analysis); undirected, 0-180."""
    lo = np.stack([ndi.gaussian_filter(spot_density(im[c]), 4) for c in chans])
    lo = (lo - lo.mean((1, 2), keepdims=True)) / lo.std((1, 2), keepdims=True)
    n0 = lo.shape[1]; yy, xx = np.mgrid[0:n0, 0:n0] - (n0 - 1) / 2; best = (-1, 0)
    for phi in np.arange(0, 180, step):
        t = np.deg2rad(phi); d = np.round(xx * np.cos(t) + yy * np.sin(t)).astype(int).ravel(); d -= d.min()
        cnt = np.bincount(d); ok = cnt > n0 // 6
        s = sum((np.bincount(d, c.ravel())[ok] / cnt[ok]).std() for c in lo)
        if s > best[0]: best = (s, phi)
    return best[1]
