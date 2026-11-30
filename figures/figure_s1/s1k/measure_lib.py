"""Per-nucleus measurements for the glia markers.
For every Hoechst nucleus and marker: mean inside the nucleus, mean in a perinuclear ring (3 px =
2.6 um outside the nucleus, excluding other nuclei), and the local background (20th percentile of
non-nuclear tissue pixels in a 64 px window, as in the layer analysis). OLIG2 is read in the nucleus,
S100B and IBA1 in the ring (cytoplasmic markers)."""
import numpy as np
from scipy import ndimage as ndi
STEP, WIN, PCT, RING = 16, 64, 20, 3

def local_pct(x, elig):
    H, W = x.shape; ys = np.arange(0, H, STEP); xs = np.arange(0, W, STEP)
    G = np.full((len(ys), len(xs)), np.nan)
    for i, y in enumerate(ys):
        for j, xx in enumerate(xs):
            sl = (slice(max(0, y - WIN // 2), y + WIN // 2), slice(max(0, xx - WIN // 2), xx + WIN // 2))
            v = x[sl][elig[sl]]
            if v.size >= 100: G[i, j] = np.percentile(v, PCT)
    idx = ndi.distance_transform_edt(np.isnan(G), return_distances=False, return_indices=True)
    G = ndi.gaussian_filter(G[tuple(idx)], 1)
    yy, xx = np.mgrid[0:H, 0:W]
    return ndi.map_coordinates(G, [yy / STEP, xx / STEP], order=1, mode="nearest")

def rings(masks, width=RING):
    """label image of perinuclear rings: each background pixel within `width` px of a nucleus gets
    that nucleus' label (nearest nucleus), other nuclei excluded."""
    d, idx = ndi.distance_transform_edt(masks == 0, return_indices=True)
    r = masks[idx[0], idx[1]]; r[(d == 0) | (d > width)] = 0
    return r

def measure(img, masks, tissue):
    """img (C, Y, X) with C = markers; returns dict of arrays per marker: nuc, ring, bg; plus ids, area, centroids."""
    ids = np.unique(masks); ids = ids[ids > 0]
    rg = rings(masks)
    elig = tissue & (ndi.binary_dilation(masks > 0, iterations=2) == 0)
    cy, cx = np.array(ndi.center_of_mass(np.ones_like(masks), masks, ids)).T
    ri, ci = cy.round().astype(int), cx.round().astype(int)
    out = dict(id=ids, area=ndi.sum(np.ones_like(masks), masks, ids), row=cy, col=cx)
    for k, x in img.items():
        bg = local_pct(x, elig)
        out[k + "_nuc"] = ndi.mean(x, masks, ids); out[k + "_ring"] = ndi.mean(x, rg, ids); out[k + "_bg"] = bg[ri, ci]
    return out
