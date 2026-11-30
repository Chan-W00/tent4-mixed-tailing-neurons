"""Soma detection for the cytoplasmic markers (S100B, IBA1) directly in the marker channel.
signal = Gaussian(sigma 1.5 px) - Gaussian(sigma 8 px), divided by the local background (20th percentile of
tissue pixels, 64 px window). Candidate somata = local maxima (11 px footprint, i.e. >= 4.7 um apart) of the
smoothed signal whose ratio exceeds a threshold; the connected region above half of that maximum must be
compact (not a vessel/process): area >= 12 px and minor/major axis >= 0.35."""
import numpy as np
from scipy import ndimage as ndi
from measure_lib import local_pct

def soma_candidates(x, tissue):
    g1 = ndi.gaussian_filter(x, 1.5); g2 = ndi.gaussian_filter(x, 8)
    bg = np.maximum(local_pct(x, tissue), 1)
    r = (g1 - g2) / bg
    pk = np.argwhere((g1 == ndi.maximum_filter(g1, size=11)) & tissue & (r > 0.2))
    rows = []
    for y, xx in pk:
        y0, y1, x0, x1 = max(0, y - 12), y + 13, max(0, xx - 12), xx + 13
        sub = g1[y0:y1, x0:x1]; half = bg[y, xx] + 0.5 * (g1[y, xx] - bg[y, xx])
        lab, _ = ndi.label(sub > half); l = lab[y - y0, xx - x0]
        if l == 0: continue
        yy, xs = np.nonzero(lab == l); area = len(yy)
        if area >= 3:
            ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([yy, xs])) + 1e-6 * np.eye(2))); asp = np.sqrt(ev[0] / ev[1])
        else: asp = 0
        rows.append((y, xx, r[y, xx], g1[y, xx] / bg[y, xx], area, asp))
    return np.array(rows).reshape(-1, 6)   # row, col, dog_ratio, peak/bg, area, aspect
