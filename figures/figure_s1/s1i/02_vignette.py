"""Step 2. Radial shading profile per channel -> rebuilt/cache/vignette_radial.npy (4 x 29 rings).
For each 25-px ring around the field centre: the 80th percentile, over all 34 fields, of the 4x4
block-averaged signal divided by its field median; normalised to the innermost three rings.
layerlib.vignette() uses the TBR1 row (flat in the centre, i.e. not shaped by the layers)."""
import os, numpy as np
from layerlib import *
yy, xx = np.mgrid[0:256, 0:256] * 4 + 1.5 - 511.5
rb = (np.hypot(xx, yy) // 25).astype(int)
acc = {c: [[] for _ in range(rb.max() + 1)] for c in range(4)}
for n in names():
    im = load(n).reshape(4, 256, 4, 256, 4).mean(axis=(2, 4))
    for c in range(4):
        x = im[c] / np.median(im[c])
        for b in range(rb.max() + 1): acc[c][b].append(x[rb == b])
prof = np.zeros((4, rb.max() + 1))
for c in range(4):
    for b in range(rb.max() + 1):
        prof[c, b] = np.percentile(np.concatenate(acc[c][b]), 80)
prof /= prof[:, :3].mean(1, keepdims=True)
np.save(os.path.join(CACHE, "vignette_radial.npy"), prof)
print("corner/centre", prof[:, -1].round(2))
