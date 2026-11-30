"""Rigid (rotation + translation only) crop sampling, replacing the column-wise shift used before.
Earlier crops put each image column's top on the fitted pia line by shifting the columns by pia_a px per
px across the width - a SHEAR (10 deg in the glia crops, 3.5 deg in the layer crops): the crop was a
parallelogram in the field, made into a rectangle. Here the crop is a true rectangle in the field: its
depth axis is turned to be exactly perpendicular to the fitted pia line, its top edge lies on that line,
and pixels are only rotated and translated (bilinear resampling, 0.857 um/px kept in both directions)."""
import numpy as np
from scipy import ndimage as ndi

def rigid_frame(u, v, l0, pia_a, pia_b):
    """u, v: depth / lateral unit vectors (row, col) of the old crop; pia depth(s) = pia_b + pia_a * s at
    lateral offset s from l0 (px). Returns centre of the pia edge C, new depth axis u2, new lateral axis v2."""
    t = pia_a * u + v; v2 = t / np.linalg.norm(t)
    u2 = u - pia_a * v; u2 = u2 / np.linalg.norm(u2)
    C = pia_b * u + l0 * v
    return C, u2, v2

def rigid_sample(img, C, u2, v2, W, NZ, order=1):
    s = np.arange(W) - (W - 1) / 2; z = np.arange(NZ)
    P = C[None, None, :] + z[:, None, None] * u2 + s[None, :, None] * v2
    return np.stack([ndi.map_coordinates(c, [P[..., 0], P[..., 1]], order=order) for c in img]), P

def rigid_corners(C, u2, v2, W, NZ):
    h = (W - 1) / 2
    return np.array([C - h * v2, C + h * v2, C + h * v2 + (NZ - 1) * u2, C - h * v2 + (NZ - 1) * u2])
