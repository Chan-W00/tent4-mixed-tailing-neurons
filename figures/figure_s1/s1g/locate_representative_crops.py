"""Verification only (not part of making the panel): locate the 234 x 234 px representative crops of
Figure S1G inside their source nd2 fields. The crops were made by the experimenter in ImageJ 1.54p
(maximum projection, rotation, crop, channel split); this script finds the rotation and position by
normalised cross-correlation of the Hoechst crop against the Hoechst MIP rotated in 3-degree steps,
then 0.25-degree steps around the best angle (scipy.ndimage.rotate, reshape=True, bilinear).
Usage: python locate_representative_crops.py <field.nd2> <C1-...tif>
Result (2026-10-23): WT_Mouse3_Section1_ROI1 -10.0 deg, r = 0.997, crop centre x 440 / y 509 px of the 1024-px MIP;
dCKO_Mouse1_Section2_ROI2 -29.75 deg, r = 0.977, centre x 408 / y 518 px (angle sign = scipy.ndimage.rotate)."""
import nd2, numpy as np, sys
from PIL import Image
from skimage.feature import match_template
from scipy.ndimage import rotate
R = r"DATA_ROOT/inputs/F/[2026.08.03] NeuN counting l 20X l 488_NeuN_594_MAP2"
n, t = sys.argv[1], sys.argv[2]
mip = nd2.imread(R + "/" + n).max(0).astype(float)[0]          # Z C Y X -> channel 0 = Hoechst (DAPI)
T = np.asarray(Image.open(R + "/Representative_image/" + t).convert("RGB")).astype(float).max(2)
def score(ang):
    res = match_template(rotate(mip, ang, reshape=True, order=1), T)
    return res.max(), ang, np.unravel_index(res.argmax(), res.shape)
best = max(score(a) for a in np.arange(-180, 180, 3))
best = max(score(a) for a in np.arange(best[1] - 3, best[1] + 3.01, 0.25))
Y, X = np.mgrid[0:mip.shape[0], 0:mip.shape[1]].astype(float)
cy, cx = best[2][0] + T.shape[0] // 2, best[2][1] + T.shape[1] // 2
print(f"angle {best[1]} r {best[0]:.3f} centre x {rotate(X, best[1], reshape=True, order=1)[cy, cx]:.0f} "
      f"y {rotate(Y, best[1], reshape=True, order=1)[cy, cx]:.0f}")
