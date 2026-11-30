"""Step 4. Counting rules and densities (cells/mm2 of in-column tissue).
Counted cell = candidate in the column, >= 30 um below the pia, compact (aspect >= 0.35) and
  OLIG2: DoG ratio > 1.5, area >= 12 px, not on an OLIG2-channel vessel (AF488 labels vessels):
         vessel = elongated component > 1.5x local background, major axis >= 25 px, minor/major <= 0.35
  S100B: DoG ratio > 2.0, area >= 12 px
  IBA1 : DoG ratio > 1.5, area >= 20 px (a microglial soma; smaller peaks sit on processes / speckle)
Rules were set by eye on overlays of WT_M1_S2_R1 and KO_M1_S2_R1 (qc/cells_calls_v2.png), the same for
every field and blind to the genotype in the sense that one rule applies to all; SENS=lo/hi scale the
DoG thresholds by 0.67 / 1.33 for the sensitivity analysis.
Outputs tables/density_bins<_sens>.csv (field x 50 um bin, 0-750 um), density_fields<_sens>.csv
(whole column 30-750 um), and the mouse means."""
import os, glob, numpy as np, pandas as pd
from scipy import ndimage as ndi
from gliolib import *; from measure_lib import local_pct
T = os.path.join(ROOT, "tables"); SENS = os.environ.get("SENS", ""); f = {"lo": 0.67, "hi": 1.33}.get(SENS, 1.0)
RULE = {"OLIG2": (1.5 * f, 12), "S100B": (2.0 * f, 12), "IBA1": (1.5 * f, 20)}
EDGES = np.arange(0, 751, 50.0); PIA = 30.0

def olig2_vessels(n):
    fn = os.path.join(CACHE, f"ves_OLIG2_{n}.npy")
    if os.path.exists(fn): return np.load(fn)
    im = load(n); x = im[1]; tis = tissue_mask(im); bg = np.maximum(local_pct(x, tis), 1)
    lab, nl = ndi.label((ndi.gaussian_filter(x, 1) > 1.5 * bg) & tis); keep = np.zeros(nl + 1, bool)
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        yy, xx = np.nonzero(lab[sl] == i)
        if len(yy) < 25: continue
        ev = np.sort(np.linalg.eigvalsh(np.cov(np.vstack([yy, xx])) + 1e-6 * np.eye(2)))
        keep[i] = 4 * np.sqrt(ev[1]) >= 25 and np.sqrt(ev[0] / ev[1]) <= 0.35
    m = ndi.binary_dilation(keep[lab], iterations=2); np.save(fn, m); return m

rows, frows = [], []
for fcsv in sorted(glob.glob(os.path.join(T, "colarea_*.csv"))):
    n = os.path.basename(fcsv)[8:-4]; ca = pd.read_csv(fcsv)
    lo = ca.depth_lo.values; a10 = ca.area_mm2.values
    full10 = 400e-3 * 10e-3                                  # a complete 10 um slice of the 400 um column
    for k, (t, amin) in RULE.items():
        fc = os.path.join(T, f"cells_{n}_{k}.csv")
        if not os.path.exists(fc): continue
        s = pd.read_csv(fc)
        ok = s.in_column & (s.depth_um >= PIA) & (s.depth_um < EDGES[-1]) & (s.dog > t) & (s.area >= amin) & (s.aspect >= 0.35)
        if k == "OLIG2":
            vm = olig2_vessels(n); ok &= ~vm[s.row.astype(int), s.col.astype(int)]
        z = s.depth_um[ok].values
        for b0, b1 in zip(EDGES[:-1], EDGES[1:]):
            sel = (lo >= max(b0, PIA) - 1e-9) & (lo < b1)
            area = a10[sel].sum(); full = full10 * sel.sum()
            cnt = ((z >= max(b0, PIA)) & (z < b1)).sum()
            rows.append(dict(image=n, mouse=n[:5], geno="WT" if n.startswith("WT") else "dCKO", marker=k,
                             depth_um=(b0 + b1) / 2, count=cnt, area_mm2=area, coverage=area / full if full else 0,
                             density=cnt / area if area > 0 and area >= 0.5 * full else np.nan))
        sel = (lo >= PIA) & (lo < EDGES[-1]); A = a10[sel].sum()
        frows.append(dict(image=n, mouse=n[:5], geno="WT" if n.startswith("WT") else "dCKO", marker=k,
                          count=len(z), area_mm2=A, density=len(z) / A))
suf = f"_{SENS}" if SENS else ""
b = pd.DataFrame(rows); b.to_csv(os.path.join(T, f"density_bins{suf}.csv"), index=False)
fd = pd.DataFrame(frows); fd.to_csv(os.path.join(T, f"density_fields{suf}.csv"), index=False)
mb = b.groupby(["geno", "mouse", "marker", "depth_um"]).density.mean().reset_index(); mb.to_csv(os.path.join(T, f"density_bins_mouse{suf}.csv"), index=False)
mf = fd.groupby(["geno", "mouse", "marker"]).density.mean().reset_index(); mf.to_csv(os.path.join(T, f"density_fields_mouse{suf}.csv"), index=False)
print(mf.pivot_table(index=["geno", "mouse"], columns="marker", values="density").round(0).to_string())
