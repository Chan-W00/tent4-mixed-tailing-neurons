"""Step 9. The chosen representative pair (user, 2026-09-29: candidate 2 of the Hoechst-matched list =
WT_M2_S2_R2 -6 deg / KO_M1_S2_R1 -9 deg) -> panel glia_images, and in representative/:
the source nd2, the full-field MIP TIFF, a Fiji polygon ROI of the rotated crop (+ corner CSV and an
overview PNG), and OME-TIFFs (0.857 um/px in x and y; nothing rescaled):
  <grp>_<name>_raw_4ch / raw_<channel>   uint16 raw intensities of the rotated crop
  <grp>_<name>_display_<channel> / display_Merged   RGB uint8 exactly as in the panel"""
import os, json, shutil, subprocess, sys, numpy as np, pandas as pd, tifffile, roifile
from scipy import ndimage as ndi
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from gliolib import *
from rigid import rigid_frame, rigid_sample, rigid_corners
T = os.path.join(ROOT, "tables"); OUT = os.path.join(ROOT, "representative"); os.makedirs(os.path.join(OUT, "ome"), exist_ok=True)
rc = pd.read_csv(os.path.join(T, "rep_crops.csv")); pr = pd.read_csv(os.path.join(T, "rep_pairs_hoechst.csv")).sort_values("hoechst").reset_index(drop=True)
PICK = ("WT_M2_S2_R2", -6, "KO_M1_S2_R1", -9)
sel = pr[(pr.WT == PICK[0]) & (pr.WT_delta == PICK[1]) & (pr.dCKO == PICK[2]) & (pr.dCKO_delta == PICK[3])].iloc[0]
iw, ik = int(sel.WT_i), int(sel.dCKO_i)
json.dump(dict(WT_row=iw, dCKO_row=ik, **{k: (v.item() if hasattr(v, "item") else v) for k, v in sel.items()}),
          open(os.path.join(T, "representative_final.json"), "w"), indent=1, default=str)
subprocess.run([sys.executable, os.path.join(os.path.dirname(os.path.abspath(__file__)), "07_panel_images.py"), str(iw), str(ik), "glia_images"], check=True)
rng = json.load(open(os.path.join(ROOT, "panels", "glia_images_display_ranges.json")))
W = int(round(150 / PX)); NZ = int(round(780 / PX)); CH4 = ["Hoechst", "OLIG2", "S100B", "IBA1"]
RGB = {"Hoechst": (0.1, 0.35, 1.0), "OLIG2": (0.0, 1.0, 0.0), "S100B": (1.0, 0.0, 0.0), "IBA1": (0.75, 0.75, 0.75)}
MD = dict(PhysicalSizeX=PX, PhysicalSizeXUnit="µm", PhysicalSizeY=PX, PhysicalSizeYUnit="µm")
def write(p, a, axes, names=None, rgb=False):
    md = dict(MD, axes=axes)
    if names: md["Channel"] = {"Name": names}
    tifffile.imwrite(p, a, ome=True, photometric="rgb" if rgb else "minisblack", metadata=md, resolution=(1e4 / PX, 1e4 / PX), resolutionunit="CENTIMETER")
for grp, i in (("WT", iw), ("dCKO", ik)):
    r = rc.loc[i]; n = r.image; im = load(n)
    shutil.copy2(os.path.join(RAW, n + ".nd2"), os.path.join(OUT, n + ".nd2"))
    tifffile.imwrite(os.path.join(OUT, f"{n}_MIP.tif"), im.astype(np.uint16), imagej=True, resolution=(1 / PX, 1 / PX), metadata={"axes": "CYX", "unit": "um", "Labels": CH4})
    u = np.array([r.u_row, r.u_col]); v = np.array([-u[1], u[0]])
    C, u2, v2 = rigid_frame(u, v, r.l0, r.pia_a, r.pia_b)          # rigid crop: rotation + translation only
    raw = rigid_sample(im, C, u2, v2, W, NZ)[0]
    poly = rigid_corners(C, u2, v2, W, NZ)[:, ::-1]                 # (x, y): a true rectangle in the field
    roi = roifile.ImagejRoi.frompoints(poly); roi.roitype = roifile.ROI_TYPE.POLYGON; roi.name = f"{n}_crop"; roi.tofile(os.path.join(OUT, f"{n}_crop.roi"))
    np.savetxt(os.path.join(OUT, f"{n}_crop_polygon_xy_px.csv"), poly, delimiter=",", header="x,y (field pixels; pia-left, pia-right, bottom-right, bottom-left)", comments="")
    fig = plt.figure(figsize=(4, 4)); a = fig.add_axes([0, 0, 1, 1])
    nz = lambda x: np.clip((x - np.percentile(x, 1)) / (np.percentile(x, 99.5) - np.percentile(x, 1)), 0, 1)
    a.imshow(np.stack([nz(im[2]), nz(im[1]), nz(im[0])], -1)); a.plot(*np.vstack([poly, poly[:1]]).T, color="white", lw=1); a.set_axis_off()
    fig.savefig(os.path.join(OUT, f"{n}_crop_overview.png"), dpi=256); plt.close(fig)
    tag = f"{grp}_{n}"; write(os.path.join(OUT, "ome", f"{tag}_raw_4ch.ome.tif"), raw.round().clip(0, 65535).astype(np.uint16), "CYX", CH4)
    merged = np.zeros((NZ, W, 3))
    for c, ch in enumerate(CH4):
        write(os.path.join(OUT, "ome", f"{tag}_raw_{ch}.ome.tif"), raw[c].round().clip(0, 65535).astype(np.uint16), "YX", [ch])
        lo, hi = rng[n][ch]; x = np.clip((raw[c] - lo) / (hi - lo), 0, 1)[..., None] * np.array(RGB[ch]); merged += x
        write(os.path.join(OUT, "ome", f"{tag}_display_{ch}.ome.tif"), (x * 255).round().astype(np.uint8), "YXS", rgb=True)
    write(os.path.join(OUT, "ome", f"{tag}_display_Merged.ome.tif"), (np.clip(merged, 0, 1) * 255).round().astype(np.uint8), "YXS", rgb=True)
print(sorted(os.listdir(OUT)), len(os.listdir(os.path.join(OUT, "ome"))), "OME files")
