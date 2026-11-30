"""Step 12. Files behind the representative image panel, written to <ROOT>/representative/.
The two crops are those of tables/representative_crops_um.json (chosen in 23_search_outside_band.py):
each is a 150 um wide column rotated to angle phi, running from its own pia line to 780 um below it.
Images are never rescaled: every file keeps the acquisition pixel size (0.857 um in x and y).
Run after 18_panel_images_um.py, whose per-image display ranges are copied into the panel TIFFs.
  <name>.nd2                         the original acquisition the crop was taken from (copy of raw/)
  <name>_MIP.tif                     full field, max projection, 4 x uint16, 0.857 um/px (ImageJ)
  <name>_crop.roi                    ImageJ polygon ROI of the crop on that field (open in Fiji
                                     with the MIP or the nd2, then ROI Manager > Open)
  <name>_crop_polygon_xy_px.csv      the same four corners in field pixels
  <name>_crop_overview.png           the field with the crop outlined
  <name>_crop_straight.tif           the crop rotated upright, raw intensities, uint16, 0.857 um/px
  <name>_crop_panel.tif              exactly the strip in the panel: shading-corrected, float32,
                                     0.857 um/px, with the panel's LUTs and display ranges
All TIFFs are ImageJ hyperstacks (C, Y, X) calibrated in um."""
import os, json, shutil, numpy as np, tifffile, roifile
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from layerlib import *
import importlib.util
sp21 = importlib.util.spec_from_file_location("p21", os.path.join(os.path.dirname(os.path.abspath(__file__)), "21_search_rotated.py"))
p21 = importlib.util.module_from_spec(sp21); sp21.loader.exec_module(p21)
OUT = os.path.join(ROOT, "representative"); os.makedirs(OUT, exist_ok=True)
rep = json.load(open(os.path.join(ROOT, "tables", "representative_crops_um.json")))
ranges_json = json.load(open(os.path.join(ROOT, "panels", "cortex_layer_images_display_ranges.json")))
W = int(rep["width_px"]); NZ = int(round(rep["crop_um"] / PX)); V = vignette()
COLORS = [(0.1, 0.35, 1.0), (0.0, 1.0, 0.0), (1.0, 0.0, 0.0), (0.75, 0.75, 0.75)]
LUTS = [np.stack([np.round(np.arange(256) * c) for c in rgb]).astype(np.uint8) for rgb in COLORS]


def save_ij(path, arr, ranges=None):
    md = {"axes": "CYX", "unit": "um", "mode": "composite", "LUTs": LUTS, "Labels": CH}
    if ranges is not None: md["Ranges"] = tuple(float(v) for r in ranges for v in r)
    tifffile.imwrite(path, arr, imagej=True, resolution=(1 / PX, 1 / PX), metadata=md)


info = {}
for g in ("WT", "dCKO"):
    n, phi, l0 = rep[g], rep[g + "_phi"], rep[g + "_l0"]; pia_p = rep[g + "_pia"]
    shutil.copy2(os.path.join(RAW, n + ".nd2"), os.path.join(OUT, n + ".nd2"))
    im = load(n)
    save_ij(os.path.join(OUT, f"{n}_MIP.tif"), im.astype(np.uint16))
    P, poly = p21.rigid_points(phi, l0, pia_p)            # rigid crop: a true rectangle in the field
    roi = roifile.ImagejRoi.frompoints(poly); roi.roitype = roifile.ROI_TYPE.POLYGON; roi.name = f"{n}_crop"
    roi.tofile(os.path.join(OUT, f"{n}_crop.roi"))
    np.savetxt(os.path.join(OUT, f"{n}_crop_polygon_xy_px.csv"), poly, delimiter=",", comments="",
               header="x,y (pixels of the 1024 x 1024 field; corners: pia-left, pia-right, bottom-right, bottom-left)")
    fig = plt.figure(figsize=(4, 4)); a = fig.add_axes([0, 0, 1, 1])
    rgb = np.clip(sum((im[c] / np.percentile(im[c], 99.5))[..., None] * np.array(COLORS[c]) for c in (0, 1, 2)), 0, 1)
    a.imshow(rgb); a.plot(*np.vstack([poly, poly[:1]]).T, color="white", lw=1); a.set_axis_off()
    fig.savefig(os.path.join(OUT, f"{n}_crop_overview.png"), dpi=256); plt.close(fig)
    raw = p21.sample_points(im, P)
    save_ij(os.path.join(OUT, f"{n}_crop_straight.tif"), np.nan_to_num(raw).round().clip(0, 65535).astype(np.uint16))
    panel = p21.sample_points(im / V[None], P)
    rg = [ranges_json[n][c] for c in CH]
    save_ij(os.path.join(OUT, f"{n}_crop_panel.tif"), panel.astype(np.float32), rg)
    info[n] = dict(group=g, rotation_deg=float(phi), rotation_vs_field_axis_deg=rep[g + "_delta"], lateral_offset_px=l0,
                   pia_line_px=pia_p, width_um=W * PX, depth_um=rep["crop_um"], rows=NZ, px_um=PX)
json.dump(dict(crops=info, display_ranges=ranges_json), open(os.path.join(OUT, "crop_info.json"), "w"), indent=1)
print(json.dumps(info, indent=1))
