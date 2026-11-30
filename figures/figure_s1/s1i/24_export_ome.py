"""Step 24. OME-TIFF copies of the two representative crops, for building the figure panel by hand
(user, 2026-09-28). Written to <ROOT>/representative/ome/. Every file carries PhysicalSizeX/Y =
0.857 um (the acquisition pixel size; nothing is rescaled) and channel names.
  <name>_raw_4ch.ome.tif          C x Y x X uint16, raw intensities of the rotated crop (0-780 um below
                                  the pia), no shading correction - for adjusting display yourself
  <name>_raw_<channel>.ome.tif    the same, one channel per file
  <name>_display_<channel>.ome.tif  Y x X x RGB uint8, exactly as in the panel: shading-corrected,
                                  display C of 18_panel_images_um.py, the panel's colour
  <name>_display_Merged.ome.tif   Y x X x RGB uint8, the panel's merged image
Run after 18 (reads panels/cortex_layer_images_display_ranges.json)."""
import os, json, numpy as np, tifffile
from layerlib import *
import importlib.util
sp21 = importlib.util.spec_from_file_location("p21", os.path.join(os.path.dirname(os.path.abspath(__file__)), "21_search_rotated.py"))
p21 = importlib.util.module_from_spec(sp21); sp21.loader.exec_module(p21)
OUT = os.path.join(ROOT, "representative", "ome"); os.makedirs(OUT, exist_ok=True)
rep = json.load(open(os.path.join(ROOT, "tables", "representative_crops_um.json")))
rng = json.load(open(os.path.join(ROOT, "panels", "cortex_layer_images_display_ranges.json")))
W = int(rep["width_px"]); NZ = int(round(rep["crop_um"] / PX)); V = vignette()
RGB = {"Hoechst": (0.1, 0.35, 1.0), "TBR1": (0.0, 1.0, 0.0), "CTIP2": (1.0, 0.0, 0.0), "SATB2": (0.75, 0.75, 0.75)}
MD = dict(PhysicalSizeX=PX, PhysicalSizeXUnit="µm", PhysicalSizeY=PX, PhysicalSizeYUnit="µm")


def write(path, arr, axes, names=None, rgb=False):
    md = dict(MD, axes=axes)
    if names: md["Channel"] = {"Name": names}
    tifffile.imwrite(path, arr, ome=True, photometric="rgb" if rgb else "minisblack", metadata=md,
                     resolution=(1e4 / PX, 1e4 / PX), resolutionunit="CENTIMETER")


for g in ("WT", "dCKO"):
    n, phi, l0, pia_p = rep[g], rep[g + "_phi"], rep[g + "_l0"], tuple(rep[g + "_pia"])
    tag = f"{g}_{n}"
    P, _ = p21.rigid_points(phi, l0, pia_p)               # rigid crop (rotation + translation only)
    raw = np.nan_to_num(p21.sample_points(load(n), P)).round().clip(0, 65535).astype(np.uint16)
    write(os.path.join(OUT, f"{tag}_raw_4ch.ome.tif"), raw, "CYX", CH)
    for c, ch in enumerate(CH):
        write(os.path.join(OUT, f"{tag}_raw_{ch}.ome.tif"), raw[c], "YX", [ch])
    corr = p21.sample_points(load(n) / V[None], P)
    merged = np.zeros((NZ, W, 3))
    for c, ch in enumerate(CH):
        lo, hi = rng[n][ch]
        x = np.clip((np.nan_to_num(corr[c], nan=lo) - lo) / (hi - lo), 0, 1)[..., None] * np.array(RGB[ch])
        merged += x
        write(os.path.join(OUT, f"{tag}_display_{ch}.ome.tif"), (x * 255).round().astype(np.uint8), "YXS", rgb=True)
    write(os.path.join(OUT, f"{tag}_display_Merged.ome.tif"), (np.clip(merged, 0, 1) * 255).round().astype(np.uint8), "YXS", rgb=True)
print(sorted(os.listdir(OUT)))
