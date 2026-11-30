"""Verification only (archive 2026-10-23). The deck holds the column strips as JPEG (quality 90)
re-encodes of the display OME-TIFFs, made when the strips were placed in PowerPoint. This script
(1) compares the pixels of every rebuilt display OME-TIFF with the archived copy in ../data/, and
(2) re-encodes each rebuilt OME-TIFF as JPEG q90 (Pillow) and finds the deck strip in ../panel/ that is
pixel-identical to it. OME-TIFF files carry a UUID and so never match byte for byte; pixels do.
Usage: python verify_strips_q90.py <rebuilt ome folder>      (prints one line per strip; exit 1 on any miss)"""
import sys, os, glob, io, numpy as np, tifffile
from PIL import Image
HERE = os.path.dirname(os.path.abspath(__file__))
new = sys.argv[1]
data, panel = os.path.join(HERE, "..", "data"), os.path.join(HERE, "..", "panel")


def arr(f):
    a = tifffile.imread(f)
    return np.moveaxis(a, 0, -1) if a.ndim == 3 and a.shape[0] == 3 else a


def q90(a):
    b = io.BytesIO(); Image.fromarray(a.astype(np.uint8)).save(b, "JPEG", quality=90); b.seek(0)
    return np.asarray(Image.open(b).convert("RGB"))


deck = {os.path.basename(d): np.asarray(Image.open(d).convert("RGB")) for d in sorted(glob.glob(os.path.join(panel, "*.png")))}
ok = True
for f in sorted(glob.glob(os.path.join(new, "*display*.ome.tif"))):
    n = os.path.basename(f); a = arr(f)
    same = np.array_equal(a, arr(os.path.join(data, n)))
    j = q90(a); hit = [k for k, D in deck.items() if D.shape == j.shape and np.array_equal(D, j)]
    ok &= same and len(hit) == 1
    print(f"{n:45s} pixels = data/: {same}   JPEG-q90 = deck: {hit}")
print("ALL VERIFIED" if ok else "MISMATCH")
sys.exit(0 if ok else 1)
