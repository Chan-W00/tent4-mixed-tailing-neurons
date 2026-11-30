"""MIP of the 3 z-planes -> cache/<name>.npy (C, Y, X) uint16, channels in the order of the file
(Hoechst, OLIG2, S100B, IBA1; KO_M2: IBA1 only -> saved as (1, Y, X))."""
import glob, os, nd2, numpy as np
from gliolib import RAW, CACHE, NAMES
for f in sorted(glob.glob(os.path.join(glob.escape(RAW), "*.nd2"))):
    n = os.path.basename(f)[:-4]; dst = os.path.join(CACHE, n + ".npy")
    if os.path.exists(dst): continue
    with nd2.ND2File(f) as d:
        ch = [NAMES[c.channel.name] for c in d.metadata.channels]
        a = d.asarray()
        a = a.max(0) if "C" in d.sizes else a.max(0)[None]
    np.save(dst, a); print(n, ch, a.shape)
