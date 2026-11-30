"""Step 1. Max-intensity projection of every raw .nd2 (3 z-planes) -> rebuilt/cache/<name>.npy,
uint16 (C, Y, X). Channels are checked: Hoechst, AF488 = TBR1, TRFP = CTIP2, AF647 = SATB2."""
import glob, os, nd2, numpy as np
from layerlib import RAW, CACHE
for f in sorted(glob.glob(os.path.join(glob.escape(RAW), "*.nd2"))):
    name = os.path.basename(f)[:-4]
    dst = os.path.join(CACHE, name + ".npy")
    if os.path.exists(dst): continue
    with nd2.ND2File(f) as d:
        assert [c.channel.name for c in d.metadata.channels] == ['Hoechst342', 'AF488', 'TRFP', 'AF647']
        np.save(dst, d.asarray().max(0))
    print(name)
