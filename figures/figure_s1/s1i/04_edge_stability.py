"""How stable are pia / TBR1-lower-edge / thickness when the 200 um column is slid sideways?
For every lateral offset where both edges are found, record them; the spread is an estimate of
the edge-localisation error (the layers should give the same depths at every offset)."""
import os, json, numpy as np
from layerlib import *
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
out = {}
for n in names():
    r = R[n]
    if r['l0'] is None: continue
    im = load(n); sd = spot_density(im, lo_res=1)
    rows = []
    for l0 in range(-400, 401, 20):
        d, cover, tissue, tbr1 = column_profiles(im, r['phi'], l0, r['width'], sd=sd)
        p, w = find_edges(d, cover, tissue, tbr1)
        if p is not None and w is not None:
            rows.append((l0, d[p] * PX, d[w] * PX, (d[w] - d[p]) * PX))
    a = np.array(rows); out[n] = a.tolist()
    print(f"{n:13s} offsets {len(a):2d}  pia SD {a[:,1].std():5.1f}  edge SD {a[:,2].std():5.1f}  thickness {np.median(a[:,3]):5.0f} +- {a[:,3].std():4.1f} um")
json.dump(out, open(os.path.join(ROOT, "qc", "edge_stability.json"), "w"))
