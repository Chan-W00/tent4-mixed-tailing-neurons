"""Step 3. Depth axis and 200 um column per field (pia + TBR1 lower edge) -> qc/columns_auto.json,
qc/find_column.png."""
import os, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from layerlib import *
res = {}
fig, ax = plt.subplots(1, 34, figsize=(34 * 0.9, 12))
for a, n in zip(ax, names()):
    im = load(n); sd = spot_density(im, lo_res=1)
    r = find_column(im, sd=sd); res[n] = r
    a.set_title(n.replace('_', '\n', 1) + f"\nok {r['n_ok']}", fontsize=8); a.axis('off')
    if r['l0'] is None:
        print(n, 'FAILED'); continue
    col, d = straighten(im, r['phi'], l0=r['l0'], width=r['width'])
    rgb = []
    for c in (2, 1, 0):
        x = col[c]; lo, hi = np.nanpercentile(x, [1, 99.5]); rgb.append(np.clip((x - lo) / (hi - lo), 0, 1))
    rgb = np.nan_to_num(np.stack(rgb, -1), nan=1.0)
    a.imshow(rgb, aspect='auto', extent=(0, r['width'], d[-1], d[0]))
    for y in np.linspace(r['pia'], r['wm'], 11):
        a.axhline(y, color='w', lw=0.5)
    a.axhline(r['pia'], color='cyan', lw=1.5); a.axhline(r['wm'], color='yellow', lw=1.5)
    a.set_ylim(d[-1], d[0])
    print(f"{n}  phi {r['phi']:5.0f}  l0 {r['l0']:5.0f}  range {r['l0_range']}  thickness {(r['wm'] - r['pia']) * PX:5.0f} um")
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", "find_column.png"), dpi=45)
json.dump(res, open(os.path.join(ROOT, "qc", "columns_auto.json"), "w"), indent=1)
