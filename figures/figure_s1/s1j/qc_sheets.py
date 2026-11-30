"""QC: for every image, the original field with the column outline, pia (cyan) and TBR1 lower
edge (yellow), next to the straightened column with the 10 depth bins."""
import os, json, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from layerlib import *
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
def rgb_of(x, q=None):
    out = []
    for c in (2, 1, 0):
        lo, hi = np.nanpercentile(x[c], [1, 99.5]); out.append(np.clip((x[c] - lo) / (hi - lo), 0, 1))
    return np.nan_to_num(np.stack(out, -1), nan=1.0)
ns = names(); per = 6
for s in range(0, len(ns), per):
    fig, ax = plt.subplots(1, 2 * per, figsize=(3.2 * 2 * per, 7), gridspec_kw=dict(width_ratios=[3, 1] * per))
    for k in range(per):
        a1, a2 = ax[2 * k], ax[2 * k + 1]; a1.axis('off'); a2.axis('off')
        if s + k >= len(ns): continue
        n = ns[s + k]; r = R[n]; im = load(n); u, v = axes(r['phi'])
        if r['l0'] is None:
            a1.imshow(rgb_of(im)[::2, ::2], extent=(0, 1024, 1024, 0)); a1.set_title(n + '   NO COLUMN', fontsize=11, color='r'); continue
        a1.imshow(rgb_of(im)[::2, ::2], extent=(0, 1024, 1024, 0))
        c0 = np.array([511.5, 511.5]) + r['l0'] * v; hw = r['width'] / 2
        for dd, colr in ((r['pia'], 'cyan'), (r['wm'], 'yellow')):
            p1 = c0 + dd * u - hw * v; p2 = c0 + dd * u + hw * v
            a1.plot([p1[0], p2[0]], [p1[1], p2[1]], color=colr, lw=2)
        for side in (-hw, hw):
            p1 = c0 + r['pia'] * u + side * v; p2 = c0 + r['wm'] * u + side * v
            a1.plot([p1[0], p2[0]], [p1[1], p2[1]], 'w-', lw=1)
        a1.set_xlim(0, 1024); a1.set_ylim(1024, 0)
        a1.set_title(f"{n}   {(r['wm'] - r['pia']) * PX:.0f} um", fontsize=11)
        col, d = straighten(im, r['phi'], l0=r['l0'], width=r['width'])
        sel = (d >= r['pia'] - 60) & (d <= r['wm'] + 60)
        a2.imshow(rgb_of(col[:, sel]), aspect='auto', extent=(0, r['width'], d[sel][-1], d[sel][0]))
        for y in np.linspace(r['pia'], r['wm'], 11): a2.axhline(y, color='w', lw=0.4)
        a2.axhline(r['pia'], color='cyan', lw=1.5); a2.axhline(r['wm'], color='yellow', lw=1.5)
    plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", f"qc_sheet_{s // per + 1}.png"), dpi=55); plt.close()
