"""Preliminary (review) figure: per-bin density profiles and whole-column summaries.
Mouse means; WT #E0E0E0 (black edge), dCKO #7B2CBF; all text black."""
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from layerlib import ROOT
T = os.path.join(ROOT, "tables"); TAG = os.environ.get("TAG", "k3")
mb = pd.read_csv(os.path.join(T, f"mouse_bin_{TAG}.csv")); sb = pd.read_csv(os.path.join(T, f"stats_bins_{TAG}.csv"))
ms = pd.read_csv(os.path.join(T, f"mouse_summary_{TAG}.csv")); ss = pd.read_csv(os.path.join(T, f"stats_summary_{TAG}.csv"))
COL = {"WT": "#E0E0E0", "dCKO": "#7B2CBF"}; EDGE = {"WT": "black", "dCKO": "#7B2CBF"}
plt.rcParams.update({"font.size": 9, "font.family": "Arial"})
prof = [("dens_nuclei", "Hoechst nuclei"), ("dens_TBR1", "TBR1+"), ("dens_CTIP2", "CTIP2+"),
        ("dens_SATB2", "SATB2+"), ("dens_CTIP2_SATB2", "CTIP2+ SATB2+"), ("lr_SATB2", "SATB2 mean log2 ratio")]
fig = plt.figure(figsize=(16, 9))
for i, (rd, lab) in enumerate(prof):
    a = fig.add_subplot(2, 6, i + 1)
    for g, off in (("WT", -0.12), ("dCKO", 0.12)):
        x = mb[mb.geno == g]
        m = x.groupby("bin")[rd].mean(); s = x.groupby("bin")[rd].std()
        a.plot(m.values / (1 if rd.startswith("lr") else 1000), m.index, color=EDGE[g], lw=1.5, label=g, zorder=3)
        a.fill_betweenx(m.index, (m - s) / (1 if rd.startswith("lr") else 1000), (m + s) / (1 if rd.startswith("lr") else 1000), color=COL[g] if g == "dCKO" else "0.6", alpha=0.25, lw=0)
        a.scatter(x[rd] / (1 if rd.startswith("lr") else 1000), x.bin + off, s=9, facecolor=COL[g], edgecolor=EDGE[g], lw=0.5, zorder=4)
    st = sb[sb.readout == rd].set_index("bin")
    xmax = a.get_xlim()[1]
    for b in range(1, 11):
        p, ph = st.loc[b, "p_welch"], st.loc[b, "p_holm_10bins"]
        if p < 0.05: a.text(xmax, b, ("*" if ph < 0.05 else "") + f" p={p:.3f}" + ("" if ph < 0.05 else " (Holm ns)"), va="center", fontsize=6, color="black")
    a.set_ylim(10.6, 0.4); a.set_yticks(range(1, 11)); a.set_ylabel("bin (pia = 1)") if i == 0 else None
    a.set_xlabel("log2 nucleus / bg" if rd.startswith("lr") else "10$^3$ cells / mm$^2$"); a.set_title(lab)
    if i == 0: a.legend(frameon=False, fontsize=8, loc="lower left")
summ = [("thickness_um", "Cortical thickness (um)"), ("dens_nuclei", "Nuclei / mm2"), ("frac_TBR1", "TBR1+ / nuclei"),
        ("frac_CTIP2", "CTIP2+ / nuclei"), ("frac_SATB2", "SATB2+ / nuclei"), ("frac_SATB2_of_CTIP2", "SATB2+ among CTIP2+")]
for i, (rd, lab) in enumerate(summ):
    a = fig.add_subplot(2, 6, 7 + i)
    for j, g in enumerate(("WT", "dCKO")):
        y = ms[ms.geno == g][rd]
        a.bar(j, y.mean(), color=COL[g], edgecolor="black", width=0.6)
        a.errorbar(j, y.mean(), y.std(), color="black", capsize=3)
        a.scatter(np.full(len(y), j) + np.linspace(-0.12, 0.12, len(y)), y, s=14, facecolor="white", edgecolor="black", zorder=3)
    p = ss.set_index("readout").loc[rd, "p_welch"]
    a.set_title(f"{lab}\nWelch p = {p:.3f}", fontsize=8); a.set_xticks([0, 1]); a.set_xticklabels(["WT", "dCKO"])
fig.suptitle(f"P5 cortex, 200 um column, mouse means (n = 3 vs 3); threshold {TAG}", fontsize=10)
plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", f"prelim_results_{TAG}.png"), dpi=110)
