"""The deciding test: is the tile-level motif effect still there once GC is held fixed?

A CNGG needs two Gs, so motif-positive fragments are GC-rich by construction (0.569 vs 0.523 here,
p 3e-13; the 0.569 was re-derived 2026-11-08 from the adopted panel data, where the
motif-positive fragments mean GC 0.569072 over n 181 - it read 0.571, from a generation of
mpra_panel_data.py this folder no longer carries. The comparator value and the p are as
first recorded and were NOT re-derived: reconstructing this script's own motif-negative set
from the panel data gives 0.522 at p 5.9e-15, which does not reproduce the p above, so the
set behind them is not the panel's 748 and is left alone rather than guessed at), and GC alone predicts the RG7834 response in independent data. The house standard is to
MATCH on GC rather than put it in a model as one more term ([[gc-confound-motif]]).

Two versions, both keeping gene identity out of it:
  1. permutation of the motif label within (gene x GC stratum)
  2. nearest-GC matching of each motif+ tile to motif- tiles of the SAME gene, |dGC| <= 0.02,
     then a paired test on the differences
"""
import collections
import csv
import os

import numpy as np
import openpyxl
from scipy import stats

# archive 2026-11-04: was a hardcoded path into the Desktop WORKING COPY, so this folder read inputs
# it does not own. Now the panel's own data/ by default; DATA_DIR overrides it.
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
D = _os.environ.get("DATA_DIR", _os.path.join(_HERE, "..", "data")).rstrip("/\\") + "/"
S5 = (r"DATA_ROOT/submission"
      r"/Table_S5_MPRA_library_and_activity.xlsx")
RNG = np.random.default_rng(11)
NPERM = 20000
GCTOL = 0.02

ws = openpyxl.load_workbook(S5, read_only=True)["Table S5"]
rows = list(ws.iter_rows(values_only=True))
olig = [dict(zip(rows[0], r)) for r in rows[1:]]
byg = collections.defaultdict(list)
for r in csv.DictReader(open(D + "loops_all_mouse.csv", encoding="utf-8")):
    byg[r["gene"]].append(r["win35"].upper().replace("U", "T"))

# --- fragment-fold loops (MPRA only, standard since 2026-10-31) --------------------------------
# Windows the canonical 3' UTR does not cover, so the genome-wide fold never evaluated them and
# their fragments were scored stem-loop NEGATIVE without ever being folded. Loop assignment here
# is by sequence (win35 inside the fragment), so these rows need nothing the others do not have.
# Appended after any positional conservation pairing, which must not see them.
# data/fragfold/README.md has the provenance. MPRA_FRAGFOLD=0 restores the annotation-only set.
if os.environ.get("MPRA_FRAGFOLD", "1") != "0":
    _n = 0
    for _r in csv.DictReader(open(D + "fragfold/mpra_extra_loops.csv", encoding="utf-8")):
        byg[_r["gene"]].append(_r["win35"].upper().replace("U", "T"))
        _n += 1
    print("fragment-fold loops added: %d" % _n)
metr = {r["gene"] for r in csv.DictReader(open(D + "gene_metrics.tsv", encoding="utf-8"),
                                          delimiter="\t")}
rec = []
for o in olig:
    g = o["gene"]
    if str(o["element_class"]).startswith("Viral") or g is None or g not in metr:
        continue
    if str(o["analysed"]).lower() not in ("true", "1", "yes"):
        continue
    s = (o["fragment_sequence"] or "").upper().replace("U", "T")
    rec.append((g, float(o["log2FC_RG7834_vs_DMSO"]),
                sum(1 for w in byg.get(g, []) if w in s) > 0,
                (s.count("G") + s.count("C")) / len(s)))
gene = np.array([r[0] for r in rec])
lfc = np.array([r[1] for r in rec])
pos = np.array([r[2] for r in rec])
gc = np.array([r[3] for r in rec])

# ---- 1. permutation within gene x GC stratum ----
q = np.quantile(gc, [0.2, 0.4, 0.6, 0.8])
stratum = np.digitize(gc, q)
key = np.array([g + "|" + str(s) for g, s in zip(gene, stratum)])
cells = [np.where(key == k)[0] for k in sorted(set(key))]
cells = [c for c in cells if 0 < pos[c].sum() < len(c)]
sel = np.concatenate(cells) if cells else np.array([], int)
print("informative gene x GC-stratum cells: %d, tiles %d (motif+ %d)"
      % (len(cells), len(sel), pos[sel].sum()))
obs = lfc[sel][pos[sel]].mean() - lfc[sel][~pos[sel]].mean()
null = np.empty(NPERM)
for k in range(NPERM):
    sh = pos.copy()
    for c in cells:
        sh[c] = RNG.permutation(pos[c])
    null[k] = lfc[sel][sh[sel]].mean() - lfc[sel][~sh[sel]].mean()
print("mean difference %+.4f   permutation p = %.4f   (GC held inside gene)"
      % (obs, (1 + np.sum(np.abs(null) >= abs(obs))) / (NPERM + 1)))

# ---- 2. nearest-GC matching inside the gene ----
d = []
for g in sorted(set(gene)):
    i = np.where(gene == g)[0]
    P, N = i[pos[i]], i[~pos[i]]
    for p_ in P:
        c = N[np.abs(gc[N] - gc[p_]) <= GCTOL]
        if len(c):
            d.append(lfc[p_] - lfc[c].mean())
d = np.array(d)
print("\nGC-matched pairs inside the gene (|dGC| <= %.2f): %d of %d motif+ tiles matched"
      % (GCTOL, len(d), int(pos.sum())))
if len(d):
    print("mean paired difference %+.4f, median %+.4f   Wilcoxon p = %.4g   sign test p = %.4g"
          % (d.mean(), np.median(d), stats.wilcoxon(d).pvalue,
             stats.binomtest((d < 0).sum(), len(d), 0.5).pvalue))
    print("motif+ tile lower than its GC-matched partners in %d of %d (%.0f%%)"
          % ((d < 0).sum(), len(d), 100 * (d < 0).mean()))

# ---- 3. leave one gene out: is it one gene's doing? ----
print("\n--- leave-one-gene-out on the GC-matched paired test ---")
res = []
for g0 in sorted(set(gene)):
    dd = []
    for g in sorted(set(gene)):
        if g == g0:
            continue
        i = np.where(gene == g)[0]
        P, N = i[pos[i]], i[~pos[i]]
        for p_ in P:
            c = N[np.abs(gc[N] - gc[p_]) <= GCTOL]
            if len(c):
                dd.append(lfc[p_] - lfc[c].mean())
    if len(dd) > 10:
        res.append((stats.wilcoxon(dd).pvalue, np.mean(dd), len(dd), g0))
res.sort(reverse=True)
print("worst (most p-inflating) genes when dropped:")
for p, m, n, g in res[:5]:
    print("   drop %-10s n %3d  mean %+.3f  Wilcoxon p = %.3f" % (g, n, m, p))
print("   ... p stays below 0.05 in %d of %d leave-one-out runs"
      % (sum(1 for p, *_ in res if p < 0.05), len(res)))
ng = {g: int((gene == g)[pos].sum()) for g in sorted(set(gene))}
print("motif+ tiles per gene (top):",
      sorted(((v, k) for k, v in ng.items() if v), reverse=True)[:8])
