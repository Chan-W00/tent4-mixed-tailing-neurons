"""MPRA x stem-loop, on the completed coverage.

Coverage was the blocker: the old prediction file reached 288 of 984 oligos. Joining to the
transcriptome-wide Chan-Woo-rule set reaches ~98 %. Everything else follows the standards already set:

* the honest unit is the GENE, because tiles of one gene share a 3'UTR and, with one barcode per
  fragment, adjacent tiles do not even agree with each other ([[mpra-reanalysis-verdict]]);
* a tile-level test therefore gets a WITHIN-GENE permutation, which removes gene identity
  completely, instead of a test that treats 849 tiles as 849 independent observations;
* 3'UTR GC confounds every motif comparison - a CNGG needs two Gs - so GC enters as a covariate
  and the tile test is repeated inside GC strata ([[gc-confound-motif]]).
"""
import collections
import csv
import os
import math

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
RNG = np.random.default_rng(7)
NPERM = 20000

ws = openpyxl.load_workbook(S5, read_only=True)["Table S5"]
rows = list(ws.iter_rows(values_only=True))
olig = [dict(zip(rows[0], r)) for r in rows[1:]]

loops = list(csv.DictReader(open(D + "loops_all_mouse.csv", encoding="utf-8")))
byg = collections.defaultdict(list)
for r in loops:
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
metr = {r["gene"]: r for r in csv.DictReader(open(D + "gene_metrics.tsv", encoding="utf-8"),
                                             delimiter="\t")}

rec = []
for o in olig:
    gene = o["gene"]
    cls = str(o["element_class"])
    if cls.startswith("Viral") or gene is None or gene not in metr:
        continue
    if str(o["analysed"]).lower() not in ("true", "1", "yes"):
        continue
    seq = (o["fragment_sequence"] or "").upper().replace("U", "T")
    n = sum(1 for w in byg.get(gene, []) if w in seq)
    gc = (seq.count("G") + seq.count("C")) / len(seq) if seq else float("nan")
    rec.append(dict(group=o["group"], gene=gene, cls=cls, lfc=float(o["log2FC_RG7834_vs_DMSO"]),
                    n=n, gc=gc, L=len(seq)))

print("analysed, testable oligos: %d  (motif+ %d)" % (len(rec), sum(r["n"] > 0 for r in rec)))
print("genes: %d, with >=1 loop in some tile: %d"
      % (len({r["gene"] for r in rec}), len({r["gene"] for r in rec if r["n"] > 0})))

lfc = np.array([r["lfc"] for r in rec])
pos = np.array([r["n"] > 0 for r in rec])
gc = np.array([r["gc"] for r in rec])
gene = np.array([r["gene"] for r in rec])

print("\n--- tile level, naive (NOT the honest unit) ---")
print("median log2FC  motif+ %+.3f (n %d)  motif- %+.3f (n %d)   MW p = %.3g"
      % (np.median(lfc[pos]), pos.sum(), np.median(lfc[~pos]), (~pos).sum(),
         stats.mannwhitneyu(lfc[pos], lfc[~pos]).pvalue))
for cut in (-0.5, -0.75, -1.0):
    a, b = (lfc[pos] <= cut).sum(), (lfc[~pos] <= cut).sum()
    tab = [[a, pos.sum() - a], [b, (~pos).sum() - b]]
    print("  responsive at %.2f: motif+ %d/%d (%.1f%%) vs motif- %d/%d (%.1f%%)  Fisher p = %.3g"
          % (cut, a, pos.sum(), 100 * a / pos.sum(), b, (~pos).sum(), 100 * b / (~pos).sum(),
             stats.fisher_exact(tab).pvalue))

print("\n--- the user's split: down tiles vs up tiles, motif rate ---")
for cut in (0.5, 0.75, 1.0):
    dn, up = lfc <= -cut, lfc >= cut
    tab = [[pos[dn].sum(), (~pos[dn]).sum()], [pos[up].sum(), (~pos[up]).sum()]]
    orr, p = stats.fisher_exact(tab)
    print("  |log2FC| >= %.2f : down %d/%d motif+ (%.1f%%)  up %d/%d (%.1f%%)  OR %.2f  p = %.3g"
          % (cut, pos[dn].sum(), dn.sum(), 100 * pos[dn].mean() if dn.sum() else 0,
             pos[up].sum(), up.sum(), 100 * pos[up].mean() if up.sum() else 0, orr, p))

print("\n--- tile level, WITHIN-GENE permutation (gene identity removed) ---")
genes = sorted(set(gene))
idx = {g: np.where(gene == g)[0] for g in genes}
usable = [g for g in genes if 0 < pos[idx[g]].sum() < len(idx[g])]
print("genes informative for a within-gene test (both motif+ and motif- tiles): %d of %d"
      % (len(usable), len(genes)))
sel = np.concatenate([idx[g] for g in usable])
obs = np.mean(lfc[sel][pos[sel]]) - np.mean(lfc[sel][~pos[sel]])
null = np.empty(NPERM)
for k in range(NPERM):
    sh = pos.copy()
    for g in usable:
        i = idx[g]
        sh[i] = RNG.permutation(pos[i])
    null[k] = np.mean(lfc[sel][sh[sel]]) - np.mean(lfc[sel][~sh[sel]])
p = (1 + np.sum(np.abs(null) >= abs(obs))) / (NPERM + 1)
print("mean difference motif+ minus motif- = %+.4f   permutation p = %.4f" % (obs, p))

print("\n--- GC ---")
print("fragment GC  motif+ %.3f  motif- %.3f   MW p = %.3g"
      % (np.mean(gc[pos]), np.mean(gc[~pos]), stats.mannwhitneyu(gc[pos], gc[~pos]).pvalue))
X = np.column_stack([np.ones(len(lfc)), pos.astype(float), gc, np.log10([r["L"] for r in rec])])
beta, *_ = np.linalg.lstsq(X, lfc, rcond=None)
resid = lfc - X @ beta
se = math.sqrt((resid @ resid) / (len(lfc) - X.shape[1])) * math.sqrt(
    np.linalg.inv(X.T @ X)[1, 1])
t = beta[1] / se
print("linear model lfc ~ motif + GC + log10 len :  b(motif) %+.4f  t %.2f  p %.3g"
      % (beta[1], t, 2 * stats.t.sf(abs(t), len(lfc) - X.shape[1])))

print("\n--- gene level (the honest unit) ---")
gl = []
for g in genes:
    i = idx[g]
    m = metr[g]
    ul = float(m["utr3_len"]) if m["utr3_len"] not in ("", "nan") else float("nan")
    gl.append((g, np.median(lfc[i]), float(m["B_n"]), float(m["B_per_kb"]), ul, len(i)))
med = np.array([x[1] for x in gl])
bn = np.array([x[2] for x in gl])
bkb = np.array([x[3] for x in gl])
print("genes %d;  with >=1 Chan-Woo-rule loop in the 3'UTR: %d" % (len(gl), int((bn > 0).sum())))
print("gene median log2FC:  loop+ %+.3f (n %d)   loop- %+.3f (n %d)   MW p = %.3g"
      % (np.median(med[bn > 0]), (bn > 0).sum(), np.median(med[bn == 0]), (bn == 0).sum(),
         stats.mannwhitneyu(med[bn > 0], med[bn == 0]).pvalue))
r, pr = stats.spearmanr(bkb, med)
print("Spearman gene median log2FC vs Chan-Woo-rule loops per kb: rho %+.3f  p = %.3g" % (r, pr))
