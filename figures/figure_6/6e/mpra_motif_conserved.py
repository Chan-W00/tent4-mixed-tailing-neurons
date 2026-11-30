"""Narrow the MPRA x stem-loop join to conserved loops, and to longer stems.

Per-loop conservation is not in loops_all_mouse.csv, but sites_3utr_for_screen.csv holds every
3'UTR CNGGN site with its conservation read on the motif bases. The two can be joined: the
per-gene kept_B counts agree for all 5,666 genes and mean_phastCons matches element-wise once the
loops are sorted by offset, so the kept_B rows are the same objects in the same order.

Conservation is read on the CNGGN bases (cnggn_pc), not on the 35-nt window - the window version
is local context and was the weaker predictor ([[motif-criteria-screen]]).

Every cut is reported, not just the best one: this is a scan, and the single best cell of a scan
does not carry its nominal p.
"""
import collections
import csv
import os

import numpy as np
import openpyxl
from scipy import stats

# archive 2026-11-04: was a hardcoded path into the Desktop WORKING COPY, so this folder read
# inputs it does not own and wrote its outputs back into the working copy. Now the panel's own
# data/ by default; DATA_DIR overrides it. OUT_BASE sets where results go (default <panel>/_rebuild,
# never back into the panel folder).
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
D = _os.environ.get("DATA_DIR", _os.path.join(_HERE, "..", "data")).rstrip("/\\") + "/"
_OUTB = _os.environ.get("OUT_BASE", _os.path.join(_HERE, "..", "_rebuild"))
_os.makedirs(_os.path.join(_OUTB, "data"), exist_ok=True)
_os.makedirs(_os.path.join(_OUTB, "stats"), exist_ok=True)
DOUT = _os.path.join(_OUTB, "data") + "/"
SOUT = _os.path.join(_OUTB, "stats") + "/"
S5 = (r"DATA_ROOT/submission"
      r"/Table_S5_MPRA_library_and_activity.xlsx")
GCTOL = 0.02
RNG = np.random.default_rng(23)

loops = collections.defaultdict(list)
for r in csv.DictReader(open(D + "loops_all_mouse.csv", encoding="utf-8")):
    loops[r["gene"]].append(r)
sites = collections.defaultdict(list)
for r in csv.DictReader(open(D + "sites_3utr_for_screen.csv", encoding="utf-8")):
    if r["kept_B"] == "True":
        sites[r["gene"]].append(r)
# The two files share no column that identifies a site (sites_3utr_for_screen.csv carries no
# offset), so this attaches by POSITION. Assert it rather than trust it: re-export either file,
# or change the kept_B filter, and every value would move to a different loop, while zip()
# truncates silently. The check is the one value both files carry, the 35-nt window mean
# phastCons; 304 sites have it empty in both and pair empty-to-empty. Checked 2026-10-30:
# 0 disagreements, 0 truncations, and no output changes (user, 2026-10-30).
def _pc(r):
    v = r["mean_phastCons"]
    return None if v in ("", None, "nan", "NA") else round(float(v), 9)

def _check(g, L, S):
    if len(L) != len(S):
        raise SystemExit("pairing broken: gene %s has %d loops but %d kept_B sites" % (g, len(L), len(S)))
    for a, b in zip(L, S):
        if _pc(a) != _pc(b):
            raise SystemExit("pairing broken: gene %s, loop offset %s - %r vs %r"
                             % (g, a["offset"], a["mean_phastCons"], b["mean_phastCons"]))

for g in loops:                                  # attach conservation and stem length
    L = sorted(loops[g], key=lambda r: int(float(r["offset"])))
    _check(g, L, sites[g])      # was: assert len(L) == len(sites[g]) - length only
    for a, b in zip(L, sites[g]):
        a.update(cnggn_pc=b["cnggn_pc"], key_pc=b["key_phastCons_min"], stem=b["stem35_bp"])
    loops[g] = L

# --- fragment-fold loops (MPRA only, standard since 2026-10-31) --------------------------------
# Windows the canonical 3' UTR does not cover, so the genome-wide fold never evaluated them and
# their fragments were scored stem-loop NEGATIVE without ever being folded. Loop assignment here
# is by sequence (win35 inside the fragment), so these rows need nothing the others do not have.
# Appended after any positional conservation pairing, which must not see them.
# data/fragfold/README.md has the provenance. MPRA_FRAGFOLD=0 restores the annotation-only set.
if os.environ.get("MPRA_FRAGFOLD", "1") != "0":
    _n = 0
    for _r in csv.DictReader(open(D + "fragfold/mpra_extra_loops.csv", encoding="utf-8")):
        loops[_r["gene"]].append(_r)
        _n += 1
    print("fragment-fold loops added: %d" % _n)

metr = {r["gene"] for r in csv.DictReader(open(D + "gene_metrics.tsv", encoding="utf-8"),
                                          delimiter="\t")}
ws = openpyxl.load_workbook(S5, read_only=True)["Table S5"]
rows = list(ws.iter_rows(values_only=True))
rec = []
for o in (dict(zip(rows[0], r)) for r in rows[1:]):
    g = o["gene"]
    if str(o["element_class"]).startswith("Viral") or g is None or g not in metr:
        continue
    if str(o["analysed"]).lower() not in ("true", "1", "yes"):
        continue
    s = (o["fragment_sequence"] or "").upper().replace("U", "T")
    hit = [L for L in loops.get(g, []) if L["win35"].upper().replace("U", "T") in s]
    rec.append((g, float(o["log2FC_RG7834_vs_DMSO"]),
                (s.count("G") + s.count("C")) / len(s), hit))

gene = np.array([r[0] for r in rec])
lfc = np.array([r[1] for r in rec])
gc = np.array([r[2] for r in rec])


def paired(pos):
    """Each motif+ tile against the GC-matched motif- tiles of the SAME gene."""
    d = []
    for g in sorted(set(gene)):
        i = np.where(gene == g)[0]
        P, N = i[pos[i]], i[~pos[i]]
        for p_ in P:
            c = N[np.abs(gc[N] - gc[p_]) <= GCTOL]
            if len(c):
                d.append(lfc[p_] - lfc[c].mean())
    d = np.array(d)
    if len(d) < 8:
        return len(d), float("nan"), float("nan")
    return len(d), d.mean(), stats.wilcoxon(d).pvalue


def rate(pos, cut=-0.5):
    a, b = (lfc[pos] <= cut).sum(), (lfc[~pos] <= cut).sum()
    p = stats.fisher_exact([[a, pos.sum() - a], [b, (~pos).sum() - b]]).pvalue
    return 100 * a / max(pos.sum(), 1), 100 * b / (~pos).sum(), p


def flt(L, key, thr, stem=0):
    v = L.get(key)
    if v in ("", None) or (stem and (L["stem"] in ("", None) or float(L["stem"]) < stem)):
        return False
    return float(v) > thr


print("tiles %d, genes %d\n" % (len(rec), len(set(gene))))
print("%-34s %5s %6s %7s | %-28s" % ("filter", "n+", "mean", "Wilcox", "responsive<=-0.5"))
rowsout = []
for label, fn in (
        ("all Chan-Woo-rule loops", lambda L: True),
        ("  + stem >= 5 bp", lambda L: flt(L, "cnggn_pc", -9, 5)),
        ("  + stem >= 8 bp", lambda L: flt(L, "cnggn_pc", -9, 8)),
        ("CNGGN phastCons > 0.3", lambda L: flt(L, "cnggn_pc", 0.3)),
        ("CNGGN phastCons > 0.5", lambda L: flt(L, "cnggn_pc", 0.5)),
        ("CNGGN phastCons > 0.7", lambda L: flt(L, "cnggn_pc", 0.7)),
        ("CNGGN phastCons > 0.9", lambda L: flt(L, "cnggn_pc", 0.9)),
        ("CNGGN > 0.5 AND stem >= 5", lambda L: flt(L, "cnggn_pc", 0.5, 5)),
        ("CNGGN > 0.9 AND stem >= 5", lambda L: flt(L, "cnggn_pc", 0.9, 5)),
        ("window phastCons > 0.7", lambda L: flt(L, "mean_phastCons", 0.7)),
):
    pos = np.array([any(fn(L) for L in r[3]) for r in rec])
    if pos.sum() < 8:
        print("%-34s %5d  (too few)" % (label, pos.sum()))
        continue
    n, m, p = paired(pos)
    ra, rb, pf = rate(pos)
    print("%-34s %5d %+6.3f %7.4f | %5.1f%% vs %4.1f%%  p %.2g"
          % (label, int(pos.sum()), m, p, ra, rb, pf))
    rowsout.append((label, int(pos.sum()), n, m, p, ra, rb, pf))

with open(SOUT + "mpra_motif_conserved_2026-10-28.csv",
          "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["filter", "motif_pos_tiles", "matched_pairs", "mean_paired_diff",
                "wilcoxon_p", "responsive_pct_motif_pos", "responsive_pct_motif_neg", "fisher_p"])
    w.writerows(rowsout)
print("\nwrote stats/mpra_motif_conserved_2026-10-28.csv")
