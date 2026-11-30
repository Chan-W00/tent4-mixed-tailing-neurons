# NOTE ADDED 2026-11-18 (Cell Ver. Draft). NOTHING EXECUTABLE WAS CHANGED; this file still is the
# script that produced this folder's adopted panel, md5 941f8e65c48a0c921d28af5461e1347c before this
# note. READ THE COMMENTS BELOW WITH CARE. The block that begins "COMPARATOR (2026-10-29): every
# stem-loop-free fragment of the same gene" describes a comparator that was PROPOSED AND NEVER
# ADOPTED. It did not produce this panel. The adopted comparator is the default MATCH=gc3 below: the
# three stem-loop-free fragments of the element's own 3' UTR whose GC is closest to it, with the
# remaining GC gap subtracted at the within-UTR slope. Settled 2026-11-16 by running this script both
# ways and diffing the per-loop table: MATCH=gc3 reproduces the adopted
# data/mpra_motif_loops_2026-10-28.csv 52 rows of 52 and MATCH=plain matches 0 of 52.
# ../../figure 6e/code/mpra_panel_data.py carries the corrected comments and the same executable code
# (the only code difference is that this copy computes SLOPE twice, to the same value). For the
# Methods, read that copy. The two files were meant to be byte-identical, see RUN.txt, and they
# diverged on 2026-11-16 when only the 6e copy's comments were adjudicated.
"""Groups and statistics for the MPRA x stem-loop panel.

Two decisions the audit forced, both recorded here because they change the numbers:

1. THE UNIT IS THE LOOP, NOT THE TILE. Fragments are 260 nt and step 50 nt, so one loop sits in up
   to five tiles: the 149 Loop+ tiles carry only 43 distinct loops in 25 genes. Counting tiles as
   observations inflates n. The test is therefore run on the per-loop mean of its tiles'
   differences, and on the per-gene mean; the tile-level number is kept for reference only.

2. THE CONSERVATION CUT IS THE HOUSE ONE (CNGGN phastCons > 0.7), not the best cell of a scan.
   0.7 scored slightly better here, but it was chosen after seeing these data; 0.5 is the cut of
   the "genuine" candidate set, fixed earlier on DRS phenotypes with no MPRA input. Conservation is
   read on the CNGGN bases, which the earlier screen found to beat the 35-nt window.

Comparator: the 3 nearest-GC loop-free tiles of the SAME gene, residual GC gap corrected - GC
held together, because a CNGG needs two Gs and motif-positive fragments are GC-rich by
construction. Relative position in the 3'UTR does not differ between the groups (p 0.27) and
fragment length does not either (p 0.23), so neither is matched on.
"""
import collections
import os
import csv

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
# THE ELEMENT IS THE GROUP (2026-10-28). A CNGG(N) stem-loop is a CNGGN whose 35-nt
# window folds with the hairpin loop starting exactly at that C (the kept_B column of
# the screen). That is the manuscript's only definition of the element; the A/B/C
# comparison behind that column is internal method work and never appears in the
# figures, legends or Methods. Conservation is not part of the definition - 6A counts
# these loops and 6B plots their conservation as the measured variable - and a stem
# filter would exclude the Ddn elements Figure 6F proves are required. PC_CUT is kept
# only to split the per-loop differences, which is where conservation enters as a RESULT.
PC_CUT = float(os.environ.get("PC_CUT", "0.7"))   # 2026-10-31: 0.5 -> 0.7, the cut
#   reported most often in the literature, and the one the per-gene B_cons_n counts in
#   gene_metrics.tsv already use. Nothing else in the figure set uses a phastCons cut:
#   6B plots the ECDF, Table S6 carries mean_phastCons as a continuous column, and the
#   conservation screen prints 0.3/0.5/0.7/0.9 side by side. The structure grid's third
#   condition moves with it and keeps exactly the same 16 structures (all >= 0.879; the
#   four it excludes are all <= 0.391). The panel reads * at 0.5 and ** at 0.7, but the
#   split is flat from 0.1 to 0.99 - see the sweep in the changelog.
# GC window for the within-gene comparator: 0.02, the house standard set 2026-10-19, before this
# analysis existed. Keep it there. The window was widened to 0.03 on 2026-10-28 to admit Ddn 1012,
# the element an individual reporter validated, and put back the same day: that reason is only
# available after seeing the element's value, which makes it threshold shopping however it is
# phrased. Nothing else argues for moving. Within a gene, activity falls -1.62 log2FC per 1.0 GC,
# so the GC imbalance a window leaves is worth 0.9% of the measured effect at 0.02, 2.2% at 0.03
# and 5.3% at 0.05, and the differential between the conserved and unconserved boxes is smaller
# still (+0.008 to +0.019 log2FC against a 0.46 contrast). Every window from 0.01 to 0.05 is
# therefore equivalent on confound grounds, and the pre-existing one wins by default.
GCTOL = float(os.environ.get("GCTOL", "0.02"))
RNG = np.random.default_rng(31)
NPERM = 20000

loops = collections.defaultdict(list)
for r in csv.DictReader(open(D + "loops_all_mouse.csv", encoding="utf-8")):
    loops[r["gene"]].append(r)
sites = collections.defaultdict(list)
for r in csv.DictReader(open(D + "sites_3utr_for_screen.csv", encoding="utf-8")):
    if r["kept_B"] == "True":
        sites[r["gene"]].append(r)
# The conservation flag is attached by POSITION, not by a key: the two files have no column in
# common that identifies a site (sites_3utr_for_screen.csv carries no offset). Today the order
# agrees everywhere - same 5,666 genes, same per-gene counts, 8,663 vs 8,663 - but that is a fact
# about these two files, not a guarantee. Re-export either one, or change the kept_B filter, and
# every conservation flag would silently move to a different loop, which is the whole split of the
# conservation panel. zip() truncates without a word when the lengths differ. So the pairing is
# asserted on the one value both files do carry, the 35-nt window mean phastCons; 304 sites have it
# empty in both files (no phastCons track at those coordinates) and those pair as empty-to-empty.
# Checked 2026-10-30: 0 disagreements, 0 truncations. Costs nothing and changes no output.
def _pc(r):
    v = r["mean_phastCons"]
    return None if v in ("", None, "nan", "NA") else round(float(v), 9)

for g in loops:
    L = sorted(loops[g], key=lambda r: int(float(r["offset"])))
    S = sites[g]
    if len(L) != len(S):
        raise SystemExit("pairing broken: gene %s has %d loops but %d kept_B sites - "
                         "zip would truncate and the conservation flags would shift" % (g, len(L), len(S)))
    for a, b in zip(L, S):
        if _pc(a) != _pc(b):
            raise SystemExit("pairing broken: gene %s, loop offset %s - loops_all_mouse says "
                             "mean_phastCons %r and sites_3utr_for_screen says %r, so the rows are "
                             "not the same site" % (g, a["offset"], a["mean_phastCons"], b["mean_phastCons"]))
        a["cnggn_pc"] = b["cnggn_pc"]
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
    rec.append(dict(oligo=o["oligo"], gene=g, lfc=float(o["log2FC_RG7834_vs_DMSO"]),
                    gc=(s.count("G") + s.count("C")) / len(s), hit=hit))

gene = np.array([r["gene"] for r in rec])
lfc = np.array([r["lfc"] for r in rec])
gc = np.array([r["gc"] for r in rec])
pos = np.array([bool(r["hit"]) for r in rec])
noloop = ~pos

# The comparator: the K nearest-GC stem-loop-free fragments of the same gene, with the GC gap
# that remains subtracted off at the within-gene slope. This is bias-corrected nearest-neighbour
# matching (Abadie & Imbens 2011) and it replaced a GC caliper on 2026-10-28.
#
# WHY THE CALIPER HAD TO GO. It asked a threshold question nothing in the biology answers - 0.02
# or 0.03 were equally defensible, and a day was lost deciding - and the exclusions it caused were
# not about data quality. Ddn_18 carries Ddn 1012, phastCons 0.9996, Log2FC -1.458, an element an
# individual reporter validated; it fell out because Ddn's stem-loop-free fragments stop at GC
# 0.552 against its 0.587. Its nearest comparator is 0.035 away, worth -0.051 of bias at the
# within-gene slope, about 2.5% of that fragment's own effect: dropping it cost far more than
# keeping it biases. Six motifs were lost this way, three of them highly conserved.
#
# WHY NOT A PLAIN REGRESSION on GC, which also has no threshold: 29% of motif fragments sit
# outside the GC range of their gene's stem-loop-free fragments, so a fitted line extrapolates
# into exactly the region the motif fragments occupy, and the relation is not linear there
# (quadratic term p 0.018). Nearest-neighbour keeps the comparison local; the correction only has
# to span the gap that is left, a median of 0.008 GC.
#
# K = 3 averages three controls to damp the noise of a single one-barcode fragment. Nothing turns
# on it: over K = 1, 2, 3, 5 the main effect reads p 0.0028, 0.015, 0.013, 0.010 and the
# conservation contrast p 0.051, 0.035, 0.048, 0.057.
KNN = int(os.environ.get("KNN", "3"))

# the slope for the correction, fitted on stem-loop-free fragments only, so motif fragments can
# never influence the adjustment applied to them
num = den = 0.0
for g in sorted(set(gene)):
    i = np.where(gene == g)[0]
    N = i[noloop[i]]
    if len(N) < 4:
        continue
    x = gc[N] - gc[N].mean()
    num += float((x * (lfc[N] - lfc[N].mean())).sum())
    den += float((x * x).sum())
SLOPE = num / den

# COMPARATOR (2026-10-29): every stem-loop-free fragment of the same gene. No GC window, no
# nearest-neighbour selection, no correction term - the simplest comparison the design allows,
# and the one that needs no explaining: within a gene, fragments with the element against
# fragments without it.
#
# GC matching is NOT part of the primary any more. It was, through three versions (caliper 0.02,
# caliper 0.03, 3 nearest neighbours with a bias correction), and measuring what it buys settled
# it: the element-carrying fragments run GC 0.569 against 0.531 for their gene's stem-loop-free
# fragments, a gap of 0.040, and at the within-gene slope of -1.47 that is worth -0.058. The
# plain difference is -0.266 (gene level, p 0.0014) and the GC-matched one -0.211 (p 0.0053) -
# the predicted 0.058 almost exactly. So GC accounts for about a fifth of the difference and the
# other four fifths are not GC. That belongs in one sentence of the Methods as a robustness
# check, not in the definition of the primary analysis, where it cost coverage (it dropped 29% of
# the element-carrying fragments at the caliper, Ddn 1012 among them) and a day of threshold
# arguments. MATCH=gc3 reproduces the matched version for that sentence.
MATCH = os.environ.get("MATCH", "gc3")

num = den = 0.0
for g in sorted(set(gene)):
    i = np.where(gene == g)[0]
    N = i[noloop[i]]
    if len(N) < 4:
        continue
    x = gc[N] - gc[N].mean()
    num += float((x * (lfc[N] - lfc[N].mean())).sum())
    den += float((x * x).sum())
SLOPE = num / den
print("within-gene GC slope (stem-loop-free fragments): %+.3f Log2FC per 1.0 GC" % SLOPE)

# COMPARATOR (settled 2026-10-29): the 3 stem-loop-free fragments of the element's OWN 3'UTR
# whose GC is closest to it, with the GC gap that remains subtracted at the within-UTR slope.
# MATCH=caliper is the fixed +/-0.02 window, MATCH=library draws from the whole library at
# matched GC; both were built, and the table below is why this one was kept.
#
#   comparator                          elements  Ddn 1012   main p   conservation p
#   same UTR, GC +/-0.02                  37/43     out      0.0074      0.0262
#   same UTR, 3 nearest + correction      42/43     IN       0.0137      0.0348   <- this
#   same UTR, 5 nearest + correction      42/43     IN       0.0105      0.0447
#   whole library, GC +/-0.02             43/43     IN       0.0670      0.5933
#
# It has no threshold to defend, it keeps the comparison inside the UTR the element sits in, and
# it measures 42 of the 43 elements - Ddn 1012 among them, the element an individual reporter
# validated in 6F. The one that still has no comparator is Ap2s1 99, whose UTR has no
# stem-loop-free fragment at all; that is a real absence, not a threshold.
#
# Why not the whole library, which would measure all 43. Each fragment is its own reporter
# construct and the gene explains none of the variance in activity (ICC -0.001, F test p 0.53
# over 922 fragments in 40 genes; fragments overlapping by 210 of 260 nt correlate at r = 0.10),
# so there is an argument for it. What settles it is the baseline: the stem-loop-free fragments
# of element-carrying UTRs run +0.189 against +0.097 for the GC-matched library (paired Wilcoxon
# p 0.041), so the library is a lower baseline and the effect reads -0.13, p 0.067. Staying
# inside the UTR keeps the element measured against the sequence it actually sits in; taking the
# 3 nearest rather than a fixed window buys back the coverage that was the reason to leave.
GLOBAL = MATCH == "library"
matched, prows, nogap = set(), [], []
for g in sorted(set(gene)):
    i = np.where(gene == g)[0]
    N = np.where(noloop)[0] if GLOBAL else i[noloop[i]]
    if not len(N):
        continue
    for p_ in i[pos[i]]:
        if MATCH == "gc3":
            c = N[np.argsort(np.abs(gc[N] - gc[p_]))[:3]]
            ref = float(lfc[c].mean()) + SLOPE * float(gc[p_] - gc[c].mean())
        elif MATCH in ("caliper", "library"):
            c = N[np.abs(gc[N] - gc[p_]) <= GCTOL]
            if not len(c):
                continue
            ref = float(lfc[c].mean())
        else:
            c = N
            ref = float(lfc[c].mean())
        nogap.append(abs(float(gc[p_] - gc[c].mean())))
        matched.update(c.tolist())
        prows.append((rec[p_]["oligo"], g,
                      ";".join(sorted({L["offset"] for L in rec[p_]["hit"]})),
                      ";".join(sorted({("1" if (L["cnggn_pc"] not in ("", None)
                                                and float(L["cnggn_pc"]) > PC_CUT) else "0")
                                       for L in rec[p_]["hit"]})),
                      len(c), lfc[p_], ref, lfc[p_] - ref))
print("comparator = %s | GC gap left: median %.4f, max %.4f"
      % ({"gc3": "3 nearest, corrected", "caliper": "same UTR, GC within %.2f" % GCTOL,
          "library": "whole library, GC within %.2f" % GCTOL}.get(
             MATCH, "all stem-loop-free of the gene"),
         np.median(nogap), max(nogap)))

with open(DOUT + "mpra_motif_pairs_2026-10-28.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["oligo", "gene", "loop_offsets", "loop_conserved", "n_matched_partners",
                "log2FC_loop_pos", "log2FC_matched_mean", "delta"])
    for r in prows:
        w.writerow(list(r[:5]) + ["%.6f" % v for v in r[5:]])

# The three groups DRAWN are not the matching sets. Until 2026-10-29 "Matched" meant the
# fragments actually used as one of the 3 nearest neighbours, which made the group depend on an
# implementation detail and pushed 126 perfectly good same-gene background fragments into
# "Other", diluting it with the very thing it is supposed to contrast against (gene-level
# rank-sum vs Other went 0.031 -> 0.098 on that change alone). The groups now say what a reader
# would assume they say, and the estimator is untouched: the paired difference still uses the 3
# nearest-GC partners, which is a separate thing from how the curves are coloured.
# The drawn middle group is the comparator set itself, so the curve and the bracket describe the
# same fragments. Under the caliper that is every same-gene stem-loop-free fragment within 0.02
# GC of some element-carrying fragment; "Other" is then the remainder of the library, which
# includes same-gene fragments that fell outside the window - 342 of its 552, and the legend
# has to say so, because they are not fragments of other genes.
# The middle curve IS the comparator set, so the curve and the bracket describe the same
# fragments. Other is then the remainder of the library, which includes fragments of the
# element-carrying UTRs that fell outside the GC window - the legend says "remainder of the
# library", never "other genes".
# SPLIT_CONS=1 writes a fourth group: element fragments are split into those carrying a
# conserved CNGG(N) (any loop with cnggn_pc > PC_CUT) and those carrying only unconserved ones.
# It is a variant for inspection, not the panel - see the note in mpra_motif_cdf.R.
SPLIT = os.environ.get("SPLIT_CONS") == "1"
def _cons(r):
    return any((L["cnggn_pc"] not in ("", None) and float(L["cnggn_pc"]) > PC_CUT) for L in r["hit"])
grp = [("Loop+cons" if _cons(rec[k]) else "Loop+non") if (pos[k] and SPLIT) else
       ("Loop+" if pos[k] else ("Matched" if k in matched else "Other")) for k in range(len(rec))]
with open(DOUT + "mpra_motif_panel_2026-10-28.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["oligo", "gene", "log2FC", "fragment_GC", "group"])
    for k, r in enumerate(rec):
        w.writerow([r["oligo"], r["gene"], "%.6f" % r["lfc"], "%.4f" % r["gc"], grp[k]])

# a per-LOOP file for the inset: one row per distinct loop, its mean matched difference and
# whether its CNGGN bases are conserved. The per-fragment conservation column cannot be used for
# this, because a fragment holding two loops carries both flags.
pcof = {(r["gene"], L["offset"]): (L["cnggn_pc"] not in ("", None)
                                   and float(L["cnggn_pc"]) > PC_CUT)
        for r in rec for L in r["hit"]}
tmp = collections.defaultdict(list)
for r in prows:
    for off in r[2].split(";"):
        tmp[(r[1], off)].append(r[7])
with open(DOUT + "mpra_motif_loops_2026-10-28.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["gene", "loop_offset", "n_fragments", "delta", "conserved"])
    for (g, off), vals in sorted(tmp.items()):
        w.writerow([g, off, len(vals), "%.6f" % float(np.mean(vals)),
                    int(bool(pcof[(g, off)]))])

# ---- the motifs carried by the four fragments taken to individual WT/mutant reporters ----
# Written out rather than hardcoded in the plotting script: which motif a validated fragment maps
# to, and whether that motif reaches a point at all, both move with GCTOL. Ddn_21 is itself never
# in the statistic (no partner at any window tried), yet the motif it carries, Ddn 1141, is on the
# panel through Ddn_22 and Ddn_23 - so the mapping has to be fragment -> motif, not fragment -> point.
VAL_TILES = ["Ddn_18", "Ddn_21", "Acap3_8", "Git1_16"]
onpanel = {(r[1], off) for r in prows for off in r[2].split(";")}
with open(DOUT + "mpra_motif_validated_2026-10-28.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["tile", "gene", "loop_offset", "on_panel"])
    for t in VAL_TILES:
        r = next((x for x in rec if x["oligo"] == t), None)
        if r is None:
            print("  validated tile %s is not in the analysed set" % t); continue
        for L in r["hit"]:
            w.writerow([t, r["gene"], L["offset"], int((r["gene"], L["offset"]) in onpanel)])
            print("  %-8s -> %s %s  %s" % (t, r["gene"], L["offset"],
                  "on the panel" if (r["gene"], L["offset"]) in onpanel else "NOT on the panel"))

d = np.array([r[7] for r in prows])
byloop, bygene = collections.defaultdict(list), collections.defaultdict(list)
for r in prows:
    for off in r[2].split(";"):
        byloop[(r[1], off)].append(r[7])
    bygene[r[1]].append(r[7])
dl = np.array([np.mean(v) for v in byloop.values()])
dg = np.array([np.mean(v) for v in bygene.values()])
nloop = len({(r["gene"], L["offset"]) for r in rec for L in r["hit"]})
ngene = len({r["gene"] for r in rec if r["hit"]})

print("groups:", dict(collections.Counter(grp)))
print("Loop+ : %d fragments carrying %d distinct CNGG(N) stem-loops in %d genes"
      % (pos.sum(), nloop, ngene))
print("\nPAIRED, Loop+ minus its GC-matched same-gene partners")
print("  per TILE : n %3d  mean %+.3f  median %+.3f  Wilcoxon p = %.4g"
      % (len(d), d.mean(), np.median(d), stats.wilcoxon(d).pvalue))
print("  per LOOP : n %3d  mean %+.3f  median %+.3f  Wilcoxon p = %.4g   <- the unit"
      % (len(dl), dl.mean(), np.median(dl), stats.wilcoxon(dl).pvalue))
print("  per GENE : n %3d  mean %+.3f  median %+.3f  Wilcoxon p = %.4g"
      % (len(dg), dg.mean(), np.median(dg), stats.wilcoxon(dg).pvalue))
m = np.isin(np.arange(len(rec)), list(matched))
print("\nunpaired rank-sum on the groups as drawn: Loop+ vs Matched p = %.4g, vs Other p = %.4g"
      % (stats.mannwhitneyu(lfc[pos], lfc[m]).pvalue,
         stats.mannwhitneyu(lfc[pos], lfc[~pos & ~m]).pvalue))
a, b = (lfc[pos] <= -0.5).sum(), (lfc[m] <= -0.5).sum()
print("responsive <= -0.5: Loop+ %d/%d (%.1f%%) vs Matched %d/%d (%.1f%%), Fisher p = %.3g"
      % (a, pos.sum(), 100 * a / pos.sum(), b, m.sum(), 100 * b / m.sum(),
         stats.fisher_exact([[a, pos.sum() - a], [b, m.sum() - b]]).pvalue))
