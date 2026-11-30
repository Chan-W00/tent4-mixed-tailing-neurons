"""Stress the one place the criterion can bias the GROUP comparison: the identity threshold.

The cut is ONE global number (51.4 %, the 99th percentile of 35-nt windows from different genes).
Chance identity is not constant, though - two GC-rich windows agree more often by accident than two
AT-rich ones, simply because the base composition is skewed. If MixT-down windows are GC-richer than
the controls' (and the motif is CNGG(N), so they might be), a single global cut is more permissive
for MixT-down, and part of the group difference would be composition, not conservation.

This script answers it three ways, with no new data:

  1. Is the null actually GC-dependent?  Draw NULL_N cross-gene window pairs, record each pair's
     mean GC, and take the 99th percentile WITHIN GC bins.
  2. Do the groups differ in window GC?
  3. Does the group result survive a GC-CONDITIONED cut?  Re-decide every conserved / repositioned
     call against the 99th percentile of its own GC bin and recount retention per group.

Also prints two sanity checks that cost nothing here:
  4. transcript choice - the human/mouse 3' UTR length ratio per group (a grossly mismatched pair
     means the alignment compared the wrong isoforms).
  5. for loops called mouse-specific, how far the UCSC chain's human position sits from the one our
     alignment projected (read from liftover_check.csv if present) - the projection has to be right
     at the loops where we conclude ABSENCE, not only where we conclude presence.

usage: python 11_threshold_stress.py
env:   NULL_N=200000  NULL_Q=99  GCBINS=0.30,0.40,0.45,0.50,0.55,0.60,0.70
"""
import importlib.util as iu
import os

import numpy as np
import pandas as pd

HERE = "SERVER_ROOT/motif_ortholog"
spec = iu.spec_from_file_location("c", HERE + "/scripts/02_motif_ortholog_call.py")
C = iu.module_from_spec(spec)
spec.loader.exec_module(C)

NULL_N = int(os.environ.get("NULL_N", 200000))
NULL_Q = float(os.environ.get("NULL_Q", 99))
EDGES = [0.0] + [float(x) for x in os.environ.get(
    "GCBINS", "0.30,0.40,0.45,0.50,0.55,0.60,0.70").split(",")] + [1.0]
rng = np.random.default_rng(20261105)

GROUP_FILE = HERE + "/scripts/loops_group.tsv"      # gene<TAB>mouse_offset<TAB>group, written locally


def gc(s):
    return (s.count("G") + s.count("C")) / len(s)


MU = C.read_fa(HERE + "/data/utr3_mouse.fa")
HU = C.read_fa(HERE + "/data/utr3_human.fa")
mm, hh = C.mouse_motifs(), C.human_motifs()

mw = [w for w in (C.window(MU[k], o) for k, o in zip(mm.key, mm.offset) if k in MU) if w]
hw = [w for w in (C.window(HU[k], o) for k, o in zip(hh.key, hh.offset) if k in HU) if w]
mgc, hgc = np.array([gc(w) for w in mw]), np.array([gc(w) for w in hw])
print("windows for the null: mouse %s, human %s" % (format(len(mw), ","), format(len(hw), ",")))

# ---------------------------------------------------------------- 1. is the null GC-dependent?
i = rng.integers(0, len(mw), NULL_N)
j = rng.integers(0, len(hw), NULL_N)
nid = np.array([C.identity(mw[a], hw[b]) for a, b in zip(i, j)])
ngc = (mgc[i] + hgc[j]) / 2
glob = float(np.percentile(nid, NULL_Q))
print("\n=== 1. the cross-gene null, %s pairs" % format(NULL_N, ","))
print("  global: median %.1f %%, %gth pct %.1f %%   (the pipeline's cut is 51.4 %%)"
      % (np.median(nid), NULL_Q, glob))
lab = pd.cut(ngc, EDGES)
T = pd.DataFrame(dict(identity=nid, gcbin=lab)).groupby("gcbin", observed=True).identity.agg(
    pairs="size", median="median", cut=lambda x: np.percentile(x, NULL_Q)).round(1)
print(T.to_string())
CUTS = {str(k): float(v) for k, v in T["cut"].items()}
print("  spread of the GC-conditioned cut: %.1f to %.1f %% (global %.1f)"
      % (T["cut"].min(), T["cut"].max(), glob))

# ---------------------------------------------------------------- the real calls
R = pd.read_csv(HERE + "/out/motif_ortholog_calls.csv")
R = R[R.mouse_offset.notna()].copy()
R["mouse_offset"] = R.mouse_offset.astype(int)
R["key"] = R.gene.str.upper()
G = pd.read_csv(GROUP_FILE, sep="\t")
G["key"] = G.gene.str.upper()
# 2026-11-08: the paper renamed MT-down to MixT-down, but GROUP_FILE lives on the server and may
# still carry the old label. Map at the point of read rather than filtering on a name the
# producer does not use - the comparisons below would otherwise return EMPTY arms with nothing to
# stop the run. Tolerant of either spelling, so this keeps working once the server copy is
# regenerated under the new name.
G["group"] = G["group"].str.replace(r"^MT-down\b", "MixT-down", regex=True)
G["group"] = G["group"].str.replace("Matched to MT-down", "Matched to MixT-down")
R = R.merge(G[["key", "mouse_offset", "group"]], on=["key", "mouse_offset"], how="inner")
n_mixt = int(R.group.eq("MixT-down").sum())
assert n_mixt >= 50, (
    "MixT-down arm holds %d loops; %s carries the labels %s. If MT-down is not among them the "
    "mapping above no longer matches the producer." % (n_mixt, GROUP_FILE, sorted(G.group.unique())))
print("\nloops of the 6H set matched to a call: %d (MixT-down %d)" % (len(R), n_mixt))

mwin, hwin, pgc = [], [], []
for _, r in R.iterrows():
    a = C.window(MU.get(r.key, ""), r.mouse_offset) if r.key in MU else None
    b = (C.window(HU.get(r.key, ""), int(r.human_offset))
         if (r.key in HU and r.human_offset == r.human_offset) else None)
    mwin.append(a); hwin.append(b)
    pgc.append((gc(a) + gc(b)) / 2 if (a and b) else (gc(a) if a else np.nan))
R["mgc"] = [gc(a) if a else np.nan for a in mwin]
R["pair_gc"] = pgc

ORD = ["MixT-down", "Expression/GC/length-matched", "Axon-translated", "Others"]
SH = dict(zip(ORD, ["MixT-down", "Matched", "Axon", "Others"]))

# ---------------------------------------------------------------- 2. do the groups differ in GC?
print("\n=== 2. 35-nt window GC by group (mouse side, every definition-B loop)")
for g in ORD:
    d = R[R.group.eq(g)]
    print("  %-9s n %4d   GC mean %.3f   median %.3f   IQR %.3f-%.3f"
          % (SH[g], len(d), d.mgc.mean(), d.mgc.median(), d.mgc.quantile(.25), d.mgc.quantile(.75)))

# ---------------------------------------------------------------- 3. GC-conditioned cut
have = R.identity.notna() & R.pair_gc.notna()
R["gcbin"] = pd.cut(R.pair_gc, EDGES).astype(str)
R["cut_gc"] = R.gcbin.map(CUTS)
R["cons_global"] = R.call.eq("conserved")
R["cons_gc"] = have & (R.identity >= R.cut_gc)
print("\n=== 3. retention per group: one global cut vs a cut taken from the pair's own GC bin")
print("  %-9s %6s   %-14s %-14s %s" % ("group", "n", "global 51.4 %", "GC-conditioned", "demoted"))
for g in ORD:
    d = R[R.group.eq(g)]
    a, b = 100 * d.cons_global.mean(), 100 * d.cons_gc.mean()
    dem = int((d.cons_global & ~d.cons_gc).sum())
    pro = int((~d.cons_global & d.cons_gc).sum())
    print("  %-9s %6d   %12.1f %% %12.1f %%   -%d / +%d" % (SH[g], len(d), a, b, dem, pro))
rg = R[R.group.eq("MixT-down")], R[R.group.eq("Others")]
print("  MixT-down / Others:  global %.2fx   GC-conditioned %.2fx"
      % (rg[0].cons_global.mean() / rg[1].cons_global.mean(),
         rg[0].cons_gc.mean() / rg[1].cons_gc.mean()))

# ---------------------------------------------------------------- 4. transcript choice
print("\n=== 4. human / mouse 3' UTR length ratio (a grossly mismatched pair = wrong isoforms)")
R["ratio"] = R.human_utr / R.mouse_utr
for g in ORD:
    d = R[R.group.eq(g)].drop_duplicates("key")
    print("  %-9s genes %4d   ratio median %.2f  IQR %.2f-%.2f   outside 0.5-2.0: %.1f %%"
          % (SH[g], len(d), d.ratio.median(), d.ratio.quantile(.25), d.ratio.quantile(.75),
             100 * ((d.ratio < 0.5) | (d.ratio > 2.0)).mean()))

# ---------------------------------------------------------------- 5. projection where we say ABSENT
lc = HERE + "/out/liftover_check.csv"
if os.path.exists(lc):
    L = pd.read_csv(lc)
    L = L[L.lifted.notna() & L.projected.notna()].copy()
    L["d"] = (L.lifted - L.projected).abs()
    print("\n=== 5. UCSC chain vs our projected position, at the loops where we conclude ABSENCE")
    for c in ("conserved", "mouse-specific", "repositioned"):
        d = L[L.call.eq(c)]
        if len(d):
            print("  %-15s n %4d   median %.0f nt   within 5 nt %.1f %%   within 25 nt %.1f %%"
                  % (c, len(d), d.d.median(), 100 * (d.d <= 5).mean(), 100 * (d.d <= 25).mean()))

R.to_csv(HERE + "/out/threshold_stress.csv", index=False)
print("\nwrote out/threshold_stress.csv")
