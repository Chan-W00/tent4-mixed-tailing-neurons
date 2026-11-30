"""Separate the two questions the identity threshold is currently answering at once.

THE PROBLEM (2026-11-05). 02_motif_ortholog_call.py decides `conserved` on the identity of the
CANDIDATE human window - the 35-nt window centred on the human loop it picked. That one number is
being asked to answer two different things:

    (i)  is the alignment trustworthy at this locus?   -> should be read AT THE PROJECTED POSITION,
                                                           where the two windows are in register
    (ii) is a CNGG(N) hairpin at the right offset?     -> should be read as a POSITIONAL tolerance

Because they are fused, an element that genuinely slid a few nt inside a well-conserved region has
its identity depressed by the slide and can fall under the cut. That also means the +-25 nt anchor
tolerance looks inert (98.8 % of partners at shift 0) partly BECAUSE the threshold punishes any use
of it - a circular reassurance, so it has to be measured.

WHAT THIS DOES. For every mouse definition-B loop of the 6H set it computes

    region_id   identity(mouse window at o, human window at the PROJECTED position p)
                both 35 nt and in register by construction, so this is a clean read on (i)
    cand_id     the number the pipeline uses today
    shift       the chosen human loop's offset from p

and then re-decides with the two tests separated:

    conserved(k) = region_id >= CUT  AND  a qualifying human loop exists within k nt of p

for k = 0, 5, 10, 25, against the SAME null cut the pipeline uses (recomputed here from in-register
cross-gene pairs, which is what the null already was). It reports per group, and it splits out the
two classes the fused test cannot distinguish:

    locus conserved, element gone    region_id >= CUT, no human loop within k   <- real element loss
    locus not alignable              region_id <  CUT                           <- we cannot say

Nothing here changes any panel. It is a measurement of whether the current call is sound.

usage: python 12_decompose_call.py
env:   NULL_N=200000  NULL_Q=99
"""
import importlib.util as iu
import os

import numpy as np
import pandas as pd
from Bio import Align

HERE = "SERVER_ROOT/motif_ortholog"
spec = iu.spec_from_file_location("c", HERE + "/scripts/02_motif_ortholog_call.py")
C = iu.module_from_spec(spec)
spec.loader.exec_module(C)

NULL_N = int(os.environ.get("NULL_N", 200000))
NULL_Q = float(os.environ.get("NULL_Q", 99))
KS = [0, 5, 10, 25]
rng = np.random.default_rng(20261105)

MU = C.read_fa(HERE + "/data/utr3_mouse.fa")
HU = C.read_fa(HERE + "/data/utr3_human.fa")
mm, hh = C.mouse_motifs(), C.human_motifs()
MG = {k: v.reset_index(drop=True) for k, v in mm.groupby("key")}
HG = {k: v.reset_index(drop=True) for k, v in hh.groupby("key")}

G = pd.read_csv(HERE + "/scripts/loops_group.tsv", sep="\t")
G["key"] = G.gene.str.upper()
U = G[["key", "mouse_offset"]].drop_duplicates()
WANT = {k: sorted(d.mouse_offset.astype(int).unique()) for k, d in U.groupby("key")}
print("group rows %d over %d distinct loops (the matched control is a subset of Others: %d rows carry two groups)"
      % (len(G), len(U), len(G) - len(U)), flush=True)

# ---------------------------------------------------------------- the null, in register
mw = [w for w in (C.window(MU[k], o) for k, o in zip(mm.key, mm.offset) if k in MU) if w]
hw = [w for w in (C.window(HU[k], o) for k, o in zip(hh.key, hh.offset) if k in HU) if w]
i = rng.integers(0, len(mw), NULL_N)
j = rng.integers(0, len(hw), NULL_N)
nid = np.array([C.identity(mw[a], hw[b]) for a, b in zip(i, j)])
CUT = float(np.percentile(nid, NULL_Q))
print("null %s cross-gene pairs: median %.1f %%, %gth pct -> CUT %.1f %% (pipeline: 51.4)"
      % (format(NULL_N, ","), np.median(nid), NULL_Q, CUT), flush=True)

# ---------------------------------------------------------------- walk the genes
rows = []
for key, offs in WANT.items():
    mu, hu = MU.get(key), HU.get(key)
    if not mu or not hu or len(mu) < 35 or len(hu) < 35 or len(mu) * len(hu) > 2.5e8:
        for o in offs:
            rows.append(dict(key=key, offset=o, status="uncallable"))
        continue
    a = C.aligner().align(mu, hu)[0]
    m2h = np.full(len(mu), -1, dtype=np.int64)
    for (m0, m1), (h0, h1) in zip(a.aligned[0], a.aligned[1]):
        m2h[m0:m1] = np.arange(h0, h1)
    ho = np.asarray(HG[key].offset, dtype=np.int64) if key in HG else np.empty(0, dtype=np.int64)
    for o in offs:
        rec = dict(key=key, offset=o)
        wm = C.window(mu, o)
        p, d = (int(m2h[o]), 0) if (0 <= o < len(m2h) and m2h[o] >= 0) else (-1, -1)
        if p < 0:
            for dd in range(1, 11):
                for jx in (o - dd, o + dd):
                    if 0 <= jx < len(m2h) and m2h[jx] >= 0:
                        p, d = int(m2h[jx]) + (o - jx), dd
                        break
                if p >= 0:
                    break
        wh = C.window(hu, p) if p >= 0 else None
        if wm is None or p < 0 or wh is None:
            rows.append(dict(rec, status="uncallable"))
            continue
        rec["region_id"] = C.identity(wm, wh)
        rec["status"] = "ok"
        if len(ho):
            dist = np.abs(ho - p)
            rec["nearest"] = int(dist.min())
            b = int(np.argmin(dist))
            whb = C.window(hu, int(ho[b]))
            rec["cand_id"] = C.identity(wm, whb) if whb else np.nan
        else:
            rec["nearest"] = 10 ** 6
        rows.append(rec)

R = pd.DataFrame(rows).rename(columns={"offset": "mouse_offset"})
R = G[["key", "mouse_offset", "group"]].merge(R, on=["key", "mouse_offset"], how="left")
assert len(R) == len(G), "join changed the row count"
R.to_csv(HERE + "/out/decompose_call.csv", index=False)
print("loops: %d (uncallable %d)" % (len(R), (R.status == "uncallable").sum()))

ORD = ["MixT-down", "Expression/GC/length-matched", "Axon-translated", "Others"]
SH = dict(zip(ORD, ["MixT-down", "Matched", "Axon", "Others"]))
ok = R[R.status.eq("ok")].copy()

print("\n=== how far the two identities come apart (the fused number vs the in-register one)")
both = ok[ok.cand_id.notna()]
print("  loops with a human loop somewhere: %d" % len(both))
print("  region_id - cand_id : median %+.1f pp, 90th pct %+.1f pp, max %+.1f pp"
      % ((both.region_id - both.cand_id).median(),
         (both.region_id - both.cand_id).quantile(.90),
         (both.region_id - both.cand_id).max()))

print("\n=== retention per group, the two tests separated   (CUT %.1f %%)" % CUT)
hdr = "  %-9s %6s" % ("group", "n") + "".join("   k=%-6s" % k for k in KS) + "   locus ok  not alignable"
print(hdr)
for g in ORD:
    d = ok[ok.group.eq(g)]
    n = len(R[R.group.eq(g)])
    cells = ""
    for k in KS:
        cells += "   %7.1f %%" % (100 * ((d.region_id >= CUT) & (d.nearest <= k)).sum() / n)
    print("  %-9s %6d%s   %6.1f %%   %6.1f %%"
          % (SH[g], n, cells, 100 * (d.region_id >= CUT).sum() / n,
             100 * (d.region_id < CUT).sum() / n))

print("\n=== of the loci where the alignment IS trustworthy (region_id >= CUT), what happened")
for g in ORD:
    d = ok[ok.group.eq(g) & (ok.region_id >= CUT)]
    if not len(d):
        continue
    print("  %-9s n %4d   element present (k=25) %5.1f %%   element GONE %5.1f %%"
          % (SH[g], len(d), 100 * (d.nearest <= 25).mean(), 100 * (d.nearest > 25).mean()))

print("\n=== does the anchor tolerance do anything once identity is read in register?")
d = ok[ok.region_id >= CUT]
for k in KS:
    print("  k = %2d nt : %d loops" % (k, int((d.nearest <= k).sum())))
