# -*- coding: utf-8 -*-
"""Loop retention in the human ortholog, four groups x loop definitions A / B / C (2026-10-19).

Same question as loop_retention.py - is a mouse 3'UTR stem-loop also present in the human ortholog's 3'UTR at the same
distance from the stop codon (within WINDOW nt) - redone on the Figure 6 standard (user, 2026-10-19):
  * groups as the motif density / conservation CDFs: MixT-down, its 3'UTR GC x length matched set (mouse_gc_matched_sets,
    3 x 3 x 3 bins - NOT the KNN set loop_retention.py used), Axon-translated ('Axon (cleaned)'), Others (not MixT-down /
    dCKO-down / Axon; loop_retention.py's 'Other' still held dCKO-down and Axon genes)
  * every definition: a mouse loop of definition D counts as retained when a human loop of the SAME definition lies
    within WINDOW nt. Loops come from server scripts/15_loop_offsets_ABC.py (human C folded there for the orthologs)
  * the test respects that loops of one gene are not independent: gene-cluster bootstrap of the difference in the
    retained fraction (genes resampled within group, 10,000 x, one seed per comparison), BH over the 3 controls;
    Fisher on loops is printed for reference only
Only loops whose offset lies inside the human 3'UTR (offset <= human length - 35) are asked (as loop_retention.py).
Usage: WINDOW=100 python loop_retention_abc.py  ->  ../stats/loop_retention_abc_w100.csv (+ _loops)
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "stats"
SCR = HERE.parent / "data"
WINDOW = int(os.environ.get("WINDOW", 100))
# MATCHED_FILE / RSUF (2026-10-22): an alternative matched set (e.g. mouse_len_expr_matched.tsv, no GC axis); outputs suffixed RSUF
RSUF = os.environ.get("RSUF", "")
B = 10000
GRP = ["MixT-down", "Expression/GC/length-matched", "Axon-translated", "Others"]

g04 = pd.read_csv(SCR / "group_membership_04.tsv", sep="\t")
gv2 = pd.read_csv(SCR / "group_membership.tsv", sep="\t")
gm = pd.read_csv(SCR / os.environ.get("MATCHED_FILE", "mouse_gc_len_expr_matched.tsv"), sep="\t")
axon = set(gv2.gene[gv2.group == "Axon (cleaned)"])
SETS = {"MixT-down": set(g04.gene[g04.group == "MixT-down"]),
        "Expression/GC/length-matched": set(gm.gene[gm.group == "Expression/GC/length-matched to MixT-down"]),
        "Axon-translated": axon,
        "Others": set(gv2.gene[gv2.group == "Others (non-dCKO-down)"]) - axon}

ml = pd.read_csv(SCR / "mouse_loops_ABC.csv")
# human C was folded for the Fig 6 genes in two runs (the 47 genes added with the expression-matched set: _add47);
# both tables hold every human A / B loop, so they are OR-combined per loop
hl = (pd.concat([pd.read_csv(SCR / "human_loops_ABC.csv"), pd.read_csv(SCR / "human_loops_ABC_add47.csv")])
      .groupby(["gene", "offset"], as_index=False)[["A", "B", "C", "C_folded"]].max())
hu = pd.read_csv(SCR / "loops_all_human_utr.csv")
hlen = dict(zip(hu.gene.str.upper(), hu.utr3_len))
# HUMAN_A=1 (2026-10-23, user via Cell Ver. Draft): the human Chan-Woo rule also requires the Chaewon rule, as mouse kept_B does
# (server 15_loop_offsets_ABC.py rule_B only checks a 4-6-dot run at index 15, so 921 of 12,622 human B loops fail A)
if os.environ.get("HUMAN_A") == "1":
    hl["B"] = hl.B & hl.A
ml["key"] = ml.gene.str.upper(); hl["key"] = hl.gene.str.upper()
folded_c = set(hl.key[hl.C_folded])


def boot_diff(a, b, seed):
    """a, b: per-gene (retained, loops) arrays; percentile p of the difference in pooled fractions."""
    rng = np.random.default_rng(seed)
    obs = a[:, 0].sum() / a[:, 1].sum() - b[:, 0].sum() / b[:, 1].sum()
    ia = rng.integers(0, len(a), (B, len(a))); ib = rng.integers(0, len(b), (B, len(b)))
    d = a[ia, 0].sum(1) / a[ia, 1].sum(1) - b[ib, 0].sum(1) / b[ib, 1].sum(1)
    return obs, np.quantile(d, 0.025), np.quantile(d, 0.975), min(1.0, 2 * min((d <= 0).mean(), (d >= 0).mean()) + 1 / B)


rows, loops_out = [], []
for D in ("A", "B", "C"):
    hloops = {k: np.sort(v.offset.values) for k, v in hl[hl[D]].groupby("key")}
    m = ml[ml[D]].copy()
    m = m[m.key.isin(hlen)]
    if D == "C":
        m = m[m.key.isin(folded_c)]            # human C exists only for the folded orthologs
    m["human_utr_len"] = m.key.map(hlen)
    m = m[m.offset <= m.human_utr_len - 35]
    def ret(r):
        arr = hloops.get(r.key)
        if arr is None:
            return False
        i = np.searchsorted(arr, r.offset)
        return any(0 <= j < len(arr) and abs(int(arr[j]) - int(r.offset)) <= WINDOW for j in (i - 1, i))
    m["retained"] = [ret(r) for r in m.itertuples()]
    per = {}
    for g in GRP:
        x = m[m.gene.isin(SETS[g])]
        gg = x.groupby("gene").retained.agg(["sum", "size"]).to_numpy(dtype=float)
        per[g] = gg
        rows.append(dict(definition=D, group=g, genes=len(gg), loops=len(x), retained=int(x.retained.sum()),
                         pct=round(100 * x.retained.mean(), 1) if len(x) else np.nan, vs="", diff=np.nan,
                         ci_lo=np.nan, ci_hi=np.nan, p=np.nan, p_fisher_loops=np.nan))
        loops_out.append(x.assign(definition=D, group=g)[["definition", "group", "gene", "offset", "mean_phastCons", "retained"]])
    tests = []
    for i, g in enumerate(GRP[1:], start=1):
        a, b = per["MixT-down"], per[g]
        obs, lo, hi, p = boot_diff(a, b, 20261019 + i)
        pf = stats.fisher_exact([[a[:, 0].sum(), a[:, 1].sum() - a[:, 0].sum()], [b[:, 0].sum(), b[:, 1].sum() - b[:, 0].sum()]])[1]
        tests.append(dict(definition=D, group="MixT-down", vs=g, diff=round(100 * obs, 1), ci_lo=round(100 * lo, 1),
                          ci_hi=round(100 * hi, 1), p=p, p_fisher_loops=pf))
    T = pd.DataFrame(tests)
    T["q"] = stats.false_discovery_control(T.p.values, method="bh")
    rows.extend(T.to_dict("records"))
R = pd.DataFrame(rows)
pd.set_option("display.width", 220, "display.max_columns", 20)
print(R.to_string(index=False))
R.to_csv(OUT / f"loop_retention_abc_w{WINDOW}{RSUF}.csv", index=False)
pd.concat(loops_out).to_csv(OUT / f"loop_retention_abc_loops_w{WINDOW}{RSUF}.csv", index=False)
print(f"wrote {OUT / f'loop_retention_abc_w{WINDOW}{RSUF}.csv'}")
