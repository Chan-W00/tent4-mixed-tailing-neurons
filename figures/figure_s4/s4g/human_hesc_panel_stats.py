# -*- coding: utf-8 -*-
"""Statistics and background curve for the hESC + RG7834 CDF panel (fig6_human_hesc_cdf.R). (2026-10-19)

Background = non-target genes matched to each target ortholog on abundance (log10 CPM, +-0.10) AND
log10 3'UTR length (+-0.10) AND 3'UTR GC (+-0.02) - the full control of human_hesc_gc_control.py, whose
matching is copied here unchanged. In these hESC data 3'UTR GC alone predicts the RG7834 response
(b -0.25, p 2e-52) and the target orthologs are GC-rich, so abundance-only matching is not enough.

Outputs (read by the panel script, nothing is pasted by hand any more):
  ../stats/human_hesc_matched_draws_full.csv   gene_set, l2fc - 200 pooled draws for the background curve
  ../stats/human_hesc_panel_stats.csv          gene_set, n_target, n_matched, target_median, background,
                                                p_matched (two-sided empirical, 10,000 draws), p_others (Mann-Whitney)
Gene sets come from stats/human_hesc_genes.csv (human_public_targets.py; dCKO-down = Table S1 dCKO-down).
Usage: python human_hesc_panel_stats.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "stats"
DATA = HERE.parent / "data"
RNG = np.random.default_rng(20261019)
B, B_CURVE = 10000, 200
W = dict(log_ab=0.10, log_len=0.10, utr3_gc=0.02)
CONTROLS = ["log_ab", "log_len", "utr3_gc"]

g = pd.read_csv(OUT / "human_hesc_genes.csv")
u = pd.read_csv(DATA / "human_utr3_gc.csv")
g = g.merge(u[["gene", "utr3_len", "utr3_gc"]], on="gene", how="left")
g["log_ab"] = np.log10(g.base + 1e-9)
g["log_len"] = np.log10(g.utr3_len)
sub = g[g.utr3_gc.notna()].copy()


def pools_for(col_set, tab):
    t = tab[tab[col_set]]
    o = tab[~tab[col_set]].sort_values(CONTROLS[0])
    key = o[CONTROLS[0]].values
    lo = np.searchsorted(key, t[CONTROLS[0]].values - W[CONTROLS[0]])
    hi = np.searchsorted(key, t[CONTROLS[0]].values + W[CONTROLS[0]])
    pools = []
    for i, (a, b) in enumerate(zip(lo, hi)):
        if b <= a:
            continue
        ok = np.ones(b - a, bool)
        for c in CONTROLS[1:]:
            ok &= np.abs(o[c].values[a:b] - t[c].values[i]) <= W[c]
        sel = np.flatnonzero(ok) + a
        if len(sel):
            pools.append(sel)
    return t, o, pools


def draw(pools, n):
    flat = np.concatenate(pools); bo = np.cumsum([0] + [len(p) for p in pools])
    return flat[(bo[:-1] + RNG.random((n, len(pools))) * np.diff(bo)).astype(int)]


# 2026-10-19 later: 10,000 draws put the dCKO-down p at its floor (1e-4, no draw as extreme), so the reported p now comes
# from 100,000 draws on a SEPARATE generator - the original stream (10,000 null + 200 curve draws) is untouched, so the
# background curve in the panel is unchanged. p_matched_10k keeps the old value.
B_BIG, CHUNK = 100000, 10000
RNG2 = np.random.default_rng(20261020)


def null_big(pools, val):
    flat = np.concatenate(pools); bo = np.cumsum([0] + [len(p) for p in pools])
    out = []
    for _ in range(B_BIG // CHUNK):
        idx = flat[(bo[:-1] + RNG2.random((CHUNK, len(pools))) * np.diff(bo)).astype(int)]
        out.append(np.median(val[idx], axis=1))
    return np.concatenate(out)


rows, curves = [], []
for s in ("dCKO-down", "MixT-down"):
    t, o, pools = pools_for(s, sub)
    val = o.l2fc.values
    null = np.median(val[draw(pools, B)], axis=1)
    obs = float(g.loc[g[s], "l2fc"].median())        # all mapped orthologs, as drawn in the panel
    p10k = max(2 * min((null <= obs).mean(), (null >= obs).mean()), 1 / B)
    nb = null_big(pools, val)
    p = max(2 * min((nb <= obs).mean(), (nb >= obs).mean()), 1 / B_BIG)
    p_oth = stats.mannwhitneyu(g.loc[g[s], "l2fc"], g.loc[~g[s], "l2fc"]).pvalue
    rows.append(dict(gene_set=s, n_target=int(g[s].sum()), n_with_utr=len(t), n_matched=len(pools),
                     target_median=round(obs, 4), background=round(float(null.mean()), 4),
                     p_matched=p, p_others=p_oth, p_matched_10k=p10k, n_draws=B_BIG,
                     draws_as_extreme=int(min((nb <= obs).sum(), (nb >= obs).sum()))))
    curves.append(pd.DataFrame(dict(gene_set=s, l2fc=val[draw(pools, B_CURVE)].ravel())))
R = pd.DataFrame(rows)
R.to_csv(OUT / "human_hesc_panel_stats.csv", index=False)
pd.concat(curves).to_csv(OUT / "human_hesc_matched_draws_full.csv", index=False)
print(R.to_string(index=False))
print(f"wrote {OUT / 'human_hesc_panel_stats.csv'} and human_hesc_matched_draws_full.csv")
