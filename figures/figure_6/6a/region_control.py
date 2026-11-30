# -*- coding: utf-8 -*-
"""Region control for the motif density: same genes, same motif, wrong part of the transcript.

The length- and GC-matched background answers "are these genes unusual among genes of the same
length and GC". It does not answer "is this about the 3'UTR at all". TENT4A/B act at the 3' end, so
a CNGGN stem-loop in the CDS or the 5'UTR of the SAME gene should show no enrichment. That makes the
other regions an internal control that needs no matching: same genes, same motif, same folding, same
conservation track, only the location differs. A positive result there would mean the signal is
something about these genes' sequence in general, not about the element where it can act.

Reported per region: loops per kb, against the same GC- and length-matched gene set used for the
3'UTR (so the comparison is like for like), and the per-site fold rate, which needs no matching.

Usage: [DEF=A|B] python region_control.py  ->  ../stats/region_control.csv (B) / region_control_defA.csv
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "stats"
SCR = Path(os.environ.get("SCR", HERE.parent / "data"))   # 2026-11-03: was a hardcoded _external_inputs path, a STALE v17-era mirror. The panel folder own data/ is the input of record; SCR overrides it.
REGIONS = [("3-utr", "3'UTR (where TENT4 acts)"), ("cds", "CDS"), ("5-utr", "5'UTR")]
MIN_LEN = 100
DEF = os.environ.get("DEF", "B")   # the Chaewon ("A") or Chan-Woo ("B") rule; the Seonghan rule is a 200-nt fold of
                                   # 3'UTR sites only and is not available here
N = f"{DEF}_n"

r = pd.read_csv(SCR / "region_control.csv")
target = set(pd.read_csv(SCR / "group_membership.tsv", sep="\t").query("group == 'MixT-down'").gene)
matched = set(pd.read_csv(SCR / "mouse_gc_len_expr_matched.tsv", sep="\t")
              .query("group == 'Expression/GC/length-matched to MixT-down'").gene)
print(f"MixT-down {len(target)} genes, expression/GC/length-matched control {len(matched)} genes")

rows = []
for reg, label in REGIONS:
    d = r[(r.region == reg) & (r.region_len >= MIN_LEN) & (r.sites > 0)].copy()
    d["per_kb"] = 1000 * d[N] / d.region_len
    t = d[d.gene.isin(target)]
    m = d[d.gene.isin(matched)]
    if len(t) < 10 or len(m) < 30:
        print(f"\n{label}: too few genes ({len(t)} / {len(m)})"); continue
    mw = stats.mannwhitneyu(t.per_kb, m.per_kb)
    kt, nt = int(t[N].sum()), int(t.sites.sum())
    km, nm = int(m[N].sum()), int(m.sites.sum())
    orr, pf = stats.fisher_exact([[kt, nt - kt], [km, nm - km]])
    print(f"\n== {label} ==")
    print(f"  region length median  target {t.region_len.median():.0f} nt, control {m.region_len.median():.0f} nt")
    print(f"  loops per kb          target {t.per_kb.mean():.3f} vs control {m.per_kb.mean():.3f}  "
          f"ratio {t.per_kb.mean() / m.per_kb.mean():.2f}x   MWU p = {mw.pvalue:.3g}")
    print(f"  per CNGGN site        target {kt / nt:.4f} vs control {km / nm:.4f}  "
          f"OR {orr:.2f}   Fisher p = {pf:.3g}")
    rows.append(dict(region=label, n_target=len(t), n_control=len(m),
                     per_kb_target=round(float(t.per_kb.mean()), 3),
                     per_kb_control=round(float(m.per_kb.mean()), 3),
                     per_kb_ratio=round(float(t.per_kb.mean() / m.per_kb.mean()), 3),
                     per_kb_p=mw.pvalue, site_rate_target=round(kt / nt, 4),
                     site_rate_control=round(km / nm, 4), site_OR=round(orr, 3), site_p=pf))
R = pd.DataFrame(rows)
R["per_kb_q"] = np.minimum(1, R.per_kb_p * len(R))       # Bonferroni over the three regions
R["site_q"] = np.minimum(1, R.site_p * len(R))
pd.set_option("display.width", 230, "display.max_columns", 20)
print("\n== summary (q = Bonferroni over the three regions) ==")
print(R.to_string(index=False))
OUT.mkdir(exist_ok=True)
f = OUT / ("region_control.csv" if DEF == "B" else f"region_control_def{DEF}.csv")
R.to_csv(f, index=False)
print(f"\nwrote {f}")
