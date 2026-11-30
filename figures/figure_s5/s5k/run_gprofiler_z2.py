"""Re-run the Figure S5K / S5L g:Profiler queries on the Figure 5F input criteria (2026-10-27).

Why this exists: in v17 the two Zcchc2 panels were drawn on cut-offs of their own, neither of them
Figure 5F's, and the legend said they followed 5F. Recovered from the exports' own intersection
genes:

    5F   Zcchc14 down   padj < 0.05, Log2FC < -1     1,608 genes   <- the criterion to match
    S5K  Zcchc2  down   padj < 0.1,  Log2FC < -1       576 genes
    S5L  Zcchc2  up     padj < 0.05, Log2FC > +0.5   1,763 genes

The user set the rule on 2026-10-27: match Zcchc14, and query GO only. This script writes both
query lists from the DESeq2 table and posts them to g:GOSt with 5F's settings (g:SCS 0.05,
domain_scope annotated, IEA kept), producing a web-export-shaped CSV for go_dotplot.R.

    python -X utf8 run_gprofiler_z2.py            # -> ../_rebuild/go/
    python -X utf8 run_gprofiler_z2.py <outdir>

Needs the network. The exports it produced are already in ../data, so the panel can be redrawn
without re-running this.
"""
import json
import math
import os
import sys

import pandas as pd
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DESEQ = os.path.join(HERE, "..", "..", "..", "_external_inputs", "Desktop", "z2_kd_mpn_rs",
                     "z2_kd_mpn_tri_rs_GRCm39.csv")
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "_rebuild", "go")
os.makedirs(OUT, exist_ok=True)

d = pd.read_csv(DESEQ)
d = d[d["Gene"].notna() & (d["Gene"] != "") & d["padj"].notna() & d["log2FoldChange"].notna()]

for tag, up, expect in (("down", False, 526), ("up", True, 762)):
    sel = d[(d["padj"] < 0.05) & ((d["log2FoldChange"] > 1) if up else (d["log2FoldChange"] < -1))]
    sel = sel.sort_values("log2FoldChange", ascending=not up).drop_duplicates("Gene")
    q = sel["Gene"].tolist()
    assert len(q) == expect, (tag, len(q), expect)
    open(os.path.join(OUT, f"z2kd_{tag}_padj0.05_lfc{'1' if up else '-1'}.txt"),
         "w", encoding="utf-8", newline="\n").write("\n".join(q) + "\n")

    body = {"organism": "mmusculus", "query": q,
            "sources": ["GO:BP", "GO:CC", "GO:MF"],          # GO only (user, 2026-10-27)
            "user_threshold": 0.05, "significance_threshold_method": "g_SCS",
            "domain_scope": "annotated", "no_evidences": False, "no_iea": False,
            "all_results": False}
    res = requests.post("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", json=body,
                        headers={"User-Agent": "TENT4-analysis"}, timeout=600).json()
    json.dump(res, open(os.path.join(OUT, f"gost_z2kd_{tag}.json"), "w", encoding="utf-8"),
              ensure_ascii=False)

    md = res["meta"]["genes_metadata"]["query"]["query_1"]
    genes, mp = md["ensgs"], md["mapping"]
    e2s = {e: s for s, es in mp.items() for e in es}
    rows = [{"source": t["source"], "term_name": t["name"], "term_id": t["native"],
             "adjusted_p_value": t["p_value"],
             "negative_log10_of_adjusted_p_value": -math.log10(t["p_value"]),
             "term_size": t["term_size"], "query_size": t["query_size"],
             "intersection_size": t["intersection_size"],
             "effective_domain_size": t["effective_domain_size"],
             "intersections": ",".join(sorted(e2s.get(genes[i], genes[i]).upper()
                                              for i, ev in enumerate(t["intersections"]) if ev))}
            for t in res["result"]]
    f = os.path.join(OUT, f"z2kd_mpn_rs_{tag}_deg_go_padj0.05_lfc1.csv")
    pd.DataFrame(rows).sort_values(["source", "adjusted_p_value"]).to_csv(f, index=False)
    print(f"{tag}: {len(q)} genes, g:Profiler {res['meta']['version']}, {len(rows)} terms -> {f}")
