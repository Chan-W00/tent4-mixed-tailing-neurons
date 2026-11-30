"""g:Profiler (g:GOSt) on the vM35 MixT-down 81 genes, same settings as the Figure 4 GO (genome background, all sources, g:SCS
0.05, IEA kept); writes a web-export-shaped CSV (same columns as the user's 2026-10-02 export) for go_dotplot.R."""
import json, requests, pandas as pd
q = [g.strip() for g in open(r"DATA_ROOT/inputs/Desktop/DRS_vM35_2026-10-15/final/MTdown_vM35_81genes.txt", encoding="utf-8") if g.strip()]
assert len(q) == 81
body = {"organism": "mmusculus", "query": q, "sources": [], "user_threshold": 0.05, "significance_threshold_method": "g_SCS",
        "domain_scope": "annotated", "no_evidences": False, "no_iea": False, "all_results": False}
res = requests.post("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", json=body, headers={"User-Agent": "TENT4-analysis"}, timeout=300).json()
json.dump(res, open("gost_genome_vM35_81.json", "w", encoding="utf-8"), ensure_ascii=False)
genes = res["meta"]["genes_metadata"]["query"]["query_1"]["ensgs"]; mp = res["meta"]["genes_metadata"]["query"]["query_1"]["mapping"]
e2s = {e: s for s, es in mp.items() for e in es}
rows = [{"source": t["source"], "term_name": t["name"], "term_id": t["native"], "highlighted": str(t.get("highlighted", False)).lower(),
         "adjusted_p_value": t["p_value"], "term_size": t["term_size"], "query_size": t["query_size"],
         "intersection_size": t["intersection_size"], "effective_domain_size": t["effective_domain_size"],
         "intersections": ",".join(sorted(e2s.get(genes[i], genes[i]).upper() for i, ev in enumerate(t["intersections"]) if ev))}
        for t in res["result"]]
pd.DataFrame(rows).sort_values(["source", "adjusted_p_value"]).to_csv("gProfiler_vM35_MTdown81.csv", index=False)
print(res["meta"]["version"], len(rows), "terms")
