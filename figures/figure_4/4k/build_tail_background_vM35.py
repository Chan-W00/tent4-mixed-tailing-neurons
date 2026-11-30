"""Background-referenced test of per-gene tail length (Figure 4 tail grid; method of 2026-10-12, see README).
Read-level Mann-Whitney on tail length is invalid (every read of a library shares its animal / RNA quality /
poly(A)-calling shift; 88-97 % false calls on a same-genotype null). Instead the gene's tail log2FC is referred to
the genes of comparable depth.
1) gene_tail_l2fc_cortex.csv - per gene: t = sample tail medians averaged with the sample's tail_read_count as weight,
   per genotype; e = summed eligible_start20perc_tail_read_count; l2 = log2(t_dCKO / t_WT).
   (Rebuilds, to 1e-13, the table the test was first run on.)
2) gene_tail_bg_p.csv - for each figure gene: background = genes with e_WT and e_dCKO >= 300 and e_WT within 0.5-2x
   of min(e_WT, e_dCKO) of the gene, the gene itself dropped; p = two-sided empirical percentile, floor 1/(n+1).
Input (vM35 rebuild 2026-10-15): the co-author vM35 parquet (shared/gene_sample_statistics.parquet), cortex WT/dCKO rows.
Usage: python build_tail_background.py Ddn,Kifc2,...
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
import os; OUTDIR = Path(os.environ.get("OUTDIR", HERE.parent / "_rebuild")); OUTDIR.mkdir(parents=True, exist_ok=True)   # archive: outputs to <panel>/_rebuild, not next to the script
GENES = sys.argv[1].split(",") if len(sys.argv) > 1 else ["Ddn", "Kifc2", "Ncdn", "Psd", "Git1", "Ppp1r9b"]
t = pd.read_parquet(Path(r"DATA_ROOT/inputs/shared/gene_sample_statistics.parquet"),   # archive: was Path.home() / "Documents" / "shared" / ...
                    columns=["gene_name", "tissue", "condition", "tail_median", "tail_read_count", "eligible_start20perc_tail_read_count"])
t = t[t.condition.isin(["WT", "dCKO"])]
t = t[t.tissue == "cortex"].copy()
t["wm"] = t.tail_median * t.tail_read_count
g = t.groupby(["gene_name", "condition"]).agg(wm=("wm", "sum"), w=("tail_read_count", "sum"),
                                              e=("eligible_start20perc_tail_read_count", "sum")).unstack()
tab = pd.DataFrame({"t_WT": g.wm.WT / g.w.WT, "t_dCKO": g.wm.dCKO / g.w.dCKO, "e_WT": g.e.WT, "e_dCKO": g.e.dCKO})
tab["l2"] = np.log2(tab.t_dCKO / tab.t_WT)
tab.index.name = "gene_name"
tab.to_csv(OUTDIR / "gene_tail_l2fc_cortex.csv")
bg = tab[(tab.e_WT >= 300) & (tab.e_dCKO >= 300)]
rows = []
for gene in GENES:
    r = bg.loc[gene]; n = min(r.e_WT, r.e_dCKO)
    b = bg[(bg.e_WT >= n / 2) & (bg.e_WT <= n * 2)].drop(index=gene, errors="ignore")
    pct = (b.l2 <= r.l2).mean()
    p = 2 * min(max(pct, 1 / (len(b) + 1)), max(1 - pct, 1 / (len(b) + 1)))
    rows.append(dict(gene=gene, log2FC=round(r.l2, 3), bg_n=len(b), percentile=round(100 * pct, 2), p=p))
out = pd.DataFrame(rows); out.to_csv(OUTDIR / "gene_tail_bg_p.csv", index=False)
print(out.to_string(index=False))
