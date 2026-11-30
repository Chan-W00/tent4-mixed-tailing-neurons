"""Statistics behind the Figure 4 tail-profile grid, one row per gene (2026-10-12).
MixT+ and G-frequency: pooled start20perc counts (gene_tail_<gene>_counts.csv, replicate 0 = pooled), WT vs dCKO,
two-sided Fisher exact test (within-library proportions - valid at read level). Tail length: medians of the pooled
reads (as drawn) and the background-referenced log2FC / p from gene_tail_bg_p.csv (NOT a read-level test).
Writes rebuilt/stats/tail_grid_stats.csv.   Usage: python tail_grid_stats.py Ddn,Kifc2,...
"""
import sys
from pathlib import Path
import pandas as pd
from scipy.stats import fisher_exact
HERE = Path(__file__).resolve().parent
import os; OUTDIR = Path(os.environ.get("OUTDIR", HERE.parent / "_rebuild")); OUTDIR.mkdir(parents=True, exist_ok=True)   # archive: outputs to <panel>/_rebuild, not next to the script
INDIR = Path(os.environ.get("TAIL_IN", OUTDIR))   # archive: reads steps 1-2 output (was HERE)
GENES = sys.argv[1].split(",")
bg = pd.read_csv(INDIR / "gene_tail_bg_p.csv").set_index("gene")
star = lambda p: "****" if p < 1e-4 else "***" if p < 1e-3 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
rows = []
for g in GENES:
    c = pd.read_csv(INDIR / f"gene_tail_{g}_counts.csv"); c = c[c.replicate == 0].set_index("condition")
    t = pd.read_csv(INDIR / f"gene_tail_{g}_tails.csv")
    r = dict(gene=g)
    for col, lab in (("non_a", "MTplus"), ("high", "Gfreq")):
        tab = [[c.loc["WT", col], c.loc["WT", "eligible"] - c.loc["WT", col]],
               [c.loc["dCKO", col], c.loc["dCKO", "eligible"] - c.loc["dCKO", col]]]
        p = fisher_exact(tab)[1]
        r.update({f"{lab}_WT_pct": round(100 * c.loc["WT", col] / c.loc["WT", "eligible"], 2),
                  f"{lab}_dCKO_pct": round(100 * c.loc["dCKO", col] / c.loc["dCKO", "eligible"], 2),
                  f"{lab}_fisher_p": p, f"{lab}_stars": star(p)})
    r.update(eligible_WT=int(c.loc["WT", "eligible"]), eligible_dCKO=int(c.loc["dCKO", "eligible"]),
             tail_median_WT=t[t.condition == "WT"].tail_length.median(), tail_median_dCKO=t[t.condition == "dCKO"].tail_length.median(),
             tail_log2FC_bg=bg.loc[g, "log2FC"], tail_bg_n=int(bg.loc[g, "bg_n"]), tail_bg_percentile=bg.loc[g, "percentile"],
             tail_p_bg=bg.loc[g, "p"], tail_stars=star(bg.loc[g, "p"]))
    rows.append(r)
out = pd.DataFrame(rows); (OUTDIR / "stats").mkdir(parents=True, exist_ok=True)
out.to_csv(OUTDIR / "stats" / "tail_grid_stats.csv", index=False)
print(out.to_string(index=False))
