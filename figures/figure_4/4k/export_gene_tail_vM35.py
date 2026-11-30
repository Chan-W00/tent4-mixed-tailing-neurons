"""vM35 rebuild (2026-10-15) of export_gene_tail.py + export_gene_tail_relwin.py in one step.
Source: the co-author's vM35 same-strand table (shared/gene_sample_statistics.parquet, cortex rows).
Per gene: gene_tail_<gene>_counts.csv (start20perc eligible / has_spike_all / has_spike_high per replicate, replicate 0 =
pooled) and gene_tail_<gene>_tails.csv (tail_lengths of both replicates pooled per condition). Gene id = the one with the
largest WT + dCKO start20perc eligible count (as before).   Usage: python export_gene_tail_vM35.py Ddn,Kifc2,...
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
HERE = Path(__file__).resolve().parent
import os; OUTDIR = Path(os.environ.get("OUTDIR", HERE.parent / "_rebuild")); OUTDIR.mkdir(parents=True, exist_ok=True)   # archive: outputs to <panel>/_rebuild, not next to the script
SRC = Path(r"DATA_ROOT/inputs/shared/gene_sample_statistics.parquet")   # archive: was Path.home() / "Documents" / "shared" / ...
GENES = sys.argv[1].split(",")
W = "start20perc"; EL = f"eligible_{W}_tail_read_count"
d = pd.read_parquet(SRC, columns=["gene_id", "gene_name", "tissue", "condition", "replicate", "tail_lengths", EL,
                                  f"has_spike_{W}_all_count", f"has_spike_{W}_high_count"])
d = d[(d.tissue == "cortex") & d.condition.isin(["WT", "dCKO"]) & d.gene_name.isin(GENES)]
for gene in GENES:
    x = d[d.gene_name == gene]; gid = x.groupby("gene_id")[EL].sum().idxmax(); x = x[x.gene_id == gid]
    rows, tails = [], []
    for cond in ["WT", "dCKO"]:
        r = (x[x.condition == cond].groupby("replicate", as_index=False)
               .agg(eligible=(EL, "sum"), non_a=(f"has_spike_{W}_all_count", "sum"), high=(f"has_spike_{W}_high_count", "sum")))
        for _, y in r.iterrows():
            rows.append(dict(condition=cond, replicate=int(y.replicate), eligible=int(y.eligible), non_a=int(y.non_a), high=int(y.high)))
        rows.append(dict(condition=cond, replicate=0, eligible=int(r.eligible.sum()), non_a=int(r.non_a.sum()), high=int(r.high.sum())))
        for v in x[x.condition == cond].tail_lengths:
            if v is None: continue
            a = np.asarray(v, dtype=float); a = a[np.isfinite(a)]
            tails.extend(dict(condition=cond, tail_length=float(t)) for t in a)
    out = pd.DataFrame(rows); out.to_csv(OUTDIR / f"gene_tail_{gene}_counts.csv", index=False)
    pd.DataFrame(tails).to_csv(OUTDIR / f"gene_tail_{gene}_tails.csv", index=False)
    p = out[out.replicate == 0].set_index("condition")
    print("%-8s %s  MixT+ WT %.2f %% (%d) -> dCKO %.2f %% (%d) | tail reads %d / %d" % (gene, gid,
          100 * p.non_a.WT / p.eligible.WT, p.eligible.WT, 100 * p.non_a.dCKO / p.eligible.dCKO, p.eligible.dCKO,
          sum(1 for t in tails if t["condition"] == "WT"), sum(1 for t in tails if t["condition"] == "dCKO")))
