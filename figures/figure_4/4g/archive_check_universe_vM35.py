"""Archive helper (written 2026-10-23 for the v17 panel archive; read-only on all inputs).
No saved script writes the current drs_universe_relwin.csv (5,153 genes, vM35); it was assembled on 2026-10-15/19 from
criteria_grid.py's gene_table_vM35.csv with the MixT-down rule below and the dCKO-down 443 list. This script rebuilds the
universe, the MixT-down (is_x) and MixT-down n dCKO-down (is_y) flags and every plotted column from gene_table_vM35.csv and
asserts that they equal drs_universe_relwin.csv, so the chain parquet -> criteria_grid.py -> panel table is documented.
Rule: universe = WT pooled eligible reads (3'-terminal 20 % window, start20perc) >= 300, gene in the ActD and cortex RNA-seq
tables (criteria_grid.py already restricts to those); MixT-down = raw WT MixT+ % >= 3, >= 5 MixT+ reads in each WT library,
continuity-corrected MixT+ log2FC (dCKO/WT) <= -1; MixT-down n dCKO-down = MixT-down and in co_down_lfc_ranking_results.csv (443).
Usage: python -I archive_check_universe_vM35.py <gene_table_vM35.csv> <drs_universe_relwin.csv> <co_down_lfc_ranking_results.csv>
"""
import sys
import numpy as np, pandas as pd
gt, uni, cd = sys.argv[1:4]
g = pd.read_csv(gt); u = pd.read_csv(uni).set_index("gene_name"); dd = set(pd.read_csv(cd).gene.dropna().astype(str))
assert len(dd) == 443
U = g[g.el_WT >= 300].set_index("gene_name")
x = (U.wt_pct >= 3) & (U.r1 >= 5) & (U.r2 >= 5) & (U.het <= -1)
y = x & U.index.isin(dd)
assert set(U.index) == set(u.index) and len(U) == 5153
U = U.loc[u.index]; x = x.loc[u.index]; y = y.loc[u.index]
assert (x == u.is_x).all() and x.sum() == 81 and (y == u.is_y).all() and y.sum() == 50
cc = lambda k, n: 100 * (k + 0.5) / (n + 1)
pairs = {"het_log2fc": U.het, "g_log2fc": U.g_log2fc, "tail_log2fc": U.tail_log2fc, "HL_L2FC": U.HL_L2FC, "rna_log2fc": U.rna_log2fc,
         "eligible_WT": U.el_WT, "eligible_dCKO": U.el_dCKO, "mixed_WT": U.mx_WT, "mixed_dCKO": U.mx_dCKO, "hi_WT": U.hi_WT, "hi_dCKO": U.hi_dCKO,
         "wt_percent": cc(U.mx_WT, U.el_WT), "dcko_percent": cc(U.mx_dCKO, U.el_dCKO)}
for c, v in pairs.items():
    d = float(np.nanmax(np.abs(u[c].values - v.values))); assert d < 1e-9, (c, d); print(f"{c:14s} max |diff| {d:.1e}")
print("OK: U 5,153 / MixT-down 81 / MixT-down n dCKO-down 50 rebuilt exactly from gene_table_vM35.csv")
