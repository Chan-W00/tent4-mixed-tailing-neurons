"""Archive helper (written 2026-10-23 for the v17 panel archive; read-only on all inputs).
Adds to the existing Figure 4 DRS statistics the numbers the archive needs but the panel scripts do not write:
 E   group sizes and the MixT-down rule counts (drs_universe_relwin.csv)
 G-J Cliff's delta per comparison next to the existing Wilcoxon/Holm p (xyz_boxplot_stats.csv), genes above the 4H axis cap
 K   Wilson 95 % CI of the pooled MixT+ / G+ percentages, per-mouse percentages, Fisher odds ratio (gene_tail_<gene>_counts.csv)
 L   reads per gene and genotype, reads per row bin, number of row bins (gene_heatmap_<gene>_relative*.csv)
Usage: python -I archive_drs_stats.py <out_dir>
"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, rankdata
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
V = "DATA_ROOT/inputs/Desktop/Figure_4_vM35"
U_CSV = os.environ.get("U_CSV")   # archive 2026-11-03: the MixT-down 91 table (../data/drs_universe_drsonly_2026-11-03.csv)
u = pd.read_csv(U_CSV or V + "code/drs/drs_universe_relwin.csv")
if U_CSV: assert len(u) == 5827 and u.is_x.sum() == 91 and u.is_y.sum() == 57
else: assert len(u) == 5153 and u.is_x.sum() == 81 and u.is_y.sum() == 50
# ---- E
raw_wt = 100 * u.mixed_WT / u.eligible_WT
e = pd.DataFrame([dict(item="genes plotted (universe U)", value=len(u)), dict(item="MixT-down (purple)", value=int(u.is_x.sum())),
     dict(item="Others (grey)", value=int((~u.is_x).sum())), dict(item="MixT-down that are dCKO-down (not drawn in E)", value=int(u.is_y.sum())),
     dict(item=("universe rule: WT pooled eligible reads (3' 20 % window) >= 300, dCKO eligible >= 1, G+ and tail Log2FC finite (DRS alone)" if U_CSV
                else "universe rule: WT pooled eligible reads (3' 20 % window) >= 300 and gene in ActD and cortex RNA-seq tables"), value=len(u)),
     dict(item="min WT eligible reads in U", value=int(u.eligible_WT.min())),
     dict(item="MixT-down: raw WT MixT+ % >= 3 (min among MixT-down)", value=round(float(raw_wt[u.is_x].min()), 3)),
     dict(item="MixT-down: continuity-corrected MixT+ log2FC dCKO/WT <= -1 (max among MixT-down)", value=round(float(u.het_log2fc[u.is_x].max()), 3)),
     dict(item="plotted coordinates = 100*(MixT+ + 0.5)/(eligible + 1), square-root axes; no test in this panel", value=np.nan)])
e.to_csv(os.path.join(OUT, "fig4E_counts.csv"), index=False)
# ---- G-J
s = pd.read_csv(os.environ.get("XYZ_STATS", V + "stats/xyz_boxplot_stats.csv"))
def cliff(a, b):
    r = rankdata(np.r_[a, b]); n1, n2 = len(a), len(b); return 2 * (r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2) - 1
rows = []
for _, r in s.iterrows():
    grp = u.is_x if r.comparison == "Z-X" else u.is_y
    a = u.loc[grp, r.metric].dropna().values; b = u.loc[~u.is_x, r.metric].dropna().values
    p = mannwhitneyu(a, b, alternative="two-sided", method="asymptotic").pvalue
    rows.append(dict(r, cliffs_delta_set_vs_Others=cliff(a, b), median_difference=np.median(a) - np.median(b), p_raw_recomputed_scipy=p))
gj = pd.DataFrame(rows)
gj.insert(0, "panel", gj.metric.map({"g_log2fc": "4G", "tail_log2fc": "4H", "HL_L2FC": "4I", "rna_log2fc": "4J"}))
gj["drawn_in_panel"] = gj.comparison.eq("Z-X")
gj["test"] = "Wilcoxon rank-sum, two-sided; Holm over the two comparisons (Z-X, Z-Y) of each readout"
gj.to_csv(os.path.join(OUT, "fig4GJ_stats_with_effect_size.csv"), index=False)
cap = u[u.tail_log2fc > 0.8][["gene_name", "is_x", "tail_log2fc"]]; cap.to_csv(os.path.join(OUT, "fig4H_genes_above_axis.csv"), index=False)
print(gj[["panel", "comparison", "median", "median_Z", "p_holm", "cliffs_delta_set_vs_Others", "p_raw", "p_raw_recomputed_scipy"]]); print(cap)
# ---- K
T = V + "code/drs/fig4_2x3_2026-10-12/tail/"
def wilson(k, n, z=1.959963984540054):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return 100 * (c - h), 100 * (c + h)
rows = []
for g in ["Ddn", "Kifc2", "Ncdn", "Psd", "Git1", "Ppp1r9b"]:
    c = pd.read_csv(T + f"gene_tail_{g}_counts.csv"); t = pd.read_csv(T + f"gene_tail_{g}_tails.csv")
    for col, lab in (("non_a", "MixT+"), ("high", "G+")):
        P = c[c.replicate == 0].set_index("condition")
        tab = [[P.loc["WT", col], P.loc["WT", "eligible"] - P.loc["WT", col]], [P.loc["dCKO", col], P.loc["dCKO", "eligible"] - P.loc["dCKO", col]]]
        orr, p = fisher_exact(tab)
        for cond in ["WT", "dCKO"]:
            k, n = P.loc[cond, col], P.loc[cond, "eligible"]; lo, hi = wilson(k, n)
            reps = c[(c.condition == cond) & (c.replicate > 0)].sort_values("replicate")
            rows.append(dict(gene=g, readout=lab, genotype=cond, reads_k=int(k), reads_n=int(n), pooled_pct=100 * k / n, wilson95_lo=lo, wilson95_hi=hi,
                             mouse1_pct=100 * reps.iloc[0][col] / reps.iloc[0].eligible,
                             mouse2_pct=100 * reps.iloc[1][col] / reps.iloc[1].eligible,
                             test="Fisher exact, two-sided, pooled reads WT vs dCKO", odds_ratio_WT_vs_dCKO=orr, p=p))
    for cond in ["WT", "dCKO"]:
        x = t[t.condition == cond].tail_length
        rows.append(dict(gene=g, readout="tail length (nt)", genotype=cond, reads_n=int(len(x)), median_nt=float(x.median()),
                         q25_nt=float(x.quantile(.25)), q75_nt=float(x.quantile(.75))))
k = pd.DataFrame(rows); k.to_csv(os.path.join(OUT, "fig4K_wilson_ci_and_reads.csv"), index=False)
print(k.head(8).to_string())
# ---- L
H = V + "code/drs/fig4_2x3_2026-10-12/heatmap/"
rows = []
for g in ["Ddn", "Kifc2", "Ncdn", "Psd", "Git1", "Ppp1r9b"]:
    pr = pd.read_csv(H + f"gene_heatmap_{g}_relative_profile.csv"); m = pd.read_csv(H + f"gene_heatmap_{g}_relative.csv")
    for cond in ["WT", "dCKO"]:
        n = int(pr[pr.condition == cond].reads.iloc[0]); nb = int(m[m.condition == cond].row.nunique())
        rows.append(dict(gene=g, genotype=cond, reads=n, row_bins=nb, reads_per_row_bin_nominal=25 if g in ("Ddn", "Kifc2", "Ncdn") else 26,
                         reads_per_row_bin_actual=round(n / nb, 2), position_columns=int(m.col.nunique()),
                         max_cell_pct=round(100 * float(m[m.condition == cond].value.max()), 2),
                         mean_profile_max_pct=round(100 * float((pr[pr.condition == cond].covered / pr[pr.condition == cond].reads).max()), 2)))
l = pd.DataFrame(rows); l["colour_cap_pct"] = 15; l["test"] = "none (descriptive panel)"
l.to_csv(os.path.join(OUT, "fig4L_reads_per_gene.csv"), index=False); print(l.to_string())
print("L reads range", l.reads.min(), l.reads.max())
