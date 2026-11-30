"""MixT-down criteria grid on the vM35 same-strand DRS table (user, 2026-10-15).
Fixed: cortex, WT pooled eligible (start20perc) >= 300, >= 5 MixT+ reads per WT replicate, MixT+ log2FC (dCKO/WT, cc) <= -1,
gene in the ActD half-life and cortex RNA-seq tables (as Figure 4's universe). Varied: dCKO eligible floor, WT MixT+ minimum %.
Per cell: MixT-down vs Others two-sided Wilcoxon for G-frequency, tail length (pooled median), half-life, RNA level log2FC;
dCKO-down overlap (Fisher). Output criteria_grid.csv."""
import numpy as np, pandas as pd
import os   # archive: OUTDIR (default <panel>/_rebuild) instead of the working directory
OUTDIR = os.environ.get("OUTDIR", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "_rebuild")); os.makedirs(OUTDIR, exist_ok=True)
from scipy.stats import mannwhitneyu, fisher_exact
A = r"DATA_ROOT/inputs/Desktop/TENT4_raw_data_claude/Figure_4_final_2026-09-21/raw/DRS_scatter_2026-09-19/data" + "/"   # archive: the path rewrite dropped the trailing "/" that A + "<file>" needs
hl = pd.read_excel(A + "ActD_mRNA_stability_assay.xlsx")
for c in ["BaseMean", "HL_FL", "HL_KO", "HL_L2FC"]: hl[c] = pd.to_numeric(hl[c], errors="coerce")
hl = hl[(hl.BaseMean > 10) & hl.HL_FL.between(2.524, 60.240) & hl.HL_KO.between(2.524, 60.240)].drop_duplicates("Gene")[["Gene", "HL_L2FC"]]
rna = pd.read_csv(A + "TENT4_8-week_Cortex_RNA-seq_GRCm39.csv"); rna["baseMean"] = pd.to_numeric(rna.baseMean, errors="coerce")
rna = rna[rna.baseMean > 10].drop_duplicates("Gene"); rna["rna_log2fc"] = pd.to_numeric(rna.log2FoldChange, errors="coerce")
dd = set(pd.read_csv(A + "co_down_lfc_ranking_results.csv").gene.dropna().astype(str))
W = "start20perc"
g = pd.read_parquet(r"DATA_ROOT/inputs/shared/gene_sample_statistics.parquet",
                    columns=["gene_id", "gene_name", "tissue", "condition", "replicate", "tail_lengths",
                             f"eligible_{W}_tail_read_count", f"has_spike_{W}_all_count", f"has_spike_{W}_high_count"])
g = g[(g.tissue == "cortex") & g.condition.isin(["WT", "dCKO"])]
rep = g.groupby(["gene_id", "gene_name", "condition", "replicate"], as_index=False).agg(
    el=(f"eligible_{W}_tail_read_count", "sum"), mx=(f"has_spike_{W}_all_count", "sum"), hi=(f"has_spike_{W}_high_count", "sum"))
wt = rep[rep.condition == "WT"].pivot(index=["gene_id", "gene_name"], columns="replicate", values="mx"); wt.columns = ["r1", "r2"]
p = rep.groupby(["gene_id", "gene_name", "condition"], as_index=False)[["el", "mx", "hi"]].sum().pivot(
    index=["gene_id", "gene_name"], columns="condition", values=["el", "mx", "hi"])
p.columns = [f"{a}_{b}" for a, b in p.columns]; p = p.join(wt).fillna(0)
med = g.groupby(["gene_id", "gene_name", "condition"])["tail_lengths"].apply(
    lambda s: np.nanmedian(np.concatenate([np.asarray(x, float) for x in s if x is not None])) if any(x is not None for x in s) else np.nan).unstack("condition")
p = p.join(med.rename(columns={"WT": "tail_WT", "dCKO": "tail_dCKO"})).reset_index()
cc = lambda k, n: (k + 0.5) / (n + 1.0)
p["het"] = np.log2(cc(p.mx_dCKO, p.el_dCKO) / cc(p.mx_WT, p.el_WT))
p["g_log2fc"] = np.log2(cc(p.hi_dCKO, p.el_dCKO) / cc(p.hi_WT, p.el_WT))
p["tail_log2fc"] = np.log2(p.tail_dCKO / p.tail_WT)
p["wt_pct"] = 100 * p.mx_WT / p.el_WT.clip(lower=1)
p = p.sort_values(["gene_name", "el_WT"], ascending=[True, False]).drop_duplicates("gene_name")
p = p.merge(hl, left_on="gene_name", right_on="Gene").drop(columns="Gene").merge(rna[["Gene", "rna_log2fc"]], left_on="gene_name", right_on="Gene").drop(columns="Gene")
p["dcko_down"] = p.gene_name.isin(dd)
p.to_csv(os.path.join(OUTDIR, "gene_table_vM35.csv"), index=False)
M = ["g_log2fc", "tail_log2fc", "HL_L2FC", "rna_log2fc"]
rows = []
for floor in [1, 50, 100, 150, 200, 250, 300]:
    for pct in [1, 1.5, 2, 2.5, 3, 3.5, 4, 5]:
        u = p[(p.el_WT >= 300) & (p.el_dCKO >= floor)].replace([np.inf, -np.inf], np.nan).dropna(subset=M)
        x = (u.wt_pct >= pct) & (u.r1 >= 5) & (u.r2 >= 5) & (u.het <= -1)
        r = dict(dcko_floor=floor, wt_min_pct=pct, U=len(u), n_mtdown=int(x.sum()))
        for m in M:
            a, b = u.loc[x, m], u.loc[~x, m]
            r[f"{m}_diff"] = a.median() - b.median(); r[f"{m}_p"] = mannwhitneyu(a, b).pvalue if len(a) > 2 else np.nan
        k1, n1, k0, n0 = int(u.dcko_down[x].sum()), int(x.sum()), int(u.dcko_down[~x].sum()), int((~x).sum())
        r.update(ov_mtdown=100 * k1 / max(n1, 1), ov_others=100 * k0 / n0, ov_p=fisher_exact([[k1, n1 - k1], [k0, n0 - k0]], "greater")[1])
        rows.append(r)
res = pd.DataFrame(rows); res.to_csv(os.path.join(OUTDIR, "criteria_grid.csv"), index=False)
print(res.round(4).to_string(index=False))
