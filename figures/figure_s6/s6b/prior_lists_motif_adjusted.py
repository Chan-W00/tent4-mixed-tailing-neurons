# -*- coding: utf-8 -*-
"""Figure S6B, adopted 2026-10-22 (user via Cell Ver. Draft): each list's CNGG(N) stem-loop density relative to control
genes, ADJUSTED for 3'UTR GC, 3'UTR length and brain expression by regression instead of bin matching.

Why: the bin-matched control of prior_lists_motif.py cannot be filled for the large lists (Hale dendrite-present needs
16,750 control genes, the pool holds 3,615; control 3'UTR GC 0.426 vs list 0.502), so rows were matched to different
degrees. Regression uses the whole pool for every row, draws nothing and is deterministic.

Model, per list (code audit 2026-10-22, scratch audit/s6b_adjust.py, moved here unchanged):
  genes = list genes + the pool (group_membership_04 'Others' minus the list itself; the Figure 6 pool)
  OLS  B_per_kb ~ L + cubic(3'UTR GC) + cubic(log10 3'UTR length) + cubic(log10 brain expression), HC3 SE
  adjusted ratio = mean(list) / (mean(list) - b_L)   [the list's mean over its expected mean at the same covariates]
  error bars (adopted 2026-10-22, second pass): 95 % gene-bootstrap percentile interval of the adjusted ratio - list
  genes and pool genes resampled with replacement, model refitted, BOOT = 1,000 resamples, seed 20261022 reset for
  every row (deterministic). The HC3 interval mean(list) / (mean(list) - b_L -/+ 1.96 SE) is kept as
  density_ratio_lo_hc3 / _hi_hc3 (it holds the list mean fixed, so its upper end runs out for small sets: MixT-down 4.21).
  p = HC3 Wald p of b_L (stars unchanged by the interval choice)
Published lists: 'without dCKO-down' (TENT4 targets = dCKO-down U MixT-down removed from the list); BH over the 8 lists
within each version. MixT-down / dCKO-down (this study) keep their own p.
Output: ../stats/prior_lists_motif_adj.csv in the schema of prior_lists_motif.csv, so fig6s_prior_lists_bars.R reads it
with PSUF=_adj (density = list mean, density_ctrl = adjusted expected mean, n_ctrl = pool size, ctrl_short = 0;
phastCons columns copied from prior_lists_motif.csv - not drawn with DENSITY_ONLY=1).
../stats/prior_lists_motif_adj_bootci.csv: both intervals side by side.
usage: python prior_lists_motif_adjusted.py
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

HERE = Path(__file__).resolve().parent
SCR = HERE.parent / "data"
OUT = HERE.parent / "stats"
LISTS = Path(r"DATA_ROOT/inputs/Documents/Data analysis hub/TENT4 MPRA - Claude/Motif_density_conservation_analysis/"   # archive 2026-10-23: the path rewrite had eaten this separator
             r"results/261018_prior_lists/Previously_reported_8_datasets_gene_lists_2026-10-19.csv")
DCKO = Path(r"DATA_ROOT/source/Figure 3/"
            r"Cortex_Hippocampus_comparison/co_down_lfc_ranking_results.csv")
T1 = Path(r"DATA_ROOT/inputs/Documents/Research/TENT4/Manuscript/Submission_Cell_v16_2026-10-21/Table_S1_RNAseq_CTX_HIP.xlsx")
FORMULA = ("B_per_kb ~ L + utr3_gc + I(utr3_gc**2) + I(utr3_gc**3) + loglen + I(loglen**2) + I(loglen**3)"
           " + expr + I(expr**2) + I(expr**3)")
BOOT = int(os.environ.get("BOOT", 1000))

m = pd.read_csv(SCR / "gene_metrics.tsv", sep="\t"); m = m.rename(columns={m.columns[0]: "gene"})
gc = pd.read_csv(SCR / "mouse_utr3_gc.csv")[["gene", "utr3_gc"]]
t1 = pd.read_excel(T1, sheet_name="Table S1", usecols=["gene", "CTX_baseMean", "HIP_baseMean"])
t1["expr"] = np.log10((t1.CTX_baseMean + t1.HIP_baseMean) / 2 + 1)
m = m.merge(gc, on="gene", how="left").merge(t1[["gene", "expr"]], on="gene", how="left")
m = m[m.utr3_gc.notna() & (m.utr3_len > 0) & m.expr.notna()].drop_duplicates("gene").set_index("gene")
m["loglen"] = np.log10(m.utr3_len)

g04 = pd.read_csv(SCR / "group_membership_04.tsv", sep="\t")
others_all = set(g04.gene[g04.group == "Others"]) & set(m.index)
MT = set(g04.gene[g04.group == "MixT-down"])
D443 = list(pd.read_csv(DCKO).gene)
dcko = set(D443) | MT
L = pd.read_csv(LISTS)
lists = {"MixT-down (this study)": list(MT), "dCKO-down (this study)": D443,
         "dCKO-down only, not MixT-down (this study)": [g for g in D443 if g not in MT],
         **{c: [g for g in L[c].dropna().astype(str)] for c in L.columns}}
ref = pd.read_csv(OUT / "prior_lists_motif.csv").set_index(["list", "version"])


def fit(t, pool):
    d = pd.concat([m.loc[t].assign(L=1), m.loc[pool].assign(L=0)])
    return smf.ols(FORMULA, d).fit(cov_type="HC3")


rows, boots = [], []
for name, genes in lists.items():
    for version in ("all genes", "without dCKO-down"):
        if name.endswith("(this study)") and version != "all genes":
            continue
        t = sorted(g for g in set(genes) if g in m.index and (version == "all genes" or g not in dcko))
        pool = sorted(others_all - set(genes))
        r = fit(t, pool)
        lm = m.loc[t, "B_per_kb"].mean(); b, se = r.params["L"], r.bse["L"]; cf = lm - b
        lo, hi = lm / (cf + 1.96 * se), (lm / (cf - 1.96 * se) if cf - 1.96 * se > 0 else np.inf)
        old = ref.loc[(name, version)]
        rows.append(dict(list=name, version=version, n=len(t), n_dcko_in_list=len(set(t) & dcko), n_ctrl=len(pool),
                         density_ratio_lo_hc3=round(lo, 3), density_ratio_hi_hc3=round(hi, 3),
                         phastCons_diff_lo=old.phastCons_diff_lo, phastCons_diff_hi=old.phastCons_diff_hi,
                         ctrl_short=0, density=round(lm, 3), density_ctrl=round(cf, 3), density_ratio=round(lm / cf, 2),
                         density_p=r.pvalues["L"], motifs=old.motifs, phastCons=old.phastCons, phastCons_ctrl=old.phastCons_ctrl,
                         phastCons_diff=old.phastCons_diff, phastCons_p=old.phastCons_p))
        if BOOT:
            rng = np.random.default_rng(20261022); rr = []
            ta, pa = np.array(t), np.array(pool)
            for _ in range(BOOT):
                tb, pb = list(rng.choice(ta, len(ta))), list(rng.choice(pa, len(pa)))
                d = pd.concat([m.loc[tb].assign(L=1), m.loc[pb].assign(L=0)])
                bb = smf.ols(FORMULA, d).fit().params["L"]; lmb = m.loc[tb, "B_per_kb"].mean()
                rr.append(lmb / (lmb - bb) if lmb - bb > 0 else np.inf)
            boots.append(dict(list=name, version=version, ratio=round(lm / cf, 2), boot_lo=round(np.quantile(rr, 0.025), 3),
                              boot_hi=round(np.quantile(rr, 0.975), 3), hc3_lo=round(lo, 3), hc3_hi=round(hi, 3)))
            rows[-1].update(density_ratio_lo=boots[-1]["boot_lo"], density_ratio_hi=boots[-1]["boot_hi"])
        print(f"done {name} / {version}", flush=True)
R = pd.DataFrame(rows)
for col in ("density_p", "phastCons_p"):
    R[col.replace("_p", "_q")] = np.nan
    for v in R.version.unique():
        k = (R.version == v) & ~R.list.str.endswith("(this study)")
        R.loc[k, col.replace("_p", "_q")] = stats.false_discovery_control(R.loc[k, col])
R = R[list(pd.read_csv(OUT / "prior_lists_motif.csv", nrows=0).columns) + ["density_ratio_lo_hc3", "density_ratio_hi_hc3"]]
R.to_csv(OUT / "prior_lists_motif_adj.csv", index=False)
if BOOT:
    pd.DataFrame(boots).to_csv(OUT / "prior_lists_motif_adj_bootci.csv", index=False)
pd.set_option("display.width", 250, "display.max_columns", 30)
print(R[["list", "version", "n", "n_ctrl", "density_ratio", "density_ratio_lo", "density_ratio_hi", "density_p",
         "density_q"]].to_string(index=False))
