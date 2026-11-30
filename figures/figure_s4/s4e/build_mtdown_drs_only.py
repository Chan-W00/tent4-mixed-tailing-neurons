"""MixT-down on the DRS universe alone (user ruling 2026-11-03: drop condition 1, the ActD half-life + RNA-seq gate).

Same gene table as criteria_grid.py (vM35 same-strand parquet, cortex, start20perc), same MixT-down conditions 2-5:
WT pooled eligible >= 300, >= 5 MixT+ reads in each WT replicate, WT MixT+ >= 3 %, MixT+ Log2FC (dCKO/WT, cc) <= -1.
DRS universe = WT eligible >= 300, dCKO eligible >= 1, G+ and tail Log2FC finite. HL_L2FC and rna_log2fc are joined
LEFT (NaN where the gene is not in that table), so each readout is compared on its own common universe downstream.
dCKO-down = the 2026-10-19 standard list (443, results/261019_hip_requant/sets/CoDown_new.txt).

Check before writing: with condition 1 switched back on, the build reproduces the current standard exactly
(U 5,153, MixT-down 81 = MTdown_vM35_81genes.txt, MixT-down ∩ dCKO-down 50 = MTdown_and_dCKOdown_vM35_50genes.txt,
and every column of Figure_4_vM35/code/drs/drs_universe_relwin.csv).
Writes (new names, nothing overwritten) to ../final_drs_only_2026-11-03/."""
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
import os   # archive 2026-11-03: inputs from _external_inputs, output to OUTDIR (default <panel>/_rebuild)
EXT = Path(r"DATA_ROOT/inputs")
FINAL = EXT / "Desktop/DRS_vM35_2026-10-15/final"
OUT = Path(os.environ.get("OUTDIR", HERE.parent / "_rebuild")); OUT.mkdir(parents=True, exist_ok=True)
A = EXT / "Desktop/TENT4_raw_data_claude/Figure_4_final_2026-09-21/raw/DRS_scatter_2026-09-19/data"
DD = EXT / "Documents/Data analysis hub/TENT4 MPRA - Claude/Motif_density_conservation_analysis/results/261019_hip_requant/sets/CoDown_new.txt"
REL = EXT / "Desktop/Figure_4_vM35/code/drs/drs_universe_relwin.csv"

hl = pd.read_excel(A / "ActD_mRNA_stability_assay.xlsx")
for c in ["BaseMean", "HL_FL", "HL_KO", "HL_L2FC"]: hl[c] = pd.to_numeric(hl[c], errors="coerce")
hl = hl[(hl.BaseMean > 10) & hl.HL_FL.between(2.524, 60.240) & hl.HL_KO.between(2.524, 60.240)].drop_duplicates("Gene")[["Gene", "HL_L2FC"]]
rna = pd.read_csv(A / "TENT4_8-week_Cortex_RNA-seq_GRCm39.csv"); rna["baseMean"] = pd.to_numeric(rna.baseMean, errors="coerce")
rna = rna[rna.baseMean > 10].drop_duplicates("Gene"); rna["rna_log2fc"] = pd.to_numeric(rna.log2FoldChange, errors="coerce")
dd = set(DD.read_text().split())
assert len(dd) == 443
W = "start20perc"
g = pd.read_parquet(EXT / "shared/gene_sample_statistics.parquet",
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
p["het_log2fc"] = np.log2(cc(p.mx_dCKO, p.el_dCKO) / cc(p.mx_WT, p.el_WT))
p["g_log2fc"] = np.log2(cc(p.hi_dCKO, p.el_dCKO) / cc(p.hi_WT, p.el_WT))
p["tail_log2fc"] = np.log2(p.tail_dCKO / p.tail_WT)
p = p.sort_values(["gene_name", "el_WT"], ascending=[True, False]).drop_duplicates("gene_name")
p = p.merge(hl, left_on="gene_name", right_on="Gene", how="left").drop(columns="Gene")
p = p.merge(rna[["Gene", "rna_log2fc"]], left_on="gene_name", right_on="Gene", how="left").drop(columns="Gene")
p = p.replace([np.inf, -np.inf], np.nan)
p["dcko_down"] = p.gene_name.isin(dd)


def build(cond1):
    need = ["g_log2fc", "tail_log2fc"] + (["HL_L2FC", "rna_log2fc"] if cond1 else [])
    u = p[(p.el_WT >= 300) & (p.el_dCKO >= 1)].dropna(subset=need).copy()
    u["is_x"] = (100 * u.mx_WT / u.el_WT >= 3) & (u.r1 >= 5) & (u.r2 >= 5) & (u.het_log2fc <= -1)
    u["is_y"] = u.is_x & u.dcko_down
    u["wt_percent"] = 100 * cc(u.mx_WT, u.el_WT); u["dcko_percent"] = 100 * cc(u.mx_dCKO, u.el_dCKO)
    u = u.rename(columns={"mx_WT": "mixed_WT", "el_WT": "eligible_WT", "mx_dCKO": "mixed_dCKO", "el_dCKO": "eligible_dCKO"})
    return u


COLS = ["gene_name", "is_x", "is_y", "wt_percent", "dcko_percent", "het_log2fc", "g_log2fc", "tail_log2fc", "HL_L2FC",
        "rna_log2fc", "mixed_WT", "eligible_WT", "mixed_dCKO", "eligible_dCKO", "hi_WT", "hi_dCKO"]
old = build(True)
x81 = set(FINAL.joinpath("MTdown_vM35_81genes.txt").read_text().split())
y50 = set(pd.read_csv(REL).query("is_y").gene_name)   # archive: the 50 list is not in _external_inputs; same genes as is_y of REL
assert len(old) == 5153 and set(old.gene_name[old.is_x]) == x81 and set(old.gene_name[old.is_y]) == y50
rel = pd.read_csv(REL).set_index("gene_name").sort_index()
o = old[COLS].set_index("gene_name").sort_index()
assert list(o.index) == list(rel.index)
for c in rel.columns:
    a, b = o[c].to_numpy(), rel[c].to_numpy()
    assert (a == b).all() if a.dtype == bool else np.allclose(a.astype(float), b.astype(float), equal_nan=True), c
print("condition-1 build reproduces U 5,153 / MixT-down 81 / ∩ 50 and every column of drs_universe_relwin.csv")

new = build(False)
X, Y = set(new.gene_name[new.is_x]), set(new.gene_name[new.is_y])
new[COLS + ["dcko_down"]].to_csv(OUT / "drs_universe_drsonly_2026-11-03.csv", index=False)
(OUT / f"MTdown_drsonly_{len(X)}genes.txt").write_text("\n".join(sorted(X)) + "\n")
(OUT / f"MTdown_and_dCKOdown_drsonly_{len(Y)}genes.txt").write_text("\n".join(sorted(Y)) + "\n")
(OUT / f"U_background_drsonly_{len(new)}.txt").write_text("\n".join(sorted(new.gene_name)) + "\n")
added = new[new.gene_name.isin(X - x81)].sort_values("het_log2fc")
added[["gene_name", "wt_percent", "dcko_percent", "het_log2fc", "HL_L2FC", "rna_log2fc", "dcko_down"]].to_csv(OUT / "added_genes.csv", index=False)
print(f"DRS-only: U {len(new)}, MixT-down {len(X)}, MixT-down ∩ dCKO-down {len(Y)}; lost {sorted(x81 - X)}")
print(f"  with half-life {int(new.HL_L2FC.notna().sum())} (MixT-down {int(new.HL_L2FC[new.is_x].notna().sum())}); "
      f"with RNA-seq {int(new.rna_log2fc.notna().sum())} (MixT-down {int(new.rna_log2fc[new.is_x].notna().sum())})")
print(added[["gene_name", "wt_percent", "dcko_percent", "HL_L2FC", "rna_log2fc", "dcko_down"]].round(2).to_string(index=False))
