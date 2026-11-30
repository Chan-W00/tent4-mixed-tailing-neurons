"""Figure S4 F-H (APA isoforms Timp2, Agap3, Mef2c) inputs from the SNU vM35 83-gene subset (2026-10-19).
Same rules as DRS_spike_position/isoform_dcko_screen.py + isoform_reads_relwin.py, read from the new tails parquets:
  reads   cortex, tail_status valid, per-read gene_name (transcriptome assignment; null = not counted for the gene)
  PAS     read 3' end = alignment start on '-', end on '+'; single-linkage clusters (gap > 50 nt), kept if >= 30 reads
          and >= 5 % of the gene's reads, named PAS1.. in transcription order
  calls   eligible = tail span (pa[2] - pa[1]) >= 500 signal samples; start500: any spike within 500 samples of
          pa[1]; rel20: any spike in the 3'-most 20 % of the span (mt), positive orientation there (g)
  tail    isoform log2FC = log2(mean dCKO replicate medians / mean WT replicate medians), referred to genes of comparable
          depth (gene_tail_l2fc_cortex.csv, both genotypes >= 300 eligible, e_WT within 0.5-2x of min(el_WT, el_dCKO)
          of the isoform), two-sided empirical percentile, floor 1/(n+1) - reproduces the 2026-10-12 isoform_tail_bg_p.csv
          exactly from the old inputs (checked 2026-10-19).
Writes dcko_screen_reads_rel20.parquet, dcko_screen_reads.parquet, apa_isoforms_vM35.csv, isoform_tail_bg_p.csv here."""
import os, collections
import numpy as np, pandas as pd, polars as pl
HERE = os.path.dirname(os.path.abspath(__file__))
SUB = os.path.join(os.path.expanduser("~"), "Desktop", "DRS_vM35_83genes_2026-10-19", "mt_downreg_subset", "tails")
TAB = os.path.join(HERE, "..", "..", "drs", "fig4_2x3_2026-10-12", "tail", "gene_tail_l2fc_cortex.csv")   # vM35 gene table
GENES = ["Timp2", "Agap3", "Mef2c"]
SAMPLES = ["Cortex_WT1", "Cortex_WT2", "Cortex_dCKO1", "Cortex_dCKO2"]
GAP, MIN_FRAC, MIN_READS = 50, 0.05, 30
d = pl.concat([pl.read_parquet(os.path.join(SUB, s + ".parquet")) for s in SAMPLES])
d = d.filter((pl.col("tail_status") == "valid") & pl.col("gene_name").is_in(GENES))
d = d.with_columns(end3=pl.when(pl.col("strand") == "-").then(pl.col("start")).otherwise(pl.col("end")),
                   condition=pl.col("sample").str.extract(r"_(WT|dCKO)\d"), replicate=pl.col("sample").str.extract(r"(\d)$").cast(pl.Int8),
                   tail_start=pl.col("pa").list.get(1), tail_end=pl.col("pa").list.get(2))
parts, rows = [], []
for g in GENES:
    x = d.filter(pl.col("gene_name") == g); strand = x["strand"][0]; e = np.sort(x["end3"].to_numpy())
    groups = np.split(e, np.where(np.diff(e) > GAP)[0] + 1)
    keep = sorted([k for k in groups if len(k) >= MIN_READS and len(k) >= MIN_FRAC * len(e)], key=lambda k: k.min(), reverse=(strand == "-"))
    for i, k in enumerate(keep):
        lo, hi = int(k.min()), int(k.max()); mode = int(collections.Counter(k.tolist()).most_common(1)[0][0])
        parts.append(x.filter(pl.col("end3").is_between(lo, hi)).with_columns(isoform=pl.lit("PAS%d" % (i + 1))))
        rows.append(dict(gene=g, isoform="PAS%d" % (i + 1), strand=strand, pas=mode, lo=lo, hi=hi, reads=len(k), share=len(k) / len(e)))
r = pl.concat(parts).with_columns(span=pl.col("tail_end") - pl.col("tail_start"))
sp = (r.select("sample", "read_id", "tail_start", "span", sk=pl.col("sk"), so=pl.col("so")).explode(["sk", "so"]).drop_nulls("sk")
        .with_columns(off=pl.col("sk") - pl.col("tail_start")).with_columns(rel=pl.col("off") / pl.col("span")))
s500 = sp.filter(pl.col("off").is_between(0, 500)).group_by("sample", "read_id").agg(mt=pl.lit(True), g=(pl.col("so") == 1).any())
srel = sp.filter((pl.col("rel") >= 0) & (pl.col("rel") <= 0.20)).group_by("sample", "read_id").agg(mt_rel=pl.lit(True), g_rel=(pl.col("so") == 1).any())
out = (r.join(s500, on=["sample", "read_id"], how="left").join(srel, on=["sample", "read_id"], how="left")
         .with_columns([pl.col(c).fill_null(False) for c in ["mt", "g", "mt_rel", "g_rel"]])
         .with_columns(eligible=pl.col("span") >= 500, eligible_rel=pl.col("span") >= 500)
         .select("sample", "read_id", "gene_name", "isoform", "condition", "replicate", "tail_length", "eligible", "mt", "g", "mt_rel", "g_rel", "eligible_rel"))
out.write_parquet(os.path.join(HERE, "dcko_screen_reads_rel20.parquet"))
out.select("sample", "read_id", "gene_name", "isoform", "condition", "replicate", "tail_length", "eligible", "mt", "g").write_parquet(os.path.join(HERE, "dcko_screen_reads.parquet"))
iso = pd.DataFrame(rows)
tab = pd.read_csv(TAB).set_index("gene_name"); bg = tab[(tab.e_WT >= 300) & (tab.e_dCKO >= 300)]
o = out.to_pandas(); bp = []
for _, k in iso.iterrows():
    y = o[(o.gene_name == k.gene) & (o.isoform == k.isoform)]
    med = y.groupby(["condition", "replicate"]).tail_length.median()
    el = y[y.eligible].groupby("condition").size()
    l2 = np.log2(med["dCKO"].mean() / med["WT"].mean()); n = min(el.get("WT", 0), el.get("dCKO", 0))
    b = bg[(bg.e_WT >= n / 2) & (bg.e_WT <= n * 2)]
    pct = (b.l2 <= l2).mean(); p = 2 * min(max(pct, 1 / (len(b) + 1)), max(1 - pct, 1 / (len(b) + 1)))
    bp.append(dict(gene=k.gene, isoform=k.isoform, log2FC=round(l2, 3), bg_n=len(b), percentile=round(100 * pct, 2), p=p))
    iso.loc[_, ["el_WT", "el_dCKO", "tailmed_WT", "tailmed_dCKO"]] = [el.get("WT", 0), el.get("dCKO", 0), med["WT"].mean(), med["dCKO"].mean()]
iso.to_csv(os.path.join(HERE, "apa_isoforms_vM35.csv"), index=False)
pd.DataFrame(bp).to_csv(os.path.join(HERE, "isoform_tail_bg_p.csv"), index=False)
print(iso.to_string(index=False)); print(pd.DataFrame(bp).to_string(index=False))
