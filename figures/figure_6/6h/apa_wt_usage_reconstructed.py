"""Reconstruction (written 2026-10-23 for the panel archive) of apa_wt_usage.csv, the WT PAS usage printed in the
Figure S4F-H gene-model labels. The original file was made interactively on 2026-10-20 and no script was kept.
Rule: WT reads at the PAS / WT reads at PAS1 + PAS2 (all valid reads, both WT mice pooled), from
dcko_screen_reads_rel20.parquet (apa_vM35.py). Reproduces apa_wt_usage.csv exactly (n, pct, pct_round).
Usage: python apa_wt_usage_reconstructed.py <dcko_screen_reads_rel20.parquet> <out.csv>"""
import sys
import polars as pl
d = pl.read_parquet(sys.argv[1]).filter(pl.col("condition") == "WT")
u = (d.group_by("gene_name", "isoform").len(name="n").sort("gene_name", "isoform")
       .with_columns(pct=100 * pl.col("n") / pl.col("n").sum().over("gene_name"))
       .with_columns(pct_round=pl.col("pct").round(0).cast(pl.Int64))
       .rename({"gene_name": "gene"}))
u.write_csv(sys.argv[2])
