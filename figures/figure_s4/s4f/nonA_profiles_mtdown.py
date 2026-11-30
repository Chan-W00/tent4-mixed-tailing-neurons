#!/usr/bin/env python3
"""Background-subtracted TENT4 signal profiles by tail length, for the plateau figure (2026-10-02).

Per tail-length bin (pooled 92 genes): WT minus dCKO spikes per read, both in nt from the 3' end
(1-nt bins, 7-nt running mean) and in relative position from the 3' end (0.01 bins, 0.05 running
mean); 5'-most 10 % of each tail dropped (3'UTR bleed). Each curve is also scaled to its own peak, so
the SHAPES can be compared across lengths. Writes spike_excess_profiles.csv (long format).
"""
import os
import numpy as np
import polars as pl

HERE = "DATA_ROOT/inputs/Desktop/DRS_spike_position"          # read-only source of the read-level spikes
OUTD = os.path.dirname(os.path.abspath(__file__))
# Figure S4 (2026-10-11, user): restrict to the CURRENT MixT-down list (rel 20 % window, WT >= 3 %; 73 genes). Read-level
# spike positions exist only for genes in mixtail_reads_92genes.parquet (the BAM subset), so 56 of the 73 are usable.
# vM35 (2026-10-19): READS = a read table in the mixtail format, GENES = a one-column gene list (header gene_name or none),
# OUT = output csv. Defaults reproduce the 2026-10-11 Figure S4 file (73 genes / 92-gene read table).
READS = os.environ.get("READS", os.path.join(HERE, "mixtail_reads_92genes.parquet"))
GFILE = os.environ.get("GENES", os.path.join(HERE, "MTdown_rel20_floor3_73genes.csv"))
OUTF = os.environ.get("OUT", "FigS4_nonA_profiles_MTdown73.csv")
MT73 = set(pl.read_csv(GFILE, has_header=GFILE.endswith(".csv"), new_columns=None if GFILE.endswith(".csv") else ["gene_name"])["gene_name"].to_list())
BINS = [(20, 60), (60, 100), (100, 140), (140, 180), (180, 240)]
d0 = pl.read_parquet(READS)
print("tissues in the read table:", d0.group_by("tissue").len().to_dicts())
d = (d0.filter(pl.col("gene_name").is_in(list(MT73)))
       .filter((pl.col("tail_length") >= 20) & (pl.col("tail_end") > pl.col("tail_start")))
       .with_columns(spn=(pl.col("tail_end") - pl.col("tail_start")) / pl.col("tail_length")))
sp = (d.select(["genotype", "tail_length", "tail_start", "spn", "spike_start"])
        .explode("spike_start").drop_nulls("spike_start")
        .with_columns(dist=(pl.col("spike_start") - pl.col("tail_start")) / pl.col("spn"))
        .with_columns(rel=pl.col("dist") / pl.col("tail_length"))
        .filter((pl.col("dist") >= 0) & (pl.col("rel") <= 0.9)))


def curve(vals_w, vals_k, nw, nk, edges, smooth):
    hw = np.histogram(vals_w, edges)[0] / nw
    hk = np.histogram(vals_k, edges)[0] / nk
    # edge-aware running mean: at the 3' end the window is cut short instead of padded with zeros, which
    # would fake a drop of the signal right at the terminus
    k = np.ones(smooth)
    return np.convolve(hw - hk, k, mode="same") / np.convolve(np.ones_like(hw), k, mode="same")


rows = []
for lo, hi in BINS:
    rd = d.filter(pl.col("tail_length").is_between(lo, hi, closed="left"))
    s = sp.filter(pl.col("tail_length").is_between(lo, hi, closed="left"))
    nw = rd.filter(pl.col("genotype") == "WT").height; nk = rd.filter(pl.col("genotype") == "dCKO").height
    L = float(rd.filter(pl.col("genotype") == "WT")["tail_length"].median())
    w = s.filter(pl.col("genotype") == "WT"); k = s.filter(pl.col("genotype") == "dCKO")
    lab = "%d-%d nt" % (lo, hi)
    for scale, col, edges, sm in [("nt", "dist", np.arange(0, 0.9 * hi + 1, 1.0), 7),
                                  ("rel", "rel", np.arange(0, 0.9 + 1e-9, 0.01), 5)]:
        ex = curve(w[col].to_numpy(), k[col].to_numpy(), nw, nk, edges, sm)
        mids = edges[:-1] + np.diff(edges) / 2
        keep = mids <= (0.9 * L if scale == "nt" else 0.9)
        for x, y in zip(mids[keep], ex[keep]):
            rows.append(dict(bin=lab, L=L, wt_reads=nw, dcko_reads=nk, scale=scale, x=float(x),
                             excess=float(y), norm=float(y / ex[keep].max())))
print("genes used:", d["gene_name"].n_unique(), " reads by tissue/genotype:", d.group_by(["tissue", "genotype"]).len().sort(["tissue", "genotype"]).to_dicts())
pl.DataFrame(rows).write_csv(os.path.join(OUTD, OUTF))
print("wrote", OUTF)
