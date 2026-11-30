#!/usr/bin/env python3
"""Bin the reads into a deepTools-style matrix: row bins x position bins, value = spike coverage.

The segment raster draws one line per read, which is honest but binary and gets noisy once the
rows are thinner than a printed pixel.  Binning the rows instead turns the same data into a
continuous density that a sequential colour map can carry, and lets every read be used rather than
a thinned sample.

Rows are all reads of the gene sorted by tail length, cut into NROW equal groups.  Columns are
position bins measured from the tail 3' end, either in nucleotides (X_MODE=absolute) or with every
tail scaled to 0-1 (relative).  A cell is (reads in that row bin covered by a spike at that
position) / (reads in that row bin whose tail reaches that position); in the relative mode every
read reaches every column, so the denominator is just the row-bin size.  Cells no read reaches are
left empty.

Usage: python gene_heatmap_matrix.py [GENE] [NROW] [NCOL]   env: X_MODE=absolute|relative, MAX_POS
       GENE=ALL pools the 92 genes.
Writes gene_heatmap_<GENE>_<mode>.csv and gene_heatmap_<GENE>_<mode>_profile.csv
"""
import os
import sys
import numpy as np
import polars as pl

HERE = os.path.dirname(os.path.abspath(__file__))
OUTDIR = os.environ.get("OUTDIR", os.path.join(HERE, "..", "_rebuild")); os.makedirs(OUTDIR, exist_ok=True)   # archive: outputs to <panel>/_rebuild (were written to HERE)
MIXDIR = os.environ.get("MIXDIR", r"DATA_ROOT/inputs/Desktop/Figure_4_vM35/code/drs/heatmap")   # archive: the per-read table in _external_inputs (was HERE/../../heatmap)
GENE = sys.argv[1] if len(sys.argv) > 1 else "Ddn"
NROW = int(sys.argv[2]) if len(sys.argv) > 2 else 200
NCOL = int(sys.argv[3]) if len(sys.argv) > 3 else 150
MODE = os.environ.get("X_MODE", "absolute")
MAX_POS = float(os.environ.get("MAX_POS", "150"))
assert MODE in ("absolute", "relative")

d = (pl.read_parquet(os.path.join(MIXDIR, os.environ.get("MIXTAIL", "mixtail_reads_92genes.parquet")))   # ARCHIVE: the copy in code/drs/heatmap
       .filter(pl.col("tissue").str.to_lowercase() == "cortex").drop("condition").rename({"genotype": "condition"})
       .filter(pl.col("tail_length") > 0)
       .with_columns(spn=(pl.col("tail_end") - pl.col("tail_start")) / pl.col("tail_length")))
if GENE != "ALL":
    d = d.filter(pl.col("gene_name") == GENE)
if d.height == 0:
    raise SystemExit("no reads for %s" % GENE)

hi = MAX_POS if MODE == "absolute" else 1.0
edges = np.linspace(0, hi, NCOL + 1)

# Reads per row bin are matched across conditions (user, 2026-09-30).  With a fixed NROW the bins
# hold different numbers of reads - 27 in WT against 11 in dCKO for Ddn - so one covered read makes
# a cell 0.04 in one panel and 0.09 in the other, and the same colour means different things.
# NROW is taken as the row count of the LARGEST condition; every other condition gets however many
# bins keep the reads per bin the same, and therefore a shorter block.
sizes = {c: d.filter(pl.col("condition") == c).height for c in ["WT", "dCKO"]}
# PER_BIN= fixes the bin size across GENES as well as across conditions, so a colour means the
# same number of reads in every panel; without it NROW fixes the row count and the bin size
# follows the gene's depth (4.5 reads for Shank3 against 36 for Ncdn).
PER_BIN = int(os.environ.get("PER_BIN", "0")) or max(1, round(max(sizes.values()) / NROW))
nrow_of = {c: max(1, round(n / PER_BIN)) for c, n in sizes.items() if n}
print("reads per row bin: %d  ->  %s" % (PER_BIN,
      ", ".join("%s %d rows (%d reads)" % (c, nrow_of[c], sizes[c]) for c in nrow_of)))

cells, profs = [], []
for cond in ["WT", "dCKO"]:
    x = d.filter(pl.col("condition") == cond).sort("tail_length").with_row_index("rank")
    n = x.height
    if n == 0:
        continue
    nr = nrow_of[cond]
    rb = np.minimum((x["rank"].to_numpy() * nr // n).astype(int), nr - 1)
    tl = x["tail_length"].to_numpy().astype(float)

    # denominator: reads in the row bin whose tail reaches the column
    den = np.zeros((nr, NCOL))
    if MODE == "absolute":
        reach = tl[:, None] >= edges[None, 1:]          # tail covers the whole column
        np.add.at(den, (rb, slice(None)), reach)
    else:
        np.add.at(den, (rb, slice(None)), np.ones((n, NCOL)))

    # numerator: (read, column) pairs touched by any spike, counted once per read
    s = (x.explode(["spike_start", "spike_length", "spike_orientation"])
           .drop_nulls("spike_start")
           .with_columns(a=(pl.col("spike_start") - pl.col("tail_start")) / pl.col("spn"),
                         b=(pl.col("spike_start") + pl.col("spike_length")
                            - pl.col("tail_start")) / pl.col("spn")))
    if MODE == "relative":
        s = s.with_columns(a=pl.col("a") / pl.col("tail_length"),
                           b=pl.col("b") / pl.col("tail_length"))
    s = s.filter((pl.col("a") >= 0) & (pl.col("a") <= hi))
    idx = s["rank"].to_numpy().astype(int)
    a = np.clip(s["a"].to_numpy(), 0, hi - 1e-9)
    b = np.clip(s["b"].to_numpy(), 0, hi - 1e-9)
    c0 = np.searchsorted(edges, a, "right") - 1
    c1 = np.searchsorted(edges, b, "right") - 1
    pairs = np.concatenate([np.stack([np.full(c - s0 + 1, i), np.arange(s0, c + 1)], 1)
                            for i, s0, c in zip(idx, c0, np.maximum(c1, c0))])
    pairs = np.unique(pairs, axis=0)                     # a read counts once per column
    num = np.zeros((nr, NCOL))
    np.add.at(num, (rb[pairs[:, 0]], pairs[:, 1]), 1)

    with np.errstate(invalid="ignore", divide="ignore"):
        val = np.where(den > 0, num / den, np.nan)
    rr, cc = np.meshgrid(np.arange(nr), np.arange(NCOL), indexing="ij")
    cells.append(pl.DataFrame(dict(condition=cond, row=rr.ravel(), col=cc.ravel(),
                                   mid=((edges[:-1] + edges[1:]) / 2)[cc.ravel()],
                                   value=val.ravel())))
    tot_n, tot_d = np.nansum(num, 0), np.nansum(den, 0)
    profs.append(pl.DataFrame(dict(condition=cond, col=np.arange(NCOL),
                                   mid=(edges[:-1] + edges[1:]) / 2,
                                   covered=tot_n, reads=tot_d)))
    print("%-5s %6d reads -> %d row bins (%.1f reads/bin), peak column mean %.3f"
          % (cond, n, nr, n / nr,
             np.nanmax(np.nansum(num, 0) / np.maximum(np.nansum(den, 0), 1))))

# Where the upstream Start500 window ends.  That window keeps spikes within 500 SIGNAL SAMPLES of
# tail_start, i.e. of the 3' terminus, so in relative coordinates its edge is 500 / (tail span in
# samples) from the 3' end - a different fraction for every read, and a curve once the rows are
# sorted by tail length.  Per row bin the median is taken.
if MODE == "relative":
    b = []
    for cond in ["WT", "dCKO"]:
        x = d.filter(pl.col("condition") == cond).sort("tail_length").with_row_index("rank")
        n = x.height
        if n == 0:
            continue
        nr = nrow_of[cond]
        x = x.with_columns(row=(pl.col("rank") * nr // n).clip(0, nr - 1),
                           frac3=500 / (pl.col("tail_end") - pl.col("tail_start")))
        b.append(x.group_by(["row"]).agg(frac3=pl.col("frac3").median(),
                                         tail=pl.col("tail_length").median())
                  .with_columns(condition=pl.lit(cond))
                  .select(["condition", "row", "frac3", "tail"]).sort("row"))
    if b:
        bb = pl.concat(b).with_columns(x5to3=1 - pl.col("frac3").clip(0, 1))
        bb.write_csv(os.path.join(OUTDIR, "gene_heatmap_%s_%s_start500.csv" % (GENE, MODE)))
        print("Start500 edge: median %.3f of the tail from the 3' end (%.1f nt at the median tail)"
              % (bb["frac3"].median(), bb["frac3"].median() * bb["tail"].median()))

tag = "%s_%s" % (GENE, MODE)
pl.concat(cells).write_csv(os.path.join(OUTDIR, "gene_heatmap_%s.csv" % tag))
pl.concat(profs).write_csv(os.path.join(OUTDIR, "gene_heatmap_%s_profile.csv" % tag))
print("wrote gene_heatmap_%s{,_profile}.csv" % tag)
