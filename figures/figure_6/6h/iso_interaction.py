# -*- coding: utf-8 -*-
"""Isoform x genotype interaction on MixT+ reads, the number the Results print for
Figures 6H and 6I.

The panel itself tests each isoform separately (Fisher per isoform). The sentence in the
text makes a second claim - that the two isoforms differ in how much they lose - and that
needs its own test. It is a 2x2x2 contingency: genotype (WT, dCKO) x isoform (PAS1, PAS2)
x read class (MixT+, not), read as the ratio of the two isoforms' odds ratios. The estimate
is the log of that ratio with a 0.5 continuity correction, and the test is a Wald test on
it, the standard treatment for a single interaction contrast in a 2x2x2 table. Reads are
pooled over the two mice per genotype, as in the per-isoform Fisher tests the panel prints.

Writes stats/Fig6_APA_<gene>_interaction.csv next to the per-isoform statistics.
Run from the panel folder's code/:  python iso_interaction.py [../data] [../stats]
"""
import csv, math, os, sys
import polars as pl

IN = sys.argv[1] if len(sys.argv) > 1 else os.path.join("..", "data")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join("..", "stats")
GENE = os.environ.get("GENE", "")
d = pl.read_parquet(os.path.join(IN, "dcko_screen_reads_rel20.parquet"))
d = d.filter(pl.col("eligible_rel"))
genes = [GENE] if GENE else sorted(d["gene_name"].unique().to_list())

os.makedirs(OUT, exist_ok=True)
for gene in genes:
    g = d.filter(pl.col("gene_name") == gene)
    cell = {}
    for iso in ("PAS1", "PAS2"):
        for cond in ("WT", "dCKO"):
            s = g.filter((pl.col("isoform") == iso) & (pl.col("condition") == cond))
            cell[(iso, cond)] = (int(s["mt_rel"].sum()), int(len(s)))
    rows, lors = [], {}
    for iso in ("PAS1", "PAS2"):
        a, na = cell[(iso, "WT")]; b, nb = cell[(iso, "dCKO")]
        # log odds ratio dCKO vs WT within this isoform, 0.5 continuity
        A, B, C, D = b + .5, nb - b + .5, a + .5, na - a + .5
        lor = math.log(A * D / (B * C)); se2 = 1 / A + 1 / B + 1 / C + 1 / D
        lors[iso] = (lor, se2)
        rows.append(dict(gene=gene, isoform=iso, wt_mt=a, wt_n=na, dcko_mt=b, dcko_n=nb,
                         wt_pct=round(100 * a / na, 3), dcko_pct=round(100 * b / nb, 3),
                         log_odds_ratio=round(lor, 4), se=round(math.sqrt(se2), 4)))
    inter = lors["PAS2"][0] - lors["PAS1"][0]
    se = math.sqrt(lors["PAS2"][1] + lors["PAS1"][1])
    z = inter / se
    p = math.erfc(abs(z) / math.sqrt(2))
    rows.append(dict(gene=gene, isoform="PAS2 vs PAS1 (interaction)", wt_mt="", wt_n="",
                     dcko_mt="", dcko_n="", wt_pct="", dcko_pct="",
                     log_odds_ratio=round(inter, 4), se=round(se, 4)))
    rows[-1].update(z=round(z, 4), p=float("%.3g" % p),
                    ci95_low=round(inter - 1.96 * se, 4), ci95_high=round(inter + 1.96 * se, 4),
                    test="Wald test on the isoform x genotype log odds ratio (MixT+ reads, "
                         "0.5 continuity, reads pooled over 2 mice per genotype)")
    f = os.path.join(OUT, "Fig6_APA_%s_interaction.csv" % gene)
    keys = ["gene", "isoform", "wt_mt", "wt_n", "wt_pct", "dcko_mt", "dcko_n", "dcko_pct",
            "log_odds_ratio", "se", "ci95_low", "ci95_high", "z", "p", "test"]
    with open(f, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, keys); w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in keys})
    print("%-6s interaction %+.3f  z %+.3f  p %.4g  -> %s"
          % (gene, inter, z, p, os.path.basename(f)))
