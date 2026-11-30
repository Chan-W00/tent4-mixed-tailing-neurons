# -*- coding: utf-8 -*-
"""Compare both exon sources of the S4F genome build against Ensembl 116.

Reports, per source: chrom/strand agreement, exact exon-tuple agreement, and the merged
exonic bases each side holds alone. The side that matters is SOURCE-ONLY exonic bases:
those are the only places where the build's exon gate could admit a read that a stricter
annotation would reject.
"""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
S4F = r"DATA_ROOT/external/drs_spike_positions"
E = json.load(open(os.path.join(HERE, "ens116_exons_93genes.json")))
new10 = json.load(open(os.path.join(S4F, "new10_exons_ens112.json")))
res83 = json.load(open(r"DATA_ROOT/external/drs_vM35_gene_resolution/gene_resolution.json"))


def merge(iv):
    iv = sorted((int(a), int(b)) for a, b in iv)
    out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def bases(iv):
    return sum(e - s + 1 for s, e in iv)


def minus(a, b):
    """merged a minus merged b, in bases"""
    tot = 0
    for s, e in a:
        cuts = [(max(s, bs), min(e, be)) for bs, be in b if bs <= e and s <= be]
        tot += (e - s + 1) - bases(merge(cuts)) if cuts else (e - s + 1)
    return tot


for label, src in (("vM35 gene_resolution.json (83 genes)", res83),
                   ("Ensembl 112 new10_exons_ens112.json (10 genes)", new10)):
    bad_cs, exact, only_src, only_e, spanrows = [], 0, 0, 0, []
    for g, v in sorted(src.items()):
        e = E[g]
        if (v["chrom"], v["strand"]) != (e["chrom"], e["strand"]):
            bad_cs.append((g, v["chrom"], v["strand"], e["chrom"], e["strand"]))
        a = set(tuple(x) for x in v["exons"])
        b = set(tuple(x) for x in e["exons"])
        if a == b:
            exact += 1
        ma, mb = merge(a), merge(b)
        da, db = minus(ma, mb), minus(mb, ma)
        only_src += da
        only_e += db
        if da:
            spanrows.append((g, da, bases(ma)))
    print("=" * 78)
    print(label)
    print("  chrom/strand mismatches vs Ens116 :", len(bad_cs), bad_cs[:4])
    print("  exact exon-tuple set equality     : %d of %d genes" % (exact, len(src)))
    print("  merged exonic bases, source only  : %d   (the only risk direction)" % only_src)
    print("  merged exonic bases, Ens116 only  : %d" % only_e)
    if spanrows:
        print("  genes with source-only exonic bases:")
        for g, da, tot in sorted(spanrows, key=lambda r: -r[1])[:12]:
            print("    %-16s %7d bases of %7d exonic (%.3f %%)" % (g, da, tot, 100.0 * da / tot))
