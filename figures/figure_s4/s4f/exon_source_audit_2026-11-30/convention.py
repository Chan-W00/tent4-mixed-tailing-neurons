# -*- coding: utf-8 -*-
"""Coordinate convention: how many individual exon tuples of each source land exactly on an
Ensembl 116 exon tuple, and how many land 1 nt off. A source parsed in a different coordinate
space would match almost nothing exactly and almost everything at an offset of 1.
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
S4F = r"DATA_ROOT/external/drs_spike_positions"
E = json.load(open(os.path.join(HERE, "ens116_exons_93genes.json")))
srcs = (("vM35 gene_resolution (83)", json.load(open(r"DATA_ROOT/external/drs_vM35_gene_resolution/gene_resolution.json"))),
        ("Ens112 new10 (10)", json.load(open(os.path.join(S4F, "new10_exons_ens112.json")))))
for label, src in srcs:
    tot = ex = off1 = 0
    for g, v in src.items():
        b = set(tuple(x) for x in E[g]["exons"])
        for s, e in (tuple(x) for x in v["exons"]):
            tot += 1
            if (s, e) in b:
                ex += 1
            elif (s + 1, e) in b or (s - 1, e) in b or (s, e + 1) in b or (s, e - 1) in b or (s + 1, e + 1) in b or (s - 1, e - 1) in b:
                off1 += 1
    print("%-28s exons %5d | exact on an Ens116 exon %5d (%5.1f %%) | only 1 nt off %4d (%4.1f %%)"
          % (label, tot, ex, 100.0 * ex / tot, off1, 100.0 * off1 / tot))

print()
print("which offset, per source (source tuple -> the Ens116 tuple it lands on):")
for label, src in srcs:
    from collections import Counter
    c = Counter()
    for g, v in src.items():
        b = set(tuple(x) for x in E[g]["exons"])
        for s, e in (tuple(x) for x in v["exons"]):
            for ds in (-1, 0, 1):
                for de in (-1, 0, 1):
                    if (s + ds, e + de) in b:
                        c[(ds, de)] += 1
                        break
                else:
                    continue
                break
    print("  %-28s %s" % (label, dict(c)))
