# -*- coding: utf-8 -*-
"""Pull exons for the 93 S4F genes from the local Ensembl 116 GRCm39 GTF.

An independent annotation release, used to test the one claim the S4F genome build makes
without a log behind it: that the co-author's vM35 exon sets (83 genes) and the Ensembl 112
exon sets (the 10 genes added on 2026-11-03) are the same kind of object in the same
coordinate space. GRCm39 is the assembly of both GENCODE vM35 and Ensembl 112/116.
"""
import gzip, json, io, os

HERE = os.path.dirname(os.path.abspath(__file__))
S4F = r"DATA_ROOT/external/drs_spike_positions"
GTF = r"DATA_ROOT/external/annotation/Mus_musculus.GRCm39.116.gtf.gz"

new10 = json.load(open(os.path.join(S4F, "new10_exons_ens112.json")))
res83 = json.load(open(r"DATA_ROOT/external/drs_vM35_gene_resolution/gene_resolution.json"))
want = set(new10) | set(res83)
print("genes wanted", len(want))

out = {}
n = 0
with gzip.open(GTF, "rt", encoding="utf-8") as fh:
    for line in fh:
        n += 1
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        if f[2] != "exon":
            continue
        a = f[8]
        i = a.find('gene_name "')
        if i < 0:
            continue
        j = a.find('"', i + 11)
        g = a[i + 11:j]
        if g not in want:
            continue
        d = out.setdefault(g, {"chrom": "chr" + f[0], "strand": f[6], "exons": set()})
        d["exons"].add((int(f[3]), int(f[4])))
print("gtf lines", n, "genes found", len(out), "missing", sorted(want - set(out)))
json.dump({g: {"chrom": d["chrom"], "strand": d["strand"],
               "exons": sorted(map(list, d["exons"]))} for g, d in out.items()},
          open(os.path.join(HERE, "ens116_exons_93genes.json"), "w"))
