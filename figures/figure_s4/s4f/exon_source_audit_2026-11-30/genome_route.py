#!/usr/bin/env python3
"""Genome route for the S4F read table (2026-11-30, Draft's counter: the Methods states genome alignment).
Reproduces the co-author's mt_downreg_subset selection (README + provenance.json of DRS_vM35_83genes_2026-10-19):
  primary, non-duplicate, MAPQ >= 10 genome alignment whose aligned (M/=/X) blocks overlap a vM35 exon of the gene ON THE
  GENE'S STRAND, and gene_name = forward-strand primary vM35 transcriptome gene, kept only when concordant with that
  genome-overlap gene. Exons: his gene_resolution.json for his 83 genes; Ensembl 112 (= GENCODE vM35, identical exon sets on
  all 83 genes, checked) for the 10 genes added on 2026-11-03.
Input: mixtail_reads_vM35_transcriptome_93genes.parquet (transcriptome gene + tags + status). Output:
mixtail_reads_vM35_genome_93genes.parquet, same schema."""
import gzip, json, struct, bisect, polars as pl

J = json.load(open("DATA_ROOT/external/drs_vM35_gene_resolution/gene_resolution.json"))
J.update(json.load(open("new10_exons_ens112.json")))
EX = {g: (v["chrom"], v["strand"], sorted(map(tuple, v["exons"]))) for g, v in J.items()}
T = pl.read_parquet("mixtail_reads_vM35_transcriptome_93genes.parquet")
hdr = struct.Struct("<iiBBHHHiiii").unpack_from
keep = []
for S in ["Cortex_WT1", "Cortex_WT2", "Cortex_dCKO1", "Cortex_dCKO2"]:
    t = T.filter(pl.col("sample") == S); gene_of = dict(zip(t["read_id"], t["gene_name"]))
    fh = gzip.open(r"DATA_ROOT/external/drs_cortex_genome_alignments/%s.bam" % S, "rb")
    assert fh.read(4) == b"BAM\1"; fh.read(struct.unpack("<i", fh.read(4))[0]); refs = []
    for _ in range(struct.unpack("<i", fh.read(4))[0]):
        refs.append(fh.read(struct.unpack("<i", fh.read(4))[0])[:-1].decode()); fh.read(4)
    why = {"pass": 0, "no_primary": 0, "dup": 0, "mapq<10": 0, "unmapped": 0, "other_chrom_or_strand": 0, "no_exon_overlap": 0}
    seen = {}
    while True:
        b = fh.read(4)
        if len(b) < 4: break
        rec = fh.read(struct.unpack("<i", b)[0])
        refID, pos, l_rn, mapq, _, n_cig, flag, *_ = hdr(rec, 0)
        if flag & 0x900: continue
        r = rec[32:32 + l_rn - 1].decode()
        g = gene_of.get(r)
        if g is None or r in seen: continue
        if flag & 0x4 or refID < 0: seen[r] = "unmapped"; continue
        if flag & 0x400: seen[r] = "dup"; continue
        if mapq < 10: seen[r] = "mapq<10"; continue
        chrom, strand, ex = EX[g]
        if refs[refID] != chrom or ("-" if flag & 0x10 else "+") != strand: seen[r] = "other_chrom_or_strand"; continue
        o = 32 + l_rn; p = pos; hit = False
        for k in range(n_cig):
            v = struct.unpack_from("<I", rec, o + 4 * k)[0]; op, ln = v & 15, v >> 4
            if op in (0, 7, 8):
                bs, be = p, p + ln
                for es, ee in ex:
                    if bs < ee and es < be: hit = True; break
                if hit: break
            if op in (0, 2, 3, 7, 8): p += ln
        seen[r] = "pass" if hit else "no_exon_overlap"
    for r in gene_of:
        why[seen.get(r, "no_primary")] += 1
    print(S, why, flush=True)
    keep.append(pl.DataFrame({"sample": [S] * len(seen), "read_id": list(seen), "g_status": list(seen.values())}))
K = pl.concat(keep)
K.write_parquet("genome_route_status.parquet")
G = T.join(K.filter(pl.col("g_status") == "pass").select("sample", "read_id"), on=["sample", "read_id"], how="semi")
G.write_parquet("mixtail_reads_vM35_genome_93genes.parquet")
print(dict(G.group_by("sample").len().sort("sample").iter_rows()), "genes", G["gene_name"].n_unique(), "reads", G.height)
