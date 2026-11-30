"""Check our pairwise 3' UTR alignment against the UCSC mm39 -> hg38 genome alignment.

WHY (user, 2026-11-04)
---------------------
phastCons35way is itself a whole-genome multiz alignment that includes human, so an authoritative
mouse-human alignment already exists. If our own pairwise 3' UTR alignment is right, the two must
agree: lifting a mouse loop's genomic position to hg38 and converting it to a human 3' UTR offset
must land where our alignment projected it. This script runs that comparison. It is a check on our
alignment, not a replacement for it - the chain gives a coordinate, not whether the human sequence
still folds into a CNGG(N) hairpin.

HOW
---
  1. the mouse loop's genomic base: sites.parquet stores chrom / strand / g_start / g_end of the
     35-nt window. Only windows inside one exon are used (g_end - g_start == 34), so window index
     15 (the C of CNGGN) is g_start + 15 on +, g_end - 15 on -.
  2. lift that base with UCSC mm39ToHg38.over.chain (own minimal parser, no install).
  3. walk the human transcript's exons (GENCODE v46, read only) to turn the hg38 base into a
     transcript index, then into a 3' UTR offset using the UTR length in our FASTA header.
  4. compare with the human position our alignment projected, and with the partner it called.

usage: python 09_liftover_check.py
"""
import gzip
import os
import urllib.request

import numpy as np
import pandas as pd

HERE = "SERVER_ROOT/motif_ortholog"
BASE = "SERVER_ROOT/fig6_overlap"
GTF = "SERVER_ROOT/annotation/gencode.v46.basic.annotation.gtf.gz"   # read only, never written
CHAIN = HERE + "/data/mm39ToHg38.over.chain.gz"
URL = "https://hgdownload.soe.ucsc.edu/goldenPath/mm39/liftOver/mm39ToHg38.over.chain.gz"


# ------------------------------------------------------------------ chain
def get_chain():
    if not os.path.exists(CHAIN):
        print("downloading the UCSC chain ...", flush=True)
        urllib.request.urlretrieve(URL, CHAIN)
    print("chain:", os.path.getsize(CHAIN) // 1024 // 1024, "MB", flush=True)


def load_chain():
    """blocks per mouse chromosome: tStart, tEnd, qStart(+ strand coords), qChromIdx, qStrand"""
    ts, te, qs, qc, qst = {}, {}, {}, {}, {}
    names = []
    name_i = {}
    with gzip.open(CHAIN, "rt") as fh:
        t = q = None
        for line in fh:
            if line.startswith("chain"):
                f = line.split()
                tName, tStart = f[2], int(f[5])
                qName, qSize, qStrand, qStart = f[7], int(f[8]), f[9], int(f[10])
                if qName not in name_i:
                    name_i[qName] = len(names); names.append(qName)
                t, q = tStart, qStart
                cur = (tName, name_i[qName], qStrand, qSize)
                continue
            f = line.split()
            if not f:
                continue
            size = int(f[0])
            tName, qi, qStrand, qSize = cur
            ts.setdefault(tName, []).append(t)
            te.setdefault(tName, []).append(t + size)
            # store q as a forward-strand start so lifting is a single add/subtract
            qs.setdefault(tName, []).append(q if qStrand == "+" else qSize - q - size)
            qc.setdefault(tName, []).append(qi)
            qst.setdefault(tName, []).append(1 if qStrand == "+" else -1)
            if len(f) == 3:
                t += size + int(f[1]); q += size + int(f[2])
            else:
                t = q = None
    C = {}
    for k in ts:
        o = np.argsort(np.asarray(ts[k]))
        C[k] = (np.asarray(ts[k])[o], np.asarray(te[k])[o], np.asarray(qs[k])[o],
                np.asarray(qc[k])[o], np.asarray(qst[k])[o])
    return C, names


def lift(C, names, chrom, pos):
    """pos: 0-based mm39. returns (hg38 chrom, 0-based pos) or None."""
    if chrom not in C:
        return None
    a, b, q, qi, st = C[chrom]
    i = np.searchsorted(a, pos, "right") - 1
    if i < 0 or pos >= b[i]:
        return None
    d = pos - a[i]
    size = b[i] - a[i]
    p = q[i] + d if st[i] == 1 else q[i] + (size - 1 - d)
    return names[qi[i]], int(p)


# ------------------------------------------------------------------ human transcript
def human_tx():
    """transcript -> (chrom, strand, genomic positions 5'->3', 0-based) for the transcripts our
    human 3' UTR FASTA used, plus the UTR length from its header."""
    want, ulen = {}, {}
    for line in open(HERE + "/data/utr3_human.fa"):
        if line[0] == ">":
            g, t, L = line[1:].strip().split("|")
            want[t.split(".")[0]] = t
            ulen[t.split(".")[0]] = int(L)
    ex = {}
    with gzip.open(GTF, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 9)
            if f[2] != "exon":
                continue
            i = f[8].find('transcript_id "')
            tid = f[8][i + 15:f[8].find('"', i + 15)].split(".")[0]
            if tid not in want:
                continue
            ex.setdefault(tid, [f[0], f[6], []])[2].append((int(f[3]) - 1, int(f[4])))
    out = {}
    for tid, (chrom, strand, blocks) in ex.items():
        blocks.sort()
        pos = np.concatenate([np.arange(s, e) for s, e in blocks])
        if strand == "-":
            pos = pos[::-1]
        out[tid] = (chrom, strand, pos, ulen[tid])
    return out


# ------------------------------------------------------------------ run
def main():
    get_chain()
    print("parsing the chain ...", flush=True)
    C, names = load_chain()
    print("mouse chromosomes in the chain:", len(C), flush=True)

    S = pd.read_parquet(BASE + "/results/02_master/sites.parquet",
                        columns=["gene", "region", "kept_B", "chrom", "strand", "g_start", "g_end"])
    S = S[(S.region == "3-utr") & (S.kept_B == True)].reset_index(drop=True)
    M = pd.read_csv(BASE + "/results/loops_all_mouse.csv")
    assert len(S) == len(M), "site table and loop table not row-aligned"
    S["offset"] = M.offset.astype(int).values
    S["key"] = M.gene.str.upper().values
    S["one_exon"] = (S.g_end - S.g_start) == 34

    R = pd.read_csv(HERE + "/out/motif_ortholog_calls.csv")
    R = R[R.mouse_offset.notna()].copy()
    R["mouse_offset"] = R.mouse_offset.astype(int)
    R["key"] = R.gene.str.upper()
    D = R.merge(S[["key", "offset", "chrom", "strand", "g_start", "g_end", "one_exon"]],
                left_on=["key", "mouse_offset"], right_on=["key", "offset"], how="left")
    print("mouse loops with genomic coordinates: %d of %d (one exon: %d)"
          % (D.chrom.notna().sum(), len(D), int(D.one_exon.fillna(False).sum())), flush=True)

    print("reading the human transcripts ...", flush=True)
    TX = human_tx()
    hdr = {}
    for line in open(HERE + "/data/utr3_human.fa"):
        if line[0] == ">":
            g, t, L = line[1:].strip().split("|")
            hdr[g.upper()] = t.split(".")[0]
    idx = {t: {} for t in ()}

    rows = []
    for _, r in D[D.one_exon == True].iterrows():
        tid = hdr.get(r.key)
        if tid is None or tid not in TX:
            continue
        # sites.parquet stores 1-BASED genomic coordinates (Chaewon's exon walk); the chain is
        # 0-based, so subtract 1. Without it the lift is 1 nt off, +1 on the plus strand and -1 on
        # the minus strand (found 2026-11-04: the signed error split 2,088 / 2,011).
        gp = int(r.g_start - 1 + 15) if r.strand == "+" else int(r.g_end - 1 - 15)
        L = lift(C, names, r.chrom, gp)
        if L is None:
            rows.append(dict(gene=r.gene, mouse_offset=r.mouse_offset, call=r.call,
                             lifted=np.nan, note="no chain"))
            continue
        hchrom, hpos = L
        chrom, strand, pos, ulen = TX[tid]
        if hchrom != chrom:
            rows.append(dict(gene=r.gene, mouse_offset=r.mouse_offset, call=r.call,
                             lifted=np.nan, note="lifts to another chromosome"))
            continue
        w = np.flatnonzero(pos == hpos)
        if not len(w):
            rows.append(dict(gene=r.gene, mouse_offset=r.mouse_offset, call=r.call,
                             lifted=np.nan, note="outside the human transcript"))
            continue
        off = int(w[0]) - (len(pos) - ulen)
        rows.append(dict(gene=r.gene, mouse_offset=r.mouse_offset, call=r.call,
                         lifted=off, projected=r.projected, human_offset=r.human_offset, note=""))
    O = pd.DataFrame(rows)
    O.to_csv(HERE + "/out/liftover_check.csv", index=False)

    print("\n=== outcome of the lift, per call")
    O["ok"] = O.lifted.notna()
    t = O.groupby("call").ok.agg(["size", "sum", "mean"])
    t.columns = ["loops", "lifted", "frac"]; t["frac"] = (100 * t["frac"]).round(1)
    print(t.to_string())
    print("\n=== why not lifted")
    print(O[~O.ok].note.value_counts().to_string())

    g = O[O.ok & O.projected.notna()].copy()
    g["d_proj"] = (g.lifted - g.projected).abs()
    print("\n=== agreement with OUR projected human position (%d loops)" % len(g))
    for lab, s in (("exact (0 nt)", g.d_proj == 0), ("within 5 nt", g.d_proj <= 5),
                   ("within 25 nt", g.d_proj <= 25), ("within 100 nt", g.d_proj <= 100)):
        print("  %-14s %5d  %5.1f %%" % (lab, int(s.sum()), 100 * s.mean()))
    print("  median |difference|: %.1f nt" % g.d_proj.median())
    print("\n  by call:")
    print(g.groupby("call").d_proj.agg(["size", "median",
                                        lambda x: 100 * (x <= 5).mean()]).round(1).to_string())

    c = O[O.ok & O.human_offset.notna()].copy()
    c["d_part"] = (c.lifted - c.human_offset).abs()
    print("\n=== for conserved pairs, distance from the lifted position to the partner we chose (%d)" % len(c))
    for lab, s in (("exact", c.d_part == 0), ("within 5 nt", c.d_part <= 5), ("within 25 nt", c.d_part <= 25)):
        print("  %-14s %5d  %5.1f %%" % (lab, int(s.sum()), 100 * s.mean()))
    print("  median |difference|: %.1f nt" % c.d_part.median())


if __name__ == "__main__":
    main()
