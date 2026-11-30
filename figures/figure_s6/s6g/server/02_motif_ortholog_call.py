"""Decide, motif by motif, whether a mouse CNGG(N) stem-loop and a human one are THE SAME element.

WHY
---
The retention analysis calls a mouse loop retained when ANY human loop lies within WINDOW nt of the
same distance from the stop codon. That is positional co-occurrence, which is fine for comparing
groups against a null but cannot say which element is conserved and which is new. In EEIG1 it pairs
human 1,290 with mouse 1,325 (35 nt apart, 49 % identical) while the true counterpart, mouse 1,143 at
91 % identity, is missed for sitting 147 nt away.

HOW
---
Stage A, ANCHOR.  Align the two orthologous canonical 3' UTRs end to end from the stop codon
(Biopython PairwiseAligner, EDNAFULL-like scores, left end anchored, right end free because the
human UTR is usually the longer) and read a mouse to human coordinate map off the alignment path.
Every mouse loop is projected to the human position it actually corresponds to.

Stage B, IDENTIFY.  Among human loops within ANCHOR nt of the projected position, score each on the
ungapped identity of the two 35-nt windows - both are cut the same way, 15 nt + CNGGN + 15 nt, so
they are already in register - and keep the reciprocal best. The identity threshold is not chosen by
hand: it is the NULL_Q-th percentile of the identity of windows drawn from DIFFERENT genes.

Calls
  conserved                      reciprocal best, identity over the null cut
  repositioned                   a partner at the aligned position, but no better than background
  mouse-specific                 no human loop at the aligned position
  human-specific (insertion)     the human loop sits in sequence absent from mouse: gain with new sequence
  human-specific (substitution)  it aligns to mouse sequence with no CNGG(N): gain in place
  human-specific (unfolded in mouse)  the mouse CNGG(N) is there but does not fold to a loop
  uncallable                     alignment gap, or the pair is too large to align

Inputs are Ensembl annotation and sequence only: no DRS, no new experiment.
usage: python 02_motif_ortholog_call.py [N_PROC] [GENES_FILE]
env:   ANCHOR=25  NULL_Q=99  MAXCELL=2.5e8  HUMAN_A=1  OUT_SUFFIX=
"""
import os
import re
import sys
import time
from multiprocessing import Pool

import numpy as np
import pandas as pd
from Bio import Align

BASE = "SERVER_ROOT/fig6_overlap"
HERE = "SERVER_ROOT/motif_ortholog"
RES = BASE + "/results"
OUT = HERE + "/out"
SUF = os.environ.get("OUT_SUFFIX", "")

ANCHOR = int(os.environ.get("ANCHOR", 25))
NULL_Q = float(os.environ.get("NULL_Q", 99))
NULL_N = int(os.environ.get("NULL_N", 30000))
MAXCELL = float(os.environ.get("MAXCELL", 2.5e8))
HUMAN_A = int(os.environ.get("HUMAN_A", 1))   # 1 = the deck retention panel: human B must also pass A
SLACK = 10          # nt to walk out of an alignment gap before giving up
CUT = None
rng = np.random.default_rng(20261104)


# ------------------------------------------------------------------ sequence
def read_fa(path):
    out, name, buf = {}, None, []
    for line in open(path):
        if line[0] == ">":
            if name:
                out[name] = "".join(buf)
            name, buf = line[1:].strip().split("|")[0].upper(), []
        else:
            buf.append(line.strip())
    if name:
        out[name] = "".join(buf)
    return out


def window(utr, off):
    """the 35-nt fold window of a loop at offset off: 15 nt + CNGGN + 15 nt."""
    a, b = off - 15, off + 20
    return utr[a:b] if a >= 0 and b <= len(utr) else None


# ------------------------------------------------------------------ motifs
def rule_B(st):
    """copied verbatim from 15_loop_offsets_ABC.py"""
    run = 0
    for i, ch in enumerate(str(st)):
        if ch == ".":
            run += 1
        else:
            if 4 <= run <= 6 and (i - run) == 15:
                return True
            run = 0
    return 4 <= run <= 6 and (len(str(st)) - run) == 15


def shape(st):
    """stem base pairs and loop length of the hairpin whose loop starts at index 15."""
    st = str(st)
    if len(st) <= 15 or st[15] != ".":
        return (np.nan, np.nan)
    j = 15
    while j < len(st) and st[j] == ".":
        j += 1
    bp, a, b = 0, 14, j
    while a >= 0 and b < len(st) and st[a] == "(" and st[b] == ")":
        bp, a, b = bp + 1, a - 1, b + 1
    return (bp, j - 15)


def mouse_motifs():
    """the retention panel's mouse set: mouse_loops_ABC, definition B. Verified identical to the
    kept_B rows of loops_all_mouse (9,520 loops, same gene/offset pairs), whose row order matches
    sites_3utr_for_screen and so carries the fold geometry."""
    ml = pd.read_csv(RES + "/15_loops_ABC/mouse_loops_ABC.csv")
    ml = ml[ml.B.astype(bool)].copy()
    s = pd.read_csv(RES + "/sites_3utr_for_screen.csv")
    m = pd.read_csv(RES + "/loops_all_mouse.csv")
    kb = s[s.kept_B == True].reset_index(drop=True)
    assert len(kb) == len(m) and (kb.gene.values == m.gene.values).all(), "mouse tables not row-aligned"
    g = pd.DataFrame(dict(key=m.gene.str.upper(), offset=m.offset.astype(int),
                          stem=kb.stem35_bp.values, loop=kb.loop35_len.values))
    ml["key"] = ml.gene.str.upper()
    chk = set(zip(ml.key, ml.offset.astype(int))) ^ set(zip(g.key, g.offset))
    assert not chk, "mouse_loops_ABC B and loops_all_mouse disagree on %d loops" % len(chk)
    return g


def human_motifs():
    """the retention panel's human set, assembled exactly as loop_retention_abc.py does: the two
    human_loops_ABC tables OR-combined per (gene, offset), definition B, and - with HUMAN_A=1, which
    is what the deck panel runs - B also required to pass A, because the server's rule_B only checks
    for a 4-6-dot run at index 15 and 1,005 of 13,572 human B loops fail A. The fold geometry is
    joined on from the 35-nt folds; it labels the call and never decides it."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("h01", BASE + "/scripts/01h_fold_human_all.py")
    h01 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(h01)
    _, ab = h01.load_boxes()
    cds = {g: v[2] for g, v in ab.items() if v != "annotation error"}

    hl = (pd.concat([pd.read_csv(RES + "/15_loops_ABC/human_loops_ABC.csv"),
                     pd.read_csv(RES + "/15_loops_ABC/human_loops_ABC_add47.csv")])
          .groupby(["gene", "offset"], as_index=False)[["A", "B", "C", "C_folded"]].max())
    hl["A"] = hl.A.astype(bool); hl["B"] = hl.B.astype(bool)
    if HUMAN_A:
        hl["B"] = hl.B & hl.A
    hl = hl[hl.B].copy()
    print("human loops: B %d, of which B & A %d (HUMAN_A=%d in force)"
          % (int(hl.B.sum()) if not HUMAN_A else -1, len(hl), HUMAN_A), flush=True)

    f = pd.read_csv(RES + "/08_human_all/human_all_eterna_box.allfolds.tsv", sep="\t", low_memory=False)
    f = f[(f.region == "3-utr") & f.structure.notna()].copy()
    f["cds_end"] = f.gene.map(cds)
    f = f[f.cds_end.notna()].copy()
    f["offset"] = f.start.astype(int) - f.cds_end.astype(int)
    f["stem"], f["loop"] = zip(*f.structure.map(shape))
    f = f.drop_duplicates(["gene", "offset"])
    hl = hl.merge(f[["gene", "offset", "stem", "loop"]], on=["gene", "offset"], how="left")
    hl["key"] = hl.gene.str.upper()
    return hl[["key", "offset", "stem", "loop"]].reset_index(drop=True)


def identity(a, b):
    return sum(1 for x, y in zip(a, b) if x == y) / len(a) * 100


# ------------------------------------------------------------------ alignment
def aligner():
    al = Align.PairwiseAligner(mode="global")
    al.match_score, al.mismatch_score = 5, -4
    al.open_gap_score, al.extend_gap_score = -10, -0.5
    for s in ("target", "query"):            # 3' ends free: the UTRs differ most in length there
        setattr(al, s + "_right_open_gap_score", 0)
        setattr(al, s + "_right_extend_gap_score", 0)
    return al


CNGGN = re.compile("C[ATGC]GG[ATGC]")


def call_gene(arg):
    g, mu, hu, M, H = arg
    nm, nh = len(mu), len(hu)
    why = None
    if nm < 35 or nh < 35:
        why = "uncallable (3' UTR shorter than one window)"
    elif nm * nh > MAXCELL:
        why = "uncallable (pair too large to align)"
    if why:
        return ([dict(gene=g, call=why, mouse_offset=o, mouse_utr=nm, human_utr=nh)
                 for o in M["offset"]] +
                [dict(gene=g, call=why, human_offset=o, mouse_utr=nm, human_utr=nh)
                 for o in H["offset"]])
    a = aligner().align(mu, hu)[0]
    m2h = np.full(nm, -1, dtype=np.int64)
    h2m = np.full(nh, -1, dtype=np.int64)
    for (m0, m1), (h0, h1) in zip(a.aligned[0], a.aligned[1]):
        m2h[m0:m1] = np.arange(h0, h1)
        h2m[h0:h1] = np.arange(m0, m1)

    def proj(mp, i):
        if 0 <= i < len(mp) and mp[i] >= 0:
            return int(mp[i]), 0
        for d in range(1, SLACK + 1):        # walk out of a short gap
            for j in (i - d, i + d):
                if 0 <= j < len(mp) and mp[j] >= 0:
                    return int(mp[j]) + (i - j), d
        return -1, -1

    ho = np.asarray(H["offset"], dtype=np.int64)
    rows, taken = [], {}
    for k in range(len(M["offset"])):
        o = int(M["offset"][k])
        wm = window(mu, o)
        p, d = proj(m2h, o)
        base = dict(gene=g, mouse_offset=o, mouse_utr=nm, human_utr=nh,
                    mouse_stem=M["stem"][k], mouse_loop=M["loop"][k])
        if p < 0 or wm is None:
            rows.append(dict(base, call="uncallable (alignment gap)"))
            continue
        cand = np.where(np.abs(ho - p) <= ANCHOR)[0]
        if not len(cand):
            rows.append(dict(base, call="mouse-specific", projected=p))
            continue
        sc = []
        for c in cand:
            wh = window(hu, int(ho[c]))
            sc.append(identity(wm, wh) if wh else -1.0)
        b = int(cand[int(np.argmax(sc))])
        best = float(max(sc))
        if best < 0:
            rows.append(dict(base, call="uncallable (window off the UTR edge)", projected=p))
            continue
        prev = taken.get(b)
        if prev is not None and prev[1] >= best:        # reciprocal best: the better mouse loop wins
            rows.append(dict(base, call="mouse-specific", projected=p))
            continue
        if prev is not None:
            rows[prev[0]] = dict(rows[prev[0]], call="mouse-specific", human_offset=np.nan,
                                 identity=np.nan, human_stem=np.nan, human_loop=np.nan)
        taken[b] = (len(rows), best)
        rows.append(dict(base, call="conserved" if best >= CUT else "repositioned",
                         human_offset=int(ho[b]), projected=p, identity=round(best, 1),
                         human_stem=H["stem"][b], human_loop=H["loop"][b],
                         align_shift=int(ho[b]) - p, stop_dist_shift=int(ho[b]) - o, gap_walk=d))
    for b in range(len(ho)):
        if b in taken:
            continue
        o = int(ho[b])
        p, d = proj(h2m, o)
        if p < 0:
            mode = "human-specific (insertion)"
        else:
            seg = mu[max(0, p - 2):p + 3]
            mode = ("human-specific (unfolded in mouse)" if CNGGN.search(seg)
                    else "human-specific (substitution)")
        rows.append(dict(gene=g, call=mode, human_offset=o,
                         projected_in_mouse=(p if p >= 0 else np.nan),
                         mouse_utr=nm, human_utr=nh,
                         human_stem=H["stem"][b], human_loop=H["loop"][b]))
    return rows


def init(cut):
    global CUT
    CUT = cut


def main():
    n_proc = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    gf = sys.argv[2] if len(sys.argv) > 2 else None
    os.makedirs(OUT, exist_ok=True)

    t0 = time.time()
    mfa = read_fa(HERE + "/data/utr3_mouse.fa")
    hfa = read_fa(HERE + "/data/utr3_human.fa")
    mm, hh = mouse_motifs(), human_motifs()
    print("loaded in %.0f s | mouse loops %s  human loops %s | UTRs %s / %s"
          % (time.time() - t0, format(len(mm), ","), format(len(hh), ","),
             format(len(mfa), ","), format(len(hfa), ",")), flush=True)

    genes = sorted((set(mfa) & set(hfa)) - {"NOVEL"})
    if gf:
        want = {x.strip().upper() for x in open(gf).read().split() if x.strip()}
        miss = want - set(genes)
        genes = [g for g in genes if g in want]
        if miss:
            print("not an orthologous pair (%d): %s" % (len(miss), sorted(miss)[:20]), flush=True)

    # identity cut: windows from DIFFERENT genes, cut from the same FASTAs the real windows come from
    mw = [w for w in (window(mfa[k], o) for k, o in zip(mm.key, mm.offset) if k in mfa) if w]
    hw = [w for w in (window(hfa[k], o) for k, o in zip(hh.key, hh.offset) if k in hfa) if w]
    i = rng.integers(0, len(mw), NULL_N)
    j = rng.integers(0, len(hw), NULL_N)
    null = np.array([identity(mw[a], hw[b]) for a, b in zip(i, j)])
    cut = float(np.percentile(null, NULL_Q))
    print("identity null, %s cross-gene window pairs: median %.1f %%, %gth pct %.1f %%  -> cut %.1f %%"
          % (format(NULL_N, ","), np.median(null), NULL_Q, cut, cut), flush=True)

    MG = {k: v.reset_index(drop=True) for k, v in mm.groupby("key")}
    HG = {k: v.reset_index(drop=True) for k, v in hh.groupby("key")}
    empty = dict(offset=[], stem=[], loop=[])

    def pack(x):
        if x is None:
            return dict(empty)
        return dict(offset=list(x.offset), stem=list(x.stem), loop=list(x.loop))

    jobs = []
    for g in genes:
        M, H = MG.get(g), HG.get(g)
        if (M is None or not len(M)) and (H is None or not len(H)):
            continue
        jobs.append((g, mfa[g], hfa[g], pack(M), pack(H)))
    print("%s ortholog pairs carry at least one loop; aligning on %d cores"
          % (format(len(jobs), ","), n_proc), flush=True)

    t0 = time.time()
    with Pool(n_proc, initializer=init, initargs=(cut,)) as pool:
        out = pool.map(call_gene, jobs, chunksize=8)
    print("aligned in %.0f s" % (time.time() - t0), flush=True)

    R = pd.DataFrame([r for rr in out for r in rr])
    R.to_csv(OUT + "/motif_ortholog_calls" + SUF + ".csv", index=False)
    print()
    print(R.call.value_counts().to_string())
    print("\n-> %s/motif_ortholog_calls%s.csv   (%s rows, %s genes)"
          % (OUT, SUF, format(len(R), ","), format(R.gene.nunique(), ",")))


if __name__ == "__main__":
    main()
