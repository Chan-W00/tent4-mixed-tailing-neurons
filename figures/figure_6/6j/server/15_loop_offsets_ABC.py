"""3'UTR stem-loops of both species as distances from the stop codon, for loop definitions A / B / C (2026-10-19).

Extends 14_loop_offsets_all.py (rule B only) so the human loop-retention panel can be shown for all three definitions:
  A  co-author rule on the 35-nt fold     mouse kept_A (02 master)          human kept_by_notebook_rule (08 allfolds)
  B  A + loop exactly the CNGGN     mouse kept_B                      human rule_B(structure), as 14
  C  200-nt pentaloop '((.....))'   mouse snu_loop200 (02, 3'UTR)     human: folded HERE, same 200-nt window, EternaFold
                                                                       call and test as 02 (task200), for the human
                                                                       orthologs (upper-case symbol) of the Fig 6 genes
Offsets = nt of 3'UTR after the stop codon, from each species' own annotation box (as 14).
usage: python 15_loop_offsets_ABC.py N_PROC   ->  results/15_loops_ABC/{mouse,human}_loops_ABC.csv
"""
import importlib.util
import os
import re
import sys
import time
from multiprocessing import Pool

import pandas as pd

BASE = 'SERVER_ROOT/fig6_prediction'
OUT = f'{BASE}/results/15_loops_ABC'


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, f'{BASE}/scripts/{path}')
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod


m02 = load('m02', '02_master_table.py')
m14_rule_B = None


def task(r):
    return m02.task200(r)


def rule_B(st):   # copied from 14_loop_offsets_all.py
    run = 0
    for i, ch in enumerate(str(st)):
        if ch == '.':
            run += 1
        else:
            if 4 <= run <= 6 and (i - run) == 15:
                return True
            run = 0
    return 4 <= run <= 6 and (len(str(st)) - run) == 15


def main():
    n_proc = int(sys.argv[1]); os.makedirs(OUT, exist_ok=True)
    want = {g.upper() for g in open(os.environ.get("GENES_FILE", f"{BASE}/results/fig6_region_genes.txt")).read().split()}
    # ---- mouse
    _, ab_m = m02.repro.load_boxes()
    cds_m = {g: v[2] for g, v in ab_m.items() if v != 'annotation error'}
    s = pd.read_parquet(f'{BASE}/results/02_master/sites.parquet',
                        columns=['gene', 'start', 'region', 'kept_A', 'kept_B', 'snu_loop200', 'mean_phastCons'])
    s = s[s.region == '3-utr'].copy()
    s['A'] = s.kept_A.astype(bool); s['B'] = s.kept_B.astype(bool); s['C'] = s.snu_loop200.fillna(False).astype(bool)
    s = s[s.A | s.B | s.C]
    s['cds_end'] = s.gene.map(cds_m); s = s[s.cds_end.notna()]
    s['offset'] = s.start.astype(int) - s.cds_end.astype(int)
    s[['gene', 'offset', 'A', 'B', 'C', 'mean_phastCons']].to_csv(f'{OUT}/mouse_loops_ABC{os.environ.get("OUT_SUFFIX", "")}.csv', index=False)
    print('mouse loops A/B/C:', int(s.A.sum()), int(s.B.sum()), int(s.C.sum()), flush=True)
    # ---- human A / B from the 35-nt folds
    h01 = load('h01', '01h_fold_human_all.py')
    mb_h, ab_h = h01.load_boxes()
    cds_h = {g: v[2] for g, v in ab_h.items() if v != 'annotation error'}
    f = pd.read_csv(f'{BASE}/results/08_human_all/human_all_eterna_box.allfolds.tsv', sep='\t', low_memory=False)
    f = f[(f.region == '3-utr') & f.structure.notna()].copy()
    f['A'] = f.kept_by_notebook_rule.astype(str).str.lower().isin(('true', '1', '1.0'))
    f['B'] = f.structure.map(rule_B)
    # ---- human C: 200-nt folds of the 3'UTR CNGGN of the orthologs
    recs = []
    for g in sorted(k for k in mb_h if k.upper() in want and isinstance(ab_h.get(k), tuple)):
        seq = str(mb_h[g][0]); ce = ab_h[g][2]
        for mm in re.compile('C[ATGC]GG[ATGC]').finditer(seq):
            st, en = mm.span()
            if st < ce:
                continue
            l200 = max(0, st - m02.LEFT200)
            recs.append(dict(gene=g, start=st, win200=seq[l200:en + m02.RIGHT200], c200=st - l200))
    print(f'human 3-UTR CNGGN to fold (200 nt): {len(recs)}', flush=True)
    t0 = time.time()
    with Pool(n_proc) as pool:
        r200 = pool.map(task, recs, chunksize=50)
    print(f'folded in {time.time() - t0:.0f} s', flush=True)
    c = pd.DataFrame(recs)[['gene', 'start']]; c['C'] = [bool(x[1]) for x in r200]
    f = f.merge(c, on=['gene', 'start'], how='outer')
    for k in ('A', 'B', 'C'):
        f[k] = f[k].fillna(False).astype(bool)
    f = f[f.A | f.B | f.C].copy()
    f['cds_end'] = f.gene.map(cds_h); f = f[f.cds_end.notna()]
    f['offset'] = f.start.astype(int) - f.cds_end.astype(int)
    f['C_folded'] = f.gene.str.upper().isin(want)   # C exists only for the orthologs folded here
    f[['gene', 'offset', 'A', 'B', 'C', 'C_folded']].to_csv(f'{OUT}/human_loops_ABC{os.environ.get("OUT_SUFFIX", "")}.csv', index=False)
    print('human loops A/B/C:', int(f.A.sum()), int(f.B.sum()), int(f.C.sum()), flush=True)
    # check: human B here must equal 14's human file
    h14 = pd.read_csv(f'{BASE}/results/loops_all_human.csv') if os.path.exists(f'{BASE}/results/loops_all_human.csv') else None
    if h14 is not None:
        print('human B loops here vs 14:', int(f.B.sum()), len(h14), flush=True)


if __name__ == '__main__':
    main()
