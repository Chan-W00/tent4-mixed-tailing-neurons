"""08b: 08_shuffle.py unchanged except the matched set = expression/GC/length-matched (Fig 6 standard 2026-10-19,
results/04_groups/mouse_gc_len_expr_matched.tsv) and OUT = results/06_shuffle_exprmatched."""
"""Dinucleotide-shuffle control: are MixT-down 3'UTR loops more than their own sequence composition predicts?

For each gene the 3'UTR is shuffled preserving dinucleotide counts (Altschul-Erickson), the last 100 nt of
CDS are kept as unshuffled upstream context (as in the real cDNA), and every CNGGN in the shuffled UTR is
folded exactly as in 02_master_table.py (35-nt -> rules A/B, 200-nt -> rule C). Expected = mean over
shuffles. Observed/expected (O/E) per gene and per group: MixT-down (10 shuffles) vs its matched Others
(3 shuffles each). Conservation cannot be shuffled, so only unconserved counts are compared.
"""
import importlib.util
import os
import random
import sys
from collections import defaultdict
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BASE = 'SERVER_ROOT/fig6_prediction'
OUT = f"{BASE}/results/06_shuffle_exprmatched"
os.makedirs(OUT, exist_ok=True)
spec = importlib.util.spec_from_file_location('mt', f'{BASE}/scripts/02_master_table.py')
mt = importlib.util.module_from_spec(spec); spec.loader.exec_module(mt)
repro = mt.repro
CTX = 100


def dinuc_shuffle(seq, rng):
    if len(seq) < 3:
        return seq
    last = seq[-1]
    edges = defaultdict(list)
    for a, b in zip(seq[:-1], seq[1:]):
        edges[a].append(b)
    nodes = list(edges)
    while True:
        last_edge = {v: rng.randrange(len(edges[v])) for v in nodes if v != last}
        ok = True
        for v in nodes:
            seen, u = set(), v
            while u != last:
                if u in seen:
                    ok = False
                    break
                seen.add(u)
                u = edges[u][last_edge[u]]
            if not ok:
                break
        if ok:
            break
    order = {}
    for v in nodes:
        lst = edges[v][:]
        if v != last:
            le = lst.pop(last_edge[v]); rng.shuffle(lst); lst.append(le)
        else:
            rng.shuffle(lst)
        order[v] = lst
    out, ptr, u = [seq[0]], {v: 0 for v in nodes}, seq[0]
    for _ in range(len(seq) - 1):
        nxt = order[u][ptr[u]]; ptr[u] += 1; out.append(nxt); u = nxt
    return ''.join(out)


def items_for(gene, utr_seq, ctx, rep):
    full, off = ctx + utr_seq, len(ctx)
    res = []
    for m_ in repro.re.compile('C[ATGC]GG[ATGC]').finditer(full):
        s, e = m_.span()
        if s < off:
            continue
        l200 = max(0, s - mt.LEFT200)
        res.append(dict(gene=gene, rep=rep, start=s - off, win35=full[s - 15:e + 15],
                        win200=full[l200:e + mt.RIGHT200], c200=s - l200))
    return res


def fold_both(it):
    s35, kA, ls, ll, sb = mt.task35(it)
    s200, snu, *_ = mt.task200(it)
    return it['gene'], it['rep'], bool(kA), bool(kA and ls == 15), bool(snu)


def main():
    n_proc = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    max_box, ann = repro.load_boxes()
    mem = pd.read_csv(f'{BASE}/results/05_groups_v2/group_membership.tsv', sep='\t')
    # 2026-11-08: the paper renamed MT-down to MixT-down, but this table lives on the co-author's
    # server and is read-only, so it still says MT-down. Map at the point of read rather than
    # filtering on a name the producer does not use - otherwise the arm comes back EMPTY and
    # nothing stops the run. Kept tolerant of either spelling so the script works whenever the
    # server copy is regenerated.
    mem['group'] = mem['group'].str.replace(r'^MT-down\b', 'MixT-down', regex=True)
    mem['group'] = mem['group'].str.replace('Matched to MT-down', 'Matched to MixT-down')
    mixt = mem[mem.group == 'MixT-down'].gene.tolist()
    assert len(mixt) >= 80, (
        "MixT-down arm has %d genes: the membership table's labels are %s - if MT-down is not "
        "among them the mapping above no longer matches the producer"
        % (len(mixt), sorted(mem.group.unique())))
    sets = {'MixT-down': (mixt, 10),
            "Matched to MixT-down": (pd.read_csv(f"{BASE}/results/04_groups/mouse_gc_len_expr_matched.tsv", sep="	").gene.tolist(), 3)}
    rng = random.Random(0)
    items, label = [], {}
    for gname, (genes, nrep) in sets.items():
        for g in genes:
            seq = str(max_box[g][0]); cs, ce = ann[g][1], ann[g][2]
            utr, ctx = seq[ce:], seq[max(0, ce - CTX):ce]
            label[g] = gname
            for k in range(nrep):
                items += items_for(g, dinuc_shuffle(utr, rng), ctx, k)
    print(f'shuffled windows to fold: {len(items)}', flush=True)
    with Pool(n_proc) as pool:
        res = pool.map(fold_both, items, chunksize=100)
    r = pd.DataFrame(res, columns=['gene', 'rep', 'A', 'B', 'C'])
    exp = r.groupby(['gene', 'rep'])[['A', 'B', 'C']].sum().groupby('gene').mean()
    nrep = {g: sets[label[g]][1] for g in label}
    exp = exp.reindex(sorted(label)).fillna(0)   # genes whose shuffles had no CNGGN -> 0

    gm = pd.read_csv(f'{BASE}/results/04_groups/gene_metrics.tsv', sep='\t', index_col=0)
    t = pd.DataFrame({'group': pd.Series(label), 'utr3_len': gm.utr3_len.reindex(sorted(label))})
    for d in 'ABC':
        t[f'{d}_obs'] = gm[f'{d}_n'].reindex(t.index)
        t[f'{d}_exp'] = exp[d]
        t[f'{d}_log2OE'] = np.log2((t[f'{d}_obs'] + 0.5) / (t[f'{d}_exp'] + 0.5))
    t.to_csv(f'{OUT}/shuffle_obs_exp.tsv', sep='\t')

    brng = np.random.default_rng(0)
    for d in 'ABC':
        print(f'== rule {d}')
        for gname in sets:
            x = t[t.group == gname]
            oe = x[f'{d}_obs'].sum() / x[f'{d}_exp'].sum()
            boots = []
            for _ in range(2000):
                b = x.sample(len(x), replace=True, random_state=int(brng.integers(1e9)))
                boots.append(b[f'{d}_obs'].sum() / max(b[f'{d}_exp'].sum(), 1e-9))
            lo, hi = np.percentile(boots, [2.5, 97.5])
            print(f'  {gname:20s} genes {len(x):4d}  observed {x[f"{d}_obs"].sum():7.0f}  expected {x[f"{d}_exp"].sum():8.1f}'
                  f'  O/E {oe:.2f} (95% CI {lo:.2f}-{hi:.2f})  median per-gene log2 O/E {x[f"{d}_log2OE"].median():+.2f}')
        a, b = t[t.group == 'MixT-down'][f'{d}_log2OE'], t[t.group == 'Matched to MixT-down'][f'{d}_log2OE']
        print(f'  per-gene log2 O/E, MixT-down vs matched: MWU p = {mannwhitneyu(a, b).pvalue:.2g}')


if __name__ == '__main__':
    main()
