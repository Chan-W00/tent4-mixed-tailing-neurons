"""Inputs for the Figure 6 motif position map (2026-10-20): definition-B loops along the 3'UTRs of the MixT-down genes in
the MPRA library, the library tiles placed on the same 3'UTRs, and the viral control fragments folded with the same rule.

Genes: the 21 MixT-down genes (current list, 91) the MPRA library covers; it tiles 18 of them.
  Corrected 2026-11-08: this line read "the 18 MixT-down genes (current list, 81)". Both numbers
  were from the retired era. The shipped data has it: ../data/position_map/map_loops.csv holds 21
  genes and map_tiles.csv 18, a strict subset. The three drawn without tiles - Kctd13, Pcsk1n,
  Scn1b - are three of the ten genes added when MixT-down went 81 -> 91 on 2026-11-03, after the
  library was designed, which is why no tile exists for them.
3'UTR = the master table's annotation box
(02_master_table.py, the sequence every Figure 6 count comes from), so loop positions match the density / region panels.
Loops: results/02_master/sites.parquet, 3'UTR CNGGN with kept_A / kept_B (B = A + loop starts exactly at the C).
Tiles: fragment_sequence of each library oligo (Table S5) searched in that 3'UTR (exact match, DNA).
Viral controls (K5, eK5, RNA2.7): every CNGGN of the fragment with a full 35-nt window inside it is folded with the
master's 35-nt EternaFold call (task35) and given the same kept_A / kept_B call.
usage: python 16_position_map.py TILES_TSV  ->  results/16_position_map/{map_loops,map_tiles,map_viral}.csv
"""
import importlib.util
import os
import re
import sys

import pandas as pd

BASE = 'SERVER_ROOT/fig6_prediction'
OUT = f'{BASE}/results/16_position_map'
spec = importlib.util.spec_from_file_location('m02', f'{BASE}/scripts/02_master_table.py')
m02 = importlib.util.module_from_spec(spec); spec.loader.exec_module(m02)
GENES = ['Thra', 'Kifc2', 'Timp2', 'Tomm34', 'Acap3', 'Agap2', 'Bok', 'Ddn', 'Git1', 'Ncdn', 'Psd', 'Slc25a22',
         'Ppp1r9b', 'Shank3', 'Fbxl16', 'Neurl1a', 'Panx2', 'Scd1']
VIRAL = ['K5', 'eK5', 'RNA2.7']


def main():
    os.makedirs(OUT, exist_ok=True)
    tiles = pd.read_csv(sys.argv[1], sep='\t')
    max_box, ann_box = m02.repro.load_boxes()
    utr = {}
    for g in GENES:
        seq, ann = str(max_box[g][0]).upper(), ann_box.get(g)
        ce, L = ann[2], ann[3]
        utr[g] = seq[ce:L]
        print(g, max_box[g][1], 'utr3', len(utr[g]), flush=True)

    s = pd.read_parquet(f'{BASE}/results/02_master/sites.parquet', columns=['gene', 'start', 'region', 'kept_A', 'kept_B'])
    s = s[(s.region == '3-utr') & s.gene.isin(GENES)].copy()
    s['offset'] = [int(st) - ann_box[g][2] for g, st in zip(s.gene, s.start)]
    s['utr_len'] = s.gene.map(lambda g: len(utr[g]))
    s['motif'] = [utr[g][o:o + 5] for g, o in zip(s.gene, s.offset)]
    s[['gene', 'offset', 'utr_len', 'motif', 'kept_A', 'kept_B']].to_csv(f'{OUT}/map_loops.csv', index=False)

    rows = []
    for r in tiles[tiles.gene.isin(GENES)].itertuples():
        frag = str(r.fragment_sequence).upper()
        i = utr[r.gene].find(frag)
        rows.append(dict(gene=r.gene, group=r.group, oligo=r.oligo, tile_number=r.tile_number, start=i,
                         end=i + len(frag) if i >= 0 else -1, utr_len=len(utr[r.gene]), found=i >= 0))
    t = pd.DataFrame(rows); t.to_csv(f'{OUT}/map_tiles.csv', index=False)
    print(t.groupby(['group', 'found']).size().to_string(), flush=True)

    vr = []
    for r in tiles[tiles.group.isin(VIRAL)].itertuples():
        frag = str(r.fragment_sequence).upper()
        for m in re.finditer('C[ATGC]GG[ATGC]', frag):
            st = m.start()
            if st < m02.FLANK35 or st + 5 + m02.FLANK35 > len(frag):
                vr.append(dict(group=r.group, start=st, frag_len=len(frag), motif=m.group(), structure='', kept_A=None,
                               kept_B=None, note='window outside fragment')); continue
            s35, ka, ls, ll, sb = m02.task35({'win35': frag[st - m02.FLANK35: st + 5 + m02.FLANK35]})
            vr.append(dict(group=r.group, start=st, frag_len=len(frag), motif=m.group(), structure=s35, kept_A=ka,
                           kept_B=bool(ka and ls == m02.FLANK35), note=''))
    pd.DataFrame(vr).to_csv(f'{OUT}/map_viral.csv', index=False)
    print(pd.DataFrame(vr).to_string(), flush=True)


if __name__ == '__main__':
    main()
