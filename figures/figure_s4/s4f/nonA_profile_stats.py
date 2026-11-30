"""Figure S4E summary numbers (written 2026-10-23 for the panel archive, read-only): per tail-length bin the read counts,
median WT tail, peak position and the 5'-ward edge of the half-maximum, in nt and as a fraction of the tail, from the
profile table FigS4_nonA_profiles_MTdown81.csv (nonA_profiles_mtdown.py). 'bincentre' = last bin centre still at
>= 50 % of the bin's maximum (gives the 0.225-0.285 range); 'interp' = linear interpolation of the 50 % crossing.
Usage: python nonA_profile_stats.py <FigS4_nonA_profiles_MTdown81.csv> <out_dir>"""
import os
import sys
import numpy as np, pandas as pd
p = pd.read_csv(sys.argv[1])
rows = []
for b, g in p.groupby('bin', sort=False):
    r = dict(bin=b, wt_reads=int(g.wt_reads.iloc[0]), dcko_reads=int(g.dcko_reads.iloc[0]), median_WT_tail_nt=g.L.iloc[0])
    for sc in ['nt', 'rel']:
        x = g[g.scale == sc].sort_values('x'); xs = x.x.values; ns = x.norm.values; i = int(np.argmax(ns)); j = i + int(np.argmax(ns[i:] < 0.5))
        r['peak_' + sc] = round(xs[i], 3); r['peak_excess_per_read_' + sc] = x.excess.values[i]
        r['halfmax_edge_bincentre_' + sc] = round(xs[j - 1], 3)
        r['halfmax_edge_interp_' + sc] = round(xs[j - 1] + (0.5 - ns[j - 1]) * (xs[j] - xs[j - 1]) / (ns[j] - ns[j - 1]), 4)
    rows.append(r)
d = pd.DataFrame(rows)
d = pd.concat([d, pd.DataFrame([dict(bin='all five bins (legend)', wt_reads=d.wt_reads.sum(), dcko_reads=d.dcko_reads.sum())])])
# 2026-11-30: this label was hardcoded and followed the profile CSV into the 91-gene run,
# where it said '81 of 81' about 91 genes. It is now an environment variable whose DEFAULT is
# the old string, so recipe B still reproduces its CSV byte for byte and recipe A passes its own.
d['genes'] = os.environ.get('GENES_LABEL', '81 of 81 MixT-down (vM35 list)')
d['statistic'] = 'descriptive; no test (WT minus dCKO non-A spikes per read, each bin scaled to its own maximum)'
d.to_csv(sys.argv[2] + '/FigS4E_nonA_position_profile_stats.csv', index=False)
