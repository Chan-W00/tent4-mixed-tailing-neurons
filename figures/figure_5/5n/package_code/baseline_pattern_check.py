"""Is the baseline (4 dpt) group pattern real, or well-to-well variation? (user, 2026-10-14)

For the AE-cut wells (AE >= AE_MIN_FRAC x 16 in every baseline recording):
 1. technical replicates - the group difference (Hedges g) in EACH of the baseline recordings (000)-(003)
    separately, and the ICC(1) per metric (share of variance that is between wells rather than between
    repeated recordings of the same well);
 2. permutation - the 7 v 8 labels reshuffled among the same wells (all C(15,7) = 6435 splits):
    p for each metric, and for the joint pattern = sum of the signed g of the metrics in PATTERN with the
    sign observed (how often a random split gives a pattern at least this strong in these directions);
 3. plate position - RG7834 = columns 1-3, DMSO = columns 4-6, so group is confounded with plate half.
    Within each group: Spearman of the metric vs column and vs row, and edge (row A/D or column 1/6) vs
    inner wells (Mann-Whitney).
usage: python baseline_pattern_check.py <baseline-day AxIS csv files>   (PLATEMAP or source/platemap_groups.txt)
"""
import itertools
import math
import os
import sys

import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mea_two_group as m2          # noqa: E402

AE_MIN = float(os.environ.get("AE_MIN_FRAC", 0.75)) * 16
KEY = [(m, t) for m, t, _ in m2.PANELS]
PATTERN = ["BurstFrequency", "BurstDuration", "NetworkBurstDuration", "SynchronyIndex"]


def hedges(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    sp = math.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (b.mean() - a.mean()) / sp * (1 - 3 / (4 * (len(a) + len(b)) - 9)) if sp else math.nan


def main(paths):
    (day, recnames, wells, group, block, recs), = list(m2.combine(paths))
    ctrl, cre = m2.GROUPS[0][0], m2.GROUPS[1][0]
    ae_min = np.array([r[3]["Number of Active Electrodes"] for r in recs], float).min(0)
    keep = [i for i in range(len(wells)) if ae_min[i] >= AE_MIN]
    lab = np.array([group[i] == cre for i in keep])           # True = Cre(+)
    print(f"{day}: {len(recs)} recordings; AE-cut wells {len(keep)} "
          f"(DMSO {int((~lab).sum())}, RG7834 {int(lab.sum())})")

    # 1. per recording + ICC
    print("\n1. group difference (Hedges g, RG7834 - Cre(-)) in each baseline recording, and ICC(1)")
    print(f"   {'metric':22s} " + " ".join(f"{r[0][-8:-5]:>7s}" for r in recs) + "   mean-of-4    ICC(1)")
    for m, tag in KEY:
        gs = []
        for r in recs:
            v = np.array([r[3][m][i] for i in keep], float)
            if m in m2.ZERO_IF_NONE:
                cnt = np.array([r[3][m2.ZERO_IF_NONE[m]][i] for i in keep], float)
                v = np.where(np.isnan(v) & (cnt == 0), 0, v)
            ok = ~np.isnan(v)
            gs.append(hedges(v[ok & ~lab], v[ok & lab]))
        mean_v = np.array([block[m][i] for i in keep], float)
        ok = ~np.isnan(mean_v)
        g_mean = hedges(mean_v[ok & ~lab], mean_v[ok & lab])
        # ICC(1): wells x recordings
        X = np.array([[r[3][m][i] for r in recs] for i in keep], float)
        X = X[~np.isnan(X).any(1)]
        k = X.shape[1]
        msb = k * X.mean(1).var(ddof=1)
        msw = ((X - X.mean(1, keepdims=True)) ** 2).sum() / (X.shape[0] * (k - 1))
        icc = (msb - msw) / (msb + (k - 1) * msw)
        sign = "same sign in all 4" if (np.sign(gs) == np.sign(g_mean)).all() else "sign flips"
        print(f"   {tag:22s} " + " ".join(f"{g:7.2f}" for g in gs) + f"   {g_mean:7.2f}   {icc:7.2f}  {sign}")

    # 2. permutation over all splits of the kept wells
    vals = {tag: np.array([block[m][i] for i in keep], float) for m, tag in KEY}
    obs = {tag: hedges(v[~lab], v[lab]) for tag, v in vals.items()}
    n, n_cre = len(keep), int(lab.sum())
    splits = list(itertools.combinations(range(n), n_cre))
    perm = {tag: [] for tag in vals}
    joint = []
    for sp in splits:
        L = np.zeros(n, bool); L[list(sp)] = True
        js = 0
        for tag, v in vals.items():
            ok = ~np.isnan(v)
            g = hedges(v[ok & ~L], v[ok & L])
            perm[tag].append(g)
            if tag in PATTERN:
                js += g * np.sign(obs[tag])
        joint.append(js)
    print(f"\n2. permutation over all {len(splits)} splits of these {n} wells into {n - n_cre} v {n_cre}")
    for tag in vals:
        p = np.mean(np.abs(perm[tag]) >= abs(obs[tag]) - 1e-12)
        print(f"   {tag:22s} observed g {obs[tag]:6.2f}   two-sided permutation p {p:.3f}")
    j_obs = sum(abs(obs[t]) for t in PATTERN)
    pj = np.mean(np.array(joint) >= j_obs - 1e-12)
    print(f"   joint pattern {'+'.join(PATTERN)} (each in its observed direction): "
          f"sum |g| {j_obs:.2f}, permutation p {pj:.3f}")

    # 3. plate position within each group
    row = np.array(["ABCD".index(wells[i][0]) for i in keep])
    col = np.array([int(wells[i][1:]) for i in keep])
    edge = (row == 0) | (row == 3) | (col == 1) | (col == 6)
    print("\n3. plate position WITHIN each group (Spearman rho vs column / row; edge vs inner)")
    for gname, glab in ((False, "Cre(-), cols 4-6"), (True, "Cre(+), cols 1-3")):
        sel = lab == gname
        print(f"   {glab}: wells {', '.join(wells[keep[i]] for i in np.where(sel)[0])}")
        for tag, v in vals.items():
            ok = sel & ~np.isnan(v)
            rc = stats.spearmanr(col[ok], v[ok])
            rr = stats.spearmanr(row[ok], v[ok])
            e, ii = v[ok & edge], v[ok & ~edge]
            pe = stats.mannwhitneyu(e, ii).pvalue if len(e) and len(ii) else math.nan
            print(f"     {tag:22s} col rho {rc.statistic:5.2f} (p {rc.pvalue:.2f})  row rho {rr.statistic:5.2f} "
                  f"(p {rr.pvalue:.2f})  edge {len(e)} v inner {len(ii)} MW p {pe:.2f}")


if __name__ == "__main__":
    main(sys.argv[1:])
