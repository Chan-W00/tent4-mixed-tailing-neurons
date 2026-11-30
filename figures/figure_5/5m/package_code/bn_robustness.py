"""Is the 6-dpt b.n. difference more than the 4-dpt starting imbalance? (user, 2026-10-14: assume NO Cre
effect at DIV11, so any 4-dpt difference is well / position variation, and be certain about 6 dpt.)

AE-cut wells (AE >= 12 in every baseline recording), day means of the technical replicates.
 a. ANCOVA       y6 ~ group + y4              (raw and log)
 b. + row        y6 ~ group + y4 + row        (plate row, the position effect found in the baseline check)
 c. permutation ANCOVA - group t of (a, log) over ALL C(15,7) = 6435 relabellings (exact, no normality)
 d. permutation of the b.n. difference itself (Hedges g of y6/y4), exact
 e. regression to the mean - within-group slope of log(b.n.) on log(y4) (b.n. assumes 0)
usage: python bn_robustness.py <baseline csvs> <day-2 csvs>
"""
import itertools
import math
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mea_two_group as m2          # noqa: E402
import mea_bn as mb                 # noqa: E402


def hedges(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    sp = math.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (b.mean() - a.mean()) / sp * (1 - 3 / (4 * (len(a) + len(b)) - 9)) if sp else math.nan


def ancova_t(y, x, g):
    """t of the group coefficient in y ~ 1 + g + x, by plain least squares (fast for the permutations)."""
    X = np.column_stack([np.ones_like(x), g, x])
    beta, res, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    s2 = r @ r / (len(y) - 3)
    cov = s2 * np.linalg.inv(X.T @ X)
    return beta[1] / math.sqrt(cov[1, 1])


def main(paths):
    days = sorted(m2.combine(paths), key=lambda t: mb.div_of(t[0]))
    d0, d1 = days[0], days[1]
    wells, group = d0[2], d0[3]
    ae0 = np.array([r[3][mb.AE_ROW] for r in d0[5]], float).min(0)
    keep = mb.drop_low_baseline([i for i in range(len(wells)) if group[i] in {g for g, _, _ in m2.GROUPS} and ae0[i] >= mb.AE_MIN], d0[4])
    cre = np.array([group[i] != m2.GROUPS[0][0] for i in keep], int)
    row = np.array(["ABCDEFGH".index(wells[i][0]) for i in keep], float)
    n, k = len(keep), int(cre.sum())
    splits = [np.isin(np.arange(n), s).astype(int) for s in itertools.combinations(range(n), k)]
    print(f"AE-cut wells {n} (DMSO {n - k}, RG7834 {k}); {len(splits)} relabellings\n")
    hdr = (f"{'metric':22s} {'b.n. Welch':>10s} {'b.n. perm':>9s} | {'ANCOVA':>7s} {'log':>6s} {'+row':>6s} "
           f"{'log+row':>7s} {'perm(log)':>9s} | slope log(bn)~log(y4) ctrl / cre")
    print(hdr)
    lines = [hdr]
    for m, tag, _ in m2.PANELS:
        y4 = np.array([d0[4][m][i] for i in keep], float)
        y6 = np.array([d1[4][m][i] for i in keep], float)
        ok = ~np.isnan(y4) & ~np.isnan(y6) & (y4 > 0) & (y6 > 0)
        y4, y6, g, rw = y4[ok], y6[ok], cre[ok], row[ok]
        bn = y6 / y4
        from scipy import stats
        p_bn = stats.ttest_ind(bn[g == 1], bn[g == 0], equal_var=False).pvalue
        g_obs = hedges(bn[g == 0], bn[g == 1])
        df = pd.DataFrame({"y4": y4, "y6": y6, "g": g, "row": rw})
        pa = smf.ols("y6 ~ g + y4", df).fit().pvalues["g"]
        pl = smf.ols("np.log(y6) ~ g + np.log(y4)", df).fit().pvalues["g"]
        pr = smf.ols("y6 ~ g + y4 + row", df).fit().pvalues["g"]
        plr = smf.ols("np.log(y6) ~ g + np.log(y4) + row", df).fit().pvalues["g"]
        # exact permutation over the relabellings of THESE wells
        sp = [s[ok] for s in splits] if not ok.all() else splits
        t_obs = ancova_t(np.log(y6), np.log(y4), g.astype(float))
        t_perm = np.array([ancova_t(np.log(y6), np.log(y4), s.astype(float)) for s in sp])
        p_tperm = np.mean(np.abs(t_perm) >= abs(t_obs) - 1e-12)
        g_perm = np.array([hedges(bn[s == 0], bn[s == 1]) if 1 < s.sum() < len(s) - 1 else 0 for s in sp])
        p_gperm = np.mean(np.abs(g_perm) >= abs(g_obs) - 1e-12)
        sl = []
        for gg in (0, 1):
            sel = g == gg
            sl.append(np.polyfit(np.log(y4[sel]), np.log(bn[sel]), 1)[0])
        line = (f"{tag:22s} {p_bn:10.3f} {p_gperm:9.3f} | {pa:7.3f} {pl:6.3f} {pr:6.3f} {plr:7.3f} {p_tperm:9.3f} |"
                f"   {sl[0]:6.2f} / {sl[1]:6.2f}")
        print(line)
        lines.append(line)
    out = os.path.join(os.path.dirname(HERE), "stats",
                       f"bn_robustness_{mb.AE_TAG}_DIV{mb.div_of(d1[0])}.txt")
    open(out, "w", encoding="utf-8").write(__doc__ + "\n" + "\n".join(lines) + "\n")
    print("\nsaved", out)


if __name__ == "__main__":
    main(sys.argv[1:])
