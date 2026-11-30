"""Baseline check for the b.n. analysis (user, 2026-10-14: 'whether the groups really do not differ at 4 dpt
matters'). For the AE-cut wells: raw 4-dpt comparison (Welch, Mann-Whitney, Hedges g - uncorrected, since the
point is not to miss a difference) and a baseline-adjusted ANCOVA (6 dpt ~ group + 4 dpt, raw and log), which
handles a starting imbalance and regression to the mean; b.n. assumes a slope of 1.
usage: python code/baseline_check.py [AE tag, default AE75]   (run after mea_bn.py)"""
import csv, math, os, sys
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
tag = sys.argv[1] if len(sys.argv) > 1 else "AE75"
base = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "timecourse")
rows = list(csv.reader(open(os.path.join(base, f"raw_{tag}", "stats", f"RAW_{tag}_well_values.csv"), encoding="utf-8")))
grp = ["cre" if "Cre" in h else "ctrl" for h in rows[0][2:]]
data = {}
for r in rows[1:]:
    data.setdefault(r[0], {})[r[1]] = [float(x) if x else np.nan for x in r[2:]]
d0, d1 = sorted(data[rows[1][0]].keys(), key=float)[:2]
out = os.path.join(base, f"bn_{tag}", "stats", f"BN_{tag}_baseline_check.csv")
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["metric", f"ctrl_mean_{d0}dpt", f"cre_mean_{d0}dpt", "ratio", "hedges_g", "welch_p", "mannwhitney_p",
                "ancova_group_p", "ancova_log_group_p", "baseline_slope"])
    for m in data:
        b, y = np.array(data[m][d0]), np.array(data[m][d1])
        a0 = b[[g == "ctrl" for g in grp]]; a1 = b[[g == "cre" for g in grp]]
        a0, a1 = a0[~np.isnan(a0)], a1[~np.isnan(a1)]
        if len(a0) < 2 or len(a1) < 2 or (a0.std() == 0 and a1.std() == 0):
            continue
        sp = math.sqrt(((len(a0) - 1) * a0.var(ddof=1) + (len(a1) - 1) * a1.var(ddof=1)) / (len(a0) + len(a1) - 2))
        g = (a1.mean() - a0.mean()) / sp * (1 - 3 / (4 * (len(a0) + len(a1)) - 9)) if sp else math.nan
        df = pd.DataFrame({"g": grp, "b": b, "y": y}).dropna()
        try:
            fit = smf.ols("y ~ C(g) + b", df).fit(); pa, slope = fit.pvalues["C(g)[T.ctrl]"], fit.params["b"]
            pos = (df.b > 0) & (df.y > 0)
            pl = smf.ols("np.log(y) ~ C(g) + np.log(b)", df[pos]).fit().pvalues["C(g)[T.ctrl]"]
        except Exception:
            pa = pl = slope = math.nan
        w.writerow([m, a0.mean(), a1.mean(), a1.mean() / a0.mean() if a0.mean() else math.nan, g,
                    stats.ttest_ind(a1, a0, equal_var=False).pvalue,
                    stats.mannwhitneyu(a1, a0, alternative="two-sided").pvalue, pa, pl, slope])
print("written", out)
