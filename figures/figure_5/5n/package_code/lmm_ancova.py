"""Recommended primary analysis (2026-10-14): baseline-adjusted linear mixed model on log values
(lmm_core.py: R lmerTest, Kenward-Roger df for every p and CI).

  log(y[well, day]) = group + day + group:day + b * log(y[well, baseline]) + u[well] + e
  post-baseline days only, u[well] = random intercept (same wells measured on every day),
  AE-cut wells (AE >= 12 in every recording of every day), day value = mean of that day's recordings.

Why: log turns the b.n. ratio into a difference; the baseline as a covariate (slope estimated, not fixed at
1 as b.n. assumes) removes the starting imbalance and regression to the mean; the random intercept handles
the repeated measures; all days are used at once. Reported as Cre(+)/Cre(-) fold difference (geometric
means, baseline-adjusted) with 95 % CI: overall (averaged over days) and per day, plus the group x day test.
usage: python lmm_ancova.py <all AxIS csv files of all days>   -> stats/lmm_ancova_AE75.csv
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mea_two_group as m2          # noqa: E402
import mea_bn as mb                 # noqa: E402
import lmm_core                     # noqa: E402


def main(paths):
    days = sorted(m2.combine(paths), key=lambda t: mb.div_of(t[0]))
    wells, group = days[0][2], days[0][3]
    ae_min = [np.array([r[3][mb.AE_ROW] for r in d[5]], float).min(0) for d in days]
    keep = mb.drop_low_baseline([i for i in range(len(wells)) if group[i] in {g for g, _, _ in m2.GROUPS} and min(a[i] for a in ae_min) >= mb.AE_MIN], days[0][4])
    names = " ".join(os.path.basename(p) for p in paths)
    td = int(os.environ.get("TD_DIV") or __import__("re").search(r"DIV(\d+)TD", names).group(1))
    dpt = [mb.div_of(d[0]) - td for d in days]
    out_rows = []
    print(f"wells {len(keep)}; baseline {dpt[0]} dpt; days {dpt[1:]}")
    print(f"{'metric':22s} {'overall fold [95% CI]':>26s} {'p':>7s} | " +
          " | ".join(f"{d} dpt fold (p)" for d in dpt[1:]) + " | group x day p | baseline slope")
    fits = lmm_core.fit_many({m: [(wells[i], int(group[i] != m2.GROUPS[0][0]), str(dpt[k]), days[k][4][m][i],
                                   days[0][4][m][i]) for k in range(1, len(days)) for i in keep
                                  if not (math.isnan(days[k][4][m][i]) or math.isnan(days[0][4][m][i]))]
                              for m, _, _ in m2.PANELS})
    for m, tag, _ in m2.PANELS:
        r = fits[m]
        per = [(lv, f, q, lo, hi) for lv, (f, lo, hi, q) in r["per_day"].items()]
        print(f"{tag:22s} {r['fold']:6.2f} [{r['lo']:.2f}, {r['hi']:.2f}]"
              f"   {r['p_group']:7.3f} | " + " | ".join(f"{f:.2f} ({q:.3f})" for _, f, q, _, _ in per)
              + f" | {r['p_int']:.3f} | {r['slope']:.2f}")
        out_rows.append([tag, r["fold"], r["lo"], r["hi"], r["p_group"], r["p_int"], r["slope"]]
                        + [x for lv, f, q, lo, hi in per for x in (lv, f, lo, hi, q)])
    out = os.path.join(os.path.dirname(HERE), "stats", f"lmm_ancova_{mb.AE_TAG}.csv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "fold_overall", "ci_lo", "ci_hi", "p_group", "p_group_x_day", "baseline_slope"]
                   + [x for d in dpt[1:] for x in (f"dpt{d}", f"fold_{d}", f"lo_{d}", f"hi_{d}", f"p_{d}")])
        w.writerows(out_rows)
    print("saved", out)


if __name__ == "__main__":
    main(sys.argv[1:])
