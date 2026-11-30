"""Rebuild the two key figures (and their checks) from every recording in source/.

Adding a new day: copy that day's AxIS Statistics Compiler csv files - <name>(000)(000).csv ... (003)(000).csv,
processed with the same Neural Offline > Spontaneous settings - into source/, then run
    python code/run_all.py
Days are told apart by the name before the first "(" and ordered by their DIV number; the lowest DIV is the
baseline. Files processed without the plate map get their groups from source/platemap_groups.txt.

Key figures (AE cut = AE_MIN_FRAC 0.75 -> >= 12 of 16 in every baseline recording):
  timecourse/bn_AE75/png/BN_AE75_ALL_box_*            b.n. panel set (8 metrics)
  timecourse/bn_AE75/support/png/AE_wells_by_dpt_*    AE wells over time
Stars on the b.n. set = baseline-adjusted mixed model (lmm_core.py; table stats/lmm_ancova_AE75.csv and
bn_AE75/stats/BN_AE75_lmm.csv). Checks rewritten on every run: bn_AE75/stats (Welch + Sidak, mixed ANOVA),
bn_AE75/stats/BN_AE75_baseline_check.csv (4-dpt comparison + ANCOVA), stats/bn_robustness_AE75.txt.
"""
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
files = sorted(glob.glob(os.path.join(ROOT, "source", "*(00[0-9])(000).csv")))
days = {}
for f in files:
    days.setdefault(os.path.basename(f).split("(")[0], []).append(f)
order = sorted(days, key=lambda d: int(re.search(r"DIV(\d+)(?!TD)", d).group(1)))
print("days (baseline first):")
for d in order:
    print(f"  {d}: {len(days[d])} recordings")
paths = [f for d in order for f in days[d]]
env = dict(os.environ, AE_MIN_FRAC=os.environ.get("AE_MIN_FRAC", "0.75"),
           TD_DIV=os.environ.get("TD_DIV", "11"),   # RG7834 added after the DIV11 recording
           AE_PRIMARY=os.environ.get("AE_PRIMARY", "baseline"))   # Ythdf2 (df2) condition: AE >= 12 in every baseline recording (user, 2026-10-15)
steps = [("lmm_ancova.py", paths), ("mea_bn.py", paths), ("bn_support_panels.py", paths), ("extra_panels.py", paths),
         ("baseline_check.py", [f"AE{round(float(env['AE_MIN_FRAC']) * 100)}"])]
# baseline-adjusted check for every post-baseline day (baseline + that day)
steps += [("bn_robustness.py", days[order[0]] + days[d]) for d in order[1:]]
for script, args in steps:
    print(f"\n### {script}")
    r = subprocess.run([sys.executable, os.path.join(HERE, script)] + args, env=env, capture_output=True, text=True)
    out = "\n".join(l for l in r.stdout.splitlines() if "NOTE" not in l and "groups match" not in l
                    and "local copy" not in l)
    print(out[-3000:])
    if r.returncode:
        print(r.stderr[-3000:])
        sys.exit(f"{script} failed")
