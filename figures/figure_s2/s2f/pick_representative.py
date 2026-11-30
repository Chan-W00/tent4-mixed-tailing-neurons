"""Pick one representative WT and one dCKO mouse and one common time window for the trace panel.

Genotype comes from matching each track's total distance to open_field_distance.prism (all 20 match
to 5 decimals): arenas 1 and 3 (left) are dCKO, arenas 2 and 4 (right) are WT in every trial.
"""
import os, itertools
import pandas as pd, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
d = pd.read_parquet(os.path.join(HERE, "data", "tracks.parquet"))
d["geno"] = np.where(d.arena.isin([1, 3]), "dCKO", "WT")
d["zc"] = np.select([d.arena == k for k in range(1, 5)], [d.z1, d.z2, d.z3, d.z4])
DT = 1 / 30
d["min"] = (d.rec_time // 60).astype(int).clip(upper=29)

# per mouse, per minute: distance (cm) and centre time (s)
pm = d.groupby(["trial", "arena", "geno", "min"]).agg(dist=("dist", "sum"), ctr=("zc", "sum")).reset_index()
pm["ctr"] *= DT
tot = pm.groupby(["trial", "arena", "geno"])[["dist", "ctr"]].sum().reset_index()
tot["dist_prism"] = tot.dist / 1000
grp = tot.groupby("geno")[["dist", "ctr"]].agg(["mean", "median"])
print(tot.round(1).to_string()); print(grp.round(1))

# how typical is each mouse: distance from its group mean in log units on both metrics
for m in ["dist", "ctr"]:
    tot["dev_" + m] = np.log(tot[m] / tot.groupby("geno")[m].transform("mean")).abs()
tot["dev"] = tot.dev_dist + tot.dev_ctr
print(tot.sort_values(["geno", "dev"])[["trial", "arena", "geno", "dist", "ctr", "dev"]].round(2).to_string())

gm = tot.groupby("geno")[["dist", "ctr"]].mean()
res = []
for L in [3, 5, 10]:
    for s0 in range(0, 30 - L + 1):
        w = pm[(pm["min"] >= s0) & (pm["min"] < s0 + L)].groupby(["trial", "arena", "geno"])[["dist", "ctr"]].sum().reset_index()
        for _, wt in w[w.geno == "WT"].iterrows():
            for _, ko in w[w.geno == "dCKO"].iterrows():
                f = L / 30
                # each trace should look like its own GROUP over the whole session, scaled to the window
                e = sum(abs(np.log((r[m] + 1) / (gm.loc[g, m] * f + 1))) for r, g in [(wt, "WT"), (ko, "dCKO")] for m in ["dist", "ctr"])
                res.append(dict(L=L, start=s0, wt=f"T{wt.trial}A{wt.arena}", ko=f"T{ko.trial}A{ko.arena}",
                                same_trial=wt.trial == ko.trial, wt_dist=wt.dist, ko_dist=ko.dist,
                                wt_ctr=wt.ctr, ko_ctr=ko.ctr, err=e))
r = pd.DataFrame(res)
for L in [3, 5, 10]:
    print(f"\n== window {L} min: best pairs (target WT dist {gm.loc['WT','dist']*L/30:.0f} cm ctr {gm.loc['WT','ctr']*L/30:.0f} s | dCKO {gm.loc['dCKO','dist']*L/30:.0f} cm ctr {gm.loc['dCKO','ctr']*L/30:.0f} s)")
    print(r[r.L == L].sort_values("err").head(12).round(2).to_string())
r.to_csv(os.path.join(HERE, "data", "window_search.csv"), index=False)
tot.to_csv(os.path.join(HERE, "data", "per_mouse_totals.csv"), index=False)
