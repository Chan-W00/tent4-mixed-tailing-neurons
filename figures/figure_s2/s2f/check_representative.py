"""Does each trace option stand for panels J (distance) and K (centre time)?"""
import os
import pandas as pd, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data")
d = pd.read_parquet(os.path.join(DATA, "tracks.parquet"))
d["geno"] = np.where(d.arena.isin([1, 3]), "dCKO", "WT")
d["zc"] = np.select([d.arena == k for k in range(1, 5)], [d.z1, d.z2, d.z3, d.z4])
d["id"] = "T" + d.trial.astype(str) + "A" + d.arena.astype(str)
d["min"] = (d.rec_time // 60).astype(int).clip(upper=29)
pm = d.groupby(["id", "geno", "min"]).agg(dist=("dist", "sum"), ctr=("zc", "sum")).reset_index(); pm.ctr /= 30
tot = pm.groupby(["id", "geno"])[["dist", "ctr"]].sum().reset_index()
tot["J_dist"] = tot.dist / 1000; tot["K_ctr"] = tot.ctr

def rank(id_, col):
    g = tot[tot.geno == tot.set_index("id").loc[id_, "geno"]].sort_values(col).reset_index(drop=True)
    return f"{g.index[g.id == id_][0] + 1}/10"

print("== group, whole 30 min (panels J, K)")
print(tot.groupby("geno")[["J_dist", "K_ctr"]].agg(["mean", "median"]).round(2))

print("\n== group mean per 5-min bin (dist cm, centre s) and dCKO/WT ratio")
pm["bin"] = pm["min"] // 5
b = pm.groupby(["id", "geno", "bin"])[["dist", "ctr"]].sum().groupby(["geno", "bin"]).mean().unstack(0)
b[("ratio", "dist")] = b[("dist", "dCKO")] / b[("dist", "WT")]
b[("ratio", "ctr")] = b[("ctr", "dCKO")] / b[("ctr", "WT")]
b.index = [f"{5*i}-{5*i+5}" for i in b.index]; print(b.round(2).to_string())
# the windows used by the options are not 5-min-aligned, so give them explicitly too
for s0, L in [(8, 5), (4, 5)]:
    w = pm[(pm["min"] >= s0) & (pm["min"] < s0 + L)].groupby(["id", "geno"])[["dist", "ctr"]].sum().groupby("geno").mean()
    print(f"{s0}-{s0+L} min group mean: WT {w.loc['WT','dist']:.0f} cm / {w.loc['WT','ctr']:.1f} s   dCKO {w.loc['dCKO','dist']:.0f} cm / {w.loc['dCKO','ctr']:.1f} s"
          f"   ratio dist {w.loc['dCKO','dist']/w.loc['WT','dist']:.2f} ctr {w.loc['dCKO','ctr']/w.loc['WT','ctr']:.2f}")
g = tot.groupby("geno")[["dist", "ctr"]].mean()
print(f"whole-session ratio dist {g.loc['dCKO','dist']/g.loc['WT','dist']:.2f} ctr {g.loc['dCKO','ctr']/g.loc['WT','ctr']:.2f}")

print("\n== options")
for name, wt, ko, s0 in [("opt1", "T5A2", "T2A3", 8), ("opt2", "T2A4", "T2A3", 8), ("opt3", "T3A2", "T2A1", 4)]:
    print(f"-- {name}")
    for id_ in (wt, ko):
        r = tot.set_index("id").loc[id_]
        w = pm[(pm.id == id_) & (pm["min"] >= s0) & (pm["min"] < s0 + 5)][["dist", "ctr"]].sum()
        print(f"  {r.geno:5s} {id_}: 30 min J {r.J_dist:.2f} (rank {rank(id_,'J_dist')})  K {r.K_ctr:.0f} s (rank {rank(id_,'K_ctr')})"
              f" | window {w.dist:.0f} cm {w.ctr:.1f} s -> x6 = J {w.dist*6/1000:.2f}, K {w.ctr*6:.0f} s")
    ww = pm[(pm["min"] >= s0) & (pm["min"] < s0 + 5)].groupby("id")[["dist", "ctr"]].sum()
    print(f"  trace ratio dCKO/WT: dist {ww.loc[ko,'dist']/ww.loc[wt,'dist']:.2f}  ctr {ww.loc[ko,'ctr']/ww.loc[wt,'ctr']:.2f}")
tot.to_csv(os.path.join(DATA, "per_mouse_JK.csv"), index=False)
pm.to_csv(os.path.join(DATA, "per_mouse_per_min.csv"), index=False)
