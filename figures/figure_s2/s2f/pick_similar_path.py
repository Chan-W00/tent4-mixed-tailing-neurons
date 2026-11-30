"""Third pick (2026-10-01): pair A matched centre TIME, but the dCKO trace still looked
wall-bound, because the eye reads the share of the INK inside the centre square, and the dCKO
mouse walks more. Criteria, to be stated in the legend:
- both mice typical of their group over 30 min (rank 3-8 of 10 on distance J and centre time K),
- the same window for both, 2, 3 or 5 min,
- distance ratio dCKO/WT in the window 1.25-1.50 (panel J: 1.37),
- centre time within 20 % and share of the path inside the centre within 20 % of each other
  (both centre measures are ns between groups after correction),
ranked by how alike the two centre measures are. Writes data/similar_path_candidates.csv."""
import os
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data")
d = pd.read_parquet(os.path.join(DATA, "tracks.parquet"))
d["zc"] = np.select([d.arena == k for k in range(1, 5)], [d.z1, d.z2, d.z3, d.z4]).astype(float)
d["id"] = "T" + d.trial.astype(str) + "A" + d.arena.astype(str)
d["min"] = (d.rec_time // 60).astype(int).clip(upper=29)
d["dist"] = d.dist.fillna(0); d["zc"] = d.zc.fillna(0)
d["cdist"] = d.dist * (d.zc > 0)
pm = d.groupby(["id", "min"]).agg(dist=("dist", "sum"), cdist=("cdist", "sum"), ctr=("zc", "sum")).reset_index()
pm["ctr"] /= 30
tot = pd.read_csv(os.path.join(DATA, "per_mouse_JK.csv"))
for c in ["J_dist", "K_ctr"]:
    tot["r_" + c] = tot.groupby("geno")[c].rank()
ok = tot[tot.r_J_dist.between(3, 8) & tot.r_K_ctr.between(3, 8)]
wt_ids, ko_ids = ok[ok.geno == "WT"].id.tolist(), ok[ok.geno == "dCKO"].id.tolist()
rows = []
for L in (2, 3, 5):
    for s0 in range(0, 30 - L + 1):
        w = pm[(pm["min"] >= s0) & (pm["min"] < s0 + L)].groupby("id")[["dist", "cdist", "ctr"]].sum()
        w["cshare"] = w.cdist / w.dist
        for a in wt_ids:
            for b in ko_ids:
                dr = w.loc[b, "dist"] / w.loc[a, "dist"]
                if not 1.25 <= dr <= 1.50: continue
                rt = w.loc[b, "ctr"] / max(w.loc[a, "ctr"], 1e-9)
                rs = w.loc[b, "cshare"] / max(w.loc[a, "cshare"], 1e-9)
                if not (0.8 <= rt <= 1.25 and 0.8 <= rs <= 1.25): continue
                if min(w.loc[a, "cshare"], w.loc[b, "cshare"]) < 0.08: continue   # both really use the centre
                rows.append(dict(L=L, start=s0, wt=a, ko=b, dist_ratio=dr, wt_ctr_s=w.loc[a, "ctr"],
                                 ko_ctr_s=w.loc[b, "ctr"], wt_cshare=w.loc[a, "cshare"], ko_cshare=w.loc[b, "cshare"],
                                 gap=abs(np.log(rt)) + abs(np.log(rs))))
r = pd.DataFrame(rows).sort_values("gap").reset_index(drop=True)
r.to_csv(os.path.join(DATA, "similar_path_candidates.csv"), index=False)
print(len(r), "candidates"); print(r.head(15).round(3).to_string())
