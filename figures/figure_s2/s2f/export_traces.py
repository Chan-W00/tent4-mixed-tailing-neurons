"""Export the candidate trace windows and the arena / centre-zone geometry for trace_panel.R."""
import os
import pandas as pd, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DATA = os.path.join(HERE, "data")
d = pd.read_parquet(os.path.join(DATA, "tracks.parquet"))
d["zc"] = np.select([d.arena == k for k in range(1, 5)], [d.z1, d.z2, d.z3, d.z4])
# arena floor = extent of every tracked point in that arena over all 5 trials;
# centre zone = extent of the points EthoVision scored as inside it
geo = []
for a, g in d.groupby("arena"):
    c = g[g.zc == 1]
    geo.append(dict(arena=a, x0=g.x.min(), x1=g.x.max(), y0=g.y.min(), y1=g.y.max(),
                    cx0=c.x.min(), cx1=c.x.max(), cy0=c.y.min(), cy1=c.y.max()))
pd.DataFrame(geo).to_csv(os.path.join(DATA, "arena_geometry.csv"), index=False)
d[["trial", "arena", "rec_time", "x", "y", "dist", "zc"]].to_csv(os.path.join(DATA, "tracks_xy.csv.gz"), index=False)
