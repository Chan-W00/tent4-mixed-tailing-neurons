"""Step 8. Add Hoechst appearance to the representative-pair ranking (user: the Hoechst strips looked
different). Hoechst image quality differs by mouse (blur / haze), so for every candidate crop of step 6:
  sharp   = nuclear contrast: std of the band-pass (DoG 1.5 - 6 px) signal / mean signal, per 50 um depth bin
  profile = depth profile of the Hoechst signal after the panel's display normalisation (5-99.7 percentile)
Hoechst distance of a pair = mean |log sharp_WT - log sharp_dCKO| + mean |profile_WT - profile_dCKO|.
New score = max(marker score of step 6, Hoechst distance). Writes tables/rep_pairs_hoechst.csv."""
import os, numpy as np, pandas as pd
from scipy import ndimage as ndi
from gliolib import *
T = os.path.join(ROOT, "tables"); rc = pd.read_csv(os.path.join(T, "rep_crops.csv"))
W = int(round(150 / PX)); NZ = int(round(780 / PX)); B = int(round(50 / PX))
cache = {}
def crop_h(r):
    if r.image not in cache: cache[r.image] = load(r.image)[0]
    u = np.array([r.u_row, r.u_col]); v = np.array([-u[1], u[0]]); s = np.arange(W) - (W - 1) / 2
    D = (r.pia_b + r.pia_a * s)[None, :] + np.arange(NZ)[:, None]; P = D[..., None] * u + (r.l0 + s)[None, :, None] * v
    return ndi.map_coordinates(cache[r.image], [P[..., 0], P[..., 1]], order=1)
S, Pf = [], []
for i, r in rc.iterrows():
    h = crop_h(r); d = ndi.gaussian_filter(h, 1.5) - ndi.gaussian_filter(h, 6)
    nb = NZ // B; hb = h[: nb * B].reshape(nb, B, W); db = d[: nb * B].reshape(nb, B, W)
    S.append(np.log(db.std(axis=(1, 2)) / hb.mean(axis=(1, 2))))
    lo, hi = np.percentile(h, [5, 99.7]); Pf.append(np.clip((hb.mean(axis=(1, 2)) - lo) / (hi - lo), 0, 1))
S, Pf = np.array(S), np.array(Pf)
pr = pd.read_csv(os.path.join(T, "rep_pairs.csv"))
# re-rank over ALL crop pairs of the passing field pairs, not only the best crop pair of each
w = np.where(rc.geno == "WT")[0]; k = np.where(rc.geno == "dCKO")[0]
hd = np.abs(S[w][:, None] - S[k][None]).mean(-1) + np.abs(Pf[w][:, None] - Pf[k][None]).mean(-1)
np.save(os.path.join(T, "rep_hoechst_dist.npy"), hd)
pr["hoechst"] = [hd[np.where(w == a)[0][0], np.where(k == b)[0][0]] for a, b in zip(pr.WT_i, pr.dCKO_i)]
pr["score_all"] = np.maximum(pr.score, pr.hoechst)
pr.sort_values("score_all").to_csv(os.path.join(T, "rep_pairs_hoechst.csv"), index=False)
print(pr.sort_values("score_all").drop(columns=["WT_i", "dCKO_i"]).round(3).to_string(index=False))
print("sharpness by mouse (mean log, all crops):", pd.Series(S.mean(1), index=rc.image.str[:5]).groupby(level=0).mean().round(2).to_dict())
