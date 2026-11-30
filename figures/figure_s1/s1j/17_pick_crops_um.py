"""Step 17. Representative WT / dCKO crops at TRUE SCALE (adopted 2026-09-28, user): every crop runs
from the pia to CROP_UM (780 um) below it, at native 0.857 um/px in both directions - no
stretching. Row z of a crop is z um below the fitted pia line at that lateral pixel, so the top edge
follows the pia exactly and every crop has the same depth range.
Candidates, typicality filter (lower 75 % of count-based distance to the genotype mean), appearance
feature (per-channel log depth-intensity profile, 4 channels x 200 depth blocks, z-scored) and
pair ranking as in 09_pick_crops.py. A candidate must lie wholly inside the field.
The best pair is taken unless listed in REJECT (checked by eye), or unless USER_PICK names a pair
the user chose; its distance and percentile are then recorded next to the rank-1 pair.
Output: tables/representative_crops_um_profile.json + csv. SUPERSEDED as the final choice by
19_match_landmarks.py (the user asked for matching layer positions and CTIP2 distribution); kept as a record."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
from layerlib import *
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
S = json.load(open(os.path.join(ROOT, "qc", "edge_stability.json")))
V = vignette()
CROP_UM = float(os.environ.get("CROP_UM", 780)); WIDTH_UM = float(os.environ.get("WIDTH_UM", 150))
TYP_Q = float(os.environ.get("TYP_Q", 0.75)); STEP = 10; NB = 200
W = int(round(WIDTH_UM / PX)); NZ = int(round(CROP_UM / PX))

def um_column(im, phi, l0, width, pia_line, nz=NZ):
    """(C, nz, width): row k = k px (0.857 um) below the pia line; NaN outside the field."""
    sp, ip = pia_line; u, v = axes(phi)
    lat = np.arange(width) - (width - 1) / 2 + l0
    D = (sp * lat + ip)[None, :] + np.arange(nz)[:, None]
    X = 511.5 + D * u[0] + lat[None, :] * v[0]; Y = 511.5 + D * u[1] + lat[None, :] * v[1]
    inside = (X >= 0) & (X <= 1023) & (Y >= 0) & (Y <= 1023)
    out = np.stack([ndi.map_coordinates(c, [Y, X], order=1, cval=np.nan) for c in im])
    out[:, ~inside] = np.nan
    return out

if __name__ == "__main__":
    ib = pd.read_csv(os.path.join(T, "image_bin_k3.csv")); ims = pd.read_csv(os.path.join(T, "image_summary_k3.csv"))
    feat = ib.pivot_table(index="image", columns="bin", values=["dens_TBR1", "dens_CTIP2", "dens_SATB2"])
    feat["thick"] = ims.set_index("image").thickness_um
    z = (feat - feat.mean()) / feat.std()
    typical = []
    for pre in ("WT_", "KO_"):
        zz = z[z.index.str.startswith(pre)]; d = np.sqrt(((zz - zz.mean()) ** 2).mean(axis=1))
        typical += list(d[d <= d.quantile(TYP_Q)].index)
    cands, profs = [], []
    for n in names():
        r = R[n]
        if r["l0"] is None or n not in typical: continue
        pia_line = fit_edge_lines(S[n])[0]; im = load(n) / V[None]
        ls = [row[0] for row in S[n]]
        for l0 in np.arange(min(ls) - 20, max(ls) + 21, STEP):
            col = um_column(im, r["phi"], l0, W, pia_line)
            if not np.isfinite(col[0]).all(): continue
            prof = np.log(col.mean(axis=2))[:, : NZ // NB * NB].reshape(4, NB, -1).mean(axis=2)
            cands.append(dict(image=n, l0=l0, geno="WT" if n.startswith("WT") else "dCKO"))
            profs.append(prof)
    P = np.array(profs); P -= P.mean(axis=0); P /= P.reshape(len(P), -1).std(axis=0).reshape(4, NB) + 1e-9
    cd = pd.DataFrame(cands)
    print(cd.groupby("geno").image.nunique().to_dict(), "fields;", cd.groupby("geno").size().to_dict(), "crops")
    w = np.where(cd.geno == "WT")[0]; k = np.where(cd.geno == "dCKO")[0]
    Dm = np.sqrt(((P[w][:, None] - P[k][None]) ** 2).mean(axis=(2, 3)))
    order = np.dstack(np.unravel_index(np.argsort(Dm, axis=None), Dm.shape))[0]
    rows = []
    for i, j in order[:400]:
        rows.append(dict(WT=cd.image[w[i]], WT_l0=cd.l0[w[i]], dCKO=cd.image[k[j]], dCKO_l0=cd.l0[k[j]], dist=Dm[i, j],
                         **{f"dist_{CH[c]}": np.sqrt(((P[w[i]][c] - P[k[j]][c]) ** 2).mean()) for c in range(4)}))
    pr = pd.DataFrame(rows).drop_duplicates(["WT", "dCKO"])
    print(pr.head(6).round(3).to_string(index=False))
    print("median pair distance over all crop pairs:", round(float(np.median(Dm)), 3))
    REJECT = {}
    pr["rejected"] = [REJECT.get((a, float(b), c, float(d)), "") for a, b, c, d in zip(pr.WT, pr.WT_l0, pr.dCKO, pr.dCKO_l0)]
    pr.to_csv(os.path.join(T, "representative_crops_um_profile.csv"), index=False)
    b = pr[pr.rejected == ""].iloc[0]
    rank1 = dict(WT=b.WT, WT_l0=float(b.WT_l0), dCKO=b.dCKO, dCKO_l0=float(b.dCKO_l0), dist=float(b.dist))
    # The user's choice (2026-09-28): the pair they had already approved by eye in the first panel,
    # now cut at true scale. It was the rank-1 pair of the first (normalised-depth) selection.
    USER_PICK = ("WT_M2_S3_R1", 130.0, "KO_M1_S2_R1", 80.0)
    ui = [a for a, ii in enumerate(w) if cd.image[ii] == USER_PICK[0] and cd.l0[ii] == USER_PICK[1]]
    uj = [a for a, ii in enumerate(k) if cd.image[ii] == USER_PICK[2] and cd.l0[ii] == USER_PICK[3]]
    assert ui and uj, "the user's pair is not among the eligible true-scale crops"
    du = float(Dm[ui[0], uj[0]]); pct = float(np.mean(Dm > du) * 100)
    print(f"chosen (user): {USER_PICK} dist {du:.3f}, closer than {pct:.1f} % of {Dm.size} crop pairs; rank 1 {rank1}")
    json.dump(dict(WT=USER_PICK[0], WT_l0=USER_PICK[1], dCKO=USER_PICK[2], dCKO_l0=USER_PICK[3], dist=du,
                   closer_than_pct_of_pairs=pct, n_pairs=int(Dm.size), median_dist=float(np.median(Dm)),
                   chosen_by="user", rank1_by_rule=rank1, width_px=W, crop_um=CROP_UM,
                   rejected={f"{k[0]} {k[1]:+g} / {k[2]} {k[3]:+g}": v for k, v in REJECT.items()}),
              open(os.path.join(T, "representative_crops_um_profile.json"), "w"), indent=1)
