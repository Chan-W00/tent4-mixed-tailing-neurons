"""Step 19. Representative pair matched on LAYER POSITION (user, 2026-09-28: "the CTIP2 band must sit
at almost exactly the same depth"). True scale only: every crop runs from the pia to 780 um below
it at 0.857 um/px (17_pick_crops_um.um_column); nothing is rescaled.
Per candidate crop (typical fields x 10 px lateral offsets, crop wholly in field), depth profiles of
nuclear-sized spot signal (layerlib.spot_density: DoG / local background, so vessels and shading
weigh little) are taken per channel, averaged over the width, in ~5 um rows and smoothed (sigma 15 um).
Landmarks (um below the pia), each a half-maximum above a baseline:
  SATB2_top   first depth below the 30 um pial surface zone where SATB2 signal reaches half its
              maximum (top of layer II)
  CTIP2_top / CTIP2_peak / CTIP2_bottom   the layer V CTIP2 band: its maximum in 350-720 um, and the
              half-maximum crossings above and below it (baseline = 20th percentile, 100-350 um)
  TBR1_top    upper half-maximum of TBR1 (going up from its maximum in 600-780 um)
Pair filter: every landmark within TOL um (default 10) between WT and dCKO. Ranking: the RMS
difference of the four z-scored log profiles of shading-corrected raw intensity (as 17), so that
brightness is matched too (dist); the spot-signal profile distance is reported as dist_spot.
RANK=ctip2 ranks instead by the CTIP2 channel alone (user, 2026-09-28: CTIP2 must look alike):
dist_ctip2 = mean of the CTIP2 spot-profile distance (cell density along depth) and the CTIP2
intensity-profile distance (brightness), both on the z-scored profiles.
RANK=display_tc ranks by what the viewer sees: each crop is display-normalised as in
18_panel_images_um.py (own 70th-99.7th percentile for TBR1 and CTIP2, clipped 0-1), and the RMS
difference of the TBR1 and CTIP2 depth profiles of those displayed values is used (user: "TBR1 still
does not look the same").
RANK=ctip2_spot ranks by the CTIP2 spot-profile distance alone - the distribution of CTIP2 cells
along depth, independent of brightness (used once the user allowed per-image display contrast). Output: tables/representative_landmarks.csv (ranked pairs),
tables/representative_landmark_crops.csv (landmarks of every crop), tables/representative_crops_um.json
(the FINAL pair, read by 18 and 12) and qc/representative_profiles.png (its overlaid depth profiles).
Defaults = the final settings: TOL 20 um, RANK=ctip2_spot. The final pair is USER_PICK (rank 3; the
user judged ranks 1-3 by eye and chose it because its CTIP2 profiles overlap most closely)."""
import os, json, numpy as np, pandas as pd
from scipy import ndimage as ndi
from layerlib import *
import importlib.util
spec = importlib.util.spec_from_file_location("p17", os.path.join(os.path.dirname(os.path.abspath(__file__)), "17_pick_crops_um.py"))
p17 = importlib.util.module_from_spec(spec); spec.loader.exec_module(p17)
T = os.path.join(ROOT, "tables")
R = json.load(open(os.path.join(ROOT, "qc", "columns_auto.json")))
S = json.load(open(os.path.join(ROOT, "qc", "edge_stability.json")))
TOL = float(os.environ.get("TOL", 20)); W = p17.W; NZ = p17.NZ; ROW = 6          # 6 px = 5.1 um
V = vignette()
zrow = (np.arange(NZ // ROW) + 0.5) * ROW * PX

def landmarks(pr):
    """pr: dict channel -> smoothed profile on zrow."""
    L = {}
    s = pr["SATB2"]; below = zrow >= 30
    i = np.where(below)[0][int(np.argmax(s[below] >= 0.5 * s[below & (zrow < 500)].max()))]; L["SATB2_top"] = zrow[i]
    c = pr["CTIP2"]; base = np.percentile(c[(zrow > 100) & (zrow < 350)], 20)
    win = (zrow >= 350) & (zrow <= 720); k = np.where(win)[0][np.argmax(c[win])]
    half = base + 0.5 * (c[k] - base)
    i = k
    while i > 0 and c[i] >= half: i -= 1
    j = k
    while j < len(c) - 1 and c[j] >= half: j += 1
    L["CTIP2_top"], L["CTIP2_peak"], L["CTIP2_bottom"] = zrow[i], zrow[k], zrow[j]
    t = pr["TBR1"]; deep = zrow >= 600; k6 = np.where(deep)[0][np.argmax(t[deep])]
    base = np.percentile(t[(zrow > L["SATB2_top"]) & (zrow < zrow[k6])], 20); half = base + 0.5 * (t[k6] - base)
    i = k6
    while i > 0 and t[i] >= half: i -= 1
    L["TBR1_top"] = zrow[i]
    return L

if __name__ == "__main__":
    ib = pd.read_csv(os.path.join(T, "image_bin_k3.csv")); ims = pd.read_csv(os.path.join(T, "image_summary_k3.csv"))
    feat = ib.pivot_table(index="image", columns="bin", values=["dens_TBR1", "dens_CTIP2", "dens_SATB2"])
    feat["thick"] = ims.set_index("image").thickness_um
    zz_ = (feat - feat.mean()) / feat.std(); typical = []
    for pre in ("WT_", "KO_"):
        zz = zz_[zz_.index.str.startswith(pre)]; d = np.sqrt(((zz - zz.mean()) ** 2).mean(axis=1))
        typical += list(d[d <= d.quantile(p17.TYP_Q)].index)
    rows, profs, iprofs, dprofs = [], [], [], []
    for n in names():
        r = R[n]
        if r["l0"] is None or n not in typical: continue
        pia_line = fit_edge_lines(S[n])[0]; im = load(n); imc = im / V[None]
        sd = spot_density(im, lo_res=1)
        ls = [row[0] for row in S[n]]
        for l0 in np.arange(min(ls) - 20, max(ls) + 21, p17.STEP):
            col = p17.um_column(sd, r["phi"], l0, W, pia_line)
            if not np.isfinite(col[0]).all(): continue
            prof = col.mean(axis=2)[:, : NZ // ROW * ROW].reshape(4, -1, ROW).mean(axis=2)
            prof = np.stack([ndi.gaussian_filter1d(p, 15 / (ROW * PX)) for p in prof])
            L = landmarks({CH[c]: prof[c] for c in range(4)})
            rows.append(dict(image=n, l0=float(l0), geno="WT" if n.startswith("WT") else "dCKO", **L))
            profs.append(np.log(prof + 1e-6))
            ic = p17.um_column(imc, r["phi"], l0, W, pia_line)
            disp = []
            for c in range(4):
                lo_, hi_ = np.percentile(ic[c], [(5, 70, 70, 5)[c], 99.7])
                dv = np.clip((ic[c] - lo_) / (hi_ - lo_), 0, 1)
                disp.append(dv.mean(axis=1)[: NZ // ROW * ROW].reshape(-1, ROW).mean(axis=1))
            dprofs.append(np.array(disp))
            iprofs.append(np.log(ic.mean(axis=2))[:, : NZ // ROW * ROW].reshape(4, -1, ROW).mean(axis=2))
    cd = pd.DataFrame(rows)
    z_ = lambda P: (P - P.mean(axis=0)) / (P.reshape(len(P), -1).std(axis=0).reshape(P.shape[1:]) + 1e-9)
    P = z_(np.array(profs)); Q = z_(np.array(iprofs))
    LM = ["SATB2_top", "CTIP2_top", "CTIP2_peak", "CTIP2_bottom", "TBR1_top"]
    w = np.where(cd.geno == "WT")[0]; k = np.where(cd.geno == "dCKO")[0]
    A = cd[LM].values
    dmax = np.abs(A[w][:, None, :] - A[k][None, :, :]).max(axis=2)          # worst landmark difference
    dspot = np.sqrt(((P[w][:, None] - P[k][None]) ** 2).mean(axis=(2, 3)))
    dist = np.sqrt(((Q[w][:, None] - Q[k][None]) ** 2).mean(axis=(2, 3)))
    c2 = CH.index("CTIP2"); c1 = CH.index("TBR1")
    D = np.array(dprofs)
    dtc = np.sqrt(((D[w][:, None][:, :, [c1, c2]] - D[k][None][:, :, [c1, c2]]) ** 2).mean(axis=(2, 3)))
    dcs = np.sqrt(((P[w][:, None, c2] - P[k][None, :, c2]) ** 2).mean(axis=2))
    dct = 0.5 * (np.sqrt(((P[w][:, None, c2] - P[k][None, :, c2]) ** 2).mean(axis=2))
                 + np.sqrt(((Q[w][:, None, c2] - Q[k][None, :, c2]) ** 2).mean(axis=2)))
    ok = dmax <= TOL
    print(f"{len(w)} WT x {len(k)} dCKO crops; pairs with every landmark within {TOL:g} um: {ok.sum()}")
    ii, jj = np.where(ok)
    out = pd.DataFrame(dict(WT=cd.image.values[w[ii]], WT_l0=cd.l0.values[w[ii]], dCKO=cd.image.values[k[jj]],
                            dCKO_l0=cd.l0.values[k[jj]], max_landmark_diff_um=dmax[ii, jj], dist=dist[ii, jj],
                            dist_spot=dspot[ii, jj], dist_ctip2=dct[ii, jj], dist_ctip2_spot=dcs[ii, jj], dist_display_tc=dtc[ii, jj]))
    for m in LM:
        out["WT_" + m] = cd[m].values[w[ii]]; out["dCKO_" + m] = cd[m].values[k[jj]]
    key = {"ctip2": "dist_ctip2", "ctip2_spot": "dist_ctip2_spot", "intensity": "dist",
           "display_tc": "dist_display_tc"}[os.environ.get("RANK", "display_tc")]
    out = out.sort_values(key).drop_duplicates(["WT", "dCKO"])
    out.to_csv(os.path.join(T, "representative_landmarks.csv"), index=False)
    show = ["WT", "WT_l0", "dCKO", "dCKO_l0", "max_landmark_diff_um", "dist_ctip2_spot", "dist_display_tc"]
    print(f"median displayed TBR1+CTIP2 distance over all crop pairs: {np.median(dtc):.4f}")
    print(f"median CTIP2 spot distance over all crop pairs: {np.median(dcs):.3f}")
    print(f"median intensity-profile distance over all crop pairs: {np.median(dist):.3f}")
    print(out[show].head(8).round(2).to_string(index=False))
    cd.to_csv(os.path.join(T, "representative_landmark_crops.csv"), index=False)
    if os.environ.get("EXPLORE") == "1": raise SystemExit
    USER_PICK = ("WT_M2_S2_R2", 30.0, "KO_M2_S1_R1", 100.0)     # user, 2026-09-28
    out = out.reset_index(drop=True)
    sel = out[(out.WT == USER_PICK[0]) & (out.WT_l0 == USER_PICK[1]) & (out.dCKO == USER_PICK[2]) & (out.dCKO_l0 == USER_PICK[3])]
    assert len(sel), "the chosen pair did not pass the landmark filter"
    b = sel.iloc[0]
    rec = dict(WT=b.WT, WT_l0=float(b.WT_l0), dCKO=b.dCKO, dCKO_l0=float(b.dCKO_l0), chosen_by="user among the top 3",
               rank=int(sel.index[0]) + 1, n_pairs_passing=int(len(out)), tol_um=TOL, rank_key=key,
               dist_ctip2_spot=float(b.dist_ctip2_spot), median_dist_ctip2_spot=float(np.median(dcs)),
               max_landmark_diff_um=float(b.max_landmark_diff_um),
               landmarks_um={m: [float(b["WT_" + m]), float(b["dCKO_" + m])] for m in LM},
               width_px=int(W), crop_um=float(p17.CROP_UM))
    json.dump(rec, open(os.path.join(T, "representative_crops_um.json"), "w"), indent=1)
    print("final:", json.dumps({k: rec[k] for k in ("WT", "WT_l0", "dCKO", "dCKO_l0", "rank", "max_landmark_diff_um")}))
    # evidence: the two crops' depth profiles overlaid
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 4, figsize=(12, 4.8), sharey=True)
    for n, l0, colr in ((b.WT, b.WT_l0, "black"), (b.dCKO, b.dCKO_l0, "#7B2CBF")):
        i = np.where((cd.image == n) & (cd.l0 == l0))[0][0]
        sd = spot_density(load(n), lo_res=1)
        col = p17.um_column(sd, R[n]["phi"], l0, W, fit_edge_lines(S[n])[0])
        prof = col.mean(axis=2)[:, : NZ // ROW * ROW].reshape(4, -1, ROW).mean(axis=2)
        prof = np.stack([ndi.gaussian_filter1d(p, 15 / (ROW * PX)) for p in prof])
        for c in range(4):
            ax[c].plot(prof[c] / prof[c].max(), zrow, color=colr, lw=1.3, label=f"{n} {l0:+g}")
            ax[c].set_title(f"{CH[c]} (cell signal, max = 1)", fontsize=9)
    ax[0].invert_yaxis(); ax[0].set_ylabel("Depth below pia (um)"); ax[0].legend(fontsize=7, loc="lower left")
    plt.tight_layout(); plt.savefig(os.path.join(ROOT, "qc", "representative_profiles.png"), dpi=110)
