"""Build the retention tables the Figure 6 / S6 retention panels read, on the alignment criterion.

Replaces the retired +-N nt window rule. A mouse 3' UTR CNGG(N) stem-loop is counted as

    retained(k) = the locus is READABLE  AND  a human CNGG(N) stem-loop lies within k nt
                  of the position the 3' UTR alignment projects

    READABLE    = region_id >= CUT, where region_id is the ungapped identity of the mouse 35-nt
                  window against the human 35-nt window AT THE PROJECTED POSITION (in register by
                  construction), and CUT = 51.4 %, the 99th percentile of cross-gene window pairs.

Loci below the cut are NOT written: they are "we cannot tell", not "the element was lost", and the
denominator is the readable loci (user ruling 2026-11-05).

Inputs
  decompose_call.csv      one row per (gene, offset, group) of the panel loop set, with region_id,
                          status and `nearest` (distance of the closest human element from the
                          projection). Written by scripts/12_decompose_call.py on the lab server.
  mouse_loops_ABC.csv     gene, offset, A, B, C, mean_phastCons - the phastCons covariate.

Outputs, one per tolerance, in the layout loop_retention_glmm.R and the panel scripts expect
(definition, group, gene, offset, mean_phastCons, retained):

  loop_retention_abc_loops_w100_humAREAD.csv   k = 25, the adopted call  -> the retention curve
  loop_retention_abc_loops_w{0,5,10,25}_humAK.csv                        -> the tolerance bars
  loop_retention_abc_loops_w{51,70,80,90}_humAREAD.csv                   readability-cut sensitivity
                                                                         (k = 25, CUT = that number)

WIN is a filename token only - it is NOT a search window. The retired rule put +-N nt there; w100 is
kept for the adopted call so the panel recipes did not have to change, and w0/w5/w10/w25 carry the
positional tolerance. Nothing in this file measures a distance from the stop codon.

usage: python -X utf8 build_read_retention.py [outdir]
"""
import os
import sys

import pandas as pd

BASE = r"DATA_ROOT\external\figure6_workdir"
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(BASE, "align_readable", "stats")
CUT = 51.4
COLS = ["definition", "group", "gene", "offset", "mean_phastCons", "retained"]

R = pd.read_csv(os.path.join(BASE, "data", "motif_ortholog", "decompose_call.csv"))
M = pd.read_csv(os.path.join(BASE, "data_91", "mouse_loops_ABC.csv"))
M["key"] = M.gene.str.upper()

# the panel's loop set carries the group; mouse_loops_ABC carries the gene's printed name and phastCons
D = R.merge(M[["key", "offset", "gene", "mean_phastCons"]],
            left_on=["key", "mouse_offset"], right_on=["key", "offset"], how="left")
assert len(D) == len(R), "the phastCons join changed the row count"
D["definition"] = "B"


def write(path, cut, k):
    d = D[D.status.eq("ok") & (D.region_id >= cut)].copy()
    d["retained"] = d.nearest <= k
    d[COLS].to_csv(path, index=False)
    print("%-46s rows %5d  retained %4d  (cut %.4g %%, tolerance %d nt)"
          % (os.path.basename(path), len(d), int(d.retained.sum()), cut, k))


os.makedirs(OUT, exist_ok=True)
write(os.path.join(OUT, "loop_retention_abc_loops_w100_humAREAD.csv"), CUT, 25)
for k in (0, 5, 10, 25):
    write(os.path.join(OUT, "loop_retention_abc_loops_w%d_humAK.csv" % k), CUT, k)
for c in (51, 70, 80, 90):
    write(os.path.join(OUT, "loop_retention_abc_loops_w%d_humAREAD.csv" % c),
          CUT if c == 51 else float(c), 25)
