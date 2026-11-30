"""Active-electrode QC table for Figures S2D / S5M (written 2026-10-21; saved as a script for the v17 archive).

Per-well number of active electrodes (AxIS 'Number of Active Electrodes', >= 5 spikes/min), averaged over the
four recordings of each day, for the analysed wells only (same wells as Figures 2F-2H / 5L-5N).
Output columns: time (dpt), well, group, value (electrodes, 0-16); mea_inh.R converts to % with AE_PCT=1.

usage: python build_ae_long.py SOURCE_CSV_DIR OUT_DIR
"""
import csv
import glob
import os
import re
import sys

import numpy as np

SETS = {
    # RG7834 vs DMSO: baseline DIV11 (drug after the DIV11 recording); B8 excluded (baseline AE 6/16)
    "mea_inh_ae_current_long.csv": ([(11, 0), (13, 2), (15, 4), (17, 6)],
                                    {"DMSO": [f"A{i}" for i in range(1, 9)], "RG7834": [f"B{i}" for i in range(1, 8)]}),
    # shRNA: baseline DIV9 (AAV after the DIV9 recording); E8, F8 excluded (baseline AE 2/16, 3/16)
    "mea_z14_kd_ae_current_long.csv": ([(9, 0), (11, 2), (13, 4), (15, 6), (17, 8)],
                                       {"shRNA-ctrl": [f"E{i}" for i in range(1, 8)],
                                        "shZcchc14": [f"F{i}" for i in range(1, 8)]}),
}


def active_electrodes(path):
    rows = list(csv.reader(open(path, encoding="utf-8-sig", errors="replace")))
    k = next(i for i, r in enumerate(rows) if r and r[0] == "Well Averages")
    wells = [w for w in rows[k][1:] if w]
    row = next(r for r in rows[k + 1:] if r and r[0] == "Number of Active Electrodes")
    return dict(zip(wells, (float(x) for x in row[1:1 + len(wells)])))


def main(src, out):
    for name, (days, keep) in SETS.items():
        rows = []
        for div, dpt in days:
            recs = [active_electrodes(f) for f in sorted(glob.glob(os.path.join(src, f"mPN_DIV{div}(*")))]
            assert len(recs) == 4, (div, len(recs))
            for g, ws in keep.items():
                for w in ws:
                    rows.append((dpt, w, g, float(np.mean([r[w] for r in recs]))))
        with open(os.path.join(out, name), "w", newline="") as fh:
            wr = csv.writer(fh)
            wr.writerow(["time", "well", "group", "value"])
            wr.writerows(rows)
        print(name, len(rows), "rows")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
