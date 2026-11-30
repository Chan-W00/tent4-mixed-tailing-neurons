"""Build raster_pair.py input (.json) for one well straight from an AxIS .spk file - used for the 4-SD raster
(user, 2026-10-15: "6 SD 유지하고 raster만 4로"). Same geometry as the JSON recovered from the Axion SVG
(source/raster_DMSO_vs_RG7834_from_54x28.3): 16 rows, electrode row 4 on top (11..41 per Axion order), a black
tick per spike and a blue tick over every spike inside a single-electrode burst; the trace on top is the
well-wide spike count per BIN seconds on a scale shared by the wells passed together (Axion's own trace
scaling could not be reproduced, so the 6-SD pair is redrawn the same way for comparison).
Bursts = AxIS ISI-threshold rule: max inter-spike interval 100 ms, >= 5 spikes.

usage: python spk_to_raster_json.py OUTDIR T_END BIN file.spk WELL LABEL [file.spk WELL LABEL ...]
"""
import json
import os
import sys

import numpy as np

from spk_reader import read_spikes

ROW0, PITCH, TICK = 11.2444, 1.0276, 0.7707          # px geometry of the Axion export
TR_BASE, TR_RANGE = 10.9875, 10.2788
ORDER = [f"{c}{r}" for r in (4, 3, 2, 1) for c in (1, 2, 3, 4)]   # top row first (matches the Axion raster)
MAX_ISI, MIN_SPIKES = 0.100, 5


def burst_mask(t):
    t = np.sort(t)
    m = np.zeros(len(t), bool)
    if len(t) < MIN_SPIKES:
        return t, m
    brk = np.flatnonzero(np.diff(t) > MAX_ISI)
    starts = np.r_[0, brk + 1]
    ends = np.r_[brk + 1, len(t)]
    for a, b in zip(starts, ends):
        if b - a >= MIN_SPIKES:
            m[a:b] = True
    return t, m


def well_data(path, well, t_end):
    s = read_spikes(path)["spikes"]
    s = s[(s.well == well) & (s.time_s < t_end)]
    per = {}
    for e in ORDER:
        per[e] = burst_mask(s.loc[s.electrode == f"{well}_{e}", "time_s"].values)
    return per


def main(argv):
    out, t_end, bw = argv[0], float(argv[1]), float(argv[2])
    trip = [argv[i:i + 3] for i in range(3, len(argv), 3)]
    os.makedirs(out, exist_ok=True)
    wells = [(lab, well_data(p, w, t_end)) for p, w, lab in trip]
    edges = np.arange(0, t_end + bw / 2, bw)
    counts = {lab: np.histogram(np.concatenate([t for t, _ in per.values()]), edges)[0] for lab, per in wells}
    ymax = max(c.max() for c in counts.values())
    for lab, per in wells:
        ticks, cols = [], []
        n_sp = n_b = 0
        for k, e in enumerate(ORDER):
            t, m = per[e]
            y1 = ROW0 + k * PITCH
            ticks += [[(float(x), y1), (float(x), y1 + TICK)] for x in t]
            cols += ["black"] * len(t)
            n_sp += len(t)
        for k, e in enumerate(ORDER):                      # blue over black, drawn afterwards
            t, m = per[e]
            y1 = ROW0 + k * PITCH
            ticks += [[(float(x), y1), (float(x), y1 + TICK)] for x in t[m]]
            cols += ["blue"] * int(m.sum())
            n_b += int(m.sum())
        c = counts[lab]
        ys = TR_BASE - TR_RANGE * c / ymax
        trace = []
        for i, y in enumerate(ys):
            trace += [(float(edges[i]), float(y)), (float(edges[i + 1]), float(y))]
        rows = [(ROW0 + k * PITCH, ROW0 + k * PITCH + TICK) for k in range(len(ORDER))]   # keeps silent electrodes
        json.dump({"ticks": ticks, "colours": cols, "traces": [trace], "rows": rows},
                  open(os.path.join(out, f"{lab}.json"), "w"))
        print(f"{lab}: spikes {n_sp:,}, in bursts {n_b:,} ({100 * n_b / max(n_sp, 1):.1f} %), trace max "
              f"{c.max()} per {bw * 1000:g} ms (shared scale {ymax})")


if __name__ == "__main__":
    main(sys.argv[1:])
