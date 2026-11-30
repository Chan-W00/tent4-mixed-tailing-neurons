#!/usr/bin/env bash
# verified 2026-10-23: vector/OF_trace_{WT,dCKO}_T2A4-T3A3_17-20min_parallax_notext_equal.svg byte for byte (md5 c16c2b38966c / 6acc3ef14766...); panel/figure_s2f_01.png + figure_s2f_02.png pixel-identical (0 pixels differ) - not byte-equal only because the deck stores the PNG re-encoded (RGB, no dpi tag)  [outputs of the check moved from code/png|svg|pdf to ../_rebuild/]
# S2F traces. Quick rebuild from data/ (1 s): the last line only.
# Full pipeline from the EthoVision export (the EthoVision export directory, ~3 min) writes code/data/ (tracks, per-mouse totals, window search).
set -e
cd "$(dirname "$0")"
# python convert_xlsx.py && python export_traces.py && python pick_representative.py && python check_representative.py && python pick_similar_path.py
SEPARATE=1 EQUAL=1 PIECEWISE=1 PW_EXTENT=mouse Rscript trace_panel.R T2A4 T3A3 17 3 T2A4-T3A3_17-20min_parallax
