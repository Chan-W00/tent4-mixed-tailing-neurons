#!/usr/bin/env bash
# CFC test freezing, 0.5 s bout (adopted 2026-11-09). Rebuilds into code/png|svg|pdf and code/stats.
# 1. parse_behaviour_pptx.R reads data/behaviour_controls_2026-11-08.pptx (md5-checked) -> data/behaviour_tidy.csv
# 2. behav_scatter_cfc05.R reads data/cfc_freezing.prism (the 1 s sheet, only to prove the same mice in the same
#    order) and draws the 0.5 s values. ALIGN_* = the original six-panel row geometry (left 8.90, x axis 8.66, top 1.50 mm).
set -e
cd "$(dirname "$0")"
R=Rscript
"$R" parse_behaviour_pptx.R
PRISM_DIR=../data OUT_DIR=. PANELS_ONLY=cfc ALIGN_LEFT=8.90 ALIGN_BOTTOM=8.66 ALIGN_TOP=1.50 "$R" behav_scatter_cfc05.R
