#!/usr/bin/env bash
# CFC test freezing, 0.5 s bout (Figure 2 CFC panel). ALIGN_* = the original six-panel row geometry (left 8.90, x axis 8.66, top 1.50 mm), as the archive run.sh of the 1 s panel.
set -e
cd "$(dirname "$0")"
R=Rscript
"$R" parse_behaviour_pptx.R
PANELS_ONLY=cfc ALIGN_LEFT=8.90 ALIGN_BOTTOM=8.66 ALIGN_TOP=1.50 "$R" behav_scatter_cfc05.R
"$R" behav_controls.R
"$R" text_numbers.R
