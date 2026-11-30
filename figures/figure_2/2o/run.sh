#!/usr/bin/env bash
# verified 2026-10-23: vector/Ymaze_Alternation_WT_dCKO_20x30mm.svg byte for byte (md5 e57935ebf833...); panel/figure_2o.png differs by <= 13/255 grey in ~4,000 antialiased pixels (deck PNG was rasterised by an earlier ragg run; no visible change, same SVG)  [outputs of the check moved from code/png|svg|pdf to ../_rebuild/]
# Rebuilds this panel into code/png|svg|pdf and writes code/behav_stats.csv (this panel's rows only).
# ALIGN_* = the row geometry the original six-panel run computed (left 8.90, x axis 8.66, top 1.50 mm).
set -e
cd "$(dirname "$0")"
PANELS_ONLY=ymaze ALIGN_LEFT=8.90 ALIGN_BOTTOM=8.66 ALIGN_TOP=1.50 Rscript behav_scatter.R
