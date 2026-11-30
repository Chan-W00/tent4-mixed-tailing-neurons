#!/usr/bin/env bash
# verified 2026-10-23: reproduces panel/figure_s2h.png byte for byte (md5 f2cb36777f24...) and vector/Nest_Building_WT_dCKO_20x30mm.svg byte for byte (md5 5bd84fbbbc45...)  [outputs of the check moved from code/png|svg|pdf to ../_rebuild/]
# Rebuilds this panel into code/png|svg|pdf and writes code/behav_stats.csv (this panel's rows only).
# Nest panel as in the deck: rendered on its own (left margin 6.15 mm), NOT aligned to the other behaviour panels.
set -e
cd "$(dirname "$0")"
PANELS_ONLY=nest Rscript behav_scatter.R
