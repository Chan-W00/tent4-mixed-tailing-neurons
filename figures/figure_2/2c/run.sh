#!/usr/bin/env bash
# verified 2026-10-23: vector/mEPSC_Amplitude_cumulative_inset_HPC_25x28.3mm.svg byte for byte (md5 ffe4e725029e...); panel/figure_2c.png pixel-identical (0 pixels differ) - not byte-equal only because the deck stores the PNG re-encoded (RGB, no dpi tag)  [outputs of the check moved from code/png|svg|pdf to ../_rebuild/]
# Rebuilds panels 2B and 2C (both are written on every run) into code/png|svg|pdf.
# Verified 2026-10-23: PNG pixel-identical to the deck images; SVG byte-identical to vector/.
set -e
cd "$(dirname "$0")"
python extract_cdf_from_pdf.py   # optional check: rewrites code/mepsc_cdf_extracted.csv, byte-identical to data/
PANEL_MM=17.0 Rscript mepsc_cumulative_inset.R 54 28.3
