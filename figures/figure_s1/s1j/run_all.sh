#!/usr/bin/env bash
# Rebuild everything from raw/nd2 into code/rebuilt (or $LAYER_OUT). ~40 min on 8 CPU cores
# (Cellpose runs on the CPU). Python 3.14 with nd2, numpy, scipy, pandas, statsmodels, matplotlib,
# scikit-image, cellpose 4.2.1.1 (cpsam weights in ~/.cellpose/models); R 4.5.2 with ggplot2,
# data.table, svglite.
set -e
cd "$(dirname "$0")"
RSCRIPT="${RSCRIPT:-Rscript}"
python 01_cache_mip.py
python 02_vignette.py
python 03_find_columns.py
python 04_edge_stability.py
python 05_segment.py
python 06_measure.py
python 07_area.py
python 08_quantify.py                      # main analysis: threshold mode + 3 SD, bins >= 50 % in field
KSD=2 python 08_quantify.py                # sensitivity
KSD=4 python 08_quantify.py
MINCOV=0.9 python 08_quantify.py
"$RSCRIPT" 11_panels.R
python 13_layers.py                        # layers I / II-IV / V / VI instead of bins
"$RSCRIPT" 14_layer_panels.R
python 15_depth_um.py                      # depth profiles in um (50 um slices below the pia)
"$RSCRIPT" 16_depth_panels.R
python 23_search_outside_band.py          # FINAL representative pair (vessel-free, band + outside-band cells)
python 18_panel_images_um.py               # the image panel (cortex_layer_images) + its axis geometry
python 12_representative_files.py          # TIFFs (with scale), ROI and source nd2 of the two crops
python 24_export_ome.py                    # OME-TIFFs of the two crops (raw 16-bit and display-applied RGB)
BINS78=1 python 15_depth_um.py              # ten 78 um bins over 0-780 um (alternative/)
BINS50=1 python 15_depth_um.py              # fifteen 50 um bins over 0-750 um (adopted)
"$RSCRIPT" 25_depth_anova.R                 # genotype x depth mixed ANOVA, 78 um bins
BINS50=1 "$RSCRIPT" 25_depth_anova.R        # the same, 50 um bins (shown in the panels)
BINS78=1 "$RSCRIPT" 16_depth_panels.R       # 78 um-bin profiles (alternative/)
BINS50=1 "$RSCRIPT" 16_depth_panels.R       # the adopted distribution plots
python qc_sheets.py
python qc_calls.py WT_M2_S2_R1 KO_M2_S1_R1
TAG=k3 python qc_prelim.py
