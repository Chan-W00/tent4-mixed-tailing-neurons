#!/usr/bin/env bash
# Rebuild every panel in this archive from raw/ into code/rebuilt/.
# The archived scripts read only this archive (raw/ and stats/) and never the original working
# folders, and they write to REBUILD so a re-run can never overwrite the archived panels.
#   bash run_all.sh
set -e
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
R=Rscript
export REBUILD="$HERE/rebuilt"
mkdir -p "$REBUILD"

echo "== volcano (37 x 35 mm, hand-placed labels)"
STYLE=fade LABELS=list GENES="Timp2,Thra,Ncdn,Psd,Kctd13,Kifc2,Ddn" PAL=house \
  "$R" "$HERE/volcano_inh_35mm.R" "$REBUILD" "" 35

echo "== GSEA: ranked list and fgsea (slow, ~2 min)"
"$R" "$HERE/gsea/gsea_inh.R" > "$REBUILD/gsea_inh.log" 2>&1
# gsea_inh.R writes RG7834.rnk / GSEA_RG7834_M5.csv into REBUILD; the drawing scripts read STATS,
# so copy them across only if you want to redraw from the fresh run rather than the archived one.

echo "== GSEA panels"
W=35 H=35 LEG=top LEG_ALIGN=plot KEY=mixed_stats TITLE="" BAR_MM=0.9 BAR_GAP_MM=0.35 \
  LEG_H=1.6 MARG_X=1.5 MARG_B=0.4 LEG_GAP=2.0 "$R" "$HERE/gsea/gsea_inh_enrichment.R"
"$R" "$HERE/gsea/gsea_inh_single.R"

echo "== disease enrichment (55 x 55 mm, 5 terms per library)"
TOP_N=5 LABEL_MM=24 X_SCALE=free LEG_GAP=3 "$R" "$HERE/disease_enrichment_tall.R" 55 55

echo "== brain anchor heatmaps (95 x 30 mm)"
# HIP and CTX share ONE symmetric colour range (user, 2026-10-01) - TISSUE=both takes it from the
# target genes of both tissues; LIM=targets (default) keeps the Tent4a/b knock-out validation
# cells off the scale-setting range and clamps them to the bar ends
TISSUE=both LABELS=short PAL=house "$R" "$HERE/brain_anchor_heatmap.R" 95 30

echo
echo "rebuilt panels:"
ls "$REBUILD/png"
