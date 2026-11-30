# Step between volcano_40mm.R / ctx_hip_scatter_40mm.R and svg_recolour_to_png.R.
#
# RECONSTRUCTED by the archiver on 2026-10-23: on 2026-09-30 (cortex) and 2026-10-19 (hippocampus, scatter)
# this step was done ad hoc, not from a saved script. It swaps the two group colours in the finished SVG
# (Down / dCKO-down #7B2CBF -> #196FB3, Up / dCKO-up #8FC1D2 -> #B11225) and writes <stem>_house.svg with LF line
# endings. Verified 2026-10-23: from a fresh render of the archived scripts it reproduces all three archived
# *_house.svg files byte-for-byte, and svg_recolour_to_png.R then gives PNGs pixel-identical to the deck
# images of Figure 3A, 3B and 3C.
#
# Usage (run inside the output folder that holds svg/ and png/):
#   Rscript recolour_svg_house.R <stem> [<stem> ...]
#   e.g. TENT4_8-week_Cortex_volcano_35mm TENT4_8-week_Hippocampus_volcano_35mm
#        TENT4_8-week_Cortex_vs_Hippocampus_log2FC_scatter_35mm
for (s in commandArgs(trailingOnly = TRUE)) {
  x <- readLines(sprintf("svg/%s.svg", s))
  x <- gsub("#7B2CBF", "#196FB3", x, fixed = TRUE)
  x <- gsub("#8FC1D2", "#B11225", x, fixed = TRUE)
  con <- file(sprintf("svg/%s_house.svg", s), "wb")   # binary connection: LF line endings
  writeLines(x, con)
  close(con)
}
