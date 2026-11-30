# Render a recoloured SVG to PNG at exactly the pixel size of the ORIGINAL panel.
#
# Why not just re-run the plotting script with the new colours: re-plotting under the current
# ggplot2 moves the panel by 0.17 mm across and 0.34 mm down against the panels already placed in
# the figure (measured 2026-09-30), and the request was to change the colour only.  So the finished
# SVG is edited instead - `sub` on the two fill colours - and the PNG and PDF are regenerated from
# it.  Geometry is then identical by construction.
#
# Usage: Rscript svg_recolour_to_png.R <stem> [<stem> ...]
#   reads svg/<stem>_house.svg and png/<stem>.png, writes png/<stem>_house.png
suppressPackageStartupMessages(library(png))
for (s in commandArgs(trailingOnly = TRUE)) {
  src <- sprintf("svg/%s_house.svg", s)
  ref <- sprintf("png/%s.png", s)
  stopifnot(file.exists(src), file.exists(ref))
  d <- dim(readPNG(ref))                       # rows x cols x channels
  rsvg::rsvg_png(src, sprintf("png/%s_house.png", s), width = d[2], height = d[1])
  cat(sprintf("%s -> %d x %d px (same as the original)\n", s, d[2], d[1]))
}
