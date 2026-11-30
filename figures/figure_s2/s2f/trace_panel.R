# Open-field representative traces: one WT and one dCKO mouse, the same time window for both.
# Source: EthoVision export, archive copy raw/ethovision (original the EthoVision export directory) -> convert_xlsx.py -> export_traces.py.
# Genotype: every track's total distance matches open_field_distance.prism to 5 decimals, which
# puts dCKO in arenas 1 and 3 (left) and WT in arenas 2 and 4 (right) in all five trials.
# Style: Arial 7 pt, black text, 0.5 pt arena outline, genotype colour on the trace only.
# Usage: Rscript trace_panel.R <WT id e.g. T5A2> <dCKO id e.g. T2A3> <start min> <length min> [tag]
# SEPARATE=1 writes the WT and the dCKO trace as two files with no text at all, both at the same
# cm-per-mm scale (arenas differ by ~1 cm, so each file's size follows its own arena); PANEL_MM is the
# height of the taller arena box in mm.
# EQUAL=1 (with SEPARATE=1) draws both arenas as the same PANEL_MM square: each arena box is mapped
# onto the square, x and y separately (user, 2026-09-29). The boxes are the same physical open
# field; the mapping stretches a trace by at most ~6 % (arena 2 box 29.2 x 28.6 cm, arena 3
# 27.5 x 27.3 cm) and puts the centre zone exactly in the middle half of both squares.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
args <- commandArgs(TRUE)
WT_ID <- args[1]; KO_ID <- args[2]; T0 <- as.numeric(args[3]) * 60; LEN <- as.numeric(args[4]) * 60
TAG <- if (length(args) >= 5) args[5] else sprintf("%s_%s_%s-%smin", WT_ID, KO_ID, args[3], as.numeric(args[3]) + as.numeric(args[4]))
HERE <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
DATA <- file.path(HERE, "..", "data"); OUT <- HERE   # panel archive: reads ../data, writes to code/{png,svg,pdf}
FONT <- "Arial"; FONT_PT <- 7
W_MM <- as.numeric(Sys.getenv("W_MM", "40")); H_MM <- as.numeric(Sys.getenv("H_MM", "22"))
COL <- c(WT = Sys.getenv("WT_COL", "#757575"), dCKO = "#7B2CBF")
TRACE_PT <- as.numeric(Sys.getenv("TRACE_PT", "0.35")); LINE_PT <- 0.5
lw <- function(x) x / (.pt * 0.75)

tr  <- fread(file.path(DATA, "of_tracks_T2A4_T3A3.csv.gz"))   # panel archive: the two plotted mice only (full file: export_traces.py -> data/tracks_xy.csv.gz)
geo <- fread(file.path(DATA, "arena_geometry.csv"))
parse_id <- function(id) as.integer(regmatches(id, gregexpr("[0-9]+", id))[[1]])

SEPARATE <- nzchar(Sys.getenv("SEPARATE")); EQUAL <- nzchar(Sys.getenv("EQUAL")); PAD_MM <- 0.3   # room for the half of the outline outside the box
# The arena box is the centre zone doubled about its own centre (the zone is the central half of
# the floor on each side), NOT the extent of the tracked points. The tracked extent runs 1-2 cm
# further out on the outer walls of the 2 x 2 rig than on the inner ones - parallax of a mouse
# rearing against a wall seen by one overhead camera - so boxed by it the zone sat off-centre, and
# differently in each arena (user noticed, 2026-09-29). Doubled zone and tracked extent agree in
# size to 0.5 cm. The few points beyond the box (WT T5A2 1.7 % of the window's frames, dCKO T2A3
# 0.2 %, at most 0.7 cm) are the same parallax and are drawn on the wall (clamped); the count is logged.
zone_box <- function(g) {
  g <- copy(g); mx <- (g$cx0 + g$cx1) / 2; my <- (g$cy0 + g$cy1) / 2
  g[, `:=`(ex0 = x0, ex1 = x1, ey0 = y0, ey1 = y1)]   # tracked extent, all 5 trials (PIECEWISE)
  g[, `:=`(x0 = mx - (cx1 - cx0), x1 = mx + (cx1 - cx0), y0 = my - (cy1 - cy0), y1 = my + (cy1 - cy0))]
}
# PIECEWISE=1 (with EQUAL=1): parallax correction per wall (user, 2026-10-01: a 1-cm empty strip
# along the right of the arena-3 dCKO trace). The zone-doubled box is symmetric, the tracked extent
# is not: against an INNER wall of the rig a mouse is tracked ~1 cm short of where it is against an
# outer one (arena 3 right side: 5.9 cm from the zone to the farthest point in any trial, left side
# 7.3 cm). Each axis is mapped in three pieces - wall-band | zone | wall-band - so the zone keeps
# exactly the middle half of the square and every point stays inside or outside it as EthoVision
# scored it, and the farthest tracked point on each side lands on that wall. Only the two wall
# bands are scaled, each by its own factor (logged).
# PW_EXTENT picks whose farthest point defines the wall: "mouse" (default) = this mouse over its
# whole 30-min session; "trials" = any mouse in that arena over the five trials (first try: other
# mice in arena 4 reached 0.4-0.8 cm further, so the WT trace stopped short of every wall);
# "window" = the plotted minutes only (the trace then touches all four walls by construction).
PIECEWISE <- nzchar(Sys.getenv("PIECEWISE"))
PW_EXTENT <- Sys.getenv("PW_EXTENT", "mouse")
pw <- function(z, e0, c0, c1, e1) ifelse(z < c0, 0.25 * (z - e0) / (c0 - e0),
                                   ifelse(z <= c1, 0.25 + 0.5 * (z - c0) / (c1 - c0), 0.75 + 0.25 * (z - c1) / (e1 - c1)))
geo <- zone_box(geo)
one <- function(id, geno) {
  k <- parse_id(id); g <- geo[arena == k[2]]
  s <- tr[trial == k[1] & arena == k[2] & rec_time >= T0 & rec_time < T0 + LEN]
  # local frame: arena floor from (0,0); y is up in EthoVision, as in the heatmap
  w <- g$x1 - g$x0; h <- g$y1 - g$y0
  if (PIECEWISE && EQUAL) {
    if (PW_EXTENT != "trials") {
      src <- if (PW_EXTENT == "window") s else tr[trial == k[1] & arena == k[2]]
      g <- copy(g)[, `:=`(ex0 = min(src$x, na.rm = TRUE), ex1 = max(src$x, na.rm = TRUE),
                          ey0 = min(src$y, na.rm = TRUE), ey1 = max(src$y, na.rm = TRUE))]
    }
    s[, `:=`(u = pmin(pmax(pw(x, g$ex0, g$cx0, g$cx1, g$ex1), 0), 1), v = pmin(pmax(pw(y, g$ey0, g$cy0, g$cy1, g$ey1), 0), 1))]
    bands <- c(left = g$cx0 - g$ex0, right = g$ex1 - g$cx1, bottom = g$cy0 - g$ey0, top = g$ey1 - g$cy1)
    message(sprintf("  %s: piecewise - wall bands %s cm, each drawn as a quarter of the square (zone %.1f x %.1f cm = middle half)",
                    id, paste(sprintf("%s %.1f", names(bands), bands), collapse = ", "), g$cx1 - g$cx0, g$cy1 - g$cy0))
    g <- copy(g)[, `:=`(x0 = 0, y0 = 0, cx0 = 0.25, cx1 = 0.75, cy0 = 0.25, cy1 = 0.75)]
    w <- 1; h <- 1
  } else {
  s[, `:=`(u = x - g$x0, v = y - g$y0)]
  out <- s[!is.na(u), sum(u < 0 | u > w | v < 0 | v > h)]
  message(sprintf("  %s: %d of %d frames (%.1f %%) beyond the box, clamped onto the wall", id, out, nrow(s), 100 * out / nrow(s)))
  s[, `:=`(u = pmin(pmax(u, 0), w), v = pmin(pmax(v, 0), h))]
  if (EQUAL) {                        # onto a unit square, x and y separately
    s[, `:=`(u = u / w, v = v / h)]
    g <- copy(g)[, `:=`(cx0 = x0 + (cx0 - x0) / w, cx1 = x0 + (cx1 - x0) / w,
                        cy0 = y0 + (cy0 - y0) / h, cy1 = y0 + (cy1 - y0) / h)]
    message(sprintf("  %s: box %.1f x %.1f cm -> one square", id, w, h))
    w <- 1; h <- 1
  }
  }
  msg <- sprintf("%-5s %s  %.0f-%.0f min  distance %.0f cm  centre %.1f s  missing %d frames",
                 geno, id, T0 / 60, (T0 + LEN) / 60, sum(s$dist, na.rm = TRUE), sum(s$zc, na.rm = TRUE) / 30, sum(is.na(s$x)))
  message(msg)
  ggplot() +
    annotate("rect", xmin = g$cx0 - g$x0, xmax = g$cx1 - g$x0, ymin = g$cy0 - g$y0, ymax = g$cy1 - g$y0,
             fill = NA, colour = "black", linewidth = lw(0.35), linetype = "22") +
    geom_path(data = s, aes(u, v), colour = COL[[geno]], linewidth = lw(TRACE_PT), na.rm = TRUE) +
    annotate("rect", xmin = 0, xmax = w, ymin = 0, ymax = h, fill = NA, colour = "black", linewidth = lw(LINE_PT)) +
    coord_equal(xlim = c(0, w), ylim = c(0, h), expand = FALSE, clip = "off") +
    (if (SEPARATE) theme_void() + theme(plot.margin = margin(PAD_MM, PAD_MM, PAD_MM, PAD_MM, "mm"))
     else labs(title = geno) + theme_void(base_family = FONT) +
       theme(plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1.2, unit = "mm")),
             plot.margin = margin(0.5, 1, 0.5, 1, "mm")))
}
# the same route as the other panels of the row: png with ragg, svg with svglite, and the PDF
# converted from that svg (rsvg), so all three share one layout
save3 <- function(p, stem, w, h) {
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
  f <- function(ext) file.path(OUT, ext, paste0(stem, ".", ext))
  ggsave(f("png"), p, width = w, height = h, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(f("svg"), p, width = w, height = h, units = "mm", device = svglite::svglite,
         system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(f("svg"), f("pdf"))
}
if (SEPARATE) {
  PANEL_MM <- as.numeric(Sys.getenv("PANEL_MM", "16"))
  ids <- c(WT = WT_ID, dCKO = KO_ID)
  g2 <- geo[match(sapply(ids, function(i) parse_id(i)[2]), arena)]
  mm_per_cm <- PANEL_MM / max(g2$y1 - g2$y0)
  for (i in seq_along(ids)) {
    w <- (g2$x1[i] - g2$x0[i]) * mm_per_cm + 2 * PAD_MM; h <- (g2$y1[i] - g2$y0[i]) * mm_per_cm + 2 * PAD_MM
    if (EQUAL) w <- h <- PANEL_MM + 2 * PAD_MM
    stem <- sprintf("OF_trace_%s_%s_notext%s", names(ids)[i], TAG, if (EQUAL) "_equal" else "")
    save3(one(ids[[i]], names(ids)[i]), stem, w, h)
    message(sprintf("%s: %.2f x %.2f mm%s", stem, w, h, if (EQUAL) "" else sprintf(" (%.3f mm per cm)", mm_per_cm)))
  }
  quit(save = "no")
}
p <- one(WT_ID, "WT") + one(KO_ID, "dCKO")
for (ext in c("png", "svg", "pdf")) {
  f <- file.path(OUT, ext, sprintf("OF_trace_%s.%s", TAG, ext))
  if (ext == "png") ggsave(f, p, width = W_MM, height = H_MM, units = "mm", dpi = 600, bg = "white")
  else if (ext == "pdf") ggsave(f, p, width = W_MM, height = H_MM, units = "mm", device = cairo_pdf)
  else ggsave(f, p, width = W_MM, height = H_MM, units = "mm")
}
