# Figure S6: Chan-Woo-rule stem-loops along the 3'UTRs the MPRA library tiles, drawn in the look of the user's reference
# map (2026-10-21). Content = fig6_position_map.R (same data: the 18 tiled MixT-down genes, the Chan-Woo rule, the three viral
# controls, the three close-pair zooms) WITHOUT the reporter-fragment outlines (user: not needed here; the tile file is
# not read); only the look follows the reference:
#   legend on top without a box, exactly square keys (3'UTR grey, predicted CNGG(N) stem-loop purple, KEY_MM mm);
#   loop-count groups as numbers beside thick black bars; no 'Loops' header and no nt column; each zoom framed
#   in its own colour with a caret of the same colour above the zoomed pair and an end-tick axis under it; 'Ctrl' written
#   vertically, control names italic; zoom frames and carets black, carets small enough to stay in the gap between bars; x title 'Relative position'. Every text 7 pt, Arial.
# Usage: Rscript fig6s_position_map_ref.R -> png|svg|pdf/Fig6S_motif_positions_ref_<W>x<H>mm   (FIG_W / FIG_H in mm)
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))); setwd(HERE)
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
W <- as.numeric(Sys.getenv("FIG_W", 52)); HH <- as.numeric(Sys.getenv("FIG_H", 90))
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5; GROUP_PT <- 1.4
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
GREY <- "#E0E0E0"; PURPLE <- "#7B2CBF"; MARK_PT <- 1.4; BAR_H <- 0.3
ZCOL <- rep("black", 4)   # zoom frames and carets all black (user 2026-10-21; the reference used one colour per zoom)

L <- fread("../data/position_map/map_loops.csv")[kept_B == TRUE]
V <- fread("../data/position_map/map_viral.csv")
GENES <- fread("../data/position_map/map_loops.csv")[, .(utr_len = utr_len[1]), by = gene]
n <- L[, .N, by = gene]; GENES <- merge(GENES, n, by = "gene", all.x = TRUE)[is.na(N), N := 0L]
rows <- GENES[order(N, gene)][, y := rev(seq_len(.N))][, group := as.character(N)]
ctrl <- data.table(gene = c("RNA2.7", "K5", "eK5"))[, y := rev(seq_len(.N))][, group := "Ctrl"]
L <- merge(L, rows[, .(gene, y)], by = "gene")[, rel := offset / utr_len]
VB <- merge(V[kept_B == TRUE, .(gene = group, rel = start / frag_len)], ctrl[, .(gene, y)], by = "gene")

# zooms (same pairs as fig6_position_map.R), ordered top to bottom as the rows, coloured as the reference
ZOOM <- data.table(gene = c("Scd1", "Acap3", "Shank3"), lo = c(0.425, 0.348, 0.783), hi = c(0.450, 0.382, 0.811))
ZOOM <- merge(ZOOM, rows[, .(gene, y)], by = "gene")[order(-y)][, col := ZCOL[seq_len(.N)]]

base <- theme_void(base_size = FONT_PT, base_family = FONT) + theme(plot.margin = margin(0, 1, 0, 0, "mm"))
GX <- -0.50                                                    # x of the group bars (data units, bar = 0..1)
bars <- function(r, mm) list(
  geom_rect(data = r, aes(xmin = 0, xmax = 1, ymin = y - BAR_H, ymax = y + BAR_H), fill = GREY, colour = NA, inherit.aes = FALSE),
  geom_segment(data = mm, aes(x = rel, xend = rel, y = y - BAR_H, yend = y + BAR_H),
               colour = PURPLE, linewidth = lw(MARK_PT), lineend = "butt", inherit.aes = FALSE),
  geom_text(data = r, aes(x = -0.04, y = y, label = gene), hjust = 1, fontface = "italic", family = FONT,
            size = pt(FONT_PT), inherit.aes = FALSE))
groups <- function(r, vertical = FALSE) {
  g <- r[, .(top = max(y) + BAR_H, bot = min(y) - BAR_H, mid = mean(y)), by = group]
  list(geom_segment(data = g, aes(x = GX, xend = GX, y = bot, yend = top), linewidth = lw(GROUP_PT), lineend = "butt",
                    inherit.aes = FALSE),
       geom_text(data = g, aes(x = GX - 0.05, y = mid, label = group), hjust = if (vertical) 0.5 else 1,
                 vjust = if (vertical) 0 else 0.5, angle = if (vertical) 90 else 0, family = FONT, size = pt(FONT_PT),
                 inherit.aes = FALSE))
}

# ZOOM_MARK (user 2026-10-21: "the triangles are too small"): "caret" (default, unchanged) or "box" = the zoomed stretch
# outlined on its bar with a thin black frame, the overview-to-inset convention: it matches the zoom frames below and its
# size follows the zoomed range, not the 0.2-unit gap between bars. BOX_PAD = frame margin outside the bar (y units;
# bars are 0.6 tall on a 1-unit pitch, so keep it < 0.2), BOX_XPAD = margin left and right of the range (relative position).
ZM <- Sys.getenv("ZOOM_MARK", "caret")
p_main <- ggplot() + bars(rows, L) + groups(rows) +
  (if (ZM == "box") annotate("rect", xmin = ZOOM$lo - as.numeric(Sys.getenv("BOX_XPAD", 0)), xmax = ZOOM$hi + as.numeric(Sys.getenv("BOX_XPAD", 0)), ymin = ZOOM$y - BAR_H - as.numeric(Sys.getenv("BOX_PAD", 0.08)),
                             ymax = ZOOM$y + BAR_H + as.numeric(Sys.getenv("BOX_PAD", 0.08)), fill = NA, colour = "black",
                             linewidth = lw(as.numeric(Sys.getenv("BOX_PT", 0.5)))) else NULL) +
  geom_point(data = if (ZM == "box") ZOOM[0] else ZOOM, aes(x = (lo + hi) / 2, y = y + BAR_H + as.numeric(Sys.getenv("CARET_DY", 0.2)), fill = col), shape = 25, size = as.numeric(Sys.getenv("CARET_SIZE", 0.55)), stroke = 0,   # small: stays in the gap above its bar
             inherit.aes = FALSE) + scale_fill_identity() +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.5, max(rows$y) + 0.75), expand = FALSE, clip = "off") + base

zoom_panel <- function(z) {
  mm <- L[gene == z$gene & rel >= z$lo & rel <= z$hi]
  ggplot() +
    annotate("rect", xmin = z$lo, xmax = z$hi, ymin = -BAR_H, ymax = BAR_H, fill = GREY) +
    geom_segment(data = mm, aes(x = rel, xend = rel, y = -BAR_H, yend = BAR_H), colour = PURPLE,
                 linewidth = lw(MARK_PT), lineend = "butt") +
    scale_x_continuous(breaks = c(z$lo, z$hi), labels = sprintf("%.3f", c(z$lo, z$hi))) +
    coord_cartesian(xlim = c(z$lo, z$hi), ylim = c(-0.5, 0.5), expand = FALSE, clip = "off") +
    labs(title = z$gene) +
    theme_void(base_size = FONT_PT, base_family = FONT) +
    theme(panel.border = element_rect(colour = z$col, fill = NA, linewidth = lw(0.75)),
          plot.title = element_text(face = "italic", size = FONT_PT, hjust = 0.5, margin = margin(0, 0, 0.4, 0, "mm")),
          axis.ticks.x = element_line(linewidth = lw(LINE_PT)), axis.ticks.length.x = unit(0.7, "mm"),
          axis.text.x = element_text(size = FONT_PT, margin = margin(t = 0.3, unit = "mm"), hjust = c(0, 1)),
          plot.margin = margin(0.3, 0.8, 0.3, 0.8, "mm"))
}
p_zoom <- wrap_plots(lapply(seq_len(nrow(ZOOM)), function(i) zoom_panel(ZOOM[i])), nrow = 1)

p_ctrl <- ggplot() + bars(ctrl, VB) + groups(ctrl, vertical = TRUE) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.5, nrow(ctrl) + 0.5), expand = FALSE, clip = "off") +
  labs(x = "Relative position") + base +
  theme(axis.line.x = element_line(linewidth = lw(LINE_PT)), axis.ticks.x = element_line(linewidth = lw(LINE_PT)),
        axis.ticks.length.x = unit(1, "mm"), axis.text.x = element_text(size = FONT_PT, margin = margin(t = 0.5, unit = "mm")),
        axis.title.x = element_text(size = FONT_PT, margin = margin(t = 1, unit = "mm")))

# legend: keys exactly KEY_MM x KEY_MM mm (drawn in mm, so they stay square whatever the panel's aspect), no box
KEY_MM <- as.numeric(Sys.getenv("KEY_MM", 2))
sq <- function(fill) grid::rectGrob(width = unit(KEY_MM, "mm"), height = unit(KEY_MM, "mm"), gp = grid::gpar(fill = fill, col = NA))
key <- ggplot() +
  annotation_custom(sq(GREY), xmin = 0, xmax = 0.06, ymin = 1, ymax = 2) +
  annotation_custom(sq(PURPLE), xmin = 0, xmax = 0.06, ymin = 0, ymax = 1) +
  annotate("text", x = 0.10, y = c(1.5, 0.5), hjust = 0, family = FONT, size = pt(FONT_PT),
           label = c(Sys.getenv("UTR_LAB", "3′UTR"), "Predicted CNGG(N) stem-loop")) +   # UTR_LAB: "3′ UTR" (user 2026-10-21, Cell style)
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 2), expand = FALSE, clip = "off") + base

LEFT <- as.numeric(Sys.getenv("LEFT", 18))
lm <- function(p) p + theme(plot.margin = margin(0.3, 1.5, 0.3, LEFT, "mm"))
# KEY_DX (mm, user 2026-10-21: "move the legend right, up to the count line"): extra left margin of the legend so its
# keys start at the x of the loop-count bars; 0 = old file
parts <- list(wrap_elements(full = key + theme(plot.margin = margin(0.5, 0, 0.5, 1 + as.numeric(Sys.getenv("KEY_DX", 0)), "mm"))),
              lm(p_main), wrap_elements(full = p_zoom) + theme(plot.margin = margin(0.8, 0, 0, 0, "mm")), lm(p_ctrl))
hts <- c(2.2, max(rows$y) + 0.25, as.numeric(Sys.getenv("ZOOM_H", 6)), nrow(ctrl))   # panel heights: 1 unit = 1 row; zoom block incl. its titles and axes
# PANEL_TITLE (user 2026-10-21, as S6A/S6F): a 7-pt title row on top, centred over the bars (same left/right margins as
# the map, so x = 0.5 is the bar centre); TITLE_U = its height in row units. Raise FIG_H by the same amount (1 unit is
# ~2.7 mm at FIG_H 80) to keep the map's scale. Unset = old file.
if (nzchar(Sys.getenv("PANEL_TITLE")) && Sys.getenv("TITLE_SPAN") == "inkey") {
  # TITLE_SPAN=inkey: the title sits at the top of the legend cell (no row of its own, so no double padding), centred on
  # the whole panel width; TITLE_U = extra legend-cell height in row units
  TU <- as.numeric(Sys.getenv("TITLE_U", 1)); KL <- 1 + as.numeric(Sys.getenv("KEY_DX", 0))
  XC <- (W / 2 - KL) / (W - KL) + as.numeric(Sys.getenv("TITLE_DX", 0))
  key2 <- key + annotate("text", x = XC, y = 2 + TU * as.numeric(Sys.getenv("TITLE_Y", 0.55)), label = Sys.getenv("PANEL_TITLE"),
                         family = FONT, size = pt(FONT_PT)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 2 + TU), expand = FALSE, clip = "off")
  parts[[1]] <- wrap_elements(full = key2 + theme(plot.margin = margin(0.5, 0, 0.5, KL, "mm")))
  hts[1] <- 2.2 + TU
} else if (nzchar(Sys.getenv("PANEL_TITLE"))) {
  ttl <- ggplot() + annotate("text", x = 0.5, y = 0.5, label = Sys.getenv("PANEL_TITLE"), family = FONT, size = pt(FONT_PT)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") + base
  # TITLE_SPAN=panel: centred over the whole panel width instead (a title longer than the bars would be cut)
  # (wrap_elements: otherwise patchwork aligns its plotting area with the map's and it stays over the bars)
  tt <- if (Sys.getenv("TITLE_SPAN") == "panel") wrap_elements(full = ttl + theme(plot.margin = margin(0.3, 0.5, 0.3, 0.5, "mm"))) else lm(ttl)
  parts <- c(list(tt), parts); hts <- c(as.numeric(Sys.getenv("TITLE_U", 1.2)), hts)
}
fig <- wrap_plots(parts, ncol = 1, heights = hts)
name <- sprintf("Fig6S_motif_positions_ref%s%s_%gx%gmm", if (ZM == "box") "_box" else "", if (nzchar(Sys.getenv("PANEL_TITLE"))) "_title" else "", W, HH)
for (e in c("png", "svg", "pdf")) dir.create(file.path("..", e), showWarnings = FALSE)
ggsave(file.path(OUTR, "png", paste0(name, ".png")), fig, width = W, height = HH, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), fig, width = W, height = HH, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
