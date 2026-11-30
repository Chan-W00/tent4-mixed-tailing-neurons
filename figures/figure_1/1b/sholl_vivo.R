# Sholl analysis in vivo (biocytin-filled neurons), 40 x 27 mm.
# Input (read only): vivo_sholl_supernova.csv - column 1 = distance from soma (um, 10-600 every
#   10), then one column per neuron, WT_1..WT_13 then dCKO_1..dCKO_17. Built by
#   collect_vivo_sholl.R from the two Sholl workbooks (the 2026-09-24 re-trace). It supersedes
#   vivo_sholl.prism: the same 30 neurons, but every one of them was traced again, so the curves
#   sit a little higher than the Prism ones (WT peak 22.1 -> 23.9, dCKO 15.4 -> 16.3).
# Drawn as mean +- SEM: dots with error bars joined by a line, as in the Prism graph (user).
# Statistics: two-way mixed ANOVA, group (between neurons) x distance (within neuron), the same
# test the Prism sheet ran ("Distance ***", "Group ***"), recomputed here on the new numbers; no
# sphericity correction, so the p values are the uncorrected ones - both are far below 1e-4 either
# way (group p = 1.1e-4, distance p = 8.4e-269 at STEP = 20).
# Style: figure_style_guide.md - Arial 7 pt throughout, 0.5 pt lines, WT #E0E0E0 markers,
# dCKO purple #7B2CBF (line, error bars and marker outline), stars U+2731 (**** p < 1e-4).
# Output: png (600 dpi), svg, pdf (PDF from the SVG) + sholl_vivo_stats.csv.
# Usage: Rscript sholl_vivo.R [width_mm] [height_mm]
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
SRC <- file.path(HERE, "..", "data", "vivo_sholl_supernova.csv")   # archive path edit 2026-10-23
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 40)[!is.na(c(args[1], 40))][1]; FIG_H <- c(args[2], 27)[!is.na(c(args[2], 27))][1]
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 7; STAT_PT <- 6; STAR_PT <- 6; LINE_PT <- 0.5
# axis and legend text 7 pt, the two ANOVA lines and their stars 6 pt (user)
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
FILL <- c(WT = "#E0E0E0", dCKO = "#7B2CBF")      # marker fill (user)
LINE <- c(WT = "black",   dCKO = "#7B2CBF")      # connecting line: WT black, dCKO purple (user)
# error bars and marker outline: the group colour, or black for both with DCKO_BLACK=1 (user)
DCKO_BLACK <- nzchar(Sys.getenv("DCKO_BLACK"))
EB <- if (DCKO_BLACK) c(WT = "black", dCKO = "black") else LINE
SUFFIX <- if (DCKO_BLACK) "_blackbars" else ""
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)

# ---- read the collected table ----
raw <- fread(SRC)
x <- raw[[1]]
wt <- as.matrix(raw[, grep("^WT_",   names(raw)), with = FALSE])
ko <- as.matrix(raw[, grep("^dCKO_", names(raw)), with = FALSE])
cat(sprintf("%d distances %g-%g um; WT n = %d, dCKO n = %d neurons\n",
            length(x), min(x), max(x), ncol(wt), ncol(ko)))

# Drawn at the spacing the neurons were measured at, every 10 um (user, 2026-09-24). It used to be
# thinned to 20 to match the in vitro Sholl beside it; STEP=20 still does that. The values are
# untouched either way - a Sholl intersection is the count at that radius, not a bin, so only the
# sampling of x changes - and the ANOVA runs on the shells that are kept.
STEP <- as.numeric(Sys.getenv("STEP", "10"))
if (STEP > 10) {
  keep <- x %% STEP == 0
  x <- x[keep]; wt <- wt[keep, , drop = FALSE]; ko <- ko[keep, , drop = FALSE]
}
cat(sprintf("drawn every %g um: %d shells\n", STEP, length(x)))
CAP <- if (STEP >= 20) 9 else 5          # error-bar cap, matched to the shell spacing
DOT <- as.numeric(Sys.getenv("DOT", if (STEP >= 20) "0.6" else "0.5"))   # marker, ditto
SUFFIX <- if (STEP != 10) paste0(SUFFIX, sprintf("_step%g", STEP)) else SUFFIX

sem <- function(m) apply(m, 1, function(v) sd(v) / sqrt(length(v)))
d <- rbind(data.table(group = "WT",   x = x, mean = rowMeans(wt), sem = sem(wt)),
           data.table(group = "dCKO", x = x, mean = rowMeans(ko), sem = sem(ko)))
d[, group := factor(group, names(FILL))]

# ---- two-way mixed ANOVA: distance within neuron, group between neurons ----
long <- rbind(data.table(y = as.vector(wt), dist = rep(x, ncol(wt)),
                         cell = rep(sprintf("WT%02d", seq_len(ncol(wt))), each = length(x)), group = "WT"),
              data.table(y = as.vector(ko), dist = rep(x, ncol(ko)),
                         cell = rep(sprintf("KO%02d", seq_len(ncol(ko))), each = length(x)), group = "dCKO"))
long[, `:=`(dist = factor(dist), cell = factor(cell), group = factor(group, names(FILL)))]
fit <- summary(aov(y ~ group * dist + Error(cell / dist), data = long))
p_group <- fit[["Error: cell"]][[1]][["Pr(>F)"]][1]
p_dist  <- fit[["Error: cell:dist"]][[1]][["Pr(>F)"]][1]
p_int   <- fit[["Error: cell:dist"]][[1]][["Pr(>F)"]][2]
cat(sprintf("two-way RM ANOVA: group p = %.3g, distance p = %.3g, interaction p = %.3g\n",
            p_group, p_dist, p_int))

# legend key: a short line through the marker, no error bar (user)
key_point <- function(data, params, size) {
  col <- data$colour %||% "black"
  grid::gList(
    grid::segmentsGrob(0.08, 0.5, 0.92, 0.5, gp = grid::gpar(col = col, lwd = 0.5 / 0.75)),
    grid::pointsGrob(0.5, 0.5, pch = 21,
                     gp = grid::gpar(fill = data$fill %||% "white", col = col,
                                     lwd = 0.35 / 0.75, fontsize = 2.6)))
}

# ---- panel ----
X_MAX <- as.numeric(Sys.getenv("X_MAX", "520"))   # the curve is flat 0 beyond ~480 um (user).
# 520, not 505: it keeps the last tick label "500" clear of the panel edge, so the right margin
# can be 1.5 mm like the spine panel and all three panels of the row get the same 31 mm x axis.
# The points stop at 500: a marker drawn at 520 would sit on the panel edge and its error-bar cap
# would stick out past it, making this axis look longer than the spine one beside it.
X_DATA <- as.numeric(Sys.getenv("X_DATA", "500"))
d <- d[x <= X_DATA]
Y_MAX <- as.numeric(Sys.getenv("Y_MAX", "26"))   # the legend sits above the panel now (user);
# 26, not 25, since the 2026-09-24 re-trace: the WT peak error bar reaches 25.4 and was touching
# the ceiling. Ticks stay 0/10/20, so only the headroom changes.
STAT_X <- as.numeric(Sys.getenv("STAT_X", "255"))   # left edge of the two ANOVA lines (um);
# 255 of 520 puts the block in the same place as the in vitro panel, which shares this row (user)
p <- ggplot(d, aes(x, mean)) +
  # the connecting line keeps its own colour, independent of the error bars
  geom_line(data = d[group == "WT"], colour = LINE[["WT"]], linewidth = lw(LINE_PT)) +
  geom_line(data = d[group == "dCKO"], colour = LINE[["dCKO"]], linewidth = lw(LINE_PT)) +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem, colour = group), width = CAP,
                linewidth = lw(0.35), key_glyph = key_point) +
  geom_point(aes(fill = group, colour = group), shape = 21, size = DOT, stroke = lw(0.35),
             show.legend = FALSE) +
  # clip = "off" makes the theme x axis line overshoot the panel by ~0.2 mm, which is longer
  # than the axis of the spine panel in the same row; draw it as a segment instead (user)
  annotate("segment", x = 0, xend = X_MAX, y = 0, yend = 0, linewidth = lw(LINE_PT)) +
  scale_colour_manual(values = EB, name = NULL,
                      guide = guide_legend(override.aes = list(fill = unname(FILL)))) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_x_continuous(breaks = seq(0, 500, 100)) +
  scale_y_continuous(breaks = seq(0, 20, 10)) +
  coord_cartesian(xlim = c(0, X_MAX), ylim = c(0, Y_MAX * 1.02), expand = FALSE, clip = "off") +
  labs(x = "Distance from soma (µm)", y = "Intersections") +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(size = FONT_PT, colour = "black",     # close to the panel letter (user)
                                    margin = margin(r = 0.5, unit = "mm")),
        axis.title.x = element_text(size = FONT_PT, colour = "black", margin = margin(t = 0.5, unit = "mm")),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.line.x = element_blank(),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        legend.position = "top", legend.justification = "right",   # above the panel (user)
        legend.direction = "horizontal",
        legend.background = element_blank(), legend.margin = margin(0, 0, 0.5, 0, "mm"),
        legend.key.width = unit(4.0, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.key.spacing.x = unit(1.5, "mm"),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        legend.box.spacing = unit(0.8, "mm"),   # same as the in vitro panel, so the tops match too
        plot.margin = margin(0.5, 1.5, 0.8, 0.5, "mm"))

# The two Sholl panels sit in the same figure row, so both are padded to a common axis position
# (user). Pass 1 with GEOM_ONLY=1 prints the geometry measured on the output device; pass 2 gets
# the common target in mm as ALIGN_LEFT / ALIGN_BOTTOM. sholl_row.R does both passes.
fixed_mm <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 600)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(p))
  pl <- g$layout[g$layout$name == "panel", ]
  c(left = sum(grid::convertWidth(g$widths[seq_len(pl$l - 1)], "mm", valueOnly = TRUE)),
    right = sum(grid::convertWidth(g$widths[seq(pl$r + 1, length(g$widths))], "mm", valueOnly = TRUE)),
    bottom = sum(grid::convertHeight(g$heights[seq(pl$b + 1, length(g$heights))], "mm", valueOnly = TRUE)))
}
geom <- fixed_mm(p)
cat(sprintf("geom left = %.2f mm, right = %.2f mm, bottom = %.2f mm\n",
            geom[["left"]], geom[["right"]], geom[["bottom"]]))
if (nzchar(Sys.getenv("GEOM_ONLY"))) quit(save = "no")
p <- p + theme(plot.margin = margin(0.5,
                 1.5 + max(0, as.numeric(Sys.getenv("ALIGN_RIGHT", "0")) - geom[["right"]]),
                 0.8 + max(0, as.numeric(Sys.getenv("ALIGN_BOTTOM", "0")) - geom[["bottom"]]),
                 0.5 + max(0, as.numeric(Sys.getenv("ALIGN_LEFT", "0")) - geom[["left"]]), "mm"))

# the two ANOVA lines: the words left-aligned at STAT_X and the stars left-aligned just after the
# longer word, so both star groups start at the same x (user). The offset is measured in mm on the
# output device and converted to data units with the real panel width.
lab_w <- function(s, size, family) systemfonts::shape_string(s, family = family, size = size,
                                                             res = 600)$metrics$width / 600 * 25.4
panel_w_mm <- local({
  ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 600)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(p))
  FIG_W - sum(grid::convertWidth(g$widths[grid::unitType(g$widths) != "null"], "mm", valueOnly = TRUE))
})
star_dx <- (max(lab_w(c("Distance", "Group"), STAT_PT, FONT)) + 0.8) * (X_MAX / panel_w_mm)
stat_y <- c(Y_MAX * 0.99, Y_MAX * 0.79)
p <- p +
  annotate("text", x = STAT_X, y = stat_y, label = c("Distance", "Group"), hjust = 0, vjust = 1,
           family = FONT, size = pt(STAT_PT), colour = "black") +
  annotate("text", x = STAT_X + star_dx, y = stat_y,
           label = c(star_lab(p_dist), star_lab(p_group)), hjust = 0, vjust = 1,
           family = STAR_FONT, size = pt(STAR_PT), colour = "black")

name <- sprintf("Sholl_vivo_WT_dCKO_%gx%gmm%s", FIG_W, FIG_H, SUFFIX)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
fwrite(dcast(d, x ~ group, value.var = c("mean", "sem"))[, .(distance_um = x, WT_mean = mean_WT,
        WT_sem = sem_WT, dCKO_mean = mean_dCKO, dCKO_sem = sem_dCKO)],
       file.path(OUT, "sholl_vivo_stats.csv"))
cat(sprintf("n WT %d / dCKO %d; peak WT %.1f, dCKO %.1f\n", ncol(wt), ncol(ko),
            max(d[group == "WT", mean]), max(d[group == "dCKO", mean])))
