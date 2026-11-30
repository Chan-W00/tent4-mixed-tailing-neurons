# Sholl analysis, primary neurons at DIV 7 after Zcchc14 knockdown (user, 2026-10-21: "same tone as the supernova
# Sholl"): sholl_vitro.R copied, groups renamed shRNA-ctrl (C-1..10) / shZcchc14 (KD-1..10).
# Input (read only): z14_div7_sholl_250825.csv = an unchanged copy of shared/250825_Total_sholl.csv
# (rows = radius 0-180 um every 10 um, one column per neuron; the header's "(?m)" is the um sign lost in encoding).
# Drawn and tested exactly as sholl_vitro.R: mean +- SEM, two-way mixed ANOVA (group between, radius within), all shells.
# FINAL (user, 2026-10-21): x 0-190 um, first shell 10 um, shZcchc14 teal #1F8A70, y 0-12 -> Sholl_DIV7_shZcchc14_40x27mm.
# Usage: Rscript sholl_z14_div7.R [width_mm] [height_mm]   (X_MAX=520 X_DATA=500 STAT_X=255 = supernova-axis variant, rejected)
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 40)[!is.na(c(args[1], 40))][1]; FIG_H <- c(args[2], 27)[!is.na(c(args[2], 27))][1]
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 7; STAT_PT <- 6; STAR_PT <- 6; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
KD_COL <- Sys.getenv("KD_COL", "#1F8A70")   # shZcchc14 teal, as the MEA shZcchc14 panels (user, 2026-10-21)
FILL <- c(ctrl = "#E0E0E0", kd = KD_COL)
LINE <- c(ctrl = "black",   kd = KD_COL)
LEG <- c(ctrl = expression("shRNA-ctrl"), kd = expression("sh" * italic("Zcchc14")))
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)

raw <- fread(file.path(HERE, "..", "data", "z14_div7_sholl_250825.csv")); setnames(raw, 1, "Radius")   # archive 2026-10-23: input in ../data
# first shell 10 um, as the supernova Sholl (user, 2026-10-21). The 0 row is the soma centre itself (the count there is
# ~ the number of primary neurites, ctrl 5.3 / KD 5.4); it is left out of the drawing AND the ANOVA, as in the
# supernova table, which starts at 10. With it: group p 7.5e-4, distance 3.6e-70; without: 4.6e-4, 9.1e-66.
R_MIN <- as.numeric(Sys.getenv("R_MIN", "10")); raw <- raw[Radius >= R_MIN]
x <- raw$Radius
wt <- as.matrix(raw[, grep("^C-", names(raw)), with = FALSE])
ko <- as.matrix(raw[, grep("^KD-", names(raw)), with = FALSE])
cat(sprintf("%d shells %g-%g um; shRNA-ctrl n = %d, shZcchc14 n = %d neurons\n",
            length(x), min(x), max(x), ncol(wt), ncol(ko)))

sem <- function(m) apply(m, 1, function(v) sd(v) / sqrt(length(v)))
d <- rbind(data.table(group = "ctrl", x = x, mean = rowMeans(wt), sem = sem(wt)),
           data.table(group = "kd",   x = x, mean = rowMeans(ko), sem = sem(ko)))
d[, group := factor(group, names(FILL))]

long <- rbind(data.table(y = as.vector(wt), dist = rep(x, ncol(wt)),
                         cell = rep(sprintf("C%02d", seq_len(ncol(wt))), each = length(x)), group = "ctrl"),
              data.table(y = as.vector(ko), dist = rep(x, ncol(ko)),
                         cell = rep(sprintf("KD%02d", seq_len(ncol(ko))), each = length(x)), group = "kd"))
long[, `:=`(dist = factor(dist), cell = factor(cell), group = factor(group, names(FILL)))]
fit <- summary(aov(y ~ group * dist + Error(cell / dist), data = long))
p_group <- fit[["Error: cell"]][[1]][["Pr(>F)"]][1]
p_dist  <- fit[["Error: cell:dist"]][[1]][["Pr(>F)"]][1]
p_int   <- fit[["Error: cell:dist"]][[1]][["Pr(>F)"]][2]
cat(sprintf("two-way RM ANOVA: group p = %.3g, distance p = %.3g, interaction p = %.3g\n",
            p_group, p_dist, p_int))

X_MAX <- as.numeric(Sys.getenv("X_MAX", "190"))   # DIV 7 arbors end by 180 um   # display only: the table keeps every shell to 800 um;
# the ANOVA above uses all 40 shells. Cut at 520 so the panel matches the in vivo Sholl (user);
# 520 leaves the last tick label "500" clear of the panel edge, so a 1.5 mm right margin is enough
# and this panel gets the same 31 mm x axis as the spine panel it shares the row with.
# The points stop at 500: a marker drawn at 520 would sit on the panel edge and its error-bar cap
# would stick out past it, making this axis look longer than the spine one beside it.
X_DATA <- as.numeric(Sys.getenv("X_DATA", "180"))
d_full <- copy(d)          # every shell, for the stats table
d <- d[x <= X_DATA]
Y_MAX <- as.numeric(Sys.getenv("Y_MAX", "12"))   # same y scale as the supernova in vitro Sholl (0-12, ticks 0/5/10)
# Marker and error-bar cap follow the shell spacing, as in sholl_vivo.R: at 10 um the shells are
# half as far apart, so a 9 um cap and a 0.6 dot run into their neighbours.
STEP <- as.numeric(Sys.getenv("STEP", diff(sort(unique(x)))[1]))
CAP <- as.numeric(Sys.getenv("CAP", 5 * X_MAX / 520))   # the supernova cap (5 um on a 520-um axis) at the same printed width
DOT <- as.numeric(Sys.getenv("DOT", if (STEP >= 20) "0.6" else "0.5"))
STAT_X <- as.numeric(Sys.getenv("STAT_X", "88"))

key_point <- function(data, params, size) {
  col <- data$colour %||% "black"
  grid::gList(
    grid::segmentsGrob(0.08, 0.5, 0.92, 0.5, gp = grid::gpar(col = col, lwd = 0.5 / 0.75)),
    grid::pointsGrob(0.5, 0.5, pch = 21,
                     gp = grid::gpar(fill = data$fill %||% "white", col = col,
                                     lwd = 0.35 / 0.75, fontsize = 2.6)))
}

p <- ggplot(d, aes(x, mean)) +
  geom_line(data = d[group == "ctrl"], colour = LINE[["ctrl"]], linewidth = lw(LINE_PT)) +
  geom_line(data = d[group == "kd"], colour = LINE[["kd"]], linewidth = lw(LINE_PT)) +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem, colour = group), width = CAP,
                linewidth = lw(0.35), key_glyph = key_point) +
  geom_point(aes(fill = group, colour = group), shape = 21, size = DOT, stroke = lw(0.35),
             show.legend = FALSE) +
  # clip = "off" makes the theme x axis line overshoot the panel by ~0.2 mm, which is longer
  # than the axis of the spine panel in the same row; draw it as a segment instead (user)
  annotate("segment", x = 0, xend = X_MAX, y = 0, yend = 0, linewidth = lw(LINE_PT)) +
  scale_colour_manual(values = LINE, name = NULL, labels = LEG,
                      guide = guide_legend(override.aes = list(fill = unname(FILL)))) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_x_continuous(breaks = if (X_MAX > 300) seq(0, 500, 100) else seq(0, 150, 50)) +
  scale_y_continuous(breaks = seq(0, 10, 5)) +
  coord_cartesian(xlim = c(0, X_MAX), ylim = c(0, Y_MAX * 1.02), expand = FALSE, clip = "off") +
  labs(x = "Distance from soma (µm)", y = "Intersections") +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(size = FONT_PT, colour = "black",
                                    margin = margin(r = 0.5, unit = "mm")),
        axis.title.x = element_text(size = FONT_PT, colour = "black", margin = margin(t = 0.5, unit = "mm")),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.line.x = element_blank(),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        legend.position = "top", legend.justification = "right",
        legend.direction = "horizontal",
        legend.background = element_blank(), legend.margin = margin(0, 0, 0.5, 0, "mm"),
        legend.key.width = unit(4.0, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.key.spacing.x = unit(1.5, "mm"),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        legend.box.spacing = unit(0.8, "mm"),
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

# the two ANOVA lines: words left-aligned, star groups left-aligned (as the in vivo panel)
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

name <- sprintf("Sholl_DIV7_shZcchc14_%gx%gmm%s", FIG_W, FIG_H, if (X_MAX > 300) "_x500" else "")
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
fwrite(dcast(d_full, x ~ group, value.var = c("mean", "sem"))[, .(distance_um = x, ctrl_mean = mean_ctrl,
        ctrl_sem = sem_ctrl, shZcchc14_mean = mean_kd, shZcchc14_sem = sem_kd)],
       file.path(OUT, "sholl_z14_div7_stats.csv"))
fwrite(data.table(test = "two-way mixed ANOVA (group between, radius within), all shells", n_ctrl = ncol(wt), n_kd = ncol(ko),
                  p_group = p_group, p_distance = p_dist, p_interaction = p_int), file.path(OUT, "sholl_z14_div7_anova.csv"))
cat(sprintf("peak ctrl %.2f, shZcchc14 %.2f\n", max(d[group == "ctrl", mean]), max(d[group == "kd", mean])))
