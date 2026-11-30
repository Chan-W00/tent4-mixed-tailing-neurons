# Synaptic puncta in vivo (WT vs dCKO), 40 x 35 mm - the same panel as spine_scatter.R, which it
# shares a figure row with.
# Input (read only): Desktop/synbot_re_red4-200_green2-100/ - the SynBot re-run at red 4-200 /
#   green 2-100 (user, 2026-09-26), which supersedes the earlier Desktop/sda_refine/ analysis.
#   synbot_fold_change_long.csv - one row per crop: group, animal, metric and
#     fold_vs_WT_crop_mean (the crop count divided by the mean WT crop count of that metric).
#   synbot_group_comparison.csv - the statistics fitted on that table by collect_synbot_puncta.R:
#     a linear mixed model over the crops with the animal as a random effect (LMM_pvalue), which
#     the stars use, plus the animal-level Welch and Mann-Whitney p values for reference.
#   The earlier tables are still readable: SDA_DIR=.../sda_refine with LONG_CSV / CMP_CSV set to
#   sda_refine_fixed_fold_change_long.csv and sda_refine_group_comparison.csv.
# Drawn as every crop a small dot, every animal a larger black-outlined dot on top - the four
# animal dots spread evenly so they can be counted - and the mean of the animal means as the green
# line with black SEM bars. Size contrast alone was not enough: at 0.6 against 0.25 the animal
# dots disappeared into the 192-crop cloud (user), hence 0.9 with a black outline.
# Output: png (600 dpi), svg, pdf (PDF from the SVG) + puncta_stats.csv.
# Usage: Rscript puncta_scatter.R [width_mm] [height_mm]    env: Y_TITLE, DOT, CROP_DOT, HALF
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
SRC <- Sys.getenv("SDA_DIR", file.path(HERE, "..", "data"))   # archive path edit 2026-10-23: reads the de-duplicated tables in ../data
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 40)[!is.na(c(args[1], 40))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
GROUPS <- c("WT", "dCKO")
FILL <- setNames(c("#E0E0E0", "#7B2CBF"), GROUPS)
EDGE <- setNames(c("#9E9E9E", "#7B2CBF"), GROUPS)
CROP <- setNames(c("#BDBDBD", "#7B2CBF"), GROUPS)   # the crop cloud behind the animal means
MEAN <- "#00FF00"; BAR <- "black"
DOT_ALPHA <- as.numeric(Sys.getenv("DOT_ALPHA", "0.55"))
# The crop cloud is told apart from the animal means by size, not by alpha and not by a symbol of
# its own (user): every crop is a small opaque dot (CROP_STYLE=solid, 0.25) and the animal means
# are the ordinary 0.6 circle of the other panels on top. open = rings, pale = the old faded dots.
# Rings, squares, + and x were all tried and dropped - a size contrast keeps "circle = one
# observation" true across the whole figure.
CROP_STYLE <- Sys.getenv("CROP_STYLE", "solid")  # none = only the four animals per group;
# solid / open / pale also draw the 96 crops behind them
CROP_ALPHA <- as.numeric(Sys.getenv("CROP_ALPHA", if (CROP_STYLE == "pale") "0.22" else "1"))
DOT <- as.numeric(Sys.getenv("DOT", "0.9"))         # bigger than the 0.6 of the other panels:
# every other panel; the crops are told apart by being much smaller, not by a different symbol (user)
CROP_DOT <- as.numeric(Sys.getenv("CROP_DOT", if (CROP_STYLE == "open") "0.35" else "0.22"))
CROP_SHAPE <- if (CROP_STYLE == "open") 1 else 16
ANIMAL_SHAPE <- as.numeric(Sys.getenv("ANIMAL_SHAPE", "21"))   # 21 circle, 23 diamond, 22 square
# The animal dots are drawn like the dots of every other panel (user): shape 21, the group fill at
# alpha 0.55 and the role outline (#9E9E9E / #7B2CBF), 0.35 pt stroke. ANIMAL_EDGE=black goes back
# to the black outline, which separates them from the crop rings more strongly.
ANIMAL_EDGE <- Sys.getenv("ANIMAL_EDGE", "black")
AE <- if (ANIMAL_EDGE == "black") setNames(c("black", "black"), GROUPS) else EDGE
# shapes 3 (+), 4 (x) and 8 (*) are drawn as strokes only: no fill, and the line width comes from
# `stroke`, so they need a heavier one than a filled circle to read at this size
OPEN_SHAPE <- ANIMAL_SHAPE %in% c(3, 4, 8)
AN_STROKE <- as.numeric(Sys.getenv("ANIMAL_STROKE", if (OPEN_SHAPE) "0.5" else "0.35"))
Y_TITLE <- Sys.getenv("Y_TITLE", "Relative puncta")   # one line: a two-line title would widen the
# left margin of every panel in the row (see morphology_scatter.R)
DODGE <- as.numeric(Sys.getenv("DODGE", "0.21"))
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)
# Which p the stars show. lmm = the crop-level mixed model of the original analysis; welch = the
# Welch t test on the four animal means, which is the test that matches the dots on the panel.
STAT <- Sys.getenv("STAT", "lmm")   # lmm | welch | both (two rows of stars, keyed at the left)

# The two tables are named per run: the defaults are the original SDA refinement, and a SynBot
# re-run is read by pointing SDA_DIR at its folder and LONG_CSV / CMP_CSV at the tables that
# collect_synbot_puncta.R writes there. The columns are the same either way.
long <- fread(file.path(SRC, Sys.getenv("LONG_CSV", "synbot_fold_change_long.csv")))
st <- fread(file.path(SRC, Sys.getenv("CMP_CSV", "synbot_group_comparison.csv")))
CLASS <- c("vGluT1", "PSD95", "Co-localized")
# The tick labels decide how deep the 45 degree block is, and this panel shares a row with the
# spine panel, whose x axis sits 9.83 mm from the bottom. "Co-localized" in one line pushes it
# to 13.5, so the label is broken over two lines (user). XLAB=full / short / flat to compare.
XLAB <- Sys.getenv("XLAB", "short")
LABELS <- switch(XLAB, full = CLASS, short = c("vGluT1", "PSD95", "Co-loc."),
                 c("vGluT1", "PSD95", "Co-
localized"))
ANGLE <- if (XLAB == "flat") 0 else 45
HJ <- if (XLAB == "flat") 0.5 else 1
long[, metric := factor(metric, CLASS)]
long[, group := factor(group, GROUPS)]
st[, metric := factor(metric, CLASS)]
setorder(st, metric)

crops  <- long[!is.na(fold_vs_WT_crop_mean), .(class = metric, group, value = fold_vs_WT_crop_mean)]
animal <- long[, .(value = mean(fold_vs_WT_crop_mean, na.rm = TRUE)),
               by = .(class = metric, group, animal)]
summ <- animal[, .(n = .N, mean = mean(value), sem = sd(value) / sqrt(.N)), by = .(class, group)]
cat(sprintf("%d crops, %d animals per group; classes %s\n", nrow(crops),
            animal[, uniqueN(animal), by = group][, max(V1)], paste(CLASS, collapse = ", ")))
for (m in CLASS) cat(sprintf("%-13s WT %.3f±%.3f | dCKO %.3f±%.3f | LMM p = %.3g %s (Welch on animal means p = %.3g)\n",
  m, summ[class == m & group == "WT", mean], summ[class == m & group == "WT", sem],
  summ[class == m & group == "dCKO", mean], summ[class == m & group == "dCKO", sem],
  st[metric == m, LMM_pvalue], stars(st[metric == m, LMM_pvalue]),
  st[metric == m, Welch_p_animal_means]))

# deterministic beeswarm, as spine_scatter.R: rows one dot high, filled from the middle outwards
swarm <- function(v, ytop, half, dot_mm, panel_mm = 24) {
  br <- seq(0, ytop, by = ytop * dot_mm / panel_mm)
  idx <- findInterval(v, br, rightmost.closed = TRUE)
  k <- max(table(idx))
  step <- if (k > 1) half / ((k - 1) / 2) else 0
  place <- function(n, flip) { p <- seq_len(n) - (n + 1) / 2; p[order(abs(p), if (flip) p else -p)] }
  off <- numeric(length(v))
  for (b in unique(idx)) {
    i <- which(idx == b); i <- i[order(v[i])]
    off[i] <- place(length(i), b %% 2 == 0) * step
  }
  off
}

Y_MAX <- as.numeric(Sys.getenv("Y_MAX",
  if (CROP_STYLE != "none") "1.8" else if (Sys.getenv("STAT") == "both") "1.34" else "1.25"))
# With only the animal means left, the dots sit between 0.75 and 1.06, so a 0-1.25 axis leaves the
# lower half of the panel empty (user). Y_MIN lifts the baseline; these are ratios to WT, so a
# non-zero baseline is legitimate, but the decimal tick labels it needs are 3.43 mm wide against
# the 2.74 mm of the Sholl "20", and that widens the whole row - unless TIGHT=1 claws the
# difference back out of the gap between the labels and the ticks.
Y_MIN <- as.numeric(Sys.getenv("Y_MIN", "0"))
Y_BREAKS <- if (nzchar(Sys.getenv("Y_BREAKS"))) {
  as.numeric(strsplit(Sys.getenv("Y_BREAKS"), ",")[[1]])
} else if (Y_MIN > 0) seq(0.6, 1.2, 0.2) else seq(0, 1, 1)
TIGHT <- nzchar(Sys.getenv("TIGHT"))
centre <- setNames(seq_along(CLASS), CLASS)
base_x <- function(cl, g) centre[as.character(cl)] + ifelse(g == GROUPS[1], -DODGE, DODGE)
crops[,  xpos := base_x(class, group) + swarm(value, Y_MAX, as.numeric(Sys.getenv("HALF", "0.16")),
                                              CROP_DOT * 1.4), by = .(class, group)]
# With the crops gone there are only four dots per group, so they are spread across the full width
# instead of being packed into a narrow swarm (user). ANIMAL_SPREAD=even puts all four in one row,
# dealt from the middle outwards by value so no left-to-right trend is implied; swarm = the old
# value-binned layout, which barely separated four points.
ANIMAL_HALF <- as.numeric(Sys.getenv("ANIMAL_HALF", if (CROP_STYLE == "none") "0.13" else "0.10"))
ANIMAL_SPREAD <- Sys.getenv("ANIMAL_SPREAD", "even")
spread_even <- function(v, half) {
  n <- length(v); if (n < 2) return(numeric(n))
  pos <- (seq_len(n) - (n + 1) / 2) / ((n - 1) / 2) * half
  off <- numeric(n); off[order(v)] <- pos[order(abs(pos), -pos)]
  off
}
animal[, xpos := base_x(class, group) + if (ANIMAL_SPREAD == "even") spread_even(value, ANIMAL_HALF)
                 else swarm(value, Y_MAX, ANIMAL_HALF, DOT * 1.4), by = .(class, group)]
# the summary bars grow with the swarm so they still read as a summary of it
MEAN_W <- as.numeric(Sys.getenv("MEAN_W", sprintf("%f", 2 * ANIMAL_HALF + 0.10)))
SEM_W  <- as.numeric(Sys.getenv("SEM_W",  sprintf("%f", 0.62 * (2 * ANIMAL_HALF + 0.10))))
summ[, xpos := base_x(class, group)]
# one common star height, just above the tallest crop in the panel (as the spine panel)
TOP <- if (CROP_STYLE == "none") max(animal$value) else max(crops$value)
Y_STAR <- as.numeric(Sys.getenv("Y_STAR", sprintf("%f", TOP + (Y_MAX - TOP) * 0.30)))
brk <- data.table(class = factor(CLASS, CLASS), y = Y_STAR,
                  x = centre - DODGE, xend = centre + DODGE,
                  lab = vapply(if (STAT == "welch") st$Welch_p_animal_means else st$LMM_pvalue,
                               star_lab, ""))
# STAT=both keeps the bracket with the crop-level LMM and adds the animal-level Welch on a second
# row above it, with a 5 pt key at the left so the two rows cannot be mixed up (user)
KEY_PT <- as.numeric(Sys.getenv("KEY_PT", "5"))
brk2 <- if (STAT == "both") data.table(class = factor(CLASS, CLASS),
              y = Y_STAR + (Y_MAX - Y_STAR) * 0.55, x = centre,
              lab = vapply(st$Welch_p_animal_means, star_lab, "")) else NULL

p <- ggplot(crops, aes(xpos, value)) +
  (if (CROP_STYLE == "none") NULL else
     geom_point(aes(colour = group), shape = CROP_SHAPE, size = CROP_DOT, alpha = CROP_ALPHA,
                stroke = lw(0.2), show.legend = FALSE)) +
  # the animal means are drawn one group at a time so their outline can be the darker EDGE colour
  # while the crop cloud behind them keeps the pale CROP colour (one colour scale cannot do both)
  geom_point(data = animal[group == GROUPS[1]], aes(xpos, value, fill = group), inherit.aes = FALSE,
             shape = ANIMAL_SHAPE, size = DOT, stroke = lw(AN_STROKE), colour = AE[[1]]) +
  geom_point(data = animal[group == GROUPS[2]], aes(xpos, value, fill = group), inherit.aes = FALSE,
             shape = ANIMAL_SHAPE, size = DOT, stroke = lw(AN_STROKE), colour = AE[[2]]) +
  geom_errorbar(data = summ, aes(xpos, ymin = mean - sem, ymax = mean + sem), inherit.aes = FALSE,
                width = SEM_W, linewidth = lw(LINE_PT), colour = BAR) +
  geom_errorbar(data = summ, aes(xpos, ymin = mean, ymax = mean), inherit.aes = FALSE,
                width = MEAN_W, linewidth = lw(LINE_PT * 2), colour = MEAN) +
  geom_segment(data = brk, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
               linewidth = lw(LINE_PT)) +
  geom_text(data = brk, aes(x = (x + xend) / 2, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.3, family = STAR_FONT, size = pt(STAR_PT)) +
  (if (is.null(brk2)) NULL else
     geom_text(data = brk2, aes(x = x, y = y, label = lab), inherit.aes = FALSE,
               vjust = -0.3, family = STAR_FONT, size = pt(STAR_PT))) +
  (if (is.null(brk2)) NULL else
     annotate("text", x = 0.42, y = c(brk$y[1], brk2$y[1]), label = c("crop", "mouse"),
              hjust = 0, vjust = -0.15, family = FONT, size = pt(KEY_PT), colour = "black")) +
  # the x axis as a segment, exactly the panel width (see spine_scatter.R)
  annotate("segment", x = 0.4, xend = length(CLASS) + 0.6, y = Y_MIN, yend = Y_MIN,
           linewidth = lw(LINE_PT)) +
  scale_fill_manual(values = scales::alpha(FILL, DOT_ALPHA), name = NULL,
                    guide = guide_legend(override.aes = list(shape = ANIMAL_SHAPE, size = 1.1,
                                                             stroke = lw(AN_STROKE), colour = unname(AE)))) +
  scale_colour_manual(values = CROP, guide = "none") +
  scale_x_continuous(breaks = centre, labels = LABELS, limits = c(0.4, length(CLASS) + 0.6),
                     expand = c(0, 0)) +
  # Only the integers are labelled: "1.5" is 0.7 mm wider than the "20" of the Sholl panels and
  # would push the left margin of every panel in the row outwards (this panel fits the row, not the
  # reverse - user). The halves are kept as short unlabelled minor ticks, so the axis still reads
  # like the 0/0.5/1/1.5 of the original Prism graph. MINOR=0 drops them.
  scale_y_continuous(breaks = Y_BREAKS, minor_breaks = if (Y_MIN > 0) numeric(0) else seq(0.5, 1.5, 1),
                     expand = c(0, 0),
                     guide = guide_axis(minor.ticks = nzchar(Sys.getenv("MINOR", "1")))) +
  # clip = "off" so the x-axis segment, which sits exactly on the panel bottom edge, is drawn
  # at full thickness: with clipping on, half its stroke is cut away and the axis comes out
  # thinner than the y axis and than the Sholl panels beside it (user)
  coord_cartesian(ylim = c(Y_MIN, Y_MAX), clip = "off") +
  labs(x = NULL, y = Y_TITLE) +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(size = FONT_PT, colour = "black",
                                    margin = margin(r = 0.5, unit = "mm")),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.line.x = element_blank(),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        axis.minor.ticks.length = rel(0.5),
        axis.text.y = element_text(size = FONT_PT, colour = "black",
                                   margin = margin(r = if (TIGHT) 0.3 else 1, unit = "mm")),
        axis.text.x = element_text(size = FONT_PT, colour = "black", angle = ANGLE, hjust = HJ,
                                   vjust = 1, lineheight = 0.95),
        legend.position = "top", legend.justification = "center", legend.direction = "horizontal",
        legend.background = element_blank(), legend.margin = margin(0, 0, 0.5, 0, "mm"),
        legend.key.width = unit(2.2, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.key.spacing.x = unit(1.2, "mm"), legend.box.spacing = unit(0.8, "mm"),
        legend.text = element_text(size = FONT_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        plot.margin = margin(1.5, 1.5, 0.8, 0.5, "mm"))

# shared row: measured on the output device, then padded to the common target (see row_align.R)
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
p <- p + theme(plot.margin = margin(1.5,
                 1.5 + max(0, as.numeric(Sys.getenv("ALIGN_RIGHT", "0")) - geom[["right"]]),
                 0.8 + max(0, as.numeric(Sys.getenv("ALIGN_BOTTOM", "0")) - geom[["bottom"]]),
                 0.5 + max(0, as.numeric(Sys.getenv("ALIGN_LEFT", "0")) - geom[["left"]]), "mm"))

name <- sprintf("Puncta_vivo_%s_%gx%gmm%s%s", paste(GROUPS, collapse = "_"), FIG_W, FIG_H,
                if (STAT == "lmm") "" else paste0("_", STAT),
                if (Y_MIN > 0) sprintf("_y%g", Y_MIN) else "")
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
fwrite(merge(summ[, .(class, group, n_animals = n, mean, sem)],
             st[, .(class = metric, lmm_p = LMM_pvalue, welch_p_animal = Welch_p_animal_means,
                    mannwhitney_p_animal = MannWhitney_p_animal_means)], by = "class")[order(class, group)],
       file.path(OUT, "puncta_stats.csv"))
