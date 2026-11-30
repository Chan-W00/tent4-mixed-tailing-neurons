# Dendritic spine quantification in vitro, restyled from the Prism file, 40 x 30 mm.
# Input (read only): vitro_spine.prism - a zip archive. The data sheet "Dendritic spine
#   quantification" is a grouped table: 3 rows (Total, Necked, Stubby) x 2 data sets (WT, dCKO)
#   x 28 replicates, stored in data/tables/<uid>/data.csv as row title + 56 numeric columns
#   (the first 28 are WT, the next 28 dCKO).
# Statistics: the Prism sheet runs "Multiple unpaired t tests", individual variance for each row
#   (so an ordinary unpaired t test, df = 54) with the Holm-Sidak correction over the 3 rows.
#   Both the raw and the adjusted p are written to the csv; the stars use the adjusted one.
# Style: as the other neuron panels (sholl_vivo.R, morphology_scatter.R) - Arial 7 pt, 0.5 pt lines,
#   every neuron a dot in a deterministic beeswarm, mean in green #00FF00 with black SEM bars,
#   WT #E0E0E0 / dCKO #7B2CBF, stars U+2731 (**** p < 1e-4), legend above the panel.
# Output: png (600 dpi), svg, pdf (PDF from the SVG) + spine_stats.csv.
# Usage: Rscript spine_scatter.R [width_mm] [height_mm]     env: Y_TITLE, DOT, HALF, DOT_MM
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
# archive path edit 2026-10-23: input in ../data
PRISM <- file.path(HERE, "..", "data", "vitro_spine.prism")
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 40)[!is.na(c(args[1], 40))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
GROUPS <- c("WT", "dFLOX")     # the Prism data set says "dCKO", but this is the in vitro FLOX line (user)
FILL <- setNames(c("#E0E0E0", "#7B2CBF"), GROUPS)
EDGE <- setNames(c("#9E9E9E", "#7B2CBF"), GROUPS)
MEAN <- "#00FF00"; BAR <- "black"
DOT_ALPHA <- as.numeric(Sys.getenv("DOT_ALPHA", "0.55"))
DOT <- as.numeric(Sys.getenv("DOT", "0.6"))      # same dot as morphology_scatter.R (user)
Y_TITLE <- Sys.getenv("Y_TITLE", "Spines per 10 µm")    # unit confirmed by the user
LEGEND <- Sys.getenv("LEGEND", "top")   # above the panel, centred (default); LEGEND=inside
# puts the key in the top right corner of the panel, where it collides with the stars
DODGE <- as.numeric(Sys.getenv("DODGE", "0.21"))        # WT / dCKO offset inside a spine class
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)

# ---- read the Prism archive ----
tmp <- file.path(tempdir(), "spine"); unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
unzip(PRISM, exdir = tmp)
raw <- NULL
for (f in list.files(file.path(tmp, "data", "tables"), "data.csv$", recursive = TRUE, full.names = TRUE)) {
  x <- suppressWarnings(fread(f, header = FALSE, na.strings = c("", "NA")))
  if (ncol(x) > 10 && is.character(x[[1]])) raw <- x            # the grouped data sheet
}
stopifnot(!is.null(raw))
CLASS <- raw[[1]]
vals <- as.matrix(raw[, -1, with = FALSE])
REP <- ncol(vals) / 2                                            # 28 replicates per group
d <- rbindlist(lapply(seq_along(CLASS), function(i) rbind(
  data.table(class = CLASS[i], group = GROUPS[1], value = vals[i, seq_len(REP)]),
  data.table(class = CLASS[i], group = GROUPS[2], value = vals[i, REP + seq_len(REP)]))))[!is.na(value)]
d[, `:=`(class = factor(class, CLASS), group = factor(group, GROUPS))]
cat(sprintf("%d spine classes (%s); n = %s per group\n", length(CLASS), paste(CLASS, collapse = ", "),
            paste(d[, .N, by = .(class, group)][, unique(N)], collapse = "/")))

# ---- unpaired t test per class, then Holm-Sidak over the classes (as in the Prism sheet) ----
tt <- d[, {
  s <- split(value, group)
  r <- t.test(s[[1]], s[[2]], var.equal = TRUE)
  .(t = unname(r$statistic), df = unname(r$parameter), p_raw = r$p.value)
}, by = class]
o <- order(tt$p_raw); m <- nrow(tt)
adj <- numeric(m)
adj[o] <- cummax(1 - (1 - tt$p_raw[o])^(m - seq_len(m) + 1))     # Holm-Sidak, kept monotone
tt[, p_adj := adj]
summ <- d[, .(n = .N, mean = mean(value), sem = sd(value) / sqrt(.N)), by = .(class, group)]
g1 <- function(cl, col) summ[class == cl & group == GROUPS[1], ..col][[1]]
g2 <- function(cl, col) summ[class == cl & group == GROUPS[2], ..col][[1]]
for (i in seq_len(m)) cat(sprintf("%-7s %s %5.2f±%.2f | %s %5.2f±%.2f | t(%g) = %.3f, p = %.3g -> Holm-Sidak %.3g %s\n",
  tt$class[i], GROUPS[1], g1(tt$class[i], "mean"), g1(tt$class[i], "sem"),
  GROUPS[2], g2(tt$class[i], "mean"), g2(tt$class[i], "sem"),
  tt$df[i], tt$t[i], tt$p_raw[i], tt$p_adj[i], stars(tt$p_adj[i])))

# ---- deterministic beeswarm: rows one dot high, spread sideways; the step is set per group so
# both groups end up the same width whatever their n.
# Unlike morphology_scatter.R the points inside a row are NOT laid out in increasing value order -
# that put the small values on the left and the large ones on the right in every row, and the rows
# stacked up into a cloud that leans to the upper right (user). Here each row is filled from the
# middle outwards (0, +1, -1, +2, -2, ...), so a row is symmetric and no slope can build up. ----
swarm <- function(v, ytop, half = as.numeric(Sys.getenv("HALF", "0.16")),
                  dot_mm = as.numeric(Sys.getenv("DOT_MM", "0.8")), panel_mm = 21) {
  br <- seq(0, ytop, by = ytop * dot_mm / panel_mm)
  idx <- findInterval(v, br, rightmost.closed = TRUE)
  k <- max(table(idx))
  step <- if (k > 1) half / ((k - 1) / 2) else 0
  # the slots of a row are symmetric about the centre; the values are dealt into them from the
  # middle outwards, and the side that gets the first of a tied pair alternates row by row, so
  # neither a slope nor a one-sided lean can build up
  place <- function(n, flip) { p <- seq_len(n) - (n + 1) / 2; p[order(abs(p), if (flip) p else -p)] }
  off <- numeric(length(v))
  for (b in unique(idx)) {
    i <- which(idx == b); i <- i[order(v[i])]
    off[i] <- place(length(i), b %% 2 == 0) * step
  }
  off
}

Y_MAX <- as.numeric(Sys.getenv("Y_MAX", "56"))
centre <- setNames(seq_along(CLASS), CLASS)
d[, base := centre[as.character(class)] + ifelse(group == GROUPS[1], -DODGE, DODGE)]
d[, xpos := base + swarm(value, Y_MAX), by = .(class, group)]
summ[, xpos := centre[as.character(class)] + ifelse(group == GROUPS[1], -DODGE, DODGE)]
# all three star brackets share one height, just above the tallest dot in the panel (user)
brk <- d[, .(y = max(d$value) * 1.06), by = class]
brk[, `:=`(x = centre[as.character(class)] - DODGE, xend = centre[as.character(class)] + DODGE,
           lab = vapply(tt$p_adj[match(class, tt$class)], star_lab, ""))]

p <- ggplot(d, aes(xpos, value)) +
  geom_point(aes(fill = group, colour = group), shape = 21, size = DOT, stroke = lw(0.35)) +
  geom_errorbar(data = summ, aes(xpos, ymin = mean - sem, ymax = mean + sem), inherit.aes = FALSE,
                width = 0.20, linewidth = lw(LINE_PT), colour = BAR) +
  geom_errorbar(data = summ, aes(xpos, ymin = mean, ymax = mean), inherit.aes = FALSE,
                width = 0.32, linewidth = lw(LINE_PT * 2), colour = MEAN) +
  geom_segment(data = brk, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
               linewidth = lw(LINE_PT)) +
  geom_text(data = brk, aes(x = (x + xend) / 2, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.3, family = STAR_FONT, size = pt(STAR_PT)) +
  # the x axis as a segment, exactly the panel width: the theme's own line adds a 0.1 mm end cap,
  # and this panel shares a row with the Sholl panels, which draw theirs the same way (user)
  annotate("segment", x = 0.4, xend = length(CLASS) + 0.6, y = 0, yend = 0, linewidth = lw(LINE_PT)) +
  scale_fill_manual(values = scales::alpha(FILL, DOT_ALPHA), name = NULL,
                    guide = guide_legend(override.aes = list(size = 1.1, stroke = lw(0.35)))) +
  scale_colour_manual(values = EDGE, guide = "none") +
  scale_x_continuous(breaks = centre, labels = names(centre), limits = c(0.4, length(CLASS) + 0.6),
                     expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 40, 20), limits = c(0, Y_MAX), expand = c(0, 0)) +
  # clip = "off" so the x-axis segment, which sits exactly on the panel bottom edge, is drawn
  # at full thickness: with clipping on, half its stroke is cut away and the axis comes out
  # thinner than the y axis and than the Sholl panels beside it (user)
  coord_cartesian(clip = "off") +
  labs(x = NULL, y = Y_TITLE) +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(size = FONT_PT, colour = "black",
                                    margin = margin(r = 0.5, unit = "mm")),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.line.x = element_blank(),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        # 45 degrees, as the other per-neuron panels (user)
        axis.text.x = element_text(size = FONT_PT, colour = "black", angle = 45, hjust = 1, vjust = 1),
        # the top strip was mostly empty, so the key sits in the free corner of the panel (user)
        legend.position = if (LEGEND == "inside") "inside" else "top",
        legend.position.inside = c(1, 1),
        # above the panel, centred on the panel (user)
        legend.justification = if (LEGEND == "inside") c(1, 1) else "center",
        legend.direction = "horizontal",
        legend.background = element_blank(), legend.margin = margin(0, 0, 0.5, 0, "mm"),
        legend.key.width = unit(2.2, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.key.spacing.x = unit(1.2, "mm"), legend.box.spacing = unit(0.8, "mm"),
        legend.text = element_text(size = FONT_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        plot.margin = margin(1.5, 1.5, 0.8, 0.5, "mm"))

# This panel shares a figure row with the two Sholl panels, so its x axis must have the same length
# and sit at the same place on the page (user). Pass 1 with GEOM_ONLY=1 prints the geometry measured
# on the output device; pass 2 gets the common target as ALIGN_LEFT / ALIGN_RIGHT. row_align.R runs
# both passes over the whole row.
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

name <- sprintf("Spine_vitro_%s_%gx%gmm%s", paste(GROUPS, collapse = "_"), FIG_W, FIG_H,
                if (LEGEND == "inside") "_legendinside" else "")
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
fwrite(merge(summ[, .(class, group, n, mean, sem)], tt, by = "class")[order(class, group)],
       file.path(OUT, "spine_stats.csv"))
