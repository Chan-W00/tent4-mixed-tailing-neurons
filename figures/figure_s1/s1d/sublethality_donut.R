# Sub-lethality of the Tent4a/b knockout lines (Figure S1): observed genotypes at weaning against
# the Mendelian expectation, as two donuts.
# Input (read only): sub-lethality_12p5.prism and sub-lethality_50.prism - Prism "parts of whole"
#   sheets; the counts sit in data/tables/<uid>/data.csv as label,count.
#     12.5 % cross: WT 109, Tent4a cKO 21, Tent4b cKO 18, Tent4a/b dCKO 8   (total 156)
#     50 %   cross: WT 28, Tent4a/b dCKO 14                                  (total 42)
# Statistics: chi-square goodness of fit against the expectation the title names - 5:1:1:1 for the
#   12.5 % cross (each mutant genotype expected at 12.5 %) and 1:1 for the 50 % cross. This
#   reproduces the p values on the user's own version exactly (0.0390 and 0.0308).
# Style: as the other panels - Arial 7 pt, 0.5 pt lines; WT #E0E0E0, Tent4a cKO #B11225,
#   Tent4b cKO #196FB3 (the colours of the user's mouse graphics), Tent4a/b dCKO #7B2CBF.
# The percentages are written on the slices, so no per-slice legend is needed and the figure is much
# narrower than the user's Prism version (user).
# Output: png (600 dpi), svg, pdf (from the SVG) + sublethality_stats.csv.
# Usage: Rscript sublethality_donut.R [width_mm] [height_mm]   env: HOLE, PCT_PT, LEG_PT, OUTER_MM
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 42)[!is.na(c(args[1], 42))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
PCT_PT <- as.numeric(Sys.getenv("PCT_PT", "5.5"))     # the percentages written on the slices
# one decimal by default: two decimals ("13.46%") do not fit along the arc of a 13 % slice at
# this size, and the text gets cut (user wants the numbers on the pie)
PCT_FMT <- sprintf("%%.%sf%%%%", Sys.getenv("PCT_DIG", "1"))
CAP_PT <- as.numeric(Sys.getenv("CAP_PT", "5.5"))   # "Total = n" and the p value
LEG_PT <- as.numeric(Sys.getenv("LEG_PT", "5.5"))
# hole / outer measured on the user's own version (70 px outer, 32 px hole): 0.46
HOLE <- as.numeric(Sys.getenv("HOLE", "0.46"))
# X_MAX (the half-width of the drawing area in pie radii) is computed below from the measured
# label width; set the env var to override it
# Every label sits outside the ring by default. Inside labels were tried twice and dropped: a
# horizontal one runs over its own slice and, in the slice colour, vanishes; a rotated one is longer
# than the arc of a 13 % slice, so its white ends spill onto the white background and vanish there.
INSIDE_MIN <- as.numeric(Sys.getenv("INSIDE_MIN", "101"))   # below this %, label outside
LAB_R <- as.numeric(Sys.getenv("LAB_R", "1.10"))    # label anchor, clear of the ring (user)
MIN_GAP <- as.numeric(Sys.getenv("MIN_GAP", "30"))  # degrees between label anchors
# The 5.1 % slice sits right at 12 o'clock, so the automatic spread leaves its label on the upper
# LEFT among the others; sent to the upper right instead (user). Degrees counter-clockwise from
# 3 o'clock, so 90 is straight up.
ANGLE_FIX <- list("Expected 12.5%" = c("Tent4a/b dCKO" = 62))
# ... and further out than the rest, or its text sits on the rim (user)
RAD_FIX <- list("Expected 12.5%" = c("Tent4a/b dCKO" = 1.34))
SKIP_LABEL <- list()   # nothing held back
OUTER_MM <- as.numeric(Sys.getenv("OUTER_MM", "0.6"))
# The legend band is built exactly like the one in qpcr_ko_validation.R, so the two panels of this
# figure row show the legend at the same height (user): two rows of LEG_PT text plus one row gap.
LEG_ROWS <- as.numeric(Sys.getenv("LEG_ROWS", "2"))
LEG_VGAP <- as.numeric(Sys.getenv("LEG_VGAP", "0.9"))
KEY_SCALE <- as.numeric(Sys.getenv("KEY_SCALE", "0.75"))
LEG_MM <- as.numeric(Sys.getenv("LEG_MM",
  sprintf("%f", LEG_PT / 6 * 2.6 * LEG_ROWS + LEG_VGAP * (LEG_ROWS - 1))))
lw <- function(x) x / (.pt * 0.75)

LEVELS <- c("WT", "Tent4a cKO", "Tent4b cKO", "Tent4a/b dCKO")
FILL <- setNames(c("#E0E0E0", "#B11225", "#196FB3", "#7B2CBF"), LEVELS)
EDGE <- setNames(rep("black", 4), LEVELS)   # inner and outer rim black throughout (user)
# the legend names the genotypes with the gene part in italics
LEG_LAB <- c("WT", expression(italic("Tent4a")~"cKO"), expression(italic("Tent4b")~"cKO"),
             expression(italic("Tent4a/b")~"dCKO"))

PANELS <- list(
  list(file = "sub-lethality_12p5.prism", title = "Expected 12.5%", expected = c(5, 1, 1, 1)),
  list(file = "sub-lethality_50.prism",   title = "Expected 50%",   expected = c(1, 1)))

read_counts <- function(file) {
  tmp <- file.path(tempdir(), sub("[.]prism$", "", file))
  unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
  unzip(file.path(HERE, file), exdir = tmp)
  csv <- list.files(file.path(tmp, "data", "tables"), "data.csv$", recursive = TRUE, full.names = TRUE)[1]
  x <- fread(csv, header = FALSE, na.strings = c("", "NA"))
  x <- x[!is.na(V1) & !is.na(V2)]
  data.table(label = x$V1, n = as.integer(x$V2))
}

build <- function(cfg) {
  d <- read_counts(cfg$file)
  stopifnot(all(d$label %in% LEVELS))
  d[, label := factor(label, LEVELS[LEVELS %in% label])]
  tot <- sum(d$n)
  p <- chisq.test(d$n, p = cfg$expected / sum(cfg$expected))$p.value
  d[, pct := n / tot * 100]
  cat(sprintf("%-22s n = %3d | %s | chi-square vs %s  p = %.4f\n", gsub("
", " ", cfg$title), tot,
              paste(sprintf("%s %d (%.2f%%)", d$label, d$n, d$pct), collapse = ", "),
              paste(cfg$expected, collapse = ":"), p))
  d[, `:=`(ymax = cumsum(pct), ymin = cumsum(pct) - pct)]
  d[, ymid := (ymin + ymax) / 2]
  # A horizontal label just outside the ring runs back over its own slice and, in the slice colour,
  # disappears. Anchor it at the ring edge and justify it away from the centre instead: text on the
  # left half grows left, text on the right half grows right (user's labels were being swallowed).
  # inside labels follow the arc: 12 o'clock is 0, angles run clockwise; flip the ones that would
  # come out upside down
  d[, rot := 90 - 360 * ymid / 100]
  d[, rot := ifelse(rot < -90, rot + 180, rot)]
  list(data = d, total = tot, p = p, title = cfg$title)
}

# The donut is drawn in Cartesian coordinates rather than with coord_polar: in polar coordinates a
# leader line is bent into an arc and a label cannot be moved away from its slice, so the labels of
# the three small slices could not be spread out (user).
# Angles run clockwise from 12 o'clock, as Prism draws them.
ang <- function(f) 90 - 360 * f / 100          # f in % of the circle -> degrees
xy <- function(r, a) list(x = r * cos(a * pi / 180), y = r * sin(a * pi / 180))

slice_poly <- function(r_in, r_out, a0, a1, n = 60) {
  a <- seq(a0, a1, length.out = n)
  data.frame(x = c(r_out * cos(a * pi / 180), rev(r_in * cos(a * pi / 180))),
             y = c(r_out * sin(a * pi / 180), rev(r_in * sin(a * pi / 180))))
}

# push the label angles apart, keeping their order, so they sit evenly around the pie (user)
spread <- function(a, gap) {
  o <- order(a, decreasing = TRUE); a <- a[o]          # clockwise order
  for (i in seq_along(a)[-1]) if (a[i - 1] - a[i] < gap) a[i] <- a[i - 1] - gap
  a[order(o)]
}

# where each label's text actually reaches, in pie radii - a label near the top costs no horizontal
# room even if it is pushed far out, so this replaces the old worst-case allowance (user)
lab_geom <- function(b) {
  d <- copy(b$data)
  d[, amid := ang(ymid)]
  skip <- SKIP_LABEL[[b$title]]
  d <- d[if (is.null(skip)) TRUE else !(as.character(label) %in% skip)]
  fix <- ANGLE_FIX[[b$title]]; rfix <- RAD_FIX[[b$title]]
  d[, alab := spread(amid, MIN_GAP)]
  if (!is.null(fix)) for (nm in names(fix)) d[as.character(label) == nm, alab := fix[[nm]]]
  d[, rlab := LAB_R]
  if (!is.null(rfix)) for (nm in names(rfix)) d[as.character(label) == nm, rlab := rfix[[nm]]]
  d[, `:=`(lx = cos(alab * pi / 180), ly = sin(alab * pi / 180))]
  d[, anchor := rlab * lx]
  d[, hj := ifelse(lx < 0, 1, 0)]
  d
}

donut <- function(b) {
  d <- copy(b$data)
  d[, `:=`(a0 = ang(ymin), a1 = ang(ymax), amid = ang(ymid))]
  skip <- SKIP_LABEL[[b$title]]
  d[, show := if (is.null(skip)) TRUE else !(as.character(label) %in% skip)]
  # Each number sits on a short leader that runs straight out from its own slice, as in the version
  # the user picked; the angles are only pushed apart enough to keep the texts off each other.
  fix <- ANGLE_FIX[[b$title]]
  d[, alab := amid]
  d[show == TRUE, alab := spread(amid, MIN_GAP)]
  if (!is.null(fix)) for (nm in names(fix)) d[as.character(label) == nm, alab := fix[[nm]]]
  rfix <- RAD_FIX[[b$title]]
  d[, rlab := LAB_R]
  if (!is.null(rfix)) for (nm in names(rfix)) d[as.character(label) == nm, rlab := rfix[[nm]]]
  d[, `:=`(cx = cos(amid * pi / 180), cy = sin(amid * pi / 180),
           lx = cos(alab * pi / 180), ly = sin(alab * pi / 180))]
  poly <- rbindlist(lapply(seq_len(nrow(d)), function(i)
    data.table(slice_poly(HOLE, 1, d$a0[i], d$a1[i]), label = d$label[i])))
  lab <- data.table(x0 = 1.03 * d$cx, y0 = 1.03 * d$cy,
                    x1 = d$rlab * d$lx, y1 = d$rlab * d$ly,
                    hj = ifelse(d$lx < 0, 1, 0), txt = sprintf(PCT_FMT, d$pct))[d$show]
  lab[, xt := x1 + ifelse(hj == 1, -0.05, 0.05)]

  ggplot() +
    geom_polygon(data = poly, aes(x, y, fill = label, group = label),
                 colour = "black", linewidth = lw(LINE_PT)) +
    (if (!LABELS) NULL else
       geom_segment(data = lab, aes(x = x0, y = y0, xend = x1, yend = y1),
                    linewidth = lw(0.35), colour = "black")) +
    (if (!LABELS) NULL else
       geom_text(data = lab, aes(xt, y1, label = txt, hjust = hj), family = FONT,
                 size = PCT_PT / .pt, colour = "black")) +
    scale_fill_manual(values = FILL, drop = FALSE, limits = LEVELS, labels = LEG_LAB, name = NULL) +
    coord_fixed(xlim = c(-X_MAX, X_MAX), ylim = c(-Y_HALF, Y_HALF), clip = "off", expand = FALSE) +
    theme_void(base_size = FONT_PT, base_family = FONT) +
    theme(legend.position = "none", plot.margin = margin(0.3, 0.3, 0, 0.3, "mm"))
}

built <- lapply(PANELS, build)

# How much room the labels need, measured rather than guessed: the panel is coord_fixed, so a label
# of w mm costs 2*w*X_MAX/COL_MM data units, and X_MAX has to satisfy
#   LAB_R + pad + 2*w*X_MAX/COL_MM <= X_MAX
COL_MM <- FIG_W / length(PANELS) - 0.6
TXT_MM <- max(vapply(unlist(lapply(built, function(b) sprintf(PCT_FMT, b$data$pct))),
                     function(t) systemfonts::shape_string(t, family = FONT, size = PCT_PT,
                                                           res = 600)$metrics$width / 600 * 25.4, 0))
# LABELS=off drops the per-slice numbers, and then only the ring needs room, so the pie can grow
# until the height stops it (user).
LABELS <- !identical(Sys.getenv("LABELS", "on"), "off")
# The layout is frozen at the values the user settled on: adding or removing a label must not move
# the pie or the text. AUTO=1 goes back to sizing it from the labels.
X_MAX <- if (nzchar(Sys.getenv("X_MAX"))) as.numeric(Sys.getenv("X_MAX")) else
  if (!nzchar(Sys.getenv("AUTO"))) 2.60 else if (!LABELS) 1.06 else {
  g <- rbindlist(lapply(built, lab_geom), fill = TRUE)
  x <- 1.06                                       # fixed point: the text width depends on the radius
  for (k in 1:6) {
    tu <- TXT_MM / (COL_MM / (2 * x))             # text width in pie radii
    x <- max(1.06, max(abs(g$anchor + ifelse(g$hj == 1, -1, 1) * (tu + 0.05)))) * 1.02
  }
  x
}
R_MM <- COL_MM / (2 * X_MAX)                      # the pie radius the width allows
LAB_SP <- (PCT_PT / 72 * 25.4 * 1.35) / R_MM      # one text height, in pie radii
# Y_HALF can be pinned so that turning the labels off does not move the pie or resize it: the
# layout stays exactly as it was with them (user).
Y_HALF <- if (nzchar(Sys.getenv("Y_HALF"))) as.numeric(Sys.getenv("Y_HALF")) else
  if (!nzchar(Sys.getenv("AUTO"))) 1.666 else if (!LABELS) 1.06 else
  max(1.06, max(vapply(built, function(b) {
    sk <- SKIP_LABEL[[b$title]]
    n <- sum(if (is.null(sk)) rep(TRUE, nrow(b$data)) else !(as.character(b$data$label) %in% sk))
    (max(1, ceiling(n / 2)) + 0.5)
  }, 0)) * LAB_SP)
cat(sprintf("widest label %.2f mm in a %.1f mm column -> x range +-%.2f, pie radius %.2f mm
",
            TXT_MM, COL_MM, X_MAX, COL_MM / (2 * X_MAX)))
TITLE_MM <- as.numeric(Sys.getenv("TITLE_MM", "3.2"))   # one line, just the probability (user)
CAP_MM <- as.numeric(Sys.getenv("CAP_MM", "4.2"))   # the Total / p band, tight under the pies
# The pie takes whatever the width allows, or whatever is left of the height after the legend, the
# numbers, the title and two EQUAL gaps - whichever is smaller. The gaps are then set so that
# pie-numbers and numbers-title are the same (user).
GAP_MM <- as.numeric(Sys.getenv("GAP_MM", "1.6"))
H_FREE <- FIG_H - 2 * OUTER_MM - LEG_MM - CAP_MM - TITLE_MM
R_MM <- min(R_MM, (H_FREE - 2 * GAP_MM) / (2 * Y_HALF))
X_MAX <- COL_MM / (2 * R_MM)
PIE_MM <- 2 * Y_HALF * R_MM
# The gap above the numbers and the gap below them are set separately: equalising them pushed the
# numbers 1 mm down from where the user wants them (measured against their reference).
GAP <- as.numeric(Sys.getenv("GAP_PIE", "0.6"))     # pie -> numbers
GAP2 <- H_FREE - PIE_MM - GAP                       # numbers -> title
cat(sprintf("pie radius %.2f mm | legend %.2f, gap %.2f, pie %.2f, gap %.2f, numbers %.2f, gap %.2f, title %.2f
",
            R_MM, LEG_MM, 0, PIE_MM, GAP, CAP_MM, GAP2, TITLE_MM))

plots <- lapply(built, donut)

# the shared legend, taken from a plot that keeps it, then drawn once in a band at the bottom
leg <- local({
  q <- donut(built[[1]]) +
    theme(legend.position = "top", legend.direction = "horizontal",
          legend.key.width = unit(LEG_PT / 6 * 2.2 * KEY_SCALE, "mm"),
          legend.key.height = unit(LEG_PT / 6 * 2.2 * KEY_SCALE, "mm"),
          legend.key.spacing.x = unit(1.4, "mm"), legend.key.spacing.y = unit(LEG_VGAP, "mm"),
          legend.margin = margin(0, 0, 0, 0, "mm"), legend.box.spacing = unit(0, "mm"),
          legend.text = element_text(size = LEG_PT, colour = "black", vjust = 0.5,
                                     margin = margin(l = 0.5, unit = "mm"))) +
    guides(fill = guide_legend(nrow = LEG_ROWS, byrow = TRUE,
                               override.aes = list(colour = unname(EDGE), linewidth = lw(LINE_PT))))
  ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 600)
  on.exit(dev.off()); g <- ggplotGrob(q)
  g$grobs[[grep("guide-box-top|guide-box", vapply(g$grobs, function(x) x$name, ""))[1]]]
})

# layout, top to bottom: the shared legend, the two donuts with their Total / p, then the two
# cross titles at the bottom (user)
# This panel is top-aligned with the qPCR panels of the same row, so its legend has to sit on the
# same line as theirs. The target is measured off the qPCR panel itself when it is there; LEG_DY is
# the correction, found by measuring this figure after a first pass (user).
ink_top <- function(f, h, band = 8) {
  if (!file.exists(f)) return(NA_real_)
  a <- png::readPNG(f)
  g <- a[, , 1] * 0.3 + a[, , 2] * 0.59 + a[, , 3] * 0.11
  lim <- max(2, round(nrow(g) * band / h))
  r <- which(rowSums(g[seq_len(lim), ] < 0.95) > 0)
  if (!length(r)) NA_real_ else (min(r) - 1) / nrow(g) * h
}
QPCR_PNG <- file.path(HERE, "png", "FigS1_qPCR_Tent4a_cKO_20x35mm.png")
LEG_TOP <- as.numeric(Sys.getenv("LEG_TOP", "NA"))
if (is.na(LEG_TOP)) LEG_TOP <- ink_top(QPCR_PNG, 35)
LEG_DY <- as.numeric(Sys.getenv("LEG_DY", "0"))
render <- function(open) {
  open()
  grid::pushViewport(grid::viewport(y = grid::unit(1, "npc") -
                                        grid::unit(OUTER_MM + LEG_DY + LEG_MM / 2, "mm"),
                                    height = grid::unit(LEG_MM, "mm")))
  grid::grid.draw(leg); grid::popViewport()
  # The legend stays pinned at the top (it has to line up with the qPCR panel of this row); the
  # slack that is left over is then shared equally between legend-pie, pie-numbers and
  # numbers-title, so the pie sits in the middle and the title at the foot (user).
  top <- grid::unit(1, "npc") - grid::unit(OUTER_MM + LEG_MM, "mm")
  grid::pushViewport(grid::viewport(y = top, just = "top", height = grid::unit(PIE_MM, "mm")))
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(1, length(plots))))
  for (i in seq_along(plots)) {
    grid::pushViewport(grid::viewport(layout.pos.col = i, layout.pos.row = 1))
    grid::grid.draw(ggplotGrob(plots[[i]])); grid::popViewport()
  }
  grid::popViewport(2)
  band <- function(off, h, f) {
    grid::pushViewport(grid::viewport(y = top - grid::unit(off, "mm"), just = "top",
                                      height = grid::unit(h, "mm"),
                                      layout = grid::grid.layout(1, length(built))))
    for (i in seq_along(built)) {
      grid::pushViewport(grid::viewport(layout.pos.col = i, layout.pos.row = 1))
      f(i); grid::popViewport()
    }
    grid::popViewport()
  }
  band(PIE_MM + GAP, CAP_MM, function(i)
    grid::grid.text(sprintf("Total = %d
p = %.4f", built[[i]]$total, built[[i]]$p),
                    gp = grid::gpar(fontfamily = FONT, fontsize = CAP_PT, lineheight = 1.05)))
  band(PIE_MM + GAP + CAP_MM + GAP2, TITLE_MM, function(i)
    grid::grid.text(built[[i]]$title, gp = grid::gpar(fontfamily = FONT, fontsize = FONT_PT)))
  dev.off()
}

name <- sprintf("FigS1_sublethality_donuts_%gx%gmm", FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(HERE, ext), recursive = TRUE, showWarnings = FALSE)
render(function() ragg::agg_png(file.path(HERE, "png", paste0(name, ".png")), width = FIG_W,
       height = FIG_H, units = "mm", res = 600, background = "white"))
render(function() svglite::svglite(file.path(HERE, "svg", paste0(name, ".svg")),
       width = FIG_W / 25.4, height = FIG_H / 25.4, system_fonts = list(sans = FONT), bg = "white"))
# second pass: put this legend on exactly the same line as the qPCR one
if (!is.na(LEG_TOP)) {
  got <- ink_top(file.path(HERE, "png", paste0(name, ".png")), FIG_H)
  cat(sprintf("legend ink top: qPCR %.2f mm, here %.2f mm -> shift %+.2f
", LEG_TOP, got, LEG_TOP - got))
  if (abs(LEG_TOP - got) > 0.03) {
    LEG_DY <- LEG_DY + (LEG_TOP - got)
    render(function() ragg::agg_png(file.path(HERE, "png", paste0(name, ".png")), width = FIG_W,
           height = FIG_H, units = "mm", res = 600, background = "white"))
    render(function() svglite::svglite(file.path(HERE, "svg", paste0(name, ".svg")),
           width = FIG_W / 25.4, height = FIG_H / 25.4, system_fonts = list(sans = FONT), bg = "white"))
    cat(sprintf("redrawn with LEG_DY = %+.2f mm, legend ink top now %.2f mm
", LEG_DY,
                ink_top(file.path(HERE, "png", paste0(name, ".png")), FIG_H)))
  }
}
rsvg::rsvg_pdf(file.path(HERE, "svg", paste0(name, ".svg")), file.path(HERE, "pdf", paste0(name, ".pdf")))

fwrite(rbindlist(lapply(built, function(b) b$data[, .(cross = b$title, genotype = label, n,
        percent = pct, total = b$total, chisq_p = b$p)])), file.path(HERE, "sublethality_stats.csv"))
