# Knockout validation by RT-qPCR (Figure S1): Tent4a and Tent4b in cortex and hippocampus.
# Input (read only): qpcr_source/<tissue>_<gene>.tsv - the qPCR software's own export, pasted by the
#   user, one file per tissue x gene. Columns: Target, Biological Group, Control, Expression,
#   Exp. Lower Error Bar, Exp. Upper Error Bar, P-Value. The reference gene is Gapdh (its rows carry
#   no numbers) and the control group is the WT of that tissue, so WT is 1.000 by construction and
#   its P-Value is blank; the knockout row carries the p value of that comparison.
#   These tables replace cortex_ko_validation_qpcr.prism, whose numbers differ slightly (user).
# The error bars are the ones the software reports (asymmetric, from the log scale); the export has
#   no replicate values and no n, so the panel shows bars with those error bars, no individual
#   points, and the stars come from the exported P-Value.
# Style: as the other panels - Arial 7 pt, 0.5 pt lines, WT #E0E0E0 with a grey outline,
#   cKO #7B2CBF, stars U+2731 on the four-level scale.
# One panel per knockout line (user): Tent4a cKO and Tent4b cKO each get their own panel, and
# inside it the two tissues stand side by side, each knockout against its own WT.
# Output: png (600 dpi), svg, pdf (from the SVG) + qpcr_ko_validation_stats.csv.
# Usage: Rscript qpcr_ko_validation.R [width_mm] [height_mm]     env: Y_TITLE, BAR_W, DODGE, PCT
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
SRC <- file.path(HERE, "qpcr_source")
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 20)[!is.na(c(args[1], 20))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
STAR_PT <- as.numeric(Sys.getenv("STAR_PT", "5.5"))   # stars and the legend can go below the 7 pt
# axis text when the panel is narrow (user)
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
# Each gene has its own single knockout line: the comparison is Tent4a cKO vs WT and Tent4b cKO
# vs WT, done separately in cortex and hippocampus (user). It is NOT the double cKO, so the key
# says "cKO" and the gene on the x axis says which knockout it is.
GROUPS <- c("WT", "Tent4a cKO", "Tent4b cKO")   # one colour per knockout line (user)
# the two knockout lines take the colours of the user's mouse graphics
# (Research - Graphics/mouse_b11225.png and mouse_196fb3.png)
FILL <- setNames(c("#E0E0E0", "#B11225", "#196FB3"), GROUPS)
EDGE <- setNames(rep("black", 3), GROUPS)   # every bar outlined in black (user)
# SHORT=1 drops " cKO" from the keys - the only way the three keys fit one row at 30 mm; say in the
# figure legend that the coloured bars are the conditional knockouts (user)
LEG_LAB <- if (nzchar(Sys.getenv("SHORT"))) {
  c("WT", expression(italic("Tent4a")), expression(italic("Tent4b")))
} else c("WT", expression(italic("Tent4a")*" cKO"), expression(italic("Tent4b")*" cKO"))
GENES <- c("Tent4a", "Tent4b")
TISSUES <- list(cortex = "Cortex", hippocampus = "Hippocampus")   # file stem -> tissue name
# "Hippocampus" is 13 mm at 7 pt and collides with "Cortex" on a 30 mm panel, so the x axis uses
# the CTX / HIP of the RRHO2 panels; XLAB=full writes them out (user).
XLAB_SHORT <- !identical(Sys.getenv("XLAB"), "full")
XLAB <- if (XLAB_SHORT) c(Cortex = "CTX", Hippocampus = "HIP") else setNames(unlist(TISSUES), unlist(TISSUES))
Y_TITLE <- Sys.getenv("Y_TITLE", "RNA level (a.u.)")
BAR_W <- as.numeric(Sys.getenv("BAR_W", "0.30"))
DODGE <- as.numeric(Sys.getenv("DODGE", "0.20"))
# what is left in the knockout, written up the side of its bar (user)
PCT <- nzchar(Sys.getenv("PCT", "1"))
PCT_PT <- as.numeric(Sys.getenv("PCT_PT", "6"))
PCT_Y <- as.numeric(Sys.getenv("PCT_Y", "0.5"))   # the label is centred on this y (user)
Y_MAX <- as.numeric(Sys.getenv("Y_MAX", "1.45"))
LEG_PT <- as.numeric(Sys.getenv("LEG_PT", "5.5"))   # legend text, smaller than the axis text (user)
# Two rows (user, 2026-09-23): the keys stacked are 12 mm wide, so the legend still fits centred on
# the panel of a 20 mm figure, where one row (21.7 mm) would be cut off.
LEG_ROWS <- as.numeric(Sys.getenv("LEG_ROWS", "2"))
KEY_SCALE <- as.numeric(Sys.getenv("KEY_SCALE", "0.75"))   # legend swatch, 3/4 size (user)
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)

read_qpcr <- function(tissue, gene) {
  f <- file.path(SRC, sprintf("%s_%s.tsv", tissue, gene))
  stopifnot(file.exists(f))
  x <- fread(f, na.strings = c("", "N/A"))
  x <- x[Target == gene]                                  # drop the Gapdh reference rows
  ko <- x[is.na(Control)]; wt <- x[!is.na(Control)]        # the control group is marked "C"
  stopifnot(nrow(ko) == 1, nrow(wt) == 1)
  data.table(gene = gene, group = c("WT", paste(gene, "cKO")),
             mean = c(wt$Expression, ko$Expression),
             lo = c(wt$`Exp. Lower Error Bar`, ko$`Exp. Lower Error Bar`),
             hi = c(wt$`Exp. Upper Error Bar`, ko$`Exp. Upper Error Bar`),
             p = c(NA_real_, ko$`P-Value`))
}

draw_gene <- function(gene, bar_y) {
  d <- rbindlist(lapply(names(TISSUES), function(t) {
    x <- read_qpcr(t, gene); x[, tissue := TISSUES[[t]]][]
  }))
  KO <- paste(gene, "cKO")
  d[, `:=`(tissue = factor(tissue, unlist(TISSUES)), group = factor(group, c("WT", KO)))]
  centre <- setNames(seq_along(TISSUES), unlist(TISSUES))
  d[, xpos := centre[as.character(tissue)] + ifelse(group == "WT", -DODGE, DODGE)]
  for (i in seq_len(nrow(d))) cat(sprintf("%-11s %-11s %-11s %.5f (%.5f-%.5f)%s
", gene,
    as.character(d$tissue[i]), as.character(d$group[i]), d$mean[i], d$lo[i], d$hi[i],
    if (is.na(d$p[i])) "" else sprintf("  p = %.3g %s", d$p[i], stars(d$p[i]))))

  ko <- d[group == KO]                      # bar_y is passed in so every panel puts its stars at
                                            # the same height (user)
  br <- data.table(x = centre[as.character(ko$tissue)] - DODGE,
                   xend = centre[as.character(ko$tissue)] + DODGE, y = bar_y,
                   lab = vapply(ko$p, star_lab, ""))
  fills <- setNames(c(FILL[["WT"]], FILL[[KO]]), c("WT", KO))
  edges <- setNames(c(EDGE[["WT"]], EDGE[[KO]]), c("WT", KO))

  p <- ggplot(d, aes(xpos, mean, fill = group)) +
    geom_col(aes(colour = group), width = BAR_W, linewidth = lw(LINE_PT)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = BAR_W * 0.55,
                  linewidth = lw(LINE_PT), colour = "black") +
    # the x axis as a segment, exactly the panel width (the theme line adds an end cap)
    annotate("segment", x = 0.4, xend = length(TISSUES) + 0.6, y = 0, yend = 0,
             linewidth = lw(LINE_PT)) +
    geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
                 linewidth = lw(LINE_PT)) +
    geom_text(data = br, aes(x = (x + xend) / 2, y = y, label = lab), inherit.aes = FALSE,
              vjust = -0.3, family = STAR_FONT, size = STAR_PT / .pt) +
    # what is left in the knockout, written up the side of its bar and centred on PCT_Y
    (if (!PCT) NULL else geom_text(data = ko, aes(xpos, PCT_Y, label = sprintf("%.1f%%", 100 * mean)),
                                   inherit.aes = FALSE, angle = 90, hjust = 0.5, vjust = 0.5,
                                   family = FONT, size = PCT_PT / .pt, colour = "black")) +
    scale_fill_manual(values = fills, name = NULL,
                      labels = if (nzchar(Sys.getenv("SHORT"))) c("WT", "cKO")
                               else c("WT", bquote(italic(.(gene)) ~ "cKO")),
                      guide = guide_legend(nrow = LEG_ROWS,
                                           override.aes = list(colour = unname(edges),
                                                               linewidth = lw(LINE_PT)))) +
    scale_colour_manual(values = edges, guide = "none") +
    scale_x_continuous(breaks = centre, labels = unname(XLAB[names(centre)]),
                       limits = c(0.4, length(TISSUES) + 0.6), expand = c(0, 0)) +
    # only 0 and 1 are labelled, 0.5 is an unlabelled minor tick
    scale_y_continuous(breaks = c(0, 1), minor_breaks = 0.5, limits = c(0, Y_MAX), expand = c(0, 0),
                       guide = guide_axis(minor.ticks = TRUE)) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = Y_TITLE, title = NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
          # 45 degrees, as the other panels of the set (user)
          axis.text.x = element_text(size = FONT_PT, colour = "black", angle = 45,
                                     hjust = 1, vjust = 1),
          axis.title.y = element_text(size = FONT_PT, colour = "black",
                                      margin = margin(r = 0.5, unit = "mm")),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.line.x = element_blank(),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"), axis.minor.ticks.length = rel(0.5),
          legend.position = "top", legend.justification = "center", legend.direction = "horizontal",
          legend.background = element_blank(), legend.margin = margin(0, 0, 0.5, 0, "mm"),
          legend.key.width = unit(LEG_PT / 6 * 2.2 * KEY_SCALE, "mm"),
          legend.key.height = unit(LEG_PT / 6 * 2.2 * KEY_SCALE, "mm"),
          # room between the two legend rows (user)
          legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_VGAP", "0.9")), "mm"),
          legend.key.spacing.x = unit(as.numeric(Sys.getenv("LEG_GAP", "2")), "mm"),
          legend.box.spacing = unit(0.8, "mm"),
          legend.title = element_blank(),
          # the gap after a key's text: legend.key.spacing.x alone left the keys touching
          legend.text = element_text(size = LEG_PT, colour = "black",
                                     vjust = 0.5,
                                     margin = margin(l = 0.5, r = 0, t = 0, b = 0, unit = "mm")),
          plot.margin = margin(1.5, 1.5, 0.8, 0.5, "mm"))
  # ggplot draws the title above a top legend, so the two touched while the title sat far from the
  # panel. The legend is lifted out and drawn in a band reserved at the top of the plot margin.
  # patchwork was used for this at first, but wrap_elements() claims the legend grob's own width -
  # which is wider than the figure - and centres the plot row inside it, wasting 3.4 mm on the left
  # and 2.4 mm on the right (user spotted the empty strip). Drawing with grid avoids that.
  LEG_MM <- as.numeric(Sys.getenv("LEG_MM",
    sprintf("%f", LEG_PT / 6 * 2.6 * LEG_ROWS + as.numeric(Sys.getenv("LEG_VGAP", "0.9")) * (LEG_ROWS - 1))))
  GAP_MM <- as.numeric(Sys.getenv("GAP_MM", "1.2"))        # between the legend band and the title
  # a small outer margin: the point of the grid composition was to drop the 3.4 mm that patchwork
  # wasted, not to run the ink into the edge of the page (user)
  OUTER_MM <- as.numeric(Sys.getenv("OUTER_MM", "0.6"))
  ttl <- p + ggtitle(bquote(italic(.(gene)))) +
    theme(legend.position = "none",
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5,
                                    margin = margin(b = 0, unit = "mm")),   # tight to the panel
          plot.margin = margin(OUTER_MM + LEG_MM + GAP_MM, 1.5, 0.8, 0.5, "mm"))
  leg <- local({
    ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 600)
    on.exit(dev.off())
    g <- ggplotGrob(p)
    g$grobs[[grep("guide-box-top|guide-box", vapply(g$grobs, function(x) x$name, ""))[1]]]
  })
  geom <- local({
    ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 600)
    on.exit(dev.off())
    g <- ggplotGrob(ttl); pl <- g$layout[g$layout$name == "panel", ]
    c(left = sum(grid::convertWidth(g$widths[seq_len(pl$l - 1)], "mm", valueOnly = TRUE)),
      right = sum(grid::convertWidth(g$widths[seq(pl$r + 1, length(g$widths))], "mm", valueOnly = TRUE)))
  })
  pc <- (geom[["left"]] + (FIG_W - geom[["right"]])) / 2
  ink <- local({                       # where the legend actually draws, so it can be centred by ink
    f <- tempfile(fileext = ".png")
    ragg::agg_png(f, width = FIG_W, height = max(LEG_MM, 3), units = "mm", res = 600, background = "white")
    grid::grid.newpage(); grid::grid.draw(leg); dev.off()
    a <- png::readPNG(f)
    dark <- (a[, , 1] * 0.3 + a[, , 2] * 0.59 + a[, , 3] * 0.11) < 0.95
    cols <- which(colSums(dark) > 0)
    if (!length(cols)) c(NA, NA) else range(cols) / ncol(dark) * FIG_W
  })
  dx <- pc - mean(ink) + as.numeric(Sys.getenv("LEG_DX", "0"))
  room <- 2 * min(pc, FIG_W - pc)
  cat(sprintf("%s: panel centre %.2f | legend %.2f mm | shift %+.2f | room %.2f%s
", gene, pc,
              diff(ink), dx, room, if (diff(ink) > room) "  !! legend wider than the panel allows" else ""))

  render <- function(path, open) {
    open()
    grid::grid.draw(ggplotGrob(ttl))
    grid::pushViewport(grid::viewport(x = grid::unit(0.5 + dx / FIG_W, "npc"),
                                      y = grid::unit(1, "npc") - grid::unit(OUTER_MM + LEG_MM / 2, "mm"),
                                      height = grid::unit(LEG_MM, "mm")))
    grid::grid.draw(leg); grid::popViewport(); dev.off()
  }
  name <- sprintf("FigS1_qPCR_%s_cKO_%gx%gmm", gene, FIG_W, FIG_H)
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(HERE, ext), recursive = TRUE, showWarnings = FALSE)
  render(NULL, function() ragg::agg_png(file.path(HERE, "png", paste0(name, ".png")), width = FIG_W,
         height = FIG_H, units = "mm", res = 600, background = "white"))
  render(NULL, function() svglite::svglite(file.path(HERE, "svg", paste0(name, ".svg")),
         width = FIG_W / 25.4, height = FIG_H / 25.4, system_fonts = list(sans = FONT), bg = "white"))
  rsvg::rsvg_pdf(file.path(HERE, "svg", paste0(name, ".svg")), file.path(HERE, "pdf", paste0(name, ".pdf")))
  invisible(list(plot = p, data = d[, ko_line := KO][], name = name))
}

# one star height for the whole set: the tallest error bar anywhere plus 10 %
BAR_Y <- max(unlist(lapply(GENES, function(g)
  unlist(lapply(names(TISSUES), function(t) read_qpcr(t, g)$hi))))) * 1.10
cat(sprintf("stars drawn at y = %.3f in every panel
", BAR_Y))
res <- lapply(GENES, draw_gene, bar_y = BAR_Y)
# Second pass: the legend sits in its own patchwork row whose margins differ from the canvas it was
# measured on, so the first shift lands ~0.3 mm short. Measure the composed PNG and redraw once.
resid <- local({
  f <- file.path(HERE, "png", paste0(res[[1]]$name, ".png"))
  a <- png::readPNG(f); g <- a[, , 1] * 0.3 + a[, , 2] * 0.59 + a[, , 3] * 0.11
  dark <- g < 0.9; mm <- function(px) px / ncol(g) * FIG_W
  lc <- which(colSums(dark[seq_len(round(nrow(g) * 0.16)), ]) > 0)
  run <- function(v) { r <- rle(v); e <- cumsum(r$lengths); st <- e - r$lengths + 1
                       i <- which(r$values); j <- i[which.max(r$lengths[i])]; c(st[j], e[j]) }
  row <- which.max(apply(dark, 1, function(v) diff(run(v))))
  ax <- run(dark[row, ])
  mm(mean(ax)) - mm(mean(range(lc)))
})
cat(sprintf("legend centre off by %+.2f mm - redrawing with that correction
", resid))
if (abs(resid) > 0.03) {
  Sys.setenv(LEG_DX = as.character(as.numeric(Sys.getenv("LEG_DX", "0")) + resid))
  res <- lapply(GENES, draw_gene, bar_y = BAR_Y)
}
out <- rbindlist(lapply(res, `[[`, "data"))
fwrite(out[, .(ko_line, tissue, group, expression = mean, err_low = lo, err_high = hi, p_value = p,
               percent_of_WT = 100 * mean)], file.path(HERE, "qpcr_ko_validation_stats.csv"))
