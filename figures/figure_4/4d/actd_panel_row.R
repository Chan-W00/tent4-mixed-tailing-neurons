# ActD decay as ONE row of panels sharing the axis titles and the legend (user, 2026-10-11).
# Genes: the four with a significant genotype difference (Ddn, Ncdn, Kifc2, Ppp1r9b) + Tbp, the negative control, set a
# little apart; Shank3 (ns) is left out (user: drop the genes without significance, keep the Tbp control).
# Data, fits and statistics are actd_decay.R's (evaluated up to its panels: same model, same stats CSV); each panel is
# drawn as there, except: one y scale for all panels, y tick labels and the y title on the first panel only, one x
# title under the row, one legend (inside the first panel).
# Output: ../png and ../pdf FigS4_ActD_row_<w>x<h>mm.*
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
src <- readLines(file.path(HERE, "actd_decay.R")); src <- src[seq_len(grep("^# ---- panels ----", src) - 1)]
eval(parse(text = src))                                 # sets the working directory to code/, reads, fits, writes stats
# genes left to right, the Tbp control last; Ppp1r9b taken out (user, 2026-10-11) - ROW=Ddn,Ncdn,Kifc2,Ppp1r9b,Tbp restores it
ROW <- strsplit(Sys.getenv("ROW", "Ddn,Ncdn,Kifc2,Tbp"), ",")[[1]]
stopifnot(all(ROW %in% GENES), all(stats[gene %in% setdiff(ROW, "Tbp"), p < 0.05]))
# 2026-10-11 (user): smaller ("needlessly big"), legend inside a panel, stars as the house ✱, dashed half-life line
PANEL_MM <- as.numeric(Sys.getenv("PANEL_MM", "15"))   # square axis area of each panel (was 20)
CTRL_GAP <- as.numeric(Sys.getenv("CTRL_GAP", "0"))    # extra space before the Tbp control, mm (2 read as uneven spacing: user, 0)
STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 5           # ✱ U+2731 as every other figure, 5 pt as the Fig 4L-N row (6 pt ran into the next panel); "ns" stays Arial 6 pt
HALF_COL <- "grey55"                                    # dashed line at 0.5 = half of the 0 h level
TITLE_IN <- Sys.getenv("TITLE_IN", "0") == "1"
Y_STEP <- as.numeric(Sys.getenv("Y_STEP", "0.5"))      # y tick step; 1 (0 / 1 / 2) when panels are short (40-mm-tall 3 + 2)
# Cre- in the house control colours (user, 2026-10-11; [[genotype-colours]]): curve and error bars #BDBDBD (a #E0E0E0
# line vanishes on white), dot fill #E0E0E0 with a black outline as every filled mark; Cre+ #7B2CBF throughout
LCOL <- c("Cre-" = "#BDBDBD", "Cre+" = "#7B2CBF")      # lines, error bars (overrides actd_decay.R's black)
PT_EDGE <- c("Cre-" = "black", "Cre+" = "#7B2CBF")     # dot outlines
YMAX <- max(1.25, ceiling(max(summ[gene %in% ROW, mean + sd]) / 0.25) * 0.25)

base_theme <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(1, "mm"),
        plot.title = element_text(size = FONT_PT, colour = "black", face = "italic", hjust = 0.5,
                                  margin = margin(0, 0, 1, 0, "mm")),
        legend.position = "right", legend.background = element_blank(), legend.key = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.4, unit = "mm")),
        legend.key.width = unit(2.6, "mm"), legend.key.height = unit(1.9, "mm"), legend.key.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"),
        panel.widths = unit(PANEL_MM, "mm"), panel.heights = unit(PANEL_MM, "mm"))
XLIM <- c(-0.6, 15.4); BR_X <- 13.15; BR_TICK <- 0.35
XLIM_NB <- c(-0.6, 12.8)                       # without the bracket the x axis needs no room right of 12 h
STAT_POS <- Sys.getenv("STAT_POS", "bottomleft")   # bottomleft (user, 2026-10-11, final) | title | bracket
panel <- function(g, first, right_pad, bottom = TRUE, legend = first) {   # first = left column
  s <- summ[gene == g]; st <- stats[gene == g]
  tt <- seq(0, 12, length.out = 200)
  cur <- rbind(data.table(geno = "Cre-", t = tt, y = exp(-st$k_neg * tt)), data.table(geno = "Cre+", t = tt, y = exp(-st$k_pos * tt)))
  br <- sort(c(exp(-st$k_neg * 12), exp(-st$k_pos * 12)))
  if (diff(br) < 0.08 * YMAX / 1.5) br <- mean(br) + c(-1, 1) * 0.04 * YMAX / 1.5
  star <- if (st$stars == "ns") "ns" else strrep("✱", nchar(st$stars))
  sfam <- if (star == "ns") FONT else STAR_FONT; ssize <- if (star == "ns") SMALL_PT else STAR_PT
  bracket <- STAT_POS == "bracket"
  ggplot() +
    # half-life reference: the level of 0.5 (each genotype starts at 1), drawn under the data
    annotate("segment", x = XLIM[1], xend = 12, y = 0.5, yend = 0.5, linetype = "22", linewidth = lw(0.35), colour = HALF_COL) +
    geom_line(data = cur, aes(t, y, colour = geno), linewidth = lw(LINE_PT * 1.2), key_glyph = "path") +
    geom_errorbar(data = s, aes(t, ymin = mean - sd, ymax = mean + sd, colour = geno), width = 0.7, linewidth = lw(0.35),
                  show.legend = FALSE) +
    geom_point(data = s, aes(t, mean, fill = geno), colour = unname(PT_EDGE[s$geno]), shape = 21, size = 1.1,
               stroke = lw(0.35), show.legend = FALSE) +
    # the statistic compares the whole curves (F test, shared vs genotype-specific k); where it is written:
    #   bracket    - a bracket joining the curves at 12 h (read as a 12-h comparison: user found it confusing)
    #   bottomleft - in the panel's empty lower-left corner
    #   title      - right under the gene name (as a subtitle)
    (if (bracket) list(
      annotate("segment", x = BR_X, xend = BR_X, y = br[1], yend = br[2], linewidth = lw(0.35)),
      annotate("segment", x = BR_X - BR_TICK, xend = BR_X, y = br, yend = br, linewidth = lw(0.35)),
      annotate("text", x = BR_X + 0.35, y = mean(br), label = star, hjust = 0, vjust = 0.5, family = sfam, size = ssize / .pt))
     else if (STAT_POS == "bottomleft")
      annotate("text", x = XLIM[1] + 0.6, y = 0.04 * YMAX, label = star, hjust = 0, vjust = 0, family = sfam, size = ssize / .pt)
     else NULL) +
    # TITLE_IN=1 (user, 2026-10-11): the gene name inside the panel, top right (y 1.25-2 is empty there), so the 40-mm
    # figure spends no row on titles and the panels get taller
    (if (TITLE_IN) annotate("text", x = (if (bracket) XLIM else XLIM_NB)[2] - 0.2, y = YMAX * 0.99, label = g, hjust = 1,
                            vjust = 1, family = FONT, fontface = "italic", size = FONT_PT / .pt) else NULL) +
    scale_colour_manual(values = LCOL, labels = c(expression(plain("Cre")^"-"), expression(plain("Cre")^"+"))) +
    scale_fill_manual(values = COL) +
    scale_x_continuous(breaks = c(0, 4, 8, 12)) +
    scale_y_continuous(breaks = seq(0, YMAX, Y_STEP), labels = function(b) sub("[.]0$", "", format(b))) +
    coord_cartesian(xlim = if (bracket) XLIM else XLIM_NB, ylim = c(0, YMAX), expand = FALSE, clip = "off") +
    labs(title = if (TITLE_IN) NULL else g, subtitle = if (STAT_POS == "title") star else NULL, x = "ActD (h)",
         y = if (first) "RNA level (a.u.)" else NULL) +
    base_theme +
    theme(plot.subtitle = element_text(family = sfam, size = ssize, colour = "black", hjust = 0.5,
                                       margin = margin(0, 0, 0.3, 0, "mm")),
          # title mode: gene name and star closer together so the row stays within 30 mm (user, 2026-10-11)
          plot.title = element_text(size = FONT_PT, colour = "black", face = "italic", hjust = 0.5,
                                    margin = margin(0, 0, if (STAT_POS == "title") 0.2 else 1, 0, "mm")),
          plot.margin = margin(1, right_pad, 1, if (first) 1 else 0.5, "mm"),
          axis.text.y = if (first) element_text(size = FONT_PT, colour = "black") else element_blank(),
          axis.text.x = if (bottom) element_text(size = FONT_PT, colour = "black") else element_blank(),
          # the one legend sits inside the first panel, top right: y 1.25-2 is empty in every panel
          legend.position = if (LEG_CELL) "right" else if (legend) "inside" else "none", legend.position.inside = c(0.98, 0.98),
          legend.justification = c(1, 1))
}
PAD <- if (STAT_POS == "bracket") 2 else 1.5   # 2 mm: room for the stars right of the bracket
# NCOL panels per row (NCOL=2 with four genes: 2 x 2, user 2026-10-11); y labels / title on the left column, x labels on
# the bottom row, both titles collected into one each, the legend in the first panel only
NCOL <- as.integer(Sys.getenv("NCOL", length(ROW))); NR <- ceiling(length(ROW) / NCOL)
# a grid with an empty cell (3 + 2): the legend goes there, framed (user, 2026-10-11) instead of inside the first panel
LEG_CELL <- NCOL * NR > length(ROW)
pl <- lapply(seq_along(ROW), function(i) {
  col <- (i - 1) %% NCOL + 1; rw <- (i - 1) %/% NCOL + 1
  panel(ROW[i], col == 1, if (NCOL == length(ROW) && i == length(ROW) - 1) PAD + CTRL_GAP else PAD,
        bottom = rw == NR || i + NCOL > length(ROW), legend = i == 1)
})
LEG_BOX <- theme(legend.background = element_rect(fill = NA, colour = "black", linewidth = lw(LINE_PT)),
                 legend.margin = margin(0.8, 1.2, 0.8, 1, "mm"), legend.justification = c(0.5, 0.5))
build <- function(pw, ph) wrap_plots(c(lapply(pl, function(q) q + theme(panel.widths = unit(pw, "mm"), panel.heights = unit(ph, "mm")) +
                                                (if (LEG_CELL) LEG_BOX else NULL)),
                                       if (LEG_CELL) list(guide_area()) else list()),
                                     ncol = NCOL) +
  plot_layout(axis_titles = "collect", guides = if (LEG_CELL) "collect" else "keep") +
  plot_annotation(theme = theme(plot.margin = margin(0.3, 0.5, 0.3, 0.3, "mm")))   # no extra outer white
size_of <- function(p) {   # fixed panels, so the figure has an absolute size: measure the gtable
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 72); on.exit(dev.off())
  g <- patchwork::patchworkGrob(p)
  c(sum(grid::convertWidth(g$widths, "mm", TRUE)), sum(grid::convertHeight(g$heights, "mm", TRUE)))
}
# FIG_W / FIG_H (user, 2026-10-11: the 2 x 2 at 63 x 40 mm): panel width and height solved separately so the figure is
# exactly that size (both are linear in the panel size); unset: square PANEL_MM panels and the figure's own size
FIG_W <- suppressWarnings(as.numeric(Sys.getenv("FIG_W", NA))); FIG_H <- suppressWarnings(as.numeric(Sys.getenv("FIG_H", NA)))
PW <- PH <- PANEL_MM
if (!is.na(FIG_W) && !is.na(FIG_H)) {
  a <- size_of(build(10, 10)); b <- size_of(build(20, 20))
  PW <- 10 + (FIG_W - a[1]) * 10 / (b[1] - a[1]); PH <- 10 + (FIG_H - a[2]) * 10 / (b[2] - a[2])
  cat(sprintf("panels %.2f x %.2f mm for a %g x %g mm figure\n", PW, PH, FIG_W, FIG_H))
}
# SQUARE=1 with FIG_W: square panels, their side solved from the width; the height follows (user, 2026-10-11)
if (Sys.getenv("SQUARE", "0") == "1" && !is.na(FIG_W)) {
  a <- size_of(build(10, 10)); b <- size_of(build(20, 20))
  PW <- PH <- 10 + (FIG_W - a[1]) * 10 / (b[1] - a[1]); FIG_H <- NA
  cat(sprintf("square panels %.2f mm for a %g mm wide figure\n", PW, FIG_W))
}
# SQUARE=1 with FIG_H only: square panels solved from the height, the width follows (user, 2026-10-11: height fixed at 40)
if (Sys.getenv("SQUARE", "0") == "1" && is.na(FIG_W) && !is.na(FIG_H)) {
  a <- size_of(build(10, 10)); b <- size_of(build(20, 20))
  PW <- PH <- 10 + (FIG_H - a[2]) * 10 / (b[2] - a[2])
  cat(sprintf("square panels %.2f mm for a %g mm tall figure\n", PW, FIG_H))
}
p <- build(PW, PH); s <- size_of(p)
W <- if (is.na(FIG_W)) ceiling(s[1] * 10) / 10 else FIG_W; H <- if (is.na(FIG_H)) ceiling(s[2] * 10) / 10 else FIG_H
nm <- sprintf("FigS4_ActD_%s_%s_%s%s_%gx%gmm", if (NR > 1) sprintf("%dx%d", NR, NCOL) else "row",
              paste(ROW, collapse = "-"), STAT_POS, if (TITLE_IN) "_namein" else "", W, H); OUT <- OUTDIR; SVG_DIR <- file.path(OUT, "svg")  # 2026-11-09: keep the svg, the archive adopts it
dir.create(SVG_DIR, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(nm, ".png")), p, width = W, height = H, units = "mm", dpi = 600, device = ragg::agg_png)
ggsave(file.path(SVG_DIR, paste0(nm, ".svg")), p, width = W, height = H, units = "mm", device = svglite::svglite,
       system_fonts = list(sans = FONT))
rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUT, "pdf", paste0(nm, ".pdf")))
cat("wrote", nm, "\n")
