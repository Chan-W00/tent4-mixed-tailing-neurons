# mEPSC cumulative distributions with the per-cell means as an inset box plot (2026-10-08, user: "like the
# NL3 R704C figure, as a main-figure candidate"), 60 x 30 mm = two 30 x 30 panels.
#   main   cumulative fraction of event amplitude / inter-event interval, WT black, dCKO #7B2CBF
#          (curves from extract_cdf_from_pdf.py, 13 vs 13 cells); statistic = the co-author's neuron-label
#          permutation p (amplitude 0.593 ns, IEI 0.039 *), the pooled-event KS p is not drawn
#   inset  per-cell mean amplitude (pA) / frequency (Hz) from mepsc_amplitude.prism / mepsc_frequency.prism
#          (12 vs 12 cells, the same data as mepsc_scatter.R); Welch t as in the Prism sheets
#          (0.024 *, 0.046 *); box = style guide: #E0E0E0 / #7B2CBF, black outline, green #00FF00 median
#          (2.5 x line), no outlier marks, cells as small black dots; flat line + U+2731 star
# 2026-10-12: inset now 13 vs 13 by default (CELLS=13) = the cells of the curves; CELLS=12 draws the old Prism set.
# Usage: Rscript mepsc_cumulative_inset.R [width_mm 60] [height_mm 30]
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
PRISM_DIR <- dirname(HERE)
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- if (length(args) >= 1 && !is.na(args[1])) args[1] else 54
FIG_H <- if (length(args) >= 2 && !is.na(args[2])) args[2] else 30
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5; CURVE_PT <- 0.6
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"; STAT_PT <- 6   # every star and ns in the panel
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
COL <- c(WT = "#BDBDBD", dCKO = "#7B2CBF")   # curves: WT grey as the Figure 4 half-life CDF "Others" (user, 2026-10-08)
FILL <- c(WT = "#E0E0E0", dCKO = "#7B2CBF")
YTOP <- 1.20                                  # band above the curves for the KS label (inside the axes)
PANEL_MM <- as.numeric(Sys.getenv("PANEL_MM", "18.7"))   # axis box width the KS label spacing is computed for (printed below; keep in step)
STAR_KERN_MM <- 0.35                          # the Segoe star carries side bearing: pull it in so it sits inside ( )
KS_Y <- 1.09                                  # KS label baseline: clear of the curves, which top out at ~0.99 (user: give it room)
COMBO_LEG_GAP <- 1.81                         # combined figure: legend box spacing (see the combined block)
KS_X0_MM <- 0.8                               # KS label: start this far right of the y axis
KEY_W <- 2.6; KEY_H <- 1.5; KEY_BOX <- 1.0      # legend key: line through a 1.0 mm square (user, 2026-10-08)
star_of <- function(p) if (p < 1e-4) strrep(STAR, 4) else if (p < 1e-3) strrep(STAR, 3) else
  if (p < 0.01) strrep(STAR, 2) else if (p < 0.05) STAR else "ns"

# ---- data -----------------------------------------------------------------------------------------
d <- fread(file.path(HERE, "..", "data", "mepsc_cdf_extracted.csv"))
d[measure == "iei", x := x / 1000]
d[, genotype := factor(genotype, c("WT", "dCKO"))]
st <- as.data.table(readxl::read_excel(file.path(HERE, "..", "data", "Tentab dKO_HPC mEPSC_cumulative plot_statistics.xlsx")))
st[, measure := c(`Amplitude (pA)` = "amp", `IEI (ms)` = "iei")[measure]]
# where the two curves are furthest apart (KS D), from the curves themselves; must agree with the sheet's D
DBAR <- lapply(setNames(nm = c("amp", "iei")), function(m) {
  w <- d[measure == m & genotype == "WT"]; k <- d[measure == m & genotype == "dCKO"]
  xs <- sort(unique(c(w$x, k$x))); fw <- approx(w$x, w$cum_frac, xs, rule = 2)$y; fk <- approx(k$x, k$cum_frac, xs, rule = 2)$y
  i <- which.max(abs(fw - fk))
  stopifnot(abs(abs(fw[i] - fk[i]) - st[measure == m, KS_D]) < 0.005)
  list(x = xs[i], lo = min(fw[i], fk[i]), hi = max(fw[i], fk[i]), D = abs(fw[i] - fk[i]))
})
for (m in names(DBAR)) cat(sprintf("D bar %s: x %.3f, %.3f -> %.3f (D %.3f)\n", m, DBAR[[m]]$x, DBAR[[m]]$lo, DBAR[[m]]$hi, DBAR[[m]]$D))

read_prism2 <- function(file) {            # the two-column data sheet of a Prism archive (as mepsc_scatter.R)
  tmp <- file.path(tempdir(), sub("[.]prism$", "", basename(file)))
  unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
  unzip(file.path(PRISM_DIR, file), exdir = tmp)
  csvs <- list.files(file.path(tmp, "data", "tables"), pattern = "data.csv$", recursive = TRUE, full.names = TRUE)
  out <- NULL
  for (f in csvs) {
    x <- suppressWarnings(fread(f, header = FALSE, na.strings = c("", "NA")))
    if (ncol(x) == 2 && sum(!is.na(suppressWarnings(as.numeric(x[[1]])))) > 5) out <- x
  }
  stopifnot(!is.null(out))
  data.table(genotype = factor(rep(c("WT", "dCKO"), each = nrow(out)), c("WT", "dCKO")),
             value = c(suppressWarnings(as.numeric(out[[1]])), suppressWarnings(as.numeric(out[[2]]))))[!is.na(value)]
}
# CELLS=13 (default from 2026-10-12, user: "update the figure"): the 13 vs 13 per-cell means the user pasted
# (../mepsc_13cells/mepsc_13cells_2026-10-12.csv) - the SAME cells as the cumulative curves. CELLS=12 = the Prism
# files, which lack WT cell 2 (14.68 pA / 5.04 Hz) and dCKO cell 1 (18.77 pA).
CELLS <- Sys.getenv("CELLS", "13")
read13 <- function(col_wt, col_ko) {
  x <- fread(file.path(HERE, "..", "data", "mepsc_13cells_2026-10-12.csv"))
  data.table(genotype = factor(rep(c("WT", "dCKO"), each = nrow(x)), c("WT", "dCKO")), value = c(x[[col_wt]], x[[col_ko]]))
}
cells <- if (CELLS == "13") list(amp = read13("WT_amp_pA", "dCKO_amp_pA"), iei = read13("WT_freq_Hz", "dCKO_freq_Hz")) else
  list(amp = read_prism2("mepsc_amplitude.prism"), iei = read_prism2("mepsc_frequency.prism"))
welch <- sapply(cells, function(x) t.test(value ~ genotype, data = x)$p.value)
# Inset test (user, 2026-10-13, after Kim Seongbin's review): Shapiro-Wilk in each genotype; Welch only when BOTH pass
# (p >= 0.05), otherwise Mann-Whitney U (exact). 13 vs 13: amplitude and frequency both fail in >= 1 group -> MWU
# (frequency 0.072 ns, amplitude 0.050 ns). INSET_TEST=welch brings back the old Welch stars.
INSET_TEST <- Sys.getenv("INSET_TEST", "rule")
# INSET_STATS=0 (default; user, 2026-10-13, Kim Seongbin): no statistic on the inset - the inset only shows the per-neuron
# distribution; the test values stay in the stats csv
INSET_STATS <- Sys.getenv("INSET_STATS", "0") == "1"
shap <- sapply(cells, function(x) min(x[, shapiro.test(value)$p.value, by = genotype]$V1))
mwu <- sapply(cells, function(x) wilcox.test(value ~ genotype, data = x, exact = TRUE)$p.value)
inset_test <- if (INSET_TEST == "welch") setNames(rep("Welch", 2), names(cells)) else ifelse(shap >= 0.05, "Welch", "Mann-Whitney")
inset_p <- ifelse(inset_test == "Welch", welch, mwu)
stats <- data.table(measure = c("amp", "iei"),
                    cumulative = c("event amplitude", "inter-event interval"),
                    perm_p = st$neuronPerm_p[match(c("amp", "iei"), st$measure)],
                    inset = c("mean amplitude per cell", "frequency per cell"),
                    n_cells_cumulative = st$WT_n_cells[match(c("amp", "iei"), st$measure)],
                    n_cells_inset = sapply(cells, function(x) x[genotype == "WT", .N]),
                    shapiro_min_p = shap, welch_p = welch, mannwhitney_p = mwu, inset_test = inset_test, inset_p = inset_p)
stats[, `:=`(perm_drawn = sapply(perm_p, star_of), inset_drawn = sapply(inset_p, star_of))]
fwrite(stats, file.path(HERE, "mepsc_cumulative_inset_stats.csv")); print(stats)

# ---- theme --------------------------------------------------------------------------------------------
base <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(margin = margin(r = 0.6, unit = "mm")),
        axis.title.x = element_text(margin = margin(t = 0.5, unit = "mm")),
        axis.line = element_line(linewidth = lw(LINE_PT)),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(0.8, "mm"),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.7, unit = "mm")),
        legend.title = element_blank(), legend.background = element_blank(), legend.key = element_blank(),
        legend.key.width = unit(KEY_W, "mm"), legend.key.height = unit(KEY_H, "mm"),
        legend.key.spacing.y = unit(0.15, "mm"), legend.margin = margin(0, 0, 0, 0),
        # top margin: the one-line y title (22.2 mm) is a little longer than the panel
        plot.margin = margin(1.0, 2.2, 0.5, 0.5, "mm"))
ibase <- theme_classic(base_size = SMALL_PT, base_family = FONT) +
  theme(axis.text.y = element_text(size = SMALL_PT, colour = "black", margin = margin(r = 0.3, unit = "mm")),
        axis.title.y = element_text(size = SMALL_PT, colour = "black", margin = margin(r = 0.3, unit = "mm")),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank(),
        axis.line.x = element_blank(),
        axis.line.y = element_line(linewidth = lw(LINE_PT)),
        axis.ticks.y = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(0.6, "mm"),
        plot.background = element_blank(), panel.background = element_blank(),
        legend.position = "none", plot.margin = margin(0, 0, 0, 0))

# one statistic style for the whole panel (user, 2026-10-08): every star and every ns at STAT_PT
stat_text <- function(x, y, s, ...) annotate("text", x = x, y = y, label = s,
                                         family = if (grepl(paste0("^", STAR, "+$"), s)) STAR_FONT else FONT,
                                         size = pt(STAT_PT), colour = "black", ...)

# "KS D = 0.15 *": D in Arial, then the permutation star in Segoe UI Symbol (or ns in Arial), right-aligned
# at the right end of the band above the curves; widths measured so the two pieces abut
STAR_W_MM <- systemfonts::string_width(STAR, family = STAR_FONT, size = STAT_PT, res = 72) * 25.4 / 72
ks_label <- function(m, xmax) {
  # Cumulative statistic (user, 2026-10-13): the neuron-label permutation result, named by an abbreviation so it is not
  # read as a KS p (Kim Seongbin) - "Perm. ✱" / "Perm. ns" - back at the top-left of the band (placing it at the curves
  # looked odd). Spell out "Perm., neuron-label permutation test" in the legend. PERM_LAB env changes the abbreviation.
  s <- star_of(st[measure == m, neuronPerm_p]); y <- KS_Y; x0 <- xmax * KS_X0_MM / PANEL_MM
  ab <- Sys.getenv("PERM_LAB", "Perm.")
  if (s == "ns") return(stat_text(x0, y, paste(ab, "ns"), hjust = 0, vjust = 0))
  w <- function(t, fam) systemfonts::string_width(t, family = fam, size = STAT_PT, res = 72) * 25.4 / 72
  x_star <- x0 + xmax * (w(ab, FONT) + 0.6) / PANEL_MM
  list(stat_text(x0, y, ab, hjust = 0, vjust = 0), stat_text(x_star, y, s, hjust = 0, vjust = 0))
}

# legend key = the curve's line and the inset's box MERGED into one symbol (user, 2026-10-08): the line
# runs through a filled box, -[]-, so one key stands for the genotype in both the curves and the boxes
FILL_OF <- setNames(FILL, toupper(COL))
draw_key_linebox <- function(data, params, size) {
  col <- data$colour; fill <- FILL_OF[[toupper(col)]]
  grid::grobTree(
    grid::segmentsGrob(0, 0.5, 1, 0.5, gp = grid::gpar(col = col, lwd = data$linewidth * .pt, lineend = "butt")),
    grid::rectGrob(x = 0.5, y = 0.5, width = unit(KEY_BOX, "mm"), height = unit(KEY_BOX, "mm"),   # square (user)
                   gp = grid::gpar(fill = fill, col = "black", lwd = LINE_PT / 0.75)))   # 0.5 pt outline, as Figure 4
}
draw_key_ghost <- function(data, params, size) grid::nullGrob()   # C: same legend space, nothing drawn

# ---- inset: per-cell box plot ------------------------------------------------------------------------
inset <- function(m, ytop, brk, ylab) {
  x <- cells[[m]]
  # bar just above the highest whisker end (no outlier marks are drawn, so a cell beyond the whiskers must not
  # push the bar off the axis - with 13 cells WT 5.04 Hz and dCKO 18.77 pA lie beyond them)
  wtop <- x[, { q <- quantile(value, c(0.25, 0.75)); max(value[value <= q[2] + 1.5 * diff(q)]) }, by = genotype]$V1
  bar_y <- max(wtop) * 1.06
  ggplot(x, aes(as.integer(genotype), value)) +
    geom_boxplot(aes(group = genotype, fill = genotype), width = 0.65, outlier.shape = NA,
                 colour = "black", linewidth = lw(LINE_PT), median.linewidth = 0) +
    # green median drawn on its own (style guide: 2.5 x the base line); no cell dots (user: too busy)
    geom_segment(data = x[, .(m = median(value)), by = genotype],
                 aes(x = as.integer(genotype) - 0.325, xend = as.integer(genotype) + 0.325, y = m, yend = m),
                 inherit.aes = FALSE, colour = "#00FF00", linewidth = lw(LINE_PT * 2.5)) +
    (if (INSET_STATS) annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) else NULL) +
    (if (INSET_STATS) stat_text(1.5, bar_y, star_of(inset_p[[m]]), vjust = -0.3) else NULL) +
    scale_fill_manual(values = FILL, guide = "none") +
    # y range by the COORDINATE, not the scale: scale limits drop cells beyond ytop BEFORE the box statistics
    # are computed (13-cell set: 14.68 / 18.77 pA, 5.04 Hz) and the boxes would be wrong
    coord_cartesian(ylim = c(0, ytop), clip = "off") +
    scale_x_continuous(limits = c(0.45, 2.55), expand = c(0, 0)) +
    scale_y_continuous(breaks = brk, expand = c(0, 0)) +
    labs(y = ylab) + ibase
}

# ---- main: cumulative curves ----------------------------------------------------------------------
# Legend OUTSIDE the axes, one row above B's panel (user, 2026-10-08); C carries the same legend drawn
# invisibly ("ghost") so its axis box sits at exactly the same height as B's.
# The cumulative statistic (neuron-label permutation, ns included) sits at the lower left INSIDE the axes in
# both panels (user, 2026-10-08); the inset's statistic stays on its bar at the lower right.
main <- function(m, xmax, brk, xlab, ytitle, legend = c("show", "ghost", "none"), top_mm = 1.0) {
  legend <- match.arg(legend)
  ggplot(d[measure == m], aes(x, cum_frac, colour = genotype)) +
    geom_line(linewidth = lw(CURVE_PT), key_glyph = if (legend == "show") draw_key_linebox else draw_key_ghost) +
    # Cumulative statistic (user, 2026-10-08): "KS D = x" + the neuron-level permutation result, at the top
    # right INSIDE the axes in the band above the curves - the same place in both panels. No D bar (user:
    # it looked odd). D is the sheet's KS statistic (checked against the curves above); the star/ns is the
    # permutation p, never the pooled-event KS p.
    ks_label(m, xmax) +
    scale_colour_manual(values = COL, guide = if (legend == "none") "none" else "legend") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, YTOP), expand = FALSE) +   # clip on: the curves run past xmax
    scale_x_continuous(breaks = brk) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "", "1")) +   # 0.5: tick only, no label (user, 2026-10-12)
    labs(x = xlab, y = ytitle) + base +
    theme(legend.position = "top", legend.justification = c(0, 1), legend.location = "panel",
          legend.direction = "horizontal", legend.key.spacing.x = unit(2.0, "mm"),
          legend.box.spacing = unit(1.8, "mm"),          # legend clear of the panel (user, 2026-10-08: they touched)
          legend.text = element_text(size = SMALL_PT, margin = margin(l = 0.7, unit = "mm"),
                                     colour = if (legend == "show") "black" else NA),
          plot.margin = margin(top_mm, 2.2, 0.5, 0.5, "mm"))
}
# inset box: lower right, flush with the panel's right edge, its top below the plateau of both curves
IN <- list(left = 0.45, bottom = 0.08, right = 1.0, top = 0.66)   # panel npc; data y 1 sits at 1/YTOP
# IEI / frequency FIRST with the legend, amplitude second (user, 2026-10-08)
pa <- main("amp", 40, c(0, 20, 40), "Amplitude (pA)", NULL, legend = "ghost") +
  inset_element(inset("amp", 15, c(0, 5, 10, 15), "pA"), IN$left, IN$bottom, IN$right, IN$top, align_to = "panel")
pb <- main("iei", 6, c(0, 3, 6), "IEI (s)", "Cumulative fraction", legend = "show") +
  inset_element(inset("iei", 3, c(0, 1, 2, 3), "Hz"), IN$left, IN$bottom, IN$right, IN$top, align_to = "panel")
p <- (pb | pa) + plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))

for (e in c("png", "svg", "pdf")) dir.create(file.path(HERE, e), showWarnings = FALSE)
save3 <- function(pl, name, w, h) {
  ggsave(file.path(HERE, "png", paste0(name, ".png")), pl, width = w, height = h, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(HERE, "svg", paste0(name, ".svg")), pl, width = w, height = h, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(HERE, "svg", paste0(name, ".svg")), file.path(HERE, "pdf", paste0(name, ".pdf")))
  cat(sprintf("wrote %s (%.1f x %.1f mm)\n", name, w, h))
}

# SPLIT=1 (default, user 2026-10-08: they are two panels, B and C): each saved on its own with the SAME
# axis box (PANEL_W x the height that makes FIG_H), so the two line up when placed side by side; the
# outer width follows from what each panel carries (B: y title; C: none - it sits next to B).
SPLIT <- Sys.getenv("SPLIT", "1") == "1"
PANEL_W <- as.numeric(Sys.getenv("PANEL_W", NA))   # default: square axis box (user, 2026-10-08) = the solved height
C_YTITLE <- Sys.getenv("C_YTITLE", "1") == "1"   # default ON (user, 2026-10-08): every panel stands alone
C_LEGEND <- Sys.getenv("C_LEGEND", "show")          # show (default, user 2026-10-08) | ghost (space only)
if (SPLIT) {
  if (C_YTITLE) pa <- main("amp", 40, c(0, 20, 40), "Amplitude (pA)", "Cumulative fraction", legend = C_LEGEND) +   # C keeps its own legend (user, 2026-10-08: Cell-style separate panels)
    inset_element(inset("amp", 15, c(0, 5, 10, 15), "pA"), IN$left, IN$bottom, IN$right, IN$top, align_to = "panel")
  fixed <- function(pl, ph) pl + plot_layout(widths = unit(PANEL_W, "mm"), heights = unit(ph, "mm")) +
    plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0)))
  size_of <- function(pl) { g <- patchworkGrob(pl)
    c(sum(grid::convertWidth(g$widths, "mm", TRUE)), sum(grid::convertHeight(g$heights, "mm", TRUE))) }
  if (is.na(PANEL_W)) PANEL_W <- 18                               # any width will do to solve the height
  ph <- FIG_H - (size_of(fixed(pb, 20))[2] - 20)                 # axis height that gives FIG_H overall
  if (is.na(Sys.getenv("PANEL_W", NA))) PANEL_W <- ph            # square
  for (k in list(list(pb, "mEPSC_IEI_cumulative_inset_HPC"), list(pa, "mEPSC_Amplitude_cumulative_inset_HPC"))) {
    pl <- fixed(k[[1]], ph); s <- size_of(pl)
    save3(pl, sprintf("%s_%gx%gmm", k[[2]], round(s[1], 1), round(s[2], 1)), s[1], s[2])
  }
  cat(sprintf("axis box %.1f x %.1f mm in both\n", PANEL_W, ph))
  # the same two panels as ONE figure as well (user, 2026-10-08): same square axis boxes; C drops its y title,
  # which it shares with B
  pa_shared <- main("amp", 40, c(0, 20, 40), "Amplitude (pA)", NULL, legend = "none") +
    inset_element(inset("amp", 15, c(0, 5, 10, 15), "pA"), IN$left, IN$bottom, IN$right, IN$top, align_to = "panel")
  # legend centred over the WHOLE figure (user, 2026-10-08): B's legend is collected and placed on top of
  # the patchwork; C draws none
  # measured on the PNGs: the single panels have 1 mm above the legend and 1.86 mm legend-to-axis; the
  # combined figure gets the same (outer top margin 1 mm, COMBO_LEG_GAP)
  combo <- function(w) ((pb_c | pa_shared) + plot_layout(widths = unit(c(w, w), "mm"), heights = unit(w, "mm"),
                                                         guides = "collect") &
    # a figure-level legend sits above the panels' own top margins, so those go to 0 and the spacing is
    # set so the legend-to-axis gap matches the single panels (1.86 mm, measured)
    theme(legend.position = "top", legend.justification = "center", legend.location = "plot",
          legend.box.spacing = unit(COMBO_LEG_GAP, "mm"))) +
    # AFTER the '&': otherwise '&' overwrites the outer margin too and the legend touches the top edge
    plot_annotation(theme = theme(plot.margin = margin(1, 0, 0, 0, "mm")))
  # solve the square box for an outer height of FIG_H (should come out as the single panels' box)
  # the KS label spacing depends on the box width, so the panels are rebuilt for the solved box
  build_c <- function() {
    # top margin 0 set on the panels themselves: a plot.margin given with '&' also reaches the insets and
    # squeezes them
    pb_c <<- main("iei", 6, c(0, 3, 6), "IEI (s)", "Cumulative fraction", legend = "show", top_mm = 0) +
      inset_element(inset("iei", 3, c(0, 1, 2, 3), "Hz"), IN$left, IN$bottom, IN$right, IN$top, align_to = "panel")
    pa_shared <<- main("amp", 40, c(0, 20, 40), "Amplitude (pA)", NULL, legend = "none", top_mm = 0) +
      inset_element(inset("amp", 15, c(0, 5, 10, 15), "pA"), IN$left, IN$bottom, IN$right, IN$top, align_to = "panel")
  }
  PANEL_MM_SINGLE <- PANEL_MM
  build_c(); pw <- FIG_H - (size_of(combo(20))[2] - 20)
  PANEL_MM <- pw; build_c()
  pc <- combo(pw); s2 <- size_of(pc)
  PANEL_MM <- PANEL_MM_SINGLE
  cat(sprintf("combined: axis box %.1f x %.1f mm\n", pw, pw))
  save3(pc, sprintf("mEPSC_cumulative_inset_HPC_BC_%gx%gmm", round(s2[1], 1), round(s2[2], 1)), s2[1], s2[2])
} else {
  save3(p, sprintf("mEPSC_cumulative_inset_HPC_%gx%gmm", FIG_W, FIG_H), FIG_W, FIG_H)
}
