# Human neurons, DMSO vs RG7834 RT-qPCR, one bar panel per gene (user, 2026-10-13). Data = the qPCR software export the
# user pasted (../qpcr_export.tsv; GAPDH = reference, not drawn): relative expression (DMSO = 1), its asymmetric error
# range and the exported P-value. The export has no replicates and no n, so - as the Figure S1 qPCR panels - bars with the
# exported error bars, no points, stars from the exported P (test as set in the qPCR software).
# Style as Figure S1 qPCR: 20 x 35 mm, 7 pt (legend / stars smaller), italic gene name, y ticks 0 and 1 (+ minor 0.5),
# DMSO #E0E0E0, RG7834 #7B2CBF, black outlines, y title "RNA level (a.u.)".
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path("..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
setwd(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
W <- 20; H <- as.numeric(Sys.getenv("H", "28"))
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 5.5; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"; pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
FILL <- c(DMSO = "#E0E0E0", RG7834 = "#7B2CBF")
# archive 2026-10-23: the export sits in the panel's data/ folder
d <- fread("../data/qpcr_export.tsv"); d[, Group := factor(Group, names(FILL))]
YTOP <- max(d$Upper); BR_Y <- YTOP + 0.06
stars <- function(p) if (is.na(p)) "" else if (p < 1e-4) strrep(STAR, 4) else if (p < 1e-3) strrep(STAR, 3) else if (p < 0.01) strrep(STAR, 2) else if (p < 0.05) STAR else "ns"
panel <- function(g) {
  x <- d[Target == g]; lab <- stars(x[Group == "RG7834", P])
  ggplot(x, aes(Group, Expression)) +
    geom_col(aes(fill = Group), width = 0.65, colour = "black", linewidth = lw(LINE_PT)) +
    geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.3, linewidth = lw(LINE_PT)) +
    annotate("segment", x = 1, xend = 2, y = BR_Y, yend = BR_Y, linewidth = lw(LINE_PT)) +
    annotate("text", x = 1.5, y = BR_Y, label = lab, vjust = if (lab == "ns") -0.4 else -0.3,
             family = if (lab == "ns") FONT else STAR_FONT, size = pt(SMALL_PT)) +
    scale_fill_manual(values = FILL, name = NULL) +
    # Y_HALF=1 (user 2026-10-20): 0.5 written as a labelled tick, not an unlabelled minor tick
    (if (Sys.getenv("Y_HALF") == "1") scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0))
     else scale_y_continuous(breaks = c(0, 1), minor_breaks = 0.5, guide = guide_axis(minor.ticks = TRUE), expand = c(0, 0))) +
    coord_cartesian(ylim = c(0, BR_Y + 0.22), clip = "off") +
    labs(title = g, x = NULL, y = "RNA level (a.u.)") +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(plot.title = element_text(face = "italic", size = FONT_PT, hjust = 0.5, margin = margin(0, 0, 0.5 + as.numeric(Sys.getenv("TITLE_UP", 0)), 0, "mm")),   # TITLE_UP: gene name further above the panel
          axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
          # X_TICKS=1 (user 2026-10-20): tick marks under the bars, no labels
          axis.text.x = element_blank(), axis.ticks.x = if (Sys.getenv("X_TICKS") == "1") element_line(linewidth = lw(LINE_PT)) else element_blank(),
          axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(1, "mm"), axis.minor.ticks.length = unit(0.6, "mm"),
          legend.position = "bottom", legend.direction = "vertical", legend.text = element_text(size = FONT_PT),   # legend text 7 pt like the rest (user, 2026-10-13)
          legend.key.width = unit(2.4, "mm"), legend.key.height = unit(2.4, "mm"),   # square keys (user) legend.key.spacing.y = unit(0.4, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1, "mm"),
          plot.margin = margin(0.6, 0.6, 0.6, 0.6, "mm"))
}
SVG <- tempfile(fileext = ".svg")
for (g in unique(d[Target != "GAPDH", Target])) {
  p <- panel(g); nm <- sprintf("hN_RG7834_qPCR_%s_%gx%gmm", g, W, H)
  ggsave(file.path(OUTR, "png", paste0(nm, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(SVG, p, width = W, height = H, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(SVG, file.path(OUTR, "pdf", paste0(nm, ".pdf")))
}
ragg::agg_png(file.path(OUTR, "png", "_preview.png"), width = 6 * 21, height = H + 1, units = "mm", res = 300, background = "white")
grid::grid.newpage(); gs <- unique(d$Target)
for (i in seq_along(gs)) grid::grid.raster(png::readPNG(sprintf(file.path(OUTR, "png", "hN_RG7834_qPCR_%s_%gx%gmm.png"), gs[i], W, H)),
  x = grid::unit((i - 0.5) * 21, "mm"), width = grid::unit(20, "mm"), height = grid::unit(H, "mm"))
invisible(dev.off()); cat("done\n")

# 2 x 3 grid (user, 2026-10-13): three per row, TBP last; each panel keeps its own axes, one shared legend at the bottom
ORDER <- strsplit(Sys.getenv("ORDER", "DDN,KCTD13,NCDN,PPP1R9B,THRA,TBP"), ",")[[1]]
ROW_GAP <- as.numeric(Sys.getenv("ROW_GAP", "3"))   # extra mm above the second row (user: rows further apart)
NR <- ceiling(length(ORDER) / 3)
# YT_FIRST=1 (user 2026-10-20): the y title only on the first panel of each row; the others keep axis and tick labels
YTF <- Sys.getenv("YT_FIRST") == "1"
grid_p <- patchwork::wrap_plots(lapply(seq_along(ORDER), function(i) panel(ORDER[i]) +
            (if (i > 3) theme(plot.margin = margin(0.6 + ROW_GAP, 0.6, 0.6, 0.6, "mm")) else NULL) +
            (if (YTF && (i - 1) %% 3 != 0) labs(y = NULL) else NULL) +
            # YNUM_FIRST=1 (user 2026-10-20): tick numbers on the first panel of a row only; the others keep their ticks
            (if (Sys.getenv("YNUM_FIRST") == "1" && (i - 1) %% 3 != 0) theme(axis.text.y = element_blank()) else NULL)), ncol = 3) +
  # TITLE_FIT=1 (user, 2026-10-29): column widths proportional to the GENE NAME widths instead of equal
  # thirds. The names are centred on their own column, so with equal columns the gap between two names is
  # (column pitch - name width) and the widest name sets the tightest gap: at 41 mm KCTD13|NCDN cleared
  # 1.95 mm while NCDN|PPP1R9B had only 1.02. Widening the margins does nothing - the title is centred on
  # the panel, so symmetric margins move it not at all. Giving each column the width its name needs
  # spends the same total width and evens the gaps out. The bars are then not all the same width, which
  # is fine here: every panel has its own y axis and nothing is compared across panels by bar size.
  patchwork::plot_layout(guides = "collect",
    widths = if (Sys.getenv("TITLE_FIT") == "1" && NR == 1)
      sapply(ORDER, function(g) as.numeric(systemfonts::string_width(g, family = FONT, italic = TRUE, size = FONT_PT)))
    else 1) & theme(legend.position = Sys.getenv("LEG_POS", "bottom"), legend.direction = "horizontal",   # LEG_POS=top (user 2026-10-20)
                                                     legend.key.spacing.x = unit(1.5, "mm"),
                                                     # LEG_SP: mm between the panels and the legend (user 2026-10-20: closer)
                                                     legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_SP", 1)), "mm"))
# LEG_ABOVE=<mm> (user 2026-10-20: legend on top): the legend is cut out and stacked in a strip that tall ABOVE the gene
# names - a plain legend.position = "top" put it between the names and the bars
LA <- suppressWarnings(as.numeric(Sys.getenv("LEG_ABOVE", NA)))
if (!is.na(LA)) {
  leg <- cowplot::get_plot_component(panel(ORDER[1]) + theme(legend.position = "top", legend.direction = "horizontal",
                                                            legend.key.spacing.x = unit(3, "mm"), legend.box.spacing = unit(0, "mm"), legend.justification = "center", legend.location = "plot",
                                                            legend.text = element_text(size = FONT_PT, margin = margin(l = 0.6, r = 1.2, unit = "mm"))),
                                     "guide-box-top")
  # TOP_PAD (mm): white between the legend strip and the gene names, so this panel's axes line up with Fig 6I
  TP <- as.numeric(Sys.getenv("TOP_PAD", 0))
  GH0 <- as.numeric(Sys.getenv("GRID_H", "56")); GHT <- GH0 + LA + TP
  grid_p <- cowplot::ggdraw() + cowplot::draw_grob(leg, x = as.numeric(Sys.getenv("LEG_DX", 0)) / as.numeric(Sys.getenv("GRID_W", 3 * W)), y = (GH0 + TP) / GHT, width = 1, height = LA / GHT) +
    cowplot::draw_plot(grid_p & theme(legend.position = "none"), x = 0, y = 0, width = 1, height = GH0 / GHT)
  Sys.setenv(GRID_H = GHT)
}
GW <- as.numeric(Sys.getenv("GRID_W", 3 * W)); GH <- as.numeric(Sys.getenv("GRID_H", "56"))   # GRID_W: row width (user 2026-10-20, 6H beside 6I)
nm <- sprintf("hN_RG7834_qPCR_grid_%dx3_%gx%gmm", NR, GW, GH)
ggsave(file.path(OUTR, "png", paste0(nm, ".png")), grid_p, width = GW, height = GH, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(SVG, grid_p, width = GW, height = GH, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
# the SVG was written to a tempfile and discarded, so vector/ could only ever hold a PDF - but the
# archive's own rule is "every panel drawn by code is saved as SVG and PDF" (README). Keep it. (2026-10-29)
dir.create(file.path(OUTR, "svg"), showWarnings = FALSE, recursive = TRUE)
file.copy(SVG, file.path(OUTR, "svg", paste0(nm, ".svg")), overwrite = TRUE)
rsvg::rsvg_pdf(SVG, file.path(OUTR, "pdf", paste0(nm, ".pdf"))); cat("wrote", nm, "\n")
