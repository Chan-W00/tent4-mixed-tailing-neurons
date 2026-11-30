# Depth profiles in micrometres (from 15_depth_um.py): marker+ density in 50 um slices below the
# pia, pia at the top, one panel per marker, 26 x 40 mm - the same look as the bin profiles of
# 11_panels.R. Mean +- SEM of the mouse means (line + dot), every mouse a small dot. Only slices
# every mouse reaches are drawn (30-880 um). Welch per slice, Holm across slices: all ns, unmarked.
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- Sys.getenv("LAYER_OUT", file.path(HERE, "..", "_rebuild"))   # archive 2026-10-23: default was code/rebuilt
T <- file.path(ROOT, "tables"); OUT <- file.path(ROOT, "panels")
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
GROUPS <- c("WT", "dCKO")
FILL <- setNames(c("#E0E0E0", "#7B2CBF"), GROUPS); LINE <- setNames(c("black", "#7B2CBF"), GROUPS)
RING <- setNames(c("#9E9E9E", "#7B2CBF"), GROUPS)
lw <- function(x) x / (.pt * 0.75)
# BINS78=1 draws the ten 78 um bins over 0-780 um (the depth range of the representative images),
# with the genotype x depth interaction p (run 25_depth_anova.R first)
# BINS50=1 (adopted): fifteen 50 um bins over 0-750 um on the same 0-780 um axis, ticks 0/250/500/750
B50 <- Sys.getenv("BINS50") == "1"
B78 <- Sys.getenv("BINS78") == "1" || B50; SUF <- if (B50) "_bins50" else if (B78) "_bins78" else ""
dm <- fread(file.path(T, paste0("depth_um", SUF, "_mouse.csv"))); st <- fread(file.path(T, paste0("stats_depth_um", SUF, ".csv")))
dm <- dm[depth_um %in% unique(st$depth_um)]; dm[, geno := factor(geno, GROUPS)]
# markers as % of Hoechst+ nuclei in each bin (user, 2026-09-28); no double-positive panel (user)
PROF <- list(frac_TBR1 = "TBR1+", frac_CTIP2 = "CTIP2+", frac_SATB2 = "SATB2+")
XMAX <- c(frac_TBR1 = 80, frac_CTIP2 = 50, frac_SATB2 = 100)
XBRK <- list(frac_TBR1 = c(0, 40, 80), frac_CTIP2 = c(0, 25, 50), frac_SATB2 = c(0, 50, 100))
OFF <- setNames(c(-6, 6), GROUPS)   # mouse dots nudged apart (um)
# BINS78: the depth axis is the image panel's (18_panel_images_um.py writes its geometry): the
# plotting area starts exactly depth_top_mm below the top of the figure and is depth_len_mm tall for
# 0-780 um, so the profiles line up with the images when the two sit side by side at 100 %.
GEO <- if (B78) jsonlite::fromJSON(file.path(OUT, "cortex_layer_images_geometry.json")) else NULL
# The user assembles the figure and sizes the image strips to 33 mm tall (2026-09-28): the depth axis
# (0-780 um) is therefore exactly DEPTH_LEN_MM long, whatever the height of our own image panel.
if (B78) GEO$depth_len_mm <- as.numeric(Sys.getenv("DEPTH_LEN_MM", "27"))   # 33 -> 30 -> 25 -> 27 mm (user, 2026-09-28)
PANEL_W <- as.numeric(Sys.getenv("PANEL_W", "14"))   # mm, plotting area width (18 -> 14, user 2026-09-28)
for (rd in names(PROF)) {
  d <- dm[, .(geno, mouse, z = depth_um, v = get(rd))]
  s <- d[, .(m = mean(v, na.rm = TRUE), se = sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))), by = .(geno, z)]
  cat(sprintf("%-18s min Holm p = %.3f\n", rd, min(st[readout == rd, p_holm_slices], na.rm = TRUE)))
  if (max(d$v, na.rm = TRUE) > XMAX[[rd]]) stop(rd, ": data beyond the axis")
  p <- ggplot() +
    geom_point(data = d, aes(v, z + OFF[as.character(geno)]), shape = 21, size = 0.4, stroke = lw(0.2),
               fill = FILL[as.character(d$geno)], colour = RING[as.character(d$geno)]) +
    geom_path(data = s[order(geno, z)], aes(m, z, colour = geno, group = geno), linewidth = lw(LINE_PT)) +
    geom_errorbar(data = s, aes(y = z, xmin = m - se, xmax = m + se, colour = geno), width = if (B50) 16 else if (B78) 24 else 18,
                  orientation = "y", linewidth = lw(LINE_PT), show.legend = FALSE) +
    geom_point(data = s, aes(m, z, fill = geno, colour = geno), shape = 21, size = 0.8, stroke = lw(0.35)) +
    scale_colour_manual(values = LINE, name = NULL) + scale_fill_manual(values = FILL, name = NULL) +
    scale_y_reverse(breaks = seq(0, 800, 200), limits = if (B78) c(780, 0) else c(900, 0), expand = c(0, 0),
                    minor_breaks = if (B78) seq(0, 780, 78) else NULL,
                    guide = guide_axis(minor.ticks = B78)) +
    scale_x_continuous(limits = c(0, XMAX[[rd]]), breaks = XBRK[[rd]], expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(title = PROF[[rd]], x = "% of nuclei",
         y = if (rd == "frac_TBR1") "Distance from pia (µm)" else NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"),
          axis.title = element_text(size = FONT_PT, colour = "black"),
          axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"), axis.minor.ticks.length.y = unit(0.5, "mm"),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1, unit = "mm")),
          legend.position = if (rd == "frac_TBR1") c(0.66, 0.84) else "none",
          legend.text = element_text(size = FONT_PT, colour = "black"),
          legend.key.size = unit(2.4, "mm"), legend.background = element_blank(),
          plot.margin = margin(1, 1.5, 1, 1, "mm"))
  name <- paste0("cortex_depth_um", SUF, "_", sub("frac_", "", rd))
  if (B78) {
    # genotype x depth interaction of the two-way mixed ANOVA (25_depth_anova.R, Greenhouse-Geisser),
    # written inside the panel in an empty region (user chose to show only the distribution test)
    av <- fread(file.path(T, paste0("stats_depth_um", SUF, "_anova.csv")))
    pint <- av[marker == sub("frac_", "", rd) & effect == "geno:depth", p_GG]
    # one line under the marker name, identical position in every panel (user, 2026-09-28)
    sublab <- sprintf("p = %s", formatC(pint, digits = 2, format = "f"))   # genotype x depth interaction; defined in the legend (user, 2026-09-29)
    p <- p + labs(subtitle = sublab) +
      theme(plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 0.4, unit = "mm")),
            plot.subtitle = element_text(size = 6, colour = "black", hjust = 0.5, margin = margin(b = 1, unit = "mm")))
    p <- p + ggh4x::force_panelsizes(rows = unit(GEO$depth_len_mm, "mm"), cols = unit(PANEL_W, "mm")) +
      scale_y_reverse(breaks = if (B50) c(0, 250, 500, 750) else GEO$ticks_um, limits = c(GEO$crop_um, 0), expand = c(0, 0),
                      minor_breaks = if (B50) seq(0, 750, 50) else NULL, guide = guide_axis(minor.ticks = B50))   # B50: every bin edge; 250 um is a multiple of 50, so no doubled ticks   # 78 um bin ticks removed: they fell next to the 200 um ticks and read as doubled ticks (user)
    # measure what sits above the plotting area and pad the top so the panel starts at depth_top_mm
    png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 300, type = "cairo"); g <- ggplotGrob(p)
    pr <- unique(g$layout$t[grepl("^panel", g$layout$name)])
    above <- sum(grid::convertHeight(g$heights[seq_len(pr - 1)], "mm", valueOnly = TRUE))
    below <- sum(grid::convertHeight(g$heights[(pr + 1):length(g$heights)], "mm", valueOnly = TRUE))
    wid <- sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE))
    # the subtitle is centred on the plotting area; when it is wider than the panel it overhangs on the
    # right, so the right margin must hold that overhang (at 12 mm it was clipped at the page edge)
    sub_w <- grid::convertWidth(grid::grobWidth(grid::textGrob(sublab, gp = grid::gpar(fontsize = 6, fontfamily = FONT))), "mm", valueOnly = TRUE)
    RMAR <- max(3, (sub_w - PANEL_W) / 2 + 0.5); dev.off()
    if (above > GEO$depth_top_mm + 1) stop(sprintf("title block %.2f mm does not fit above the depth axis (%.2f mm)", above - 1, GEO$depth_top_mm))
    # CENTRED (user, 2026-09-28: image and graph are aligned by their vertical centres): equal space above
    # and below the depth axis, so the middle of the file is the middle of the 0-780 um axis
    SPACE <- max(GEO$depth_top_mm, above - 1, below)
    p <- p + theme(plot.margin = margin(1 + SPACE - above, RMAR, 1 + SPACE - below, 1, "mm"))
    wid <- wid + RMAR - 1.5    # right margin: >= 3 mm (last x tick label) and the subtitle overhang
    H_TOT <- 2 * SPACE + GEO$depth_len_mm
    GEO$depth_top_mm <- SPACE
    for (ext in c("png", "svg", "pdf")) {
      f <- file.path(OUT, ext, paste0(name, ".", ext))
      if (ext == "png") ggsave(f, p, width = wid, height = H_TOT, units = "mm", dpi = 600)
      else if (ext == "svg") ggsave(f, p, width = wid, height = H_TOT, units = "mm", device = svglite::svglite)
      else ggsave(f, p, width = wid, height = H_TOT, units = "mm", device = cairo_pdf)
    }
    cat(sprintf("%s: %.1f x %.1f mm, depth axis %.2f-%.2f mm from the top
", name, wid, H_TOT,
                GEO$depth_top_mm, GEO$depth_top_mm + GEO$depth_len_mm))
    next
  }
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = 26, height = 40, units = "mm", dpi = 600)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = 26, height = 40, units = "mm", device = svglite::svglite)
  ggsave(file.path(OUT, "pdf", paste0(name, ".pdf")), p, width = 26, height = 40, units = "mm", device = cairo_pdf)
}
