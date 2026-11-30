# Glia depth distribution plots (P5, WT vs dCKO), same style and geometry as the cortical layer panels
# (Figure_cortical_layer_P5: 50 um bins over 0-750 um, depth axis 0-780 um = 27 mm, plot area 14 x 27 mm,
# page vertically centred). x = marker+ cells per mm2 of in-column tissue.
# WT: mean +- SEM of 3 mice, each mouse a small dot. dCKO: n = 1 (OLIG2, S100B) or 2 (IBA1) mice -
# drawn as the mouse mean(s) without SEM, and no statistics (the subtitle states n).
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- Sys.getenv("GLIA_OUT", file.path(HERE, "..", "_rebuild")); T <- file.path(ROOT, "tables"); OUT <- file.path(ROOT, "panels")   # archive 2026-10-23: default ROOT was the panel folder
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5; GROUPS <- c("WT", "dCKO")
FILL <- setNames(c("#E0E0E0", "#7B2CBF"), GROUPS); LINE <- setNames(c("black", "#7B2CBF"), GROUPS)
RING <- setNames(c("#9E9E9E", "#7B2CBF"), GROUPS)
lw <- function(x) x / (.pt * 0.75)
DEPTH_LEN <- 27; PANEL_W <- 14; CROP <- 780
mb <- fread(file.path(T, "density_bins_mouse.csv")); mb[, geno := factor(geno, GROUPS)]
XMAX <- c(OLIG2 = 1500, S100B = 800, IBA1 = 2000); XBRK <- list(OLIG2 = c(0, 750, 1500), S100B = c(0, 400, 800), IBA1 = c(0, 1000, 2000))
OFF <- setNames(c(-5, 5), GROUPS)
for (m in c("OLIG2", "S100B", "IBA1")) {
  d <- mb[marker == m, .(geno, mouse, z = depth_um, v = density)]
  s <- d[, .(mu = mean(v, na.rm = TRUE), se = if (.N > 1) sd(v, na.rm = TRUE) / sqrt(.N) else NA_real_, n = .N), by = .(geno, z)]
  nk <- d[geno == "dCKO", uniqueN(mouse)]
  if (max(d$v, na.rm = TRUE) > XMAX[[m]]) stop(m, ": data beyond the axis")
  p <- ggplot() +
    geom_point(data = d[geno == "WT"], aes(v, z + OFF["WT"]), shape = 21, size = 0.4, stroke = lw(0.2), fill = FILL[["WT"]], colour = RING[["WT"]]) +
    (if (nk > 1) geom_point(data = d[geno == "dCKO"], aes(v, z + OFF["dCKO"]), shape = 21, size = 0.4, stroke = lw(0.2), fill = FILL[["dCKO"]], colour = RING[["dCKO"]]) else NULL) +
    geom_path(data = s[order(geno, z)], aes(mu, z, colour = geno, group = geno), linewidth = lw(LINE_PT)) +
    geom_errorbar(data = s[!is.na(se)], aes(y = z, xmin = mu - se, xmax = mu + se, colour = geno), width = 16, orientation = "y",
                  linewidth = lw(LINE_PT), show.legend = FALSE) +
    geom_point(data = s, aes(mu, z, fill = geno, colour = geno), shape = 21, size = 0.8, stroke = lw(0.35)) +
    scale_colour_manual(values = LINE, name = NULL) + scale_fill_manual(values = FILL, name = NULL) +
    scale_y_reverse(breaks = c(0, 250, 500, 750), limits = c(CROP, 0), expand = c(0, 0), minor_breaks = seq(0, 750, 50),
                    guide = guide_axis(minor.ticks = TRUE)) +
    scale_x_continuous(limits = c(0, XMAX[[m]]), breaks = XBRK[[m]], expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(title = paste0(m, "+"), subtitle = " ", x = "cells mm⁻²",   # subtitle line left EMPTY: same
         # spacing as the layer panels, where it carries the statistics (user, 2026-09-29); n not printed
         y = if (m == "OLIG2") "Distance from pia (µm)" else NULL) +
    ggh4x::force_panelsizes(rows = unit(DEPTH_LEN, "mm"), cols = unit(PANEL_W, "mm")) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
          axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"), axis.minor.ticks.length.y = unit(0.5, "mm"),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 0.4, unit = "mm")),
          plot.subtitle = element_text(size = 6, colour = "black", hjust = 0.5, margin = margin(b = 1, unit = "mm")),
          legend.position = if (m == "IBA1") c(0.72, 0.5) else "none", legend.text = element_text(size = FONT_PT, colour = "black"),
          legend.key.size = unit(2.4, "mm"), legend.background = element_blank())
  png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 300, type = "cairo"); g <- ggplotGrob(p)
  pr <- unique(g$layout$t[grepl("^panel", g$layout$name)])
  above <- sum(grid::convertHeight(g$heights[seq_len(pr - 1)], "mm", valueOnly = TRUE))
  below <- sum(grid::convertHeight(g$heights[(pr + 1):length(g$heights)], "mm", valueOnly = TRUE))
  wid <- sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE))
  sub_w <- 0
  RMAR <- max(3, (sub_w - PANEL_W) / 2 + 0.5); dev.off()
  SPACE <- max(8.02, above - 1, below - 1)   # 8.02 mm above and below the axis = the layer panels (page 43.0 mm)
  p <- p + theme(plot.margin = margin(1 + SPACE - above, RMAR, 1 + SPACE - below, 1, "mm"))
  wid <- wid + RMAR - 1.5; H <- 2 * SPACE + DEPTH_LEN; name <- paste0("glia_depth_", m)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = wid, height = H, units = "mm", dpi = 600)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = wid, height = H, units = "mm", device = svglite::svglite)
  ggsave(file.path(OUT, "pdf", paste0(name, ".pdf")), p, width = wid, height = H, units = "mm", device = cairo_pdf)
  cat(sprintf("%s: %.1f x %.1f mm\n", name, wid, H))
}
