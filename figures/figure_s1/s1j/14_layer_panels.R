# Layer panels (P5, WT vs dCKO), 40 x 35 mm each, from 13_layers.py:
#  - layer thickness as % of the cortex (pia -> lower edge of layer VI)
#  - TBR1+ / CTIP2+ / SATB2+ density in each layer
# Layers I, II-IV, V, VI (IV cannot be told from II/III without a layer IV marker). Layer I is
# left out of the density panels: after the 30 um pial surface zone only ~20-30 um of it remains.
# Mouse means as filled black-outlined dots (spread evenly), every field a small ring behind them,
# green mean of the mouse means, black SEM. Welch on mouse means, Holm over the layers shown: all ns,
# left unmarked. All text black, 7 pt Arial.
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- Sys.getenv("LAYER_OUT", file.path(HERE, "..", "_rebuild"))
T <- file.path(ROOT, "tables"); OUT <- file.path(ROOT, "panels")
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
GROUPS <- c("WT", "dCKO"); LAYERS <- c("L1", "L2-4", "L5", "L6"); LAB <- c("I", "II–IV", "V", "VI")
FILL <- setNames(c("#E0E0E0", "#7B2CBF"), GROUPS); RING <- setNames(c("#9E9E9E", "#7B2CBF"), GROUPS)
MEAN <- "#00FF00"; DODGE <- 0.21
lw <- function(x) x / (.pt * 0.75)
li <- fread(file.path(T, "layers_image.csv")); lm <- fread(file.path(T, "layers_mouse.csv"))
st <- fread(file.path(T, "stats_layers.csv"))
for (d in list(li, lm)) { d[, geno := factor(geno, GROUPS)]; d[, layer := factor(layer, LAYERS)] }
save_all <- function(p, name, w = 40, h = 35) {
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 600)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = w, height = h, units = "mm", device = svglite::svglite)
  ggsave(file.path(OUT, "pdf", paste0(name, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf)
}
xpos <- function(layer, geno) as.integer(layer) + ifelse(geno == "WT", -DODGE, DODGE)
PANELS <- list(thickness_pct = c("Thickness (% cortex)", 1, 60), frac_TBR1 = c("TBR1+ (%)", 0.01, 80),
               frac_CTIP2 = c("CTIP2+ (%)", 0.01, 60), frac_SATB2 = c("SATB2+ (%)", 0.01, 100))
for (rd in names(PANELS)) {
  sc <- as.numeric(PANELS[[rd]][2]); ymax <- as.numeric(PANELS[[rd]][3])
  keepL <- if (rd == "thickness_pct") LAYERS else LAYERS[-1]
  f <- li[layer %in% keepL, .(geno, layer = factor(layer, keepL), mouse, v = get(rd) / sc)][is.finite(v)]
  a <- lm[layer %in% keepL, .(geno, layer = factor(layer, keepL), mouse, v = get(rd) / sc)][is.finite(v)]
  f[, x := xpos(layer, geno) + (seq_len(.N) - (.N + 1) / 2) * 0.012, by = .(geno, layer)]
  a[, x := xpos(layer, geno) + (rank(v, ties.method = "first") - 2) * 0.07, by = .(geno, layer)]
  s <- a[, .(m = mean(v), se = sd(v) / sqrt(.N)), by = .(geno, layer)][, x := xpos(layer, geno)]
  cat(sprintf("%-14s max Holm p = %.3f  min = %.3f\n", rd, max(st[readout == rd, p_holm_layers], na.rm = TRUE),
              min(st[readout == rd, p_holm_layers], na.rm = TRUE)))
  if (max(f$v) > ymax) stop(sprintf("%s: data %.2f above the axis %.2f", rd, max(f$v), ymax))
  p <- ggplot() +
    geom_point(data = f, aes(x, v), shape = 1, size = 0.3, stroke = lw(0.2), colour = RING[as.character(f$geno)]) +
    geom_point(data = a, aes(x, v, fill = geno), shape = 21, size = 0.8, stroke = lw(0.35), colour = "black") +
    geom_errorbar(data = s, aes(x, ymin = m - se, ymax = m + se), width = 0.2, linewidth = lw(LINE_PT)) +
    geom_errorbar(data = s, aes(x, ymin = m, ymax = m), width = 0.32, linewidth = lw(LINE_PT * 2), colour = MEAN) +
    scale_fill_manual(values = scales::alpha(FILL, 0.8), name = NULL) +
    scale_x_continuous(breaks = seq_along(keepL), labels = LAB[match(keepL, LAYERS)],
                       limits = c(0.45, length(keepL) + 0.55), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, ymax), expand = c(0, 0)) +
    labs(x = "Layer", y = PANELS[[rd]][1]) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"),
          axis.title = element_text(size = FONT_PT, colour = "black"),
          axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          legend.position = if (rd == "thickness_pct") "top" else "none",
          legend.text = element_text(size = FONT_PT, colour = "black"),
          legend.key.size = unit(2.4, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(0.5, "mm"), plot.margin = margin(1, 1.5, 1, 1, "mm"))
  save_all(p, paste0("cortex_layer_", sub("^(dens|frac)_", "", rd)))
}
