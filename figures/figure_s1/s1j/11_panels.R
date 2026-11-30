# Cortical layer panels (P5, WT vs dCKO), in the style of Desktop/Prism_claude:
#  - profiles: marker+ density per relative-depth bin (pia = bin 1), one panel per marker,
#    mean +- SEM of the 3 mouse means, each mouse a small dot; 26 x 40 mm each
#  - summary: whole-column values, every field a small ring, every mouse a filled black-outlined
#    dot, green mean line, black SEM; 20 x 30 mm each
# No stars: every comparison is ns (Welch on mouse means; per-bin p Holm-corrected over 10 bins),
# and ns is left unmarked as in the other panels. All text black, 7 pt Arial.
# Input: <LAYER_OUT or code/rebuilt>/tables/{mouse_bin,image_bin,mouse_summary,image_summary,stats_bins,stats_summary}_k3.csv
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- Sys.getenv("LAYER_OUT", file.path(HERE, "..", "_rebuild"))   # same as layerlib.ROOT
T <- file.path(ROOT, "tables"); OUT <- file.path(ROOT, "panels")
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
GROUPS <- c("WT", "dCKO")
FILL <- setNames(c("#E0E0E0", "#7B2CBF"), GROUPS)
LINE <- setNames(c("black", "#7B2CBF"), GROUPS)
RING <- setNames(c("#9E9E9E", "#7B2CBF"), GROUPS)
MEAN <- "#00FF00"
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
theme_panel <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1, unit = "mm")),
        legend.text = element_text(size = FONT_PT, colour = "black"),
        plot.margin = margin(1, 1.5, 1, 1, "mm"))
save_all <- function(p, name, w, h) {
  for (ext in c("png", "svg", "pdf")) {
    f <- file.path(OUT, ext, paste0(name, ".", ext))
    if (ext == "png") ggsave(f, p, width = w, height = h, units = "mm", dpi = 600)
    else if (ext == "svg") ggsave(f, p, width = w, height = h, units = "mm", device = svglite::svglite)
    else ggsave(f, p, width = w, height = h, units = "mm", device = cairo_pdf)
  }
}

# ---- profiles ----
mb <- fread(file.path(T, "mouse_bin_k3.csv")); sb <- fread(file.path(T, "stats_bins_k3.csv"))
mb[, geno := factor(geno, GROUPS)]
PROF <- list(dens_TBR1 = "TBR1+", dens_CTIP2 = "CTIP2+", dens_SATB2 = "SATB2+")   # no double-positive panel (user)
XMAX <- c(dens_TBR1 = 5, dens_CTIP2 = 3.5, dens_SATB2 = 8, dens_CTIP2_SATB2 = 2)
XBRK <- list(dens_TBR1 = c(0, 2, 4), dens_CTIP2 = 0:3, dens_SATB2 = c(0, 4, 8), dens_CTIP2_SATB2 = 0:2)
OFF <- setNames(c(-0.14, 0.14), GROUPS)
for (rd in names(PROF)) {
  d <- mb[, .(geno, mouse, bin, v = get(rd) / 1000)]
  s <- d[, .(m = mean(v, na.rm = TRUE), se = sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))), by = .(geno, bin)]
  cat(sprintf("%-18s min Holm p over bins = %.3f\n", rd, min(sb[readout == rd, p_holm_10bins], na.rm = TRUE)))
  p <- ggplot() +
    geom_point(data = d, aes(v, bin + OFF[as.character(geno)], fill = geno), shape = 21, size = 0.5,
               stroke = lw(0.2), colour = RING[as.character(d$geno)], show.legend = FALSE) +
    geom_path(data = s[order(geno, bin)], aes(m, bin, colour = geno, group = geno), linewidth = lw(LINE_PT)) +
    geom_errorbar(data = s, aes(y = bin, xmin = m - se, xmax = m + se, colour = geno), width = 0.35, orientation = "y",
                   linewidth = lw(LINE_PT), show.legend = FALSE) +
    geom_point(data = s, aes(m, bin, fill = geno, colour = geno), shape = 21, size = 0.8, stroke = lw(0.35)) +
    scale_colour_manual(values = LINE, name = NULL) + scale_fill_manual(values = FILL, name = NULL) +
    scale_y_reverse(breaks = 1:10, limits = c(10.5, 0.5), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, XMAX[[rd]]), breaks = XBRK[[rd]], expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(title = PROF[[rd]], x = expression(10^3~cells~mm^-2), y = if (rd == "dens_TBR1") "Bin (pia = 1)" else NULL) +
    theme_panel +
    theme(legend.position = if (rd == "dens_TBR1") c(0.66, 0.84) else "none",
          legend.key.size = unit(2.4, "mm"), legend.background = element_blank())
  save_all(p, paste0("cortex_profile_", sub("dens_", "", rd)), 26, 40)
}

# ---- summary ----
ms <- fread(file.path(T, "mouse_summary_k3.csv")); im <- fread(file.path(T, "image_summary_k3.csv"))
ss <- fread(file.path(T, "stats_summary_k3.csv"))
ms[, geno := factor(geno, GROUPS)]; im[, geno := factor(geno, GROUPS)]
SUMM <- list(thickness_um = c("Thickness (µm)", 1, 1200), dens_nuclei = c("Nuclei (10³ mm⁻²)", 1000, 8),
             frac_TBR1 = c("TBR1+ (%)", 0.01, 30), frac_CTIP2 = c("CTIP2+ (%)", 0.01, 30),
             frac_SATB2 = c("SATB2+ (%)", 0.01, 100))   # markers as % of Hoechst+ nuclei (user)
X <- setNames(c(1, 2), GROUPS)
for (rd in names(SUMM)) {
  sc <- as.numeric(SUMM[[rd]][2]); ymax <- as.numeric(SUMM[[rd]][3])
  a <- ms[, .(geno, mouse, v = get(rd) / sc)]; f <- im[, .(geno, mouse, v = get(rd) / sc)]
  # fields: small rings spread by mouse; mice: three dots side by side
  f[, x := X[as.character(geno)] + (as.integer(factor(mouse)) - 2) * 0.12 + (seq_len(.N) - (.N + 1) / 2) * 0.025, by = .(geno, mouse)]
  a[, x := X[as.character(geno)] + (as.integer(factor(mouse)) - 2) * 0.12, by = geno]
  s <- a[, .(m = mean(v), se = sd(v) / sqrt(.N)), by = geno][, x := X[as.character(geno)]]
  cat(sprintf("%-14s WT %.3f  dCKO %.3f  Welch p = %.3f\n", rd, s[geno == "WT", m], s[geno == "dCKO", m], ss[readout == rd, p_welch]))
  p <- ggplot() +
    geom_point(data = f, aes(x, v), shape = 1, size = 0.35, stroke = lw(0.2), colour = RING[as.character(f$geno)]) +
    geom_point(data = a, aes(x, v, fill = geno), shape = 21, size = 0.9, stroke = lw(0.35), colour = "black", show.legend = FALSE) +
    geom_errorbar(data = s, aes(x, ymin = m - se, ymax = m + se), width = 0.28, linewidth = lw(LINE_PT)) +
    geom_errorbar(data = s, aes(x, ymin = m, ymax = m), width = 0.45, linewidth = lw(LINE_PT * 2), colour = MEAN) +
    scale_fill_manual(values = scales::alpha(FILL, 0.8)) +
    scale_x_continuous(breaks = X, labels = GROUPS, limits = c(0.45, 2.55), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, ymax), expand = c(0, 0)) +
    labs(x = NULL, y = SUMM[[rd]][1]) + theme_panel +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))
  save_all(p, paste0("cortex_summary_", sub("^(dens|frac)_", "", sub("_um", "", rd))), 20, 30)
}
