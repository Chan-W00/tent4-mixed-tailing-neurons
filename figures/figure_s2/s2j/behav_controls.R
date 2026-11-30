# Supplementary behaviour controls (2026-11-09), house style of behav_scatter.R (dot panels 20 x 30 mm)
# and of the Sholl curves (training curve 40 x 30 mm).
# Data: ../data/behaviour_tidy.csv, written by parse_behaviour_pptx.R from a collaborator's 2026-11-08 deck.
#   Y-maze arm entries and distance moved (m), same session as the alternation panel; WT 10 / dCKO 10.
#   CFC pre-shock baseline freezing and the training curve (30 s bins), 0.5 s bout; WT 9 / dCKO 10.
# Tests: Welch two-sided for the dot panels (house rule); the curve is a two-way mixed ANOVA
# (genotype between, time bin within, mouse as subject) with Greenhouse-Geisser on the within terms,
# epsilon from the pooled within-group covariance (house method, as the body-weight curve).
# Shock arrows at 150 and 240 s: the bins where the collaborator's slide places them (shock timing not stated
# in numbers anywhere else).
# The dot panels share the Figure 2 behaviour row geometry (left 8.90, x axis 8.66, top 1.50 mm),
# so they line up with those panels wherever they are placed; ALIGN_* override as in behav_scatter.R.
# Usage: Rscript behav_controls.R   (writes ../png ../svg ../pdf and ../stats/behav_controls_stats.csv)
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, ".."))
TIDY <- Sys.getenv("TIDY_CSV", file.path(HERE, "..", "data", "behaviour_tidy.csv"))
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 6; STAT_PT <- 6; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
GROUPS <- c("WT", "dCKO")
FILL <- c(WT = "#E0E0E0", dCKO = "#7B2CBF")
LINE <- c(WT = "#9E9E9E", dCKO = "#7B2CBF")     # dot outlines, as behav_scatter.R
CLINE <- c(WT = "black", dCKO = "#7B2CBF")      # curve lines, as the Sholl panels
MEAN <- "#00FF00"; DOT_ALPHA <- 0.55
DOT_W <- 20; DOT_H <- 30; CURVE_W <- 40; CURVE_H <- 30
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)
# deterministic beeswarm, identical to behav_scatter.R
swarm <- function(v, ytop, half = 0.26, dot_mm = 0.9, panel_mm = 21) {
  br <- seq(0, ytop, by = ytop * dot_mm / panel_mm)
  idx <- findInterval(v, br, rightmost.closed = TRUE)
  k <- max(table(idx)); step <- if (k > 1) half / ((k - 1) / 2) else 0
  place <- function(n, flip) { p <- seq_len(n) - (n + 1) / 2; p[order(abs(p), if (flip) p else -p)] }
  off <- numeric(length(v))
  for (b in unique(idx)) { i <- which(idx == b); i <- i[order(v[i])]; off[i] <- place(length(i), b %% 2 == 0) * step }
  off
}
save3 <- function(p, name, w, h) {
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), showWarnings = FALSE)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = w, height = h, units = "mm",
         dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = w, height = h, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
}
fixed_mm <- function(p, w, h) {                  # as behav_scatter.R: where the panel sits inside the file
  ragg::agg_png(tempfile(fileext = ".png"), width = w, height = h, units = "mm", res = 600)
  on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  c(left = sum(grid::convertWidth(g$widths[seq_len(pl$l - 1)], "mm", valueOnly = TRUE)),
    bottom = sum(grid::convertHeight(g$heights[seq(pl$b + 1, length(g$heights))], "mm", valueOnly = TRUE)),
    top = sum(grid::convertHeight(g$heights[seq_len(pl$t - 1)], "mm", valueOnly = TRUE)))
}
ext_mm <- function(v, d) { x <- suppressWarnings(as.numeric(Sys.getenv(v, ""))); if (is.na(x)) d else x }
base_theme <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(size = FONT_PT, colour = "black", lineheight = 0.95,
                                    margin = margin(r = 0.5, unit = "mm")),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"))

d_all <- fread(TIDY); d_all[, group := factor(group, GROUPS)]
rows <- list()

# ---- dot panels ----
PAN <- list(ymaze_entries  = list(y = "Arm entries",  name = "Ymaze_ArmEntries"),
            ymaze_distance = list(y = "Distance (m)", name = "Ymaze_Distance"),
            cfc_baseline   = list(y = "Freezing (%)", name = "CFC_Baseline_0.5sBout", floor = TRUE))
plots <- list()
for (k in names(PAN)) {
  d <- d_all[assay == k]; cfg <- PAN[[k]]
  tt <- t.test(value ~ group, data = d)                     # Welch
  st <- t.test(value ~ group, data = d, var.equal = TRUE)
  mw <- suppressWarnings(wilcox.test(value ~ group, data = d))
  summ <- d[, .(n = .N, mean = mean(value), sem = sd(value) / sqrt(.N), median = median(value)), by = group][order(group)]
  rows[[k]] <- data.table(panel = k, measure = cfg$y,
                          n_WT = summ[group == "WT", n], n_dCKO = summ[group == "dCKO", n],
                          WT_mean_sem = sprintf("%.4g +- %.3g", summ[group == "WT", mean], summ[group == "WT", sem]),
                          dCKO_mean_sem = sprintf("%.4g +- %.3g", summ[group == "dCKO", mean], summ[group == "dCKO", sem]),
                          test = "two-sided Welch's unpaired t test",
                          statistic = sprintf("t = %.3f, df = %.2f", abs(tt$statistic), tt$parameter),
                          p = signif(tt$p.value, 3), drawn = stars(tt$p.value),
                          other_tests_p = sprintf("Student %.3g; Mann-Whitney %.3g", st$p.value, mw$p.value))
  top <- max(d$value); bar_y <- top * 1.10
  d[, xpos := as.numeric(group) + swarm(value, top * 1.25), by = group]
  summ[, xpos := as.numeric(group)]
  plots[[k]] <- ggplot(d, aes(xpos, value)) +
    geom_point(aes(fill = group, colour = group), shape = 21, size = 0.6, stroke = lw(0.35)) +
    geom_errorbar(data = summ, aes(xpos, ymin = mean - sem, ymax = mean + sem), inherit.aes = FALSE,
                  width = 0.28, linewidth = lw(LINE_PT), colour = "black") +
    geom_errorbar(data = summ, aes(xpos, ymin = mean, ymax = mean), inherit.aes = FALSE,
                  width = 0.44, linewidth = lw(LINE_PT * 2), colour = MEAN) +
    annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
    annotate("text", x = 1.5, y = bar_y, label = star_lab(tt$p.value), vjust = -0.3,
             family = if (stars(tt$p.value) == "ns") FONT else STAR_FONT, size = pt(STAR_PT)) +
    scale_fill_manual(values = scales::alpha(FILL, DOT_ALPHA), guide = "none") +
    scale_colour_manual(values = LINE, guide = "none") +
    scale_x_continuous(breaks = 1:2, labels = GROUPS, limits = c(0.45, 2.55), expand = c(0, 0)) +
    # a mouse at 0 % would be cut in half by the axis; a little room below 0 shows it whole
    scale_y_continuous(limits = c(if (isTRUE(cfg$floor)) -top * 0.04 else 0, top * 1.25), expand = c(0, 0)) +
    labs(x = NULL, y = cfg$y) + base_theme +
    theme(axis.text.x = element_text(size = FONT_PT, colour = "black", angle = 45, hjust = 1, vjust = 1),
          plot.margin = margin(1.5, 1.5, 0.8, 0.5, "mm"))
}
geom <- t(sapply(plots, fixed_mm, w = DOT_W, h = DOT_H))
target <- c(left = max(ext_mm("ALIGN_LEFT", 8.90), geom[, "left"]),
            bottom = max(ext_mm("ALIGN_BOTTOM", 8.66), geom[, "bottom"]),
            top = max(ext_mm("ALIGN_TOP", 1.50), geom[, "top"]))
cat(sprintf("dot panels: left %.2f, x axis %.2f from the bottom, %.2f above (mm)\n",
            target[["left"]], target[["bottom"]], target[["top"]]))
for (k in names(plots)) {
  p <- plots[[k]] + theme(plot.margin = margin(1.5 + target[["top"]] - geom[k, "top"], 1.5,
                                               0.8 + target[["bottom"]] - geom[k, "bottom"],
                                               0.5 + target[["left"]] - geom[k, "left"], "mm"))
  chk <- fixed_mm(p, DOT_W, DOT_H)
  stopifnot(all(abs(chk - target) < 0.01))
  save3(p, sprintf("%s_WT_dCKO_%gx%gmm", PAN[[k]]$name, DOT_W, DOT_H), DOT_W, DOT_H)
}

# ---- CFC training curve ----
long <- d_all[assay == "cfc_curve"]
long[, mouse_id := paste(group, mouse)]
fit <- summary(aov(value ~ group * factor(time_s) + Error(mouse_id / factor(time_s)), data = long))
btw <- fit[["Error: mouse_id"]][[1]]; w <- fit[["Error: mouse_id:factor(time_s)"]][[1]]
p_group <- btw[["Pr(>F)"]][1]
wide <- dcast(long, mouse_id + group ~ time_s, value.var = "value")
Y <- as.matrix(wide[, -(1:2)]); g <- wide$group
S <- Reduce(`+`, lapply(split(seq_len(nrow(Y)), g), function(i) cov(Y[i, ]) * (length(i) - 1))) / (nrow(Y) - 2)
k <- ncol(Y); C <- diag(k) - 1 / k
SC <- C %*% S %*% C; eps <- sum(diag(SC))^2 / ((k - 1) * sum(SC^2))
gg <- function(row) pf(w[["F value"]][row], w$Df[row] * eps, w$Df[3] * eps, lower.tail = FALSE)
p_time <- gg(1); p_int <- gg(2)
cat(sprintf("CFC curve: genotype F(%d,%d) = %.2f p = %.3g; time p_GG = %.3g; time x genotype F = %.2f p_GG = %.3g (eps %.3f)\n",
            btw$Df[1], btw$Df[2], btw[["F value"]][1], p_group, p_time, w[["F value"]][2], p_int, eps))
cs <- long[, .(mean = mean(value), sem = sd(value) / sqrt(.N), n = .N), by = .(group, time_s)]
# per-bin Welch, reported in the stats file only (not drawn)
bins <- long[, .(p = t.test(value ~ group)$p.value), by = time_s]
rows$curve <- data.table(panel = "cfc_training_curve", measure = "Freezing (%), 30 s bins",
                         n_WT = uniqueN(long[group == "WT", mouse]), n_dCKO = uniqueN(long[group == "dCKO", mouse]),
                         WT_mean_sem = NA, dCKO_mean_sem = NA,
                         test = c("mixed ANOVA, genotype (between)", "mixed ANOVA, time bin (within, GG)",
                                  "mixed ANOVA, time x genotype (GG)"),
                         statistic = c(sprintf("F(%d, %d) = %.2f", btw$Df[1], btw$Df[2], btw[["F value"]][1]),
                                       sprintf("F = %.2f, GG eps = %.3f", w[["F value"]][1], eps),
                                       sprintf("F = %.2f, GG eps = %.3f", w[["F value"]][2], eps)),
                         p = signif(c(p_group, p_time, p_int), 3),
                         drawn = c(stars(p_group), stars(p_time), stars(p_int)),
                         other_tests_p = c(paste(sprintf("bin %g s Welch %.3g", bins$time_s, bins$p), collapse = "; "), NA, NA))
X_MAX <- 285   # last bin starts at 270; ticks stop at 240 so the last label stays inside the panel
Y_MAX <- 50   # 40 put the 240 s shock arrow into the "Time" stars; 50 leaves >= 2 mm between them
stopifnot(max(cs$mean + cs$sem) < Y_MAX - 12)
key_point <- function(data, params, size) {
  col <- data$colour %||% "black"
  grid::gList(grid::segmentsGrob(0.08, 0.5, 0.92, 0.5, gp = grid::gpar(col = col, lwd = 0.5 / 0.75)),
              grid::pointsGrob(0.5, 0.5, pch = 21, gp = grid::gpar(fill = data$fill %||% "white", col = col,
                               lwd = 0.35 / 0.75, fontsize = 2.6)))
}
SHOCK <- c(150, 240)
lab_w <- function(s) systemfonts::shape_string(s, family = FONT, size = STAT_PT, res = 600)$metrics$width / 600 * 25.4
STAT_LAB <- c("Time", "Genotype", "Time × genotype")
STAR_X <- (max(lab_w(STAT_LAB)) + 0.8) * (X_MAX + 15) / 28
SHOCK_Y <- sapply(SHOCK, function(t) cs[time_s == t, max(mean + sem)])
pc <- ggplot(cs, aes(time_s, mean)) +
  geom_line(data = cs[group == "WT"], colour = CLINE[["WT"]], linewidth = lw(LINE_PT)) +
  geom_line(data = cs[group == "dCKO"], colour = CLINE[["dCKO"]], linewidth = lw(LINE_PT)) +
  geom_errorbar(aes(ymin = mean - sem, ymax = mean + sem, colour = group), width = 9,
                linewidth = lw(0.35), key_glyph = key_point) +
  geom_point(aes(fill = group, colour = group), shape = 21, size = 0.6, stroke = lw(0.35), show.legend = FALSE) +
  # each arrow sits just above the highest error bar at its time, clear of the statistics block
  annotate("segment", x = SHOCK, xend = SHOCK, y = SHOCK_Y + 6, yend = SHOCK_Y + 1,
           linewidth = lw(LINE_PT), arrow = arrow(length = unit(0.8, "mm"), type = "closed")) +
  annotate("text", x = 0, y = Y_MAX * c(0.99, 0.84, 0.69), label = STAT_LAB,
           hjust = 0, vjust = 1, family = FONT, size = pt(STAT_PT)) +
  annotate("text", x = STAR_X, y = Y_MAX * c(0.99, 0.84, 0.69),
           label = c(star_lab(p_time), star_lab(p_group), star_lab(p_int)),
           hjust = 0, vjust = 1, family = STAR_FONT, size = pt(STAR_PT)) +
  annotate("segment", x = -15, xend = X_MAX, y = 0, yend = 0, linewidth = lw(LINE_PT)) +
  scale_colour_manual(values = CLINE, name = NULL, guide = guide_legend(override.aes = list(fill = unname(FILL)))) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_x_continuous(breaks = seq(0, 240, 60)) +
  scale_y_continuous(breaks = seq(0, Y_MAX, 10)) +
  coord_cartesian(xlim = c(-15, X_MAX), ylim = c(0, Y_MAX * 1.02), expand = FALSE, clip = "off") +
  labs(x = "Training time (s)", y = "Freezing (%)") + base_theme +
  theme(axis.line.x = element_blank(),
        axis.title.x = element_text(size = FONT_PT, colour = "black", margin = margin(t = 0.5, unit = "mm")),
        legend.position = "top", legend.justification = "right", legend.direction = "horizontal",
        legend.background = element_blank(), legend.margin = margin(0, 0, 0.5, 0, "mm"),
        legend.key.width = unit(4.0, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.key.spacing.x = unit(1.5, "mm"),
        legend.text = element_text(size = FONT_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        legend.box.spacing = unit(0.8, "mm"),
        plot.margin = margin(0.5, 1.5, 0.8, 0.5, "mm"))
# x axis at the same height as the dot panels' x axis, so the curve sits in the same row
gc <- fixed_mm(pc, CURVE_W, CURVE_H)
pc <- pc + theme(plot.margin = margin(0.5, 1.5, 0.8 + max(0, target[["bottom"]] - gc[["bottom"]]),
                                      0.5 + max(0, target[["left"]] - gc[["left"]]), "mm"))
cat(sprintf("curve: left %.2f, x axis %.2f from the bottom (mm)\n",
            fixed_mm(pc, CURVE_W, CURVE_H)[["left"]], fixed_mm(pc, CURVE_W, CURVE_H)[["bottom"]]))
save3(pc, sprintf("CFC_TrainingCurve_0.5sBout_WT_dCKO_%gx%gmm", CURVE_W, CURVE_H), CURVE_W, CURVE_H)
dir.create(file.path(OUT, "stats"), showWarnings = FALSE)
fwrite(rbindlist(rows, fill = TRUE), file.path(OUT, "stats", "behav_controls_stats.csv"))
fwrite(cs[order(group, time_s)], file.path(OUT, "stats", "cfc_training_curve_mean_sem.csv"))
print(rbindlist(rows, fill = TRUE)[, .(panel, test, statistic, p, drawn)])
