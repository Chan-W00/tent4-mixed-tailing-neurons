# Human loop retention against the mouse loop's own conservation - Figure 6 standard (2026-10-19)
#
# The question: is retention in human just "conserved sequence stays conserved"? If it were, the four groups would lie on
# one curve once the mouse loop's phastCons is held. Same loops and groups as fig6_loop_retention_abc.R (MixT-down,
# Expression/GC/length-matched, Axon-translated, Others; definitions A / B / C; +-100 nt; loop_retention_abc.py).
# Per group a logistic fit of kept ~ phastCons (35-nt mean of the mouse loop). Loops of one gene are not independent,
# so the 95 % band and the test come from a gene-cluster bootstrap (genes resampled within group, 2,000 x), not from the
# glm standard errors: the band is the 2.5-97.5 % range of the refitted curves; the test is the bootstrap p of the
# difference in slope (log-odds per unit phastCons) between MixT-down and each control, BH over 3 per definition.
# Groups with < 10 loops are not fitted (the Seonghan rule: Axon-translated has 5).
# Usage: Rscript fig6_loop_retention_curve_abc.R  -> png|svg|pdf/Fig6_loop_retention_curve_defABC_*
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
ST <- file.path(HERE, "..", "stats")
PW <- as.numeric(Sys.getenv("PANEL_W", 32)); PH <- as.numeric(Sys.getenv("PANEL_H", 30)); NB <- as.integer(Sys.getenv("NBOOT", 2000))
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5; STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
GRP <- c("MixT-down", "Expression/GC/length-matched", "Axon-translated", "Others")
LINE_COL <- setNames(c("#7B2CBF", "#000000", "#4A9BB8", "#C8C8C8"), GRP)
DEF_TITLE <- c(A = "A: 35-nt fold", B = "B: loop = CNGGN", C = "C: 200-nt pentaloop")
stars <- function(q) ifelse(q < 1e-4, "****", ifelse(q < 1e-3, "***", ifelse(q < 1e-2, "**", ifelse(q < 0.05, "*", "ns"))))
XS <- seq(0, 1, 0.02)

RSUF <- Sys.getenv("RSUF", "")   # RSUF (2026-10-22): alternative matched set, inputs and outputs suffixed
L <- fread(file.path(ST, sprintf("loop_retention_abc_loops_w100%s.csv", RSUF)))[is.finite(mean_phastCons)]
fit1 <- function(d) {
  g <- suppressWarnings(glm(retained ~ mean_phastCons, family = binomial, data = d))
  list(slope = unname(coef(g)[2]), curve = plogis(coef(g)[1] + coef(g)[2] * XS))
}
REUSE <- Sys.getenv("REUSE") == "1"   # REUSE=1: redraw from the saved fits (same seed, same numbers), no bootstrap
set.seed(20261019)
CUR <- list(); BOOT <- list()
if (!REUSE) {
for (D in c("A", "B", "C")) for (G in GRP) {
  d <- L[definition == D & group == G]
  if (nrow(d) < 10) next
  f <- fit1(d)
  genes <- split(seq_len(nrow(d)), d$gene)
  bs <- replicate(NB, { i <- unlist(genes[sample.int(length(genes), replace = TRUE)], use.names = FALSE); fit1(d[i]) }, simplify = FALSE)
  M <- sapply(bs, `[[`, "curve")
  CUR[[paste(D, G)]] <- data.table(definition = D, group = G, x = XS, fit = f$curve,
                                   lo = apply(M, 1, quantile, 0.025), hi = apply(M, 1, quantile, 0.975))
  BOOT[[paste(D, G)]] <- list(slope = f$slope, bs = sapply(bs, `[[`, "slope"), loops = nrow(d), genes = length(genes))
}
C <- rbindlist(CUR)
TST <- rbindlist(lapply(c("A", "B", "C"), function(D) {
  a <- BOOT[[paste(D, "MixT-down")]]
  t <- rbindlist(lapply(GRP[-1], function(G) {
    b <- BOOT[[paste(D, G)]]
    if (is.null(b) || is.null(a)) return(data.table(definition = D, vs = G, slope_MT = NA_real_, slope_ctrl = NA_real_, diff = NA_real_, p = NA_real_))
    dd <- a$bs - b$bs
    data.table(definition = D, vs = G, slope_MT = a$slope, slope_ctrl = b$slope, diff = a$slope - b$slope,
               p = min(1, 2 * min(mean(dd <= 0), mean(dd >= 0)) + 1 / NB))
  }))
  t[!is.na(p), q := p.adjust(p, "BH")]; t
}), fill = TRUE)
print(TST)
fwrite(TST, file.path(ST, sprintf("loop_retention_curve_abc_w100_stats%s.csv", RSUF))); fwrite(C, file.path(ST, sprintf("loop_retention_curve_abc_w100_fits%s.csv", RSUF)))
} else C <- fread(file.path(ST, sprintf("loop_retention_curve_abc_w100_fits%s.csv", RSUF)))
GSUF <- Sys.getenv("GLMM_SUF", "")   # GLMM_SUF: e.g. _agq10 (loop_retention_glmm.R NAGQ)
GLMM <- fread(file.path(ST, sprintf("loop_retention_glmm_w100%s%s.csv", RSUF, GSUF)))[model == "adjusted for phastCons"]   # loop_retention_glmm.R

panel <- function(D, show_y, show_x, legend = FALSE) {
  d <- C[definition == D][, group := factor(group, GRP)]
  t <- GLMM[definition == D][match(GRP[-1], vs)]   # stars: GLMM adjusted for phastCons (slope difference stays in the stats csv)
  key <- data.table(grp = GRP[-1], y = c(95, 85, 75), lab = ifelse(is.na(t$q), "n/a", stars(t$q)))
  key[, txt := ifelse(lab %in% c("ns", "n/a"), lab, gsub("*", STAR, lab, fixed = TRUE))][, star := !lab %in% c("ns", "n/a")]
  ggplot(d, aes(x, 100 * fit, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = lw(0.75)) +
    annotate("segment", x = 0.04, xend = 0.16, y = key$y, yend = key$y, colour = LINE_COL[key$grp], linewidth = lw(0.75)) +
    annotate("text", x = 0.20, y = key$y, label = key$txt, hjust = 0, vjust = 0.45,
             family = ifelse(key$star, STAR_FONT, FONT), size = pt(ifelse(key$star, 5, SMALL_PT))) +
    scale_colour_manual(values = LINE_COL, breaks = GRP, limits = GRP, drop = FALSE, name = NULL) +
    scale_fill_manual(values = LINE_COL, limits = GRP, drop = FALSE, guide = "none") +   # same legend in every panel (C has no Axon fit), so patchwork collects ONE
    scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = seq(0, 100, 25)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 100), expand = FALSE, clip = "on") +
    labs(x = if (show_x) "Conservation of the mouse loop (phastCons)" else NULL,
         y = if (show_y) "Mouse loops kept\nin human (%)" else NULL, title = DEF_TITLE[[D]]) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, lineheight = 0.9),
          axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(1, "mm"), plot.title = element_text(size = FONT_PT, hjust = 0.5, margin = margin(b = 1, unit = "mm")),
          legend.text = element_text(size = SMALL_PT, margin = margin(l = 0.8, r = 2, unit = "mm")),
          legend.key.width = unit(3, "mm"), legend.key.height = unit(2.3, "mm"),
          legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 2.5, 1, 1, "mm"),
          legend.position = if (legend) "bottom" else "none")
}
# one legend for the row, cut from panel A (collecting from all three gave two rows, C has no Axon fit)
leg <- cowplot::get_plot_component(panel("A", TRUE, FALSE, legend = TRUE), "guide-box-bottom", return_all = TRUE)
grid <- (panel("A", TRUE, FALSE) | panel("B", FALSE, TRUE) | panel("C", FALSE, FALSE)) / wrap_elements(full = leg) +
  plot_layout(heights = c(1, 0.13))
W <- 3 * PW + 4; H <- PH + 10
name <- sprintf("Fig6_loop_retention_curve_defABC_%gx%gmm", W, H)
# SHOW=B: the main-figure version, the Chan-Woo rule alone, legend in one column under the panel
if (Sys.getenv("SHOW") == "B") {
  pB <- panel("B", TRUE, TRUE) + labs(x = "Conservation of the\nmouse loop (phastCons)", title = NULL) +
    theme(axis.title.x = element_text(lineheight = 0.9))
  legB <- cowplot::get_plot_component(panel("B", TRUE, TRUE, legend = TRUE) + guides(colour = guide_legend(ncol = 1)) +
                                        theme(legend.key.spacing.y = unit(0, "mm"), legend.key.height = unit(2.4, "mm")),
                                      "guide-box-bottom", return_all = TRUE)
  grid <- pB / wrap_elements(full = legB) + plot_layout(heights = c(1, 0.30))
  W <- as.numeric(Sys.getenv("FIG_W", 40)); H <- as.numeric(Sys.getenv("FIG_H", PH + 14))
  name <- sprintf("Fig6_loop_retention_curve_defB_%gx%gmm", W, H)
}
# SHOW=Bbox (user 2026-10-20): the style of Fig 6A/B - square plotting area FIX_PANEL mm, boxed legend on the right with
# the full group names wrapped and the key on their first line, Matched orange, every text 7 pt and stars 6 pt
if (Sys.getenv("SHOW") == "Bbox") {
  FXP <- as.numeric(Sys.getenv("FIX_PANEL", 20.3))
  COLB <- LINE_COL; COLB[["Expression/GC/length-matched"]] <- "#E69F00"
  DISP <- setNames(c("MixT-down", "Expression/\nGC/length-\nmatched", "Axon-\ntranslated", "Others"), GRP)
  # MATCH_CTRL=1 (user 2026-10-21): the matched set is named "Matched control" everywhere in Fig 6
  if (Sys.getenv("MATCH_CTRL") == "1") DISP[["Expression/GC/length-matched"]] <- "Matched\ncontrol"
  KT <-as.numeric(Sys.getenv("KEY_TOP", 1.2))
  key_line <- function(data, params, size) {
    y <- grid::unit(1, "npc") - grid::unit(KT, "mm")
    grid::segmentsGrob(0, y, 1, y, gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt"))
  }
  d <- C[definition == "B"][, group := factor(group, GRP)]
  t <- GLMM[definition == "B"][match(GRP[-1], vs)]
  key <- data.table(grp = GRP[-1], y = c(93, 80, 67), lab = ifelse(is.na(t$q), "n/a", stars(t$q)))
  key[, txt := ifelse(lab %in% c("ns", "n/a"), lab, gsub("*", STAR, lab, fixed = TRUE))][, star := !lab %in% c("ns", "n/a")]
  pB <- ggplot(d, aes(x, 100 * fit, colour = group, fill = group)) +
    geom_ribbon(aes(ymin = 100 * lo, ymax = 100 * hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = lw(0.75), key_glyph = key_line) +
    annotate("segment", x = 0.04, xend = 0.16, y = key$y, yend = key$y, colour = COLB[key$grp], linewidth = lw(0.75)) +
    annotate("text", x = 0.20, y = key$y, label = key$txt, hjust = 0, vjust = 0.45,
             family = ifelse(key$star, STAR_FONT, FONT), size = pt(ifelse(key$star, 6, FONT_PT))) +
    scale_colour_manual(values = COLB, breaks = GRP, limits = GRP, labels = DISP, drop = FALSE, name = NULL) +
    scale_fill_manual(values = COLB, limits = GRP, drop = FALSE, guide = "none") +
    guides(colour = guide_legend(ncol = 1)) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = seq(0, 100, 25)) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 100), expand = FALSE, clip = "on") +
    # XLAB_G / YLAB_G (user 2026-10-21: every stem-loop is a CNGG(N) stem-loop); unset = old titles
    labs(x = Sys.getenv("XLAB_G", "Conservation of the\nmouse loop (phastCons)"), y = Sys.getenv("YLAB_G", "Mouse loops kept\nin human (%)")) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"),
          axis.title = element_text(size = FONT_PT, colour = "black", lineheight = 0.9),
          axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          legend.position = "right", legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_BOX_SPACE", 3)), "mm"),
          legend.text = element_text(size = FONT_PT, colour = "black", margin = margin(l = 0.6, r = 0.2, unit = "mm")),
          legend.key.width = unit(2, "mm"), legend.key.height = unit(2.3, "mm"),
          legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_VSPACE", 0.7)), "mm"),
          # LEG_BOX=0 (user, 2026-10-29): no rule around the legend. Default 1 keeps the box, so every
          # RUN.txt written before this switch existed still reproduces its panel byte for byte.
          legend.background = if (Sys.getenv("LEG_BOX", "1") == "1")
            element_rect(fill = "white", colour = "black", linewidth = lw(LINE_PT)) else element_blank(),
          legend.margin = margin(0.6, 0.3, 0.6, 0.3, "mm"),
          plot.margin = margin(0.5, 0.3, 0.3, 0.3, "mm"))
  grid <- wrap_plots(pB) + plot_layout(widths = unit(FXP, "mm"), heights = unit(FXP, "mm"))
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 600)
  g <- patchwork::patchworkGrob(grid)
  W <- ceiling(10 * grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)) / 10
  H <- ceiling(10 * grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)) / 10
  grDevices::dev.off()
  name <- sprintf("Fig6_loop_retention_curve_defB_legright%s%s_%gx%gmm", if (Sys.getenv("MATCH_CTRL") == "1") "_mc" else "", paste0(RSUF, GSUF), W, H)
}
for (e in c("png", "svg", "pdf")) dir.create(file.path(HERE, "..", e), showWarnings = FALSE)
ggsave(file.path(OUTR, "png", paste0(name, ".png")), grid, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), grid, width = W, height = H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
