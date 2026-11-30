# S6: human loop retention does not depend on the +-100 nt window (2026-10-20)
#
# The retention call (loop_retention_abc.py) asks for a human loop of the same definition within +-W nt of the mouse
# loop's offset from the stop codon; W = 100 nt in the main figure is a choice. Redone at W = 50 and 200 nt. Points = % of
# mouse loops kept per group, error bars = 95 % gene-cluster bootstrap interval (genes resampled, 2,000 x); lines join the
# three windows. Stars = MixT-down vs Expression/GC/length-matched at that window, mixed-effects logistic regression
# kept ~ group + (1 | gene), BH over the 3 controls (loop_retention_glmm.R, WINDOW=50/100/200), printed above MixT-down.
# Usage: Rscript fig6s_retention_window.R -> png|svg|pdf/Fig6S_retention_window_defABC_*
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
ST <- file.path(HERE, "..", "stats")
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5; STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
GRP <- c("MixT-down", "Expression/GC/length-matched", "Axon-translated", "Others")
COL <- setNames(c("#7B2CBF", "#000000", "#4A9BB8", "#C8C8C8"), GRP)
DEF_TITLE <- c(A = "A: 35-nt fold", B = "B: loop = CNGGN", C = "C: 200-nt pentaloop")
stars <- function(q) ifelse(is.na(q), "", ifelse(q < 1e-4, "****", ifelse(q < 1e-3, "***", ifelse(q < 1e-2, "**", ifelse(q < 0.05, "*", "ns")))))
RSUF <- Sys.getenv("RSUF", "")   # RSUF (2026-10-22): alternative matched set, inputs and outputs suffixed
set.seed(20261020)
CI <- rbindlist(lapply(c(50, 100, 200), function(w) {
  L <- fread(file.path(ST, sprintf("loop_retention_abc_loops_w%d%s.csv", w, RSUF)))
  L[, { g <- .SD[, .(k = sum(retained), n = .N), by = gene]
        b <- replicate(2000, { i <- sample.int(nrow(g), replace = TRUE); sum(g$k[i]) / sum(g$n[i]) })
        .(pct = 100 * sum(g$k) / sum(g$n), lo = 100 * quantile(b, 0.025), hi = 100 * quantile(b, 0.975)) }, by = .(definition, group)][, window := w]
}))
Q <- rbindlist(lapply(c(50, 100, 200), function(w) fread(file.path(ST, sprintf("loop_retention_glmm_w%d%s%s.csv", w, RSUF, Sys.getenv("GLMM_SUF", ""))))[
  model == "unadjusted" & vs == "Expression/GC/length-matched", .(definition, q, window = w)]))
fwrite(merge(CI, Q, by = c("definition", "window"), all.x = TRUE), file.path(ST, sprintf("retention_window_sensitivity%s%s.csv", RSUF, Sys.getenv("GLMM_SUF", ""))))
CI[, grp := factor(group, GRP)][, xw := factor(window, c(50, 100, 200), c("±50", "±100", "±200"))]
panel <- function(D, show_y) {
  d <- CI[definition == D]; q <- Q[definition == D][, xw := factor(window, c(50, 100, 200), c("±50", "±100", "±200"))]
  q <- merge(q, d[group == "MixT-down", .(xw, hi)], by = "xw")[, lab := stars(q)][, ns := lab == "ns"][, txt := ifelse(ns, "ns", gsub("*", STAR, lab, fixed = TRUE))]
  dodge <- position_dodge(width = 0.45)
  ggplot(d, aes(xw, pct, colour = grp, group = grp)) +
    geom_line(position = dodge, linewidth = lw(0.6)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, position = dodge, linewidth = lw(0.4)) +
    geom_point(position = dodge, size = 0.9) +
    geom_text(data = q[ns == FALSE], aes(xw, hi + 4, label = txt), inherit.aes = FALSE, family = STAR_FONT, size = pt(3.6), nudge_x = -0.17) +
    geom_text(data = q[ns == TRUE], aes(xw, hi + 4, label = txt), inherit.aes = FALSE, family = FONT, size = pt(SMALL_PT), nudge_x = -0.17) +
    scale_colour_manual(values = COL, breaks = GRP, name = NULL) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    labs(x = if (D == "B") "Window around the mouse loop position (nt)" else NULL, y = if (show_y) "Mouse loops kept\nin human (%)" else NULL, title = DEF_TITLE[[D]]) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, lineheight = 0.9),
          axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)), axis.ticks.length = unit(1, "mm"),
          plot.title = element_text(size = FONT_PT, hjust = 0.5, margin = margin(b = 1, unit = "mm")), legend.position = "none",
          plot.margin = margin(1, 2.5, 1, 1, "mm"))
}
# SHOW=B: the paper version (the Chan-Woo rule only, user 2026-10-20) in the Fig 6F house style - no definition title, 7-pt
# text, 6-pt stars, Matched orange, boxed legend on the right with the full names wrapped, 20.3-mm square plot area
if (Sys.getenv("SHOW") == "B") {
  GRP2 <- c("MixT-down", "Expression/GC/length-matched", "Axon-translated", "Others")
  LAB2 <- c("MixT-down", "Expression/\nGC/length-\nmatched", "Axon-\ntranslated", "Others")
  COL2 <- setNames(c("#7B2CBF", "#E69F00", "#4A9BB8", "#C8C8C8"), GRP2)
  d <- CI[definition == "B"]
  q <- Q[definition == "B"][, xw := factor(window, c(50, 100, 200), c("±50", "±100", "±200"))]
  q <- merge(q, d[group == "MixT-down", .(xw, hi)], by = "xw")[, lab := stars(q)][, ns := lab == "ns"][
    , txt := ifelse(ns, "ns", gsub("*", STAR, lab, fixed = TRUE))]
  dodge <- position_dodge(width = 0.45)
  p <- ggplot(d, aes(xw, pct, colour = grp, group = grp)) +
    geom_line(position = dodge, linewidth = lw(0.6)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, position = dodge, linewidth = lw(0.4)) +
    geom_point(position = dodge, size = 0.9) +
    geom_text(data = q[ns == FALSE], aes(xw, hi + 5, label = txt), inherit.aes = FALSE, family = STAR_FONT, size = pt(6),
              nudge_x = -0.17) +
    geom_text(data = q[ns == TRUE], aes(xw, hi + 5, label = txt), inherit.aes = FALSE, family = FONT, size = pt(FONT_PT),
              nudge_x = -0.17) +
    scale_colour_manual(values = COL2, breaks = GRP2, labels = LAB2, name = NULL) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
    # PANEL_TITLE / TITLE_GAP (user 2026-10-21, as S6A): short title centred over the plotting area; unset = old file
    # XLAB_F / YLAB_F (user 2026-10-21: CNGG(N) stem-loop naming); unset = old titles
    labs(x = Sys.getenv("XLAB_F", "Window around the\nmouse loop position (nt)"), y = Sys.getenv("YLAB_F", "Mouse loops kept\nin human (%)"),
         title = if (nzchar(Sys.getenv("PANEL_TITLE"))) Sys.getenv("PANEL_TITLE") else NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"),
          axis.title = element_text(size = FONT_PT, colour = "black", lineheight = 0.9),
          axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(1, "mm"),
          # PANEL_W / LEG_SPACE (user 2026-10-21: F stacked over G in one column): plotting-area width and legend gap as
          # the hESC panel (30 mm, 3 mm) so axes and legends line up; defaults 20.3 / 2.5 = old file
          panel.widths = unit(as.numeric(Sys.getenv("PANEL_W", 20.3)), "mm"), panel.heights = unit(20.3, "mm"),
          legend.position = "right", legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_SPACE", 2.5)), "mm"),
          legend.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9, margin = margin(l = 0.8, unit = "mm")),
          legend.key.width = unit(3, "mm"), legend.key.height = unit(2.6, "mm"), legend.key.spacing.y = unit(0.7, "mm"),
          legend.background = element_rect(colour = "black", fill = "white", linewidth = lw(LINE_PT)),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5,
                                    margin = margin(b = as.numeric(Sys.getenv("TITLE_GAP", 1)), unit = "mm")),
          legend.margin = margin(0.6, 0.6, 0.6, 0.5, "mm"), plot.margin = margin(1, 1, 1, 1, "mm"))
  # LEG_BELOW=1 (user 2026-10-21: F and G side by side under the top of the C row): boxed legend under the panel in two
  # rows, starting at the panel's left edge; Matched in two lines, Axon-translated in one
  if (Sys.getenv("LEG_BELOW") == "1") p <- p +
    scale_colour_manual(values = COL2, breaks = GRP2, name = NULL,
                        labels = c("MixT-down", "Expression/GC/\nlength-matched", "Axon-translated", "Others")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.justification = "left",
          legend.location = "plot", legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_SPACE", 1.5)), "mm"),
          legend.key.spacing.x = unit(1.5, "mm"), legend.key.spacing.y = unit(0.5, "mm"))
  # LEG_V2=1 (user 2026-10-21, with S6G): no frame; one key per group (line + dot, no error bar) on the first text line;
  # the two-line Matched entry last; key size as S6G so the two legends match
  V2 <- Sys.getenv("LEG_BELOW") == "1" && Sys.getenv("LEG_V2") == "1"
  if (V2) {
    KT <- as.numeric(Sys.getenv("KEY_TOP", 1.2))
    keyF <- function(data, params, size) {
      y <- grid::unit(1, "npc") - grid::unit(KT, "mm")
      ln <- draw_key_path(transform(data, linewidth = lw(0.6), linetype = 1), params, size); ln$y0 <- y; ln$y1 <- y; ln$x0 <- grid::unit(0, "npc"); ln$x1 <- grid::unit(1, "npc")
      dt <- draw_key_point(data, params, size); dt$y <- y
      grid::grobTree(ln, dt)
    }
    p$layers[[1]] <- geom_line(position = dodge, linewidth = lw(0.6), show.legend = FALSE)
    p$layers[[2]] <- geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.25, position = dodge, linewidth = lw(0.4),
                                   show.legend = FALSE)
    p$layers[[3]] <- geom_point(position = dodge, size = 0.9, key_glyph = keyF)
    p <- p + scale_colour_manual(values = COL2, name = NULL,
                                 breaks = c("MixT-down", "Axon-translated", "Others", "Expression/GC/length-matched"),
                                 # LEG_1LINE=1 (user 2026-10-21): the Matched name in one line, the legend in two lines
                                 labels = c("MixT-down", "Axon-translated", "Others",
                                            if (Sys.getenv("LEG_1LINE") == "1") "Expression/GC/length-matched"
                                            else "Expression/GC/\nlength-matched")) +
      guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
      theme(legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
            legend.key.width = unit(3.2, "mm"), legend.key.height = unit(2.3, "mm"),
            legend.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9, vjust = 1,
                                       margin = margin(l = 0.6, r = 0.2, unit = "mm")))
    # LEG_FLOW=1 (user 2026-10-21: S6F at most 44.3 mm wide; the full names cannot fit two lines, so three): row 1
    # MixT-down, Others (as S6G's row 1), row 2 Axon-translated, row 3 the one-line Matched name; each row its own legend
    # (fill and shape carry rows 2 and 3 through empty layers) so the rows do not share column widths
    if (Sys.getenv("LEG_FLOW") == "1") {
      keyFix <- function(col) function(data, params, size) keyF(transform(data, colour = col, shape = 19, size = 0.9), params, size)
      MB <- "Expression/GC/length-matched"; AX <- "Axon-translated"
      MLAB <- if (Sys.getenv("LEG_1LINE") == "1") MB else "Expression/GC/\nlength-matched"
      e <- data.frame(xw = d$xw[1], pct = NA_real_, ax = AX, mb = MB)
      # MATCH_CTRL=1 (user 2026-10-21): "Matched control" as in main Fig 6; the shorter name lets the legend fit two
      # lines: row 1 MixT-down, Axon-translated / row 2 Others, Matched control (row 2 = a fill legend on an empty layer)
      MC <- Sys.getenv("MATCH_CTRL") == "1"
      if (MC) {
        keyBy <- function(data, params, size) keyF(transform(data, colour = data$fill, shape = 19, size = 0.9), params, size)
        e2 <- data.frame(xw = d$xw[1], pct = NA_real_, g = factor(c("Others", MB), c("Others", MB)))
        p <- p + scale_colour_manual(values = COL2, name = NULL, breaks = c("MixT-down", AX)) +
          geom_point(data = e2, aes(xw, pct, fill = g), inherit.aes = FALSE, na.rm = TRUE, key_glyph = keyBy) +
          scale_fill_manual(values = COL2[c("Others", MB)], labels = c("Others", "Matched control"), name = NULL) +
          guides(colour = guide_legend(order = 1, nrow = 1), fill = guide_legend(order = 2, nrow = 1))
      } else
      p <- p + scale_colour_manual(values = COL2, name = NULL, breaks = c("MixT-down", "Others")) +
        geom_point(data = e, aes(xw, pct, fill = ax), inherit.aes = FALSE, na.rm = TRUE, key_glyph = keyFix(COL2[[AX]])) +
        geom_point(data = e, aes(xw, pct, shape = mb), inherit.aes = FALSE, na.rm = TRUE, key_glyph = keyFix(COL2[[MB]])) +
        scale_fill_manual(values = setNames("white", AX), name = NULL) +
        scale_shape_manual(values = setNames(19, MB), labels = MLAB, name = NULL) +
        guides(colour = guide_legend(order = 1, nrow = 1), fill = guide_legend(order = 2), shape = guide_legend(order = 3))
      p <- p +
        theme(legend.box = "vertical", legend.box.just = "left",
              # LEG_JUST=right (user 2026-10-21): the legend block moved right until its longest row ends at the right edge
              legend.justification = if (Sys.getenv("LEG_JUST") == "right") "right" else "left",
              # LEG_TOP=1 (user 2026-10-21): the legend above the plot instead of under it
              legend.position = if (Sys.getenv("LEG_TOP") == "1") "top" else "bottom",
              legend.box.margin = margin(0, -as.numeric(Sys.getenv("LEG_DX", 0)), 0, 0, "mm"),   # LEG_DX: further right, mm
              legend.spacing.y = unit(as.numeric(Sys.getenv("LEG_ROW_GAP", 0.5)), "mm"))
    }
  }
  W <- as.numeric(Sys.getenv("FIG_W", 56)); H <- as.numeric(Sys.getenv("FIG_H", 36))
  name <- sprintf("Fig6S_retention_window_defB_%s%s%gx%gmm", if (nzchar(Sys.getenv("PANEL_TITLE"))) "title_" else "",
                  if (Sys.getenv("LEG_BELOW") == "1") paste0("legbelow", if (V2) "2" else "", if (Sys.getenv("LEG_1LINE") == "1") "_1line" else "", if (Sys.getenv("LEG_FLOW") == "1") "_flow" else "", if (Sys.getenv("LEG_TOP") == "1") "_top" else "", if (Sys.getenv("MATCH_CTRL") == "1") "_mc" else "", RSUF, Sys.getenv("GLMM_SUF", ""), "_") else "", W, H)
  ggsave(file.path(OUTR, "png", paste0(name, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), p, width = W, height = H, units = "mm", device = svglite::svglite,
         system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
  cat("wrote", name, "\n"); quit(save = "no")
}
leg <- cowplot::get_plot_component(panel("A", TRUE) + theme(legend.position = "bottom", legend.text = element_text(size = SMALL_PT, margin = margin(l = 0.8, r = 2, unit = "mm")),
  legend.key.width = unit(3, "mm"), legend.key.height = unit(2.3, "mm"), legend.margin = margin(0, 0, 0, 0)), "guide-box-bottom", return_all = TRUE)
grid <- (panel("A", TRUE) | panel("B", FALSE) | panel("C", FALSE)) / wrap_elements(full = leg) + plot_layout(heights = c(1, 0.12))
W <- 100; H <- 40
name <- sprintf("Fig6S_retention_window_defABC_%gx%gmm", W, H)
ggsave(file.path(OUTR, "png", paste0(name, ".png")), grid, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), grid, width = W, height = H, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
