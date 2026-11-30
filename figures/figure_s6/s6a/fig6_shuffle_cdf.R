# Dinucleotide-shuffle control as CDFs, loop definitions A / B / C (2026-10-20; the "motif density CDF" format)
#
# Each gene's own 3'UTR is shuffled preserving dinucleotide counts (so GC and CpG are held exactly) and refolded; the
# readout is observed / expected stem-loops per gene, log2((obs + 0.5) / (exp + 0.5)). A value above 0 = more loops than
# the gene's own composition predicts. Server scripts/08b_shuffle_exprmatched.py (08_shuffle.py with the Fig 6 matched
# set): MixT-down 10 shuffles per gene, Expression/GC/length-matched 3 per gene; both groups only (Axon / Others were not
# shuffled). Test: Mann-Whitney on per-gene log2 O/E, MixT-down vs matched (one test per definition).
# Data: data/shuffle_obs_exp_exprmatched.tsv. Usage: Rscript fig6_shuffle_cdf.R -> png|svg|pdf/Fig6_shuffle_CDF_defABC_*
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
SCR <- file.path(HERE, "..", "data"); ST <- file.path(HERE, "..", "stats")
PW <- as.numeric(Sys.getenv("PANEL_W", 32)); PH <- as.numeric(Sys.getenv("PANEL_H", 30))
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5; STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
GRP <- c("MixT-down", "Expression/GC/length-matched")
LINE_COL <- setNames(c("#7B2CBF", "#000000"), GRP)
DEF_TITLE <- c(A = "A: 35-nt fold", B = "B: loop = CNGGN", C = "C: 200-nt pentaloop")
stars <- function(p) ifelse(p < 1e-4, "****", ifelse(p < 1e-3, "***", ifelse(p < 1e-2, "**", ifelse(p < 0.05, "*", "ns"))))
key_line <- function(data, params, size) grid::segmentsGrob(0, 0.5, 1, 0.5,
  gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt"))

s <- fread(file.path(SCR, "shuffle_obs_exp_exprmatched.tsv")); setnames(s, 1, "gene")
s[, grp := factor(ifelse(group == "MixT-down", GRP[1], GRP[2]), GRP)]
ST_ROWS <- list(); P <- list()
for (D in c("A", "B", "C")) {
  d <- s[, .(gene, grp, obs = get(paste0(D, "_obs")), exp = get(paste0(D, "_exp")))][is.finite(exp)]
  d[, v := log2((obs + 0.5) / (exp + 0.5))]
  a <- d[grp == GRP[1], v]; b <- d[grp == GRP[2], v]
  p <- wilcox.test(a, b)$p.value
  ST_ROWS[[D]] <- data.table(definition = D, n_MT = length(a), n_matched = length(b),
                             pooled_OE_MT = d[grp == GRP[1], sum(obs) / sum(exp)], pooled_OE_matched = d[grp == GRP[2], sum(obs) / sum(exp)],
                             median_log2OE_MT = median(a), median_log2OE_matched = median(b), p = p)
  lab <- stars(p); is_ns <- lab == "ns"
  P[[D]] <- ggplot(d, aes(v, colour = grp)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = lw(0.4), colour = "#9E9E9E") +
    stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key_line) +
    annotate("segment", x = 0.9, xend = 1.5, y = 0.12, yend = 0.12, colour = LINE_COL[2], linewidth = lw(0.75)) +
    annotate("text", x = 1.7, y = 0.12, label = if (is_ns) "ns" else gsub("*", STAR, lab, fixed = TRUE), hjust = 0, vjust = 0.45,
             family = if (is_ns) FONT else STAR_FONT, size = pt(if (is_ns) SMALL_PT else 5)) +
    scale_colour_manual(values = LINE_COL, breaks = GRP, name = NULL) +
    scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(-2.5, 3), ylim = c(0, 1), expand = FALSE, clip = "on") +
    labs(x = if (D == "B") "Observed / expected stem-loops (log2)" else NULL, y = if (D == "A") "CDF" else NULL, title = DEF_TITLE[[D]]) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
          axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(1, "mm"), plot.title = element_text(size = FONT_PT, hjust = 0.5, margin = margin(b = 1, unit = "mm")),
          legend.position = "none", plot.margin = margin(1, 2.5, 1, 1, "mm"))
}
S <- rbindlist(ST_ROWS); print(S); fwrite(S, file.path(ST, "fig6_shuffle_cdf_stats.csv"))
# SHOW=BOX: Figure S6A as a violin+box pair (user 2026-11-02, "저 tail length 처럼"), drawn to the Figure 4 H-K
# recipe in code/xyz_boxplots.R rather than approximated: plotting rectangle fixed in mm, coord xlim 0.5-2.5,
# UNTRIMMED violin of width 0.9 with a 0.28-wide box inside, 1-pt bright-green median, 6-pt star over a plain
# bracket, x names at 45 deg, short y title, readout name as a one-line panel title. The Chan-Woo rule only; the same
# per-gene log2 O/E and the same Mann-Whitney as the CDF above - p is taken from the stats table, not recomputed.
if (Sys.getenv("SHOW") == "BOX") {
  GB     <- c("Matched", "MixT-\ndown")
  FILL   <- setNames(c("#E69F00", "#7B2CBF"), GB)
  VLIN   <- setNames(c("#F2CF7F", "#B38BDC"), GB)   # half-strength tint for the violin outline
  MEDIAN <- "#00FF00"; STAR_PT <- 6
  d <- s[is.finite(B_exp), .(group = factor(ifelse(group == "MixT-down", GB[2], GB[1]), GB),
                             value = log2((B_obs + 0.5) / (B_exp + 0.5)))]
  lab <- stars(S[definition == "B", p])
  box <- d[, { q <- quantile(value, c(.25, .5, .75), names = FALSE); iqr <- q[3] - q[1]
               .(lower = q[1], middle = q[2], upper = q[3],
                 ymin = min(value[value >= q[1] - 1.5 * iqr]),
                 ymax = max(value[value <= q[3] + 1.5 * iqr])) }, by = group]
  VW <- 0.9; BW <- 0.28
  vb <- ggplot_build(ggplot(d, aes(group, value)) + geom_violin(trim = FALSE, width = VW))$data[[1]]
  lo <- min(vb$y); hi <- max(vb$y); span <- hi - lo
  BRY   <- hi + 0.06 * span                      # the bracket sits above the taller violin, as in Figure 4
  y_lim <- c(lo - 0.02 * span, BRY + 0.13 * span)
  stopifnot(y_lim[1] < lo, y_lim[2] > BRY)       # a density shape cut by the panel edge is a data error
  PWB <- as.numeric(Sys.getenv("BOX_PANEL_W", 12.8)); PHB <- as.numeric(Sys.getenv("BOX_PANEL_H", 15.5))
  pbx <- ggplot(d, aes(group, value)) +
    geom_violin(aes(fill = group, colour = group), alpha = 0.35, width = VW, trim = FALSE, linewidth = lw(0.25)) +
    geom_boxplot(data = box, aes(x = group, ymin = ymin, lower = lower, middle = middle, upper = upper,
                                 ymax = ymax, fill = group), stat = "identity", inherit.aes = FALSE,
                 width = BW, colour = "black", linewidth = lw(LINE_PT),
                 median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
    annotate("segment", x = 1, xend = 2, y = BRY, yend = BRY, linewidth = lw(LINE_PT)) +
    annotate("text", x = 1.5, y = BRY, label = gsub("*", STAR, lab, fixed = TRUE), vjust = -0.3,
             family = STAR_FONT, size = pt(STAR_PT)) +
    scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = VLIN, guide = "none") +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 4),
                       labels = function(b) sub("^-?0$", "0", format(b, drop0trailing = TRUE, trim = TRUE))) +
    coord_cartesian(xlim = c(0.5, 2.5), ylim = y_lim, expand = FALSE, clip = "off") +
    labs(title = Sys.getenv("BOX_TITLE", "Shuffle control"), x = NULL,
         y = parse(text = 'paste("Log"[2]," (O/E)")')) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"),
          axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, lineheight = 0.9,
                                     margin = margin(t = 0.8, unit = "mm")),
          axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1.5, unit = "mm")),
          axis.title.y = element_text(size = FONT_PT, colour = "black", margin = margin(r = 0.5, unit = "mm")),
          panel.widths = unit(PWB, "mm"), panel.heights = unit(PHB, "mm"),
          # right margin 1.8 mm so the title, which is wider than the plotting area, clears the file edge
          plot.margin = margin(0.6, as.numeric(Sys.getenv("BOX_RM", 1.8)), 0, 0, "mm"))
  fixed_mm <- function(p) {   # measure the furniture so the file is exactly panel + furniture
    ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 600); on.exit(dev.off())
    g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
    ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE); hh <- grid::convertHeight(g$heights, "mm", valueOnly = TRUE)
    c(left = sum(ww[seq_len(pl$l - 1)]), right = sum(ww[-seq_len(pl$r)]),
      top = sum(hh[seq_len(pl$t - 1)]), bottom = sum(hh[-seq_len(pl$b)]))
  }
  m  <- fixed_mm(pbx)
  WX <- ceiling(10 * (m[["left"]] + PWB + m[["right"]])) / 10
  HX <- ceiling(10 * (m[["top"]]  + PHB + m[["bottom"]])) / 10
  cat(sprintf("furniture mm  left %.2f right %.2f top %.2f bottom %.2f -> file %.1f x %.1f mm\n",
              m[["left"]], m[["right"]], m[["top"]], m[["bottom"]], WX, HX))
  cat(sprintf("p = %.3g -> %s | medians  %s %.3f  %s %.3f\n", S[definition == "B", p], lab,
              GB[1], box[group == GB[1], middle], "MixT-down", box[group == GB[2], middle]))
  nameX <- sprintf("Fig6S_shuffle_BOX_%gx%gmm", WX, HX)
  for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), showWarnings = FALSE)
  ggsave(file.path(OUTR, "png", paste0(nameX, ".png")), pbx, width = WX, height = HX, units = "mm",
         dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(file.path(OUTR, "svg", paste0(nameX, ".svg")), pbx, width = WX, height = HX, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(nameX, ".svg")), file.path(OUTR, "pdf", paste0(nameX, ".pdf")))
  cat("wrote", nameX, "\n"); quit(save = "no")
}
# SHOW=B: Figure S6 version (2026-10-21) - the Chan-Woo rule only, house style of the main Fig 6 CDFs: no definition title,
# Matched orange, 20.3-mm square plotting area, in-panel key line + 6-pt stars, legend below in two rows, Log2 capital L
if (Sys.getenv("SHOW") == "B") {
  # LEG_RIGHT=1 (user 2026-10-21: S6 in the main Fig 6B style): boxed legend right of the panel, full names wrapped as
  # in 6A/6B, key line on the first line of a wrapped name (1.2 mm below the key top), 3 mm from the panel
  LEG_RIGHT <- Sys.getenv("LEG_RIGHT") == "1"
  COL_B <- setNames(c("#7B2CBF", "#E69F00"), GRP)
  LAB_B <- if (LEG_RIGHT) c("MixT-down", "Expression/\nGC/length-\nmatched") else c("MixT-down", "Expression/GC/\nlength-matched")
  # MATCH_CTRL=1 (user 2026-10-21): the matched set is named "Matched control", as in main Fig 6
  MC <- Sys.getenv("MATCH_CTRL") == "1"
  if (MC) LAB_B[2] <- "Matched\ncontrol"
  key_top <- function(data, params, size) grid::segmentsGrob(0, grid::unit(1, "npc") - grid::unit(1.2, "mm"), 1,
    grid::unit(1, "npc") - grid::unit(1.2, "mm"), gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt"))
  KY <- if (LEG_RIGHT) 0.19 else 0.12   # in-panel key row, lifted as KEY_DY in 6A/6B
  d <- s[, .(gene, grp, obs = B_obs, exp = B_exp)][is.finite(exp)][, v := log2((obs + 0.5) / (exp + 0.5))]
  lab <- stars(S[definition == "B", p]); is_ns <- lab == "ns"
  pb <- ggplot(d, aes(v, colour = grp)) +
    geom_vline(xintercept = 0, linetype = "22", linewidth = lw(LINE_PT), colour = "black") +
    stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = if (LEG_RIGHT) key_top else key_line) +
    annotate("segment", x = 0.5, xend = 1.05, y = KY, yend = KY, colour = COL_B[2], linewidth = lw(0.75)) +
    annotate("text", x = 1.2, y = KY, label = if (is_ns) "ns" else gsub("*", STAR, lab, fixed = TRUE), hjust = 0, vjust = 0.45,
             family = if (is_ns) FONT else STAR_FONT, size = pt(if (is_ns) FONT_PT else 6)) +
    scale_colour_manual(values = COL_B, breaks = GRP, labels = LAB_B, name = NULL) +
    scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(-2.5, 3), ylim = c(0, 1), expand = FALSE, clip = "on") +
    # PANEL_TITLE (user 2026-10-21, S6A): a short title centred over the plotting area, 7 pt, as the region headers of
    # main Fig 6A ("Dinucleotide shuffle"); unset = no title (the file reproduces byte-identically)
    labs(x = Sys.getenv("XLAB_SHUF", "Log<sub>2</sub> (observed /<br>expected stem-loops)"), y = "CDF",   # XLAB_SHUF: user 2026-10-21
         title = if (nzchar(Sys.getenv("PANEL_TITLE"))) Sys.getenv("PANEL_TITLE") else NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title.y = element_text(size = FONT_PT, colour = "black"),
          axis.title.x = ggtext::element_markdown(size = FONT_PT, colour = "black", lineheight = 1.1, halign = 0.5),
          axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(1, "mm"), legend.position = if (LEG_RIGHT) "right" else "bottom", legend.direction = "vertical",
          legend.background = if (LEG_RIGHT) element_rect(fill = "white", colour = "black", linewidth = lw(LINE_PT)) else element_blank(),
          legend.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9, margin = margin(l = 0.8, unit = "mm")),
          legend.key.width = unit(if (LEG_RIGHT) 2 else 3, "mm"), legend.key.height = unit(if (LEG_RIGHT) 2.3 else 2.6, "mm"),
          legend.key.spacing.y = unit(0.7, "mm"),
          legend.margin = if (LEG_RIGHT) margin(0.6, 0.3, 0.6, 0.3, "mm") else margin(0, 0, 0, 0),
          legend.box.spacing = unit(if (LEG_RIGHT) 3 else 1.5, "mm"),
          # TITLE_GAP (mm, user 2026-10-21: "title further from the panel"): space between the title and the plotting area
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = as.numeric(Sys.getenv("TITLE_GAP", 1)), unit = "mm")),
          plot.margin = if (LEG_RIGHT) margin(0.5, 0.1, 0.3, 0.1, "mm") else margin(1, 2, 1, 1, "mm"))
  gb <- wrap_plots(pb) + plot_layout(widths = unit(20.3, "mm"), heights = unit(20.3, "mm"))
  ragg::agg_png(tempfile(fileext = ".png"), width = 200, height = 200, units = "mm", res = 600)
  g <- patchwork::patchworkGrob(gb)
  WB <- ceiling(10 * grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)) / 10
  HB <- ceiling(10 * grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)) / 10
  grDevices::dev.off()
  nameB <- sprintf("Fig6S_shuffle_CDF_defB_%s%s%gx%gmm", if (LEG_RIGHT) "legright_" else "", if (nzchar(Sys.getenv("PANEL_TITLE"))) paste0("title_", if (MC) "mc_" else "") else if (MC) "mc_" else "", WB, HB)
  ggsave(file.path(OUTR, "png", paste0(nameB, ".png")), gb, width = WB, height = HB, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTR, "svg", paste0(nameB, ".svg")), gb, width = WB, height = HB, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(nameB, ".svg")), file.path(OUTR, "pdf", paste0(nameB, ".pdf")))
  cat("wrote", nameB, "\n"); quit(save = "no")
}
leg <- cowplot::get_plot_component(P$A + theme(legend.position = "bottom",
  legend.text = element_text(size = SMALL_PT, margin = margin(l = 0.8, r = 2, unit = "mm")),
  legend.key.width = unit(3, "mm"), legend.key.height = unit(2.3, "mm"), legend.margin = margin(0, 0, 0, 0)),
  "guide-box-bottom", return_all = TRUE)
grid <- (P$A | P$B | P$C) / wrap_elements(full = leg) + plot_layout(heights = c(1, 0.12))
W <- 3 * PW; H <- PH + 4
name <- sprintf("Fig6_shuffle_CDF_defABC_%gx%gmm", W, H)
for (e in c("png", "svg", "pdf")) dir.create(file.path(HERE, "..", e), showWarnings = FALSE)
ggsave(file.path(OUTR, "png", paste0(name, ".png")), grid, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), grid, width = W, height = H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
