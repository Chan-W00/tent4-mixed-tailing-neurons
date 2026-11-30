# S6: CNGG(N) stem-loops in previously reported localized-transcript lists, each against its own matched control
# (2026-10-20; user asked for bars).
# One row per list, MixT-down (this study) on top. Left: 3'UTR stem-loops per kb, ratio of the list mean to its own
# Expression/GC/length-matched control (line at 1). Right: phastCons per stem-loop, list minus its matched control (line at 0).
# Error bars = 95 % bootstrap interval (genes resampled). Prior lists are drawn WITHOUT the TENT4 targets (dCKO-down U MixT-down), so an excess
# carried by TENT4 targets inside a list is not credited to the list; MixT-down is drawn whole. Stars: BH q over the 8 lists
# (Mann-Whitney for density, gene-cluster bootstrap for phastCons); MixT-down and dCKO-down (this study, drawn whole, light purple): own p. Data: stats/prior_lists_motif.csv
# (code/prior_lists_motif.py). House style: 7-pt text, 6-pt stars, 0.5-pt lines, text black.
# HOUSE=1 (user 2026-10-21: match the main Fig 6 panels): plotting areas fixed at PANEL_W x PANEL_H mm (default 20.3 x 29),
# bars outlined in black 0.5 pt as the main reporter qPCR bars, prior lists light grey #E0E0E0, reference line grey dashed,
# error bars black 0.5 pt with caps; file cut to its content -> Fig6S_prior_lists_stemloop_house_<W>x<H>mm.
# Usage: Rscript fig6s_prior_lists_bars.R -> png|svg|pdf/Fig6S_prior_lists_stemloop_<W>x<H>mm
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))); setwd(HERE)
W <- as.numeric(Sys.getenv("FIG_W", 154)); H <- as.numeric(Sys.getenv("FIG_H", 44))
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5; STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
HOUSE <- Sys.getenv("HOUSE") == "1"
PW <- as.numeric(Sys.getenv("PANEL_W", 20.3)); PH <- as.numeric(Sys.getenv("PANEL_H", 29))
stars <- function(q) ifelse(q < 1e-4, "****", ifelse(q < 1e-3, "***", ifelse(q < 1e-2, "**", ifelse(q < 0.05, "*", "ns"))))

PSUF <- Sys.getenv("PSUF", "")   # PSUF (2026-10-22): alternative matching (prior_lists_motif.py PSUF)
ST <- Sys.getenv("STATS_DIR", "../stats"); OUTB <- Sys.getenv("OUT_BASE", Sys.getenv("OUTDIR", "../_rebuild"))   # archive 2026-11-03: a re-run from the
# archive writes to <panel>/_rebuild, never back into the panel folder; OUT_BASE / OUTDIR override it.
# This file was refreshed from the working copy on 2026-11-03: the archived one predated the 2026-11-02
# switches GAP / YEXP / LAB_NO_YEAR / LAB_NO_NEQ / LAB_NO_N and could not run the adopted recipe. The old
# archive copy is in ../_superseded_MTdown81_2026-11-03/code/.   # STATS_DIR / OUT_BASE (2026-11-03)
PFILE <- Sys.getenv("PRIOR_CSV", sprintf("prior_lists_motif%s.csv", PSUF))
d <- fread(file.path(ST, PFILE))
# this study drawn whole (dCKO-down = all 443; its non-MixT-down part gives the same answer, see stats csv);
# prior lists drawn without the TENT4 targets
STUDY <- c("MixT-down (this study)", "dCKO-down (this study)")
d <- d[(list %in% STUDY & version == "all genes") | (!list %like% "this study" & version == "without dCKO-down")]
SHORT <- c("MixT-down (this study)" = "MixT-down (this study)",
           "dCKO-down (this study)" = "dCKO-down (this study)",
           "Hale et al., 2021, Dendrite-present" = "Hale 2021, dendrite-present",
           "Hale et al., 2021, Dendrite-enriched" = "Hale 2021, dendrite-enriched",
           "Hale et al., 2021, Dendritic FMRP target" = "Hale 2021, dendritic FMRP target",
           "Tushev et al., 2018, Neuropil-enriched" = "Tushev 2018, neuropil-enriched",
           "Stickels et al., 2021, Dendrite-enriched" = "Stickels 2021, dendrite-enriched",
           "Glock et al., 2021, Neuropil-translated" = "Glock 2021, neuropil-translated",
           "Hacisuleyman et al., 2024, TurboID-PSD95" = "Hacisuleyman 2024, TurboID-PSD95",
           "Shigeoka et al., 2016, Axon-translated" = "Shigeoka 2016, axon-translated")
if (Sys.getenv("STUDY_SHORT") == "1") SHORT[STUDY] <- c("MixT-down", "dCKO-down")   # '(this study)' goes to the legend text
# label width knobs (user 2026-11-02, "B's width"): LAB_NO_NEQ drops the "n = " prefix, LAB_NO_YEAR drops the
# four-digit year, LAB_NO_N drops the count altogether (it then has to be stated in the legend instead).
d[, lab := {
  nm <- SHORT[list]
  if (Sys.getenv("LAB_NO_YEAR") == "1") nm <- sub("^([A-Za-z]+) [0-9]{4},", "\\1,", nm)
  cnt <- formatC(n, big.mark = ",", format = "d")
  if (Sys.getenv("LAB_NO_N") == "1") nm
  else sprintf(if (Sys.getenv("LAB_NO_NEQ") == "1") "%s (%s)" else "%s (n = %s)", nm, cnt)
}]   # no padding spaces
d <- d[match(names(SHORT), list)]
GAP <- as.numeric(Sys.getenv("GAP", 0.7))   # extra space between this study and the prior lists; GAP=0 = one even ladder (user 2026-11-02)
d[, y := rev(seq_len(.N)) + fifelse(list %in% STUDY, GAP, 0)]
d[, fill := fifelse(list %like% "^MixT-down", "#7B2CBF", fifelse(list %like% "^dCKO-down", "#C39BE0",
                    fifelse(list %like% "Axon", "#4A9BB8", if (HOUSE) "#E0E0E0" else "#9E9E9E")))]
d[, sd := stars(fifelse(list %in% STUDY, density_p, density_q))]
d[, sp := stars(fifelse(list %in% STUDY, phastCons_p, phastCons_q))]

bar_panel <- function(x, lo, hi, s, base, xlab, xlim, show_y, rm = as.numeric(Sys.getenv("RMARG", 6))) {
  dd <- copy(d)[, `:=`(v = get(x), l = get(lo), h = get(hi), st = get(s))]
  dd[, ns := st == "ns"][, txt := ifelse(ns, "ns", gsub("*", STAR, st, fixed = TRUE))]
  ggplot(dd, aes(y = y)) +
    geom_vline(xintercept = base, linewidth = lw(LINE_PT), linetype = "22", colour = if (HOUSE) "#9E9E9E" else "black") +
    geom_rect(aes(xmin = base, xmax = v, ymin = y - 0.32, ymax = y + 0.32, fill = fill),
              colour = if (HOUSE) "black" else NA, linewidth = lw(LINE_PT)) +
    scale_fill_identity() +
    (if (HOUSE) geom_errorbar(aes(xmin = l, xmax = h), width = 0.35, linewidth = lw(LINE_PT), orientation = "y")
     else geom_errorbarh(aes(xmin = l, xmax = h), height = 0.3, linewidth = lw(0.4))) +
    geom_text(data = dd[ns == FALSE], aes(x = pmax(h, base) + diff(xlim) * 0.02, label = txt), hjust = 0, vjust = 0.45,
              family = STAR_FONT, size = pt(6)) +
    geom_text(data = dd[ns == TRUE], aes(x = pmax(h, base) + diff(xlim) * 0.02, label = txt), hjust = 0, vjust = 0.5,
              family = FONT, size = pt(FONT_PT)) +
    scale_x_continuous(expand = c(0, 0)) + scale_y_continuous(breaks = dd$y, labels = dd$lab, expand = expansion(add = as.numeric(Sys.getenv("YEXP", 0.6)))) +
    coord_cartesian(xlim = xlim, clip = "off") +
    labs(x = xlab, y = NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black",
          lineheight = 0.9), axis.text.y = if (show_y) element_text(size = FONT_PT, colour = "black") else element_blank(),
          axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          axis.line.x = element_line(linewidth = lw(LINE_PT)), axis.ticks.x = element_line(linewidth = lw(LINE_PT)),
          axis.ticks.length.x = unit(1, "mm"),
          plot.margin = if (HOUSE) margin(0.5, rm, 0.3, 0.3, "mm") else margin(1, 7, 1, 1, "mm"))   # room for the stars past the axis end
}
p1 <- bar_panel("density_ratio", "density_ratio_lo", "density_ratio_hi", "sd", 1,
                Sys.getenv("XLAB1", "Stem-loops per kb\n(ratio to matched control)"), c(0, as.numeric(Sys.getenv("XMAX1", 3.6))), TRUE,   # XLAB1/2: shorter titles for a narrow file; XMAX1 (2026-10-22): room for a longer MixT-down CI
                rm = as.numeric(Sys.getenv("RMARG1", Sys.getenv("RMARG", 6))))   # RMARG1/2: right margin per panel (mm)
p2 <- bar_panel("phastCons_diff", "phastCons_diff_lo", "phastCons_diff_hi", "sp", 0,
                Sys.getenv("XLAB2", "phastCons per stem-loop\n(difference from matched control)"), c(-0.12, 0.3), FALSE,
                rm = as.numeric(Sys.getenv("RMARG2", Sys.getenv("RMARG", 6))))
fig <- p1 + p2 + plot_layout(widths = c(1, 1))
name <- sprintf("Fig6S_prior_lists_stemloop_%gx%gmm", W, H)
# DENSITY_ONLY=1 (user 2026-10-21): stem-loop density panel only, no phastCons - the S6 claim here is about the motif
DENSITY_ONLY <- Sys.getenv("DENSITY_ONLY") == "1"
if (HOUSE) {
  fig <- if (DENSITY_ONLY) wrap_plots(p1) + plot_layout(widths = unit(PW, "mm"), heights = unit(PH, "mm")) else
    p1 + p2 + plot_layout(widths = unit(c(PW, PW), "mm"), heights = unit(PH, "mm"))
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 600)
  g <- patchwork::patchworkGrob(fig)
  W <- ceiling(10 * grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)) / 10
  H <- ceiling(10 * grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)) / 10
  grDevices::dev.off()
  name <- sprintf("Fig6S_prior_lists_stemloop_house_%s%s%gx%gmm", if (DENSITY_ONLY) "density_" else "", if (nzchar(PSUF)) paste0(sub("^_", "", PSUF), "_") else "", W, H)
}
# archive 2026-11-04: recursive, so the folder can rebuild itself from scratch - without it
# dir.create cannot make <panel>/_rebuild/png when _rebuild does not exist yet and ggsave aborts.
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUTB, e), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUTB, "png", paste0(name, ".png")), fig, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTB, "svg", paste0(name, ".svg")), fig, width = W, height = H, units = "mm", device = svglite::svglite,
       system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTB, "svg", paste0(name, ".svg")), file.path(OUTB, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
