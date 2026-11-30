# Human neuron ActD chase, DMSO vs RG7834 (TENT4 inhibitor), one 30 x 30 mm panel per gene (user, 2026-10-12):
# "draw it the same as the mouse plot" = Figure_S4_claude/code/actd_decay.R + actd_panel_row.R (final look).
# Data (read only): shared/260820_hN_ActD.xlsx, one sheet per gene; the "Normalized" block
# (rows 24-26, columns K-R) = 2^-(Ct gene - Ct GAPDH) per biological replicate, each condition / its own 0 h mean.
# Checked: rows = 3 biological replicates (technical duplicates already averaged, adjacent rows 2-7 / 9-14); the block
# recomputes exactly from the averaged Ct; the 0 h means are 1.
# Model and test as mouse: Y = exp(-k t), Y0 = 1, plateau 0, k >= 0 per condition; extra sum-of-squares F test
# (separate k vs one shared k); points mean +- SD, n = 3.
# Style as the mouse final: control (DMSO) curve/error bars #BDBDBD, dot #E0E0E0 with black edge; RG7834 #7B2CBF;
# dashed half line at 0.5; star (house ✱) in the lower-left corner; gene name italic on top; legend inside, top right.
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(readxl)})
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
pdf(NULL)   # archive 2026-10-23: keep the run from dropping an Rplots.pdf in code/
OUTR <- Sys.getenv("OUTDIR", file.path("..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
setwd(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
# 2026-10-18: the 260820 file had GAPDH RG 12 h copied from RG 4 h in all twelve sheets; 261018 is the corrected
# replacement (verified: Normalized block recomputes from the raw Ct to 1e-16, every 0 h mean exactly 1).
SRC <- Sys.getenv("HN_ACTD_SRC", "DATA_ROOT/inputs/shared/261018_hN_ActD.xlsx")
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5; FIG <- 30
STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 5; HALF_COL <- "grey55"
lw <- function(x) x / (.pt * 0.75)
COND <- c("DMSO", "RG7834")
COL <- c(DMSO = "#E0E0E0", RG7834 = "#7B2CBF"); LCOL <- c(DMSO = "#BDBDBD", RG7834 = "#7B2CBF")
EDGE <- c(DMSO = "black", RG7834 = "#7B2CBF")
TIMES <- c(0, 4, 8, 12)

sheets <- excel_sheets(SRC)
bio <- rbindlist(lapply(sheets, function(sh) {
  m <- as.matrix(suppressMessages(read_excel(SRC, sheet = sh, range = "K24:R26", col_names = FALSE)))
  lab <- unlist(suppressMessages(read_excel(SRC, sheet = sh, range = "J24", col_names = FALSE)))
  if (!identical(unname(lab), "Normalized")) stop(sh, ": no Normalized block at J24")   # some sheets have no header row 23
  data.table(sheet = sh, gene = toupper(sub("-[0-9]+$", "", sh)), rep = rep(1:3, 8),
             cond = rep(rep(COND, each = 4), each = 3), t = rep(rep(TIMES, 2), each = 3), y = as.vector(m))
}))
stopifnot(bio[t == 0, abs(mean(y) - 1) < 1e-6, by = .(gene, cond)]$V1)
summ <- bio[, .(mean = mean(y), sd = sd(y)), by = .(gene, cond, t)]

fit_gene <- function(d) {
  d <- copy(d); d[, rg := as.integer(cond == "RG7834")]
  full <- nls(y ~ exp(-(k0 * (1 - rg) + k1 * rg) * t), d, algorithm = "port", start = list(k0 = 0.05, k1 = 0.05), lower = c(0, 0))
  red  <- nls(y ~ exp(-k * t), d, algorithm = "port", start = list(k = 0.05), lower = 0)
  rss1 <- sum(resid(full)^2); rss0 <- sum(resid(red)^2); df2 <- nrow(d) - 2
  Fv <- (rss0 - rss1) / (rss1 / df2); cf <- coef(full)
  data.table(k_dmso = cf[["k0"]], k_rg = cf[["k1"]], hl_dmso = log(2) / cf[["k0"]], hl_rg = log(2) / cf[["k1"]],
             F = Fv, df1 = 1, df2 = df2, p = pf(Fv, 1, df2, lower.tail = FALSE), n_bio = 3)
}
stats <- bio[, fit_gene(.SD), by = .(sheet, gene)]
stats[, stars := fifelse(p < 1e-4, "****", fifelse(p < 1e-3, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "ns"))))]
fwrite(stats, file.path(OUTR, "hN_ActD_decay_stats.csv"))   # archive 2026-10-23: was written into code/
print(stats[, .(sheet, hl_dmso = signif(hl_dmso, 3), hl_rg = signif(hl_rg, 3), p = signif(p, 3), stars)])

XLIM <- c(-0.6, 12.8)
theme_p <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(1, "mm"),
        plot.title = element_text(size = FONT_PT, colour = "black", face = "italic", hjust = 0.5, margin = margin(0, 0, 1, 0, "mm")),
        legend.position = "inside", legend.position.inside = c(0.98, 0.98), legend.justification = c(1, 1),
        legend.background = element_blank(), legend.key = element_blank(), legend.title = element_blank(),
        legend.text = element_text(size = FONT_PT, colour = "black", margin = margin(l = 0.4, unit = "mm")),   # 7 pt like the rest (user)
        legend.key.width = unit(2.6, "mm"), legend.key.height = unit(1.9, "mm"), legend.key.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 1.5, 1, 1, "mm"))
make_panel <- function(sh) {
  s <- summ[gene == stats[sheet == sh, gene]]; st <- stats[sheet == sh]
  tt <- seq(0, 12, length.out = 200)
  cur <- rbind(data.table(cond = "DMSO", t = tt, y = exp(-st$k_dmso * tt)), data.table(cond = "RG7834", t = tt, y = exp(-st$k_rg * tt)))
  ymax <- max(1.25, ceiling(max(s$mean + s$sd) / 0.25) * 0.25)
  star <- if (st$stars == "ns") "ns" else strrep("\u2731", nchar(st$stars))
  ggplot() +
    annotate("segment", x = XLIM[1], xend = 12, y = 0.5, yend = 0.5, linetype = "22", linewidth = lw(0.35), colour = HALF_COL) +
    geom_line(data = cur, aes(t, y, colour = cond), linewidth = lw(LINE_PT * 1.2), key_glyph = "path") +
    geom_errorbar(data = s, aes(t, ymin = mean - sd, ymax = mean + sd, colour = cond), width = 0.7, linewidth = lw(0.35), show.legend = FALSE) +
    geom_point(data = s, aes(t, mean, fill = cond), colour = unname(EDGE[s$cond]), shape = 21, size = 1.1, stroke = lw(0.35), show.legend = FALSE) +
    annotate("text", x = XLIM[1] + 0.6, y = 0.04 * ymax, label = star, hjust = 0, vjust = 0,
             family = if (star == "ns") FONT else STAR_FONT, size = (if (star == "ns") SMALL_PT else STAR_PT) / .pt) +
    scale_colour_manual(values = LCOL) + scale_fill_manual(values = COL) +
    scale_x_continuous(breaks = TIMES) +
    scale_y_continuous(breaks = seq(0, ymax, 0.5), labels = function(b) sub("[.]0$", "", format(b))) +
    coord_cartesian(xlim = XLIM, ylim = c(0, ymax), expand = FALSE, clip = "off") +
    labs(title = st$gene, x = "ActD (h)", y = "RNA level (a.u.)") + theme_p
}
SVG_DIR <- tempfile("svg"); dir.create(SVG_DIR)
for (sh in sheets) {
  p <- make_panel(sh); nm <- sprintf("hN_ActD_%s_%gx%gmm", sh, FIG, FIG)
  ggsave(file.path(OUTR, "png", paste0(nm, ".png")), p, width = FIG, height = FIG, units = "mm", dpi = 600, device = ragg::agg_png)
  ggsave(file.path(SVG_DIR, paste0(nm, ".svg")), p, width = FIG, height = FIG, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT))
  rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUTR, "pdf", paste0(nm, ".pdf")))
}
# preview sheet (not a figure): all panels on one page
ragg::agg_png(file.path(OUTR, "png", "_preview_all.png"), width = 4 * 31, height = 3 * 31, units = "mm", res = 300, background = "white")
grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 4)))
for (i in seq_along(sheets)) { grid::pushViewport(grid::viewport(layout.pos.row = (i - 1) %/% 4 + 1, layout.pos.col = (i - 1) %% 4 + 1))
  grid::grid.raster(png::readPNG(sprintf(file.path(OUTR, "png", "hN_ActD_%s_%gx%gmm.png"), sheets[i], FIG, FIG))); grid::popViewport() }
invisible(dev.off())
cat("done\n")

# grid in the qPCR order first, then the rest in sheet order (user, 2026-10-13), 3 per row; legend in the first panel only
QPCR <- c("DDN-2", "KCTD13", "NCDN", "PPP1R9B", "THRA", "TBP")
ORDER <- c(QPCR, setdiff(sheets, c(QPCR, "ACAP3")))   # ACAP3 left out of every RT-qPCR figure (user, 2026-10-13)
# one shared legend under the grid (inside DDN it covered the RG7834 4-h point)
pl <- lapply(seq_along(ORDER), function(i) make_panel(ORDER[i]))
NC <- 3; GW <- NC * FIG; GH <- ceiling(length(ORDER) / NC) * FIG
GH <- GH + 4
g <- patchwork::wrap_plots(pl, ncol = NC) + patchwork::plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.direction = "horizontal", legend.key.spacing.x = unit(2, "mm"))
nm <- sprintf("hN_ActD_grid_%dx%d_%gx%gmm", ceiling(length(ORDER) / NC), NC, GW, GH)
ggsave(file.path(OUTR, "png", paste0(nm, ".png")), g, width = GW, height = GH, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(SVG_DIR, paste0(nm, ".svg")), g, width = GW, height = GH, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUTR, "pdf", paste0(nm, ".pdf"))); cat("wrote", nm, "\n")

# one row (user, 2026-10-16): the significant genes in the grid order, then TBP and RANBP1 as negative controls behind a
# small gap under a "Neg. Ctrl" bar; the ns targets (DDN, THRA, CLSTN1, PSD, PCSK1N) are not in this row (user's choice;
# they stay in the grid and the stats csv). ACAP3 (*) IS in the row - the user's request lists only ns genes for removal.
ROW_FIG <- as.numeric(Sys.getenv("ROW_FIG", FIG))
# significant genes only, plus the two controls (user, 2026-10-18; ACAP3 and KIFC2 fell to ns on the corrected file)
ROW_T <- strsplit(Sys.getenv("ROW_T", "KCTD13,NCDN,PPP1R9B"), ",")[[1]]
ROW_N <- c("TBP", "RANBP1")
stopifnot(all(stats[sheet %in% ROW_T, stars] != "ns"))
GAP_F <- 0.15                                            # gap before the negative controls, in panel widths
HEAD_MM <- 1.6   # each panel already has ~2.5 mm white above its gene name; the bar and legend use it
pr <- lapply(c(ROW_T, ROW_N), make_panel)
pr[-1] <- lapply(pr[-1], function(p) p + labs(y = NULL))   # y title on the first panel only (numbers kept on each)
nT <- length(ROW_T); nN <- length(ROW_N)
RW <- (nT + nN + GAP_F) * ROW_FIG; RH <- ROW_FIG + HEAD_MM
# legend and the "Neg. Ctrl" bar share the strip above the gene names, so the panels keep their full 30 mm
# (a legend under the row took ~8 mm off every panel)
leg <- cowplot::get_plot_component(pr[[1]] + theme(legend.position = "top", legend.direction = "horizontal",
                                                   legend.key.spacing.x = unit(2.5, "mm"),
                                                   legend.text = element_text(size = FONT_PT, margin = margin(l = 0.6, r = 1.5, unit = "mm"))), "guide-box-top")
row <- patchwork::wrap_plots(c(lapply(pr[seq_len(nT)], `+`, theme(legend.position = "none")), list(patchwork::plot_spacer()),
                               lapply(pr[nT + seq_len(nN)], `+`, theme(legend.position = "none"))), nrow = 1,
                             widths = c(rep(1, nT), GAP_F, rep(1, nN)))
x0 <- ((nT + GAP_F) * ROW_FIG + 5) / RW; x1 <- 1 - 1.5 / RW; yb <- (ROW_FIG - 1.7) / RH   # bar just above the gene names, label above it
gr <- cowplot::ggdraw() + cowplot::draw_plot(row, 0, 0, 1, ROW_FIG / RH) +
  cowplot::draw_grob(leg, x = 6 / RW, y = yb + 0.2 / RH, width = 40 / RW, height = 2.6 / RH, hjust = 0) +
  cowplot::draw_line(x = c(x0, x1), y = c(yb, yb), linewidth = lw(LINE_PT)) +
  cowplot::draw_label("Neg. Ctrl", x = (x0 + x1) / 2, y = yb, vjust = -0.3, fontfamily = FONT, size = FONT_PT) +
  theme(plot.background = element_rect(fill = "white", colour = NA))
nm <- sprintf("hN_ActD_row_sig_negctrl_%gx%gmm", RW, RH)
ggsave(file.path(OUTR, "png", paste0(nm, ".png")), gr, width = RW, height = RH, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(SVG_DIR, paste0(nm, ".svg")), gr, width = RW, height = RH, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUTR, "pdf", paste0(nm, ".pdf"))); cat("wrote", nm, "\n")
