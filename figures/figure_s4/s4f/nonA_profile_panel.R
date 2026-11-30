# Where the TENT4-dependent non-(A) signal sits in the poly(A) tail (2026-10-02, user: "draw it").
# Background-subtracted profiles (WT minus dCKO spikes per read; pooled 92 MixT-down genes, cortex DRS),
# one line per tail-length bin, each scaled to its own peak so the SHAPES compare. Two panels:
#   a  distance from the 3' end in nt - the curves start at the terminus and peak at ~10-13 nt
#   b  relative position from the 3' end - the reach of the spread scales with tail length
# Drawn 5' -> 3' like the heatmaps (3' end on the right). Data: spike_excess_profiles.py.
# Style: Arial 7 pt (6 pt legend), 0.5 pt axes, black text, purple ramp light (short) -> dark (long).
# Figure S4 copy (2026-10-11): 69 x 30 mm, panels placed on the S4 row grid (panel top 3.78 mm, x axis 21.76 mm from the
# top, as FigS4_DRS_vs_RNAseq_scatter). Reads FigS4_nonA_profiles_MTdown73.csv (nonA_profiles_mtdown.py).
# Env TOP_MM / BOT_MM = outer margins found by measuring the PNG (measure_png.R).
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
HERE <- "DATA_ROOT/inputs/Desktop/DRS_spike_position"; OUTD <- Sys.getenv("OUTD", "..")   # vM35 copy: OUTD=Figure_4_vM35/S4
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- 69; FIG_H <- 30
TOP_MM <- as.numeric(Sys.getenv("TOP_MM", "1.89")); BOT_MM <- as.numeric(Sys.getenv("BOT_MM", "0.45"))
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)

p <- fread(Sys.getenv("PROFILE_CSV", "FigS4_nonA_profiles_MTdown73.csv"))   # 56 of the 73 current MixT-down genes (nonA_profiles_mtdown.py); was the 92-gene set
lv <- unique(p$bin)
p[, bin := factor(bin, lv)]
COL <- setNames(colorRampPalette(c("#D9C4EF", "#7B2CBF", "#2E0B4F"))(length(lv)), lv)
NT_MAX <- 80

base <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
        axis.ticks.length = unit(1, "mm"),
        legend.text = element_text(size = SMALL_PT, colour = "black"),
        legend.title = element_text(size = SMALL_PT, colour = "black"),
        legend.key.height = unit(2, "mm"), legend.key.width = unit(3, "mm"),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
        plot.margin = margin(TOP_MM, 1.5, BOT_MM, 1, "mm"))
# y in % of each curve's own maximum (user, 2026-10-10: "TENT4 signal (scaled to peak)" was unclear,
# and "peak = 1" was not intuitive either): the same profiles x 100
p[, pct := 100 * norm]
yax <- scale_y_continuous(limits = c(-5, 105), breaks = c(0, 50, 100), expand = c(0, 0))

# S4 version (user, 2026-10-11): square panels (17.97 mm = the row's panel); full x titles "From 3′ end (nt / fraction)"
# (the unit-only titles + shared header looked odd to the user and were reverted)
# Legend title: "Tail (nt)" first (one-line "Tail length (nt)" is 3.5 mm too wide for 69 mm); user 2026-10-11 wants
# "Tail length (nt)" like the other panels -> two lines "Tail length" / "(nt)"
PANEL_MM <- 17.97
levels(p$bin) <- sub(" nt$", "", levels(p$bin)); names(COL) <- sub(" nt$", "", names(COL))
pa <- ggplot(p[scale == "nt" & x <= NT_MAX], aes(x, pct, colour = bin)) +
  geom_hline(yintercept = 50, linetype = "22", linewidth = lw(0.4), colour = "grey60") +
  geom_line(linewidth = lw(0.7)) +
  scale_x_reverse(limits = c(NT_MAX, 0), breaks = c(80, 40, 0), expand = c(0, 0)) + yax +
  scale_colour_manual(values = COL, name = "Tail length\n(nt)") +
  labs(x = "From 3′ end (nt)", y = "Non-A residues
(% of max)") + base + theme(plot.margin = margin(0, 1, BOT_MM, 0, "mm"), axis.title.y = element_text(margin = margin(r = 0.8, unit = "mm"), lineheight = 0.9))
pb <- ggplot(p[scale == "rel" & x <= 0.6], aes(x, pct, colour = bin)) +
  geom_hline(yintercept = 50, linetype = "22", linewidth = lw(0.4), colour = "grey60") +
  geom_line(linewidth = lw(0.7)) +
  scale_x_reverse(limits = c(0.6, 0), breaks = c(0.6, 0.3, 0), labels = c("0.6", "0.3", "0"), expand = c(0, 0)) + yax +
  scale_colour_manual(values = COL, name = "Tail length\n(nt)") +
  labs(x = "From 3′ end (fraction)", y = NULL) + base + theme(plot.margin = margin(0, 0, BOT_MM, 1, "mm"))
# Assembly by hand (patchwork shrank the square panels): every grob has FIXED panels of PANEL_MM, then
# [header] over [panel a | panel b | legend]; the panel top lands at ROW_TOP and the figure is exactly 69 x 30 mm.
LEG_GAP <- 2   # mm between panel b and the legend (user: legend was too close)
ROW_TOP <- 3.77                                   # S4 row: panel top 3.77 mm, x axis at 21.76 mm (measure_png.R)
fix <- theme(panel.widths = unit(PANEL_MM, "mm"), panel.heights = unit(PANEL_MM, "mm"),
             plot.background = element_blank())   # transparent, so neighbouring grobs never hide a tick label
leg_theme <- theme(legend.title = element_text(size = SMALL_PT, colour = "black", lineheight = 0.9),
                   legend.key.width = unit(2.2, "mm"), legend.text = element_text(size = SMALL_PT, margin = margin(l = 0.4, unit = "mm")))
pdf(NULL)   # archive 2026-10-23: measure on a file-less pdf device, not Rplots.pdf in the working folder (same device and metrics)
ga <- ggplotGrob(pa + fix + theme(legend.position = "none"))
gb <- ggplotGrob(pb + fix + theme(legend.position = "none"))
gl <- ggplotGrob(pb + leg_theme + theme(legend.position = "right"))
gl <- gl$grobs[[grep("^guide-box", gl$layout$name)[which(sapply(grep("^guide-box", gl$layout$name), function(i) !inherits(gl$grobs[[i]], "zeroGrob")))[1]]]]
mm_w <- function(g) sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE))
mm_h <- function(g) sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE))
panel_top <- function(g) { pl <- g$layout[g$layout$name == "panel", ]; sum(grid::convertHeight(g$heights[seq_len(pl$t - 1)], "mm", valueOnly = TRUE)) }
panel_lr <- function(g) { pl <- g$layout[g$layout$name == "panel", ]; w <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)
  c(sum(w[seq_len(pl$l - 1)]), sum(w[seq_len(pl$r)])) }
draw_fig <- function() {
  wa <- mm_w(ga); wb <- mm_w(gb); wl <- grid::convertWidth(grid::grobWidth(gl), "mm", valueOnly = TRUE) + LEG_GAP
  extra <- FIG_W - (wa + wb + wl); if (extra < 0) stop(sprintf("%.2f mm too wide (a %.2f, b %.2f, legend %.2f)", -extra, wa, wb, wl))
  lead <- extra / 2 - 0.68                          # centre the INK: the legend grob reports 1.36 mm less than its text (measured in the PNG)
  top_a <- panel_top(ga); stopifnot(abs(top_a - panel_top(gb)) < 1e-6)
  y0 <- ROW_TOP - top_a                             # top of the plot grobs, mm from the figure top
  grid::grid.newpage()
  vp <- function(x, w, y, h) grid::viewport(x = unit(x, "mm"), y = unit(FIG_H - y, "mm"), width = unit(w, "mm"),
                                            height = unit(h, "mm"), just = c("left", "top"))
  grid::pushViewport(vp(lead, wa, y0, mm_h(ga))); grid::grid.draw(ga); grid::popViewport()
  grid::pushViewport(vp(lead + wa, wb, y0, mm_h(gb))); grid::grid.draw(gb); grid::popViewport()
  grid::pushViewport(vp(lead + wa + wb + LEG_GAP, wl, ROW_TOP, PANEL_MM)); grid::grid.draw(gl); grid::popViewport()
  xa <- lead + panel_lr(ga)[1]; xb <- lead + wa + panel_lr(gb)[2]
  cat(sprintf("blocks: a %.2f, b %.2f, legend %.2f, spare %.2f mm; plot height %.2f (bottom at %.2f of %d)
",
              wa, wb, wl, extra, mm_h(ga), y0 + mm_h(ga), FIG_H))
}
name <- "FigS4_nonA_position_profile"
SVG_DIR <- tempfile("svg"); dir.create(SVG_DIR)
ragg::agg_png(file.path(OUTD, "png", paste0(name, ".png")), width = FIG_W, height = FIG_H, units = "mm", res = 600, background = "white")
draw_fig(); invisible(dev.off())
svglite::svglite(file.path(SVG_DIR, paste0(name, ".svg")), width = FIG_W / 25.4, height = FIG_H / 25.4, system_fonts = list(sans = FONT), bg = "white")
draw_fig(); invisible(dev.off())
rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(name, ".svg")), file.path(OUTD, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "
")
