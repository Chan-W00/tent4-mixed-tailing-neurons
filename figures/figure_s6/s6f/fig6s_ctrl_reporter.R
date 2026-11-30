# Figure S6E (user 2026-10-21): 1-to-1 reporter validation of the two MPRA control oligos labelled in main 6D -
# RNA2.7 (one predicted loop; the MPRA positive control) and eK5 (no loop; negative control). mCherry / Gapdh RT-qPCR,
# RG7834 vs DMSO, DMSO = 1. Style = the main reporter bars (fig6_reporter.R).
# Sources: the user's pasted CFX exports (2026-10-21), saved as ../data/reporter_qpcr_{RNA2.7,eK5}_2026-10-21.tsv.
# CAUTION: the two exports carry different error bars - eK5 "Exp. Lower / Upper Error Bar", RNA2.7 "Expression 95% CI
# Low / High". Drawn as exported; one type must be chosen before the figure is final.
# usage: Rscript fig6s_ctrl_reporter.R [W mm] [H mm] -> png|svg|pdf/Fig6S_ctrl_reporter_qPCR_<W>x<H>mm
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path("..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
setwd(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
W <- if (length(args) >= 1 && !is.na(args[1])) args[1] else 28; H <- if (length(args) >= 2 && !is.na(args[2])) args[2] else 29.6
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 5.5; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"; pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
FILL <- c(DMSO = "#E0E0E0", RG7834 = "#7B2CBF")

OLI <- c("RNA2.7", "eK5")   # order of the map's Ctrl rows
d <- rbindlist(lapply(OLI, function(o) fread(sprintf("../data/reporter_qpcr_%s_2026-10-21.tsv", o))[Target == "mCherry"][
  , .(oligo = o, Group = fifelse(Control == "C", "DMSO", "RG7834"), Expression, Lower, Upper, P)]))
d[, `:=`(xc = match(oligo, OLI), Group = factor(Group, names(FILL)))]
fwrite(d, "../stats/fig6s_ctrl_reporter_values.csv")

BW <- 0.3; DODGE <- 0.21
d[, x := xc + fifelse(Group == "DMSO", -DODGE, DODGE)]
stars <- function(p) if (is.na(p)) "" else if (p < 1e-4) strrep(STAR, 4) else if (p < 1e-3) strrep(STAR, 3) else
  if (p < 0.01) strrep(STAR, 2) else if (p < 0.05) STAR else "ns"
YMAX <- 1.55
st <- d[Group == "RG7834", .(xc, lab = vapply(P, stars, ""))][, y := max(d$Upper) + 0.08]
KEY_MM <- 1.6
draw_key_square <- function(data, params, size) grid::rectGrob(width = grid::unit(KEY_MM, "mm"), height = grid::unit(KEY_MM, "mm"),
  gp = grid::gpar(fill = data$fill, col = "black", lwd = LINE_PT / 0.75))
p <- ggplot(d, aes(x, Expression)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = lw(0.35), colour = "grey55") +
  geom_col(aes(fill = Group), width = BW, colour = "black", linewidth = lw(LINE_PT), key_glyph = draw_key_square) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = BW * 0.45, linewidth = lw(LINE_PT)) +
  geom_segment(data = st, aes(x = xc - DODGE, xend = xc + DODGE, y = y, yend = y), inherit.aes = FALSE, linewidth = lw(LINE_PT)) +
  geom_text(data = st, aes(xc, y + 0.2, label = lab), inherit.aes = FALSE, vjust = 0.5,
            family = ifelse(st$lab == "ns", FONT, STAR_FONT), size = pt(SMALL_PT)) +
  scale_fill_manual(values = FILL, name = NULL) +
  scale_x_continuous(breaks = seq_along(OLI), labels = OLI, expand = c(0, 0), limits = c(0.4, length(OLI) + 0.6)) +
  scale_y_continuous(breaks = c(0, 0.5, 1, 1.5), labels = c("0", "", "1", ""), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, YMAX), clip = "off") +
  labs(x = NULL, y = "RNA level (a.u.)") +   # mCherry / Gapdh, as the main reporter panel
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        # LEG_POS=bottom (user 2026-10-21): legend under the plot
        legend.position = Sys.getenv("LEG_POS", "top"), legend.justification = "center",
        legend.box.spacing = unit(if (Sys.getenv("LEG_POS", "top") == "bottom") 1.5 else 2.2, "mm"),
        legend.direction = "horizontal", legend.text = element_text(size = FONT_PT, margin = margin(l = 0.6, r = 1.5, unit = "mm")),
        legend.key.width = unit(1.6, "mm"), legend.key.height = unit(1.6, "mm"),
        legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(1, 1, 0.5, 0.5, "mm"))
# FIX_W / FIX_H (user 2026-10-21: E in the G column): fixed plotting area (G: 33.9 x 20.3 mm); the file is then trimmed
# with fit_width.py / crop_height.py
FIX <- nzchar(Sys.getenv("FIX_W"))
if (FIX) p <- p + theme(panel.widths = unit(as.numeric(Sys.getenv("FIX_W")), "mm"),
                        panel.heights = unit(as.numeric(Sys.getenv("FIX_H", 20.3)), "mm"))
nm <- sprintf("Fig6S_ctrl_reporter_qPCR%s%s_%gx%gmm", if (FIX) "_fix" else "", if (Sys.getenv("LEG_POS") == "bottom") "_legbottom" else "", W, H)
ggsave(file.path(OUTR, "png", paste0(nm, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUTR, "svg", paste0(nm, ".svg")), p, width = W, height = H, units = "mm", device = svglite::svglite,
       system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(nm, ".svg")), file.path(OUTR, "pdf", paste0(nm, ".pdf")))
print(d[, .(oligo, Group, Expression, Lower, Upper, P)]); cat("wrote", nm, "\n")
