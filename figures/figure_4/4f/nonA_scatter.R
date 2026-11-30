# UPDATED 2026-10-02 (user): MixT-down is now defined on the RELATIVE window - non-(A) in the 3'-most
# 20 % of the tail (start20perc), WT >= 3 % - from drs_universe_relwin.csv (export_universe_relwin.py).
# U is unchanged (4,936); X = 73, Y = 45, Z = 4,863. The published start500 / 2 % version of this script
# and its panels are in superseded/start500_2pct/. Original header follows (numbers there are start500).
# Figure 4 (DRS, mouse cortex): WT vs dCKO percentage of non-(A)-tailed reads, X genes highlighted.
# Plot 1 of DRS_scatter_2026-09-19/AI_REPRODUCTION_GUIDE.md, restyled.
# Groups are not recomputed here: drs_universe.csv comes from export_universe.py, which calls the
# archived build_shared_universe() (U = 4,936; X = 101 purple; Others = Z = 4,835 grey).
# Coordinates: 100 * (mixed + 0.5) / (eligible + 1); both axes log2 with the same limits and ticks (2^n %).
# Lines over the dots (no text on them, one style: 0.5 pt dashed): grey y = x; purple y = 0.5x
# (non-(A)-tail Log2FC = -1); sky-blue vertical WT = 2% (technical-filter threshold).
# Labels (user): the MPRA anchor genes (Rank_curve_plot/rank_curve_plot.R) that are Non-(A)-down;
# 9 of the 10 (Clstn1 is in Others: WT 1.5 %, below the 2 % filter). LABEL_BY=top gives the X genes
# with the highest WT percentage instead (guide: 10), N_LAB of them.
# Style: Arial 7 pt (legend and gene labels 6 pt), 0.5 pt axes, X #7B2CBF, Others #E0E0E0.
# Layout (user): 35 x 35 mm; axes "WT" / "dCKO"; title "MixT+ transcripts (%)" (+ superscript);
# legend "Others" / "MixT-down" inside the top left; title centred over the panel, 1.5 mm above it; gene labels keep off the purple Log2FC = -1 line.
# Output: png (600 dpi), svg, pdf (PDF from the SVG).
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- dirname(dirname(HERE))   # <root>/code/drs -> <root>
OUT  <- Sys.getenv("FIG4_OUT", file.path(dirname(HERE), "_rebuild"))   # archive: default output <panel>/_rebuild (was ROOT)
RAW  <- file.path(ROOT, "raw", "DRS_scatter_2026-09-19", "data")
STATS <- file.path(OUT, "stats"); dir.create(STATS, showWarnings = FALSE, recursive = TRUE)
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LABEL_PT <- as.numeric(Sys.getenv("LABEL_PT", "6")); LINE_PT <- 0.5   # LABEL_PT env 2026-11-03
FIG_W <- as.numeric(c(commandArgs(trailingOnly = TRUE), 35)[1]); FIG_H <- FIG_W   # figure size (mm); square panel
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
COL <- c("Others" = "#E0E0E0", "X" = "#7B2CBF")
REF_LTY <- "22"; REF_GREY <- "#9E9E9E"; REF_WT2 <- "#8FC1D2"   # sky blue as dCKO-up in Figure 3
REF_ALPHA <- as.numeric(Sys.getenv("REF_ALPHA", "1"))   # 2026-11-03: < 1 lightens the three dashed reference lines
N_LAB <- as.numeric(Sys.getenv("N_LAB", "7")); POINT_SIZE <- 0.6   # 10 labels (the guide) do not fit a 20 mm panel
source(file.path(HERE, "label_layout.R"))   # archive: label_layout.R sits in code/ (was dirname(HERE))

# archive 2026-11-03: MixT-down on the DRS universe alone (U 5,827 / MixT-down 91 / MixT-down ∩ dCKO-down 57); env UNIV takes
# another table of the same columns. The 81-gene table and the code that read it are in ../_superseded_MTdown81_2026-11-03/.
u <- fread(Sys.getenv("UNIV", file.path(dirname(HERE), "data", "drs_universe_drsonly_2026-11-03.csv")))
if (!nzchar(Sys.getenv("UNIV"))) stopifnot(nrow(u) == 5827, sum(u$is_x) == 91, sum(u$is_y) == 57, all(!u$is_y | u$is_x))
FLOOR <- 3   # WT MixT+ threshold of the relative-window definition (%), drawn as the sky-blue line
u[, `:=`(x = log2(wt_percent), y = log2(dcko_percent), grp = factor(ifelse(is_x, "X", "Others"), names(COL)))]
setorder(u, grp)                                          # Others first, X on top
LIM <- c(floor(min(u$x, u$y)), ceiling(max(u$x, u$y)))   # same limits on both axes (log2 units)
# AXIS_LAB=sqrt (user, 2026-10-18: chosen over 2^n / log-% / linear): square-root axes 0-50 %, plain-number ticks at
# squares so they are evenly spaced (0, 4, 16, 36 %; minor 1, 9, 25, 49 %); every reference line goes through the origin:
# y = x, log2FC = -1 is y = x / sqrt(2), the 3 % floor is x = sqrt(3)
SQRT <- Sys.getenv("AXIS_LAB", "pow2") == "sqrt"
if (SQRT) { u[, `:=`(x = sqrt(wt_percent), y = sqrt(dcko_percent))]; LIM <- c(0, sqrt(50)); stopifnot(max(u$x, u$y) <= LIM[2]) }
FX <- if (SQRT) sqrt else log2                            # % -> axis units
HALF_SLOPE <- if (SQRT) 1 / sqrt(2) else 1; HALF_INT <- if (SQRT) 0 else -1   # the log2FC = -1 line in axis units
half_y <- function(x) HALF_SLOPE * x + HALF_INT
# log2 axes in % (user): ticks every 2 powers of two, labelled 2^n
BRK <- seq(LIM[1], LIM[2], by = 2)
# AXIS_LAB=pct (user, 2026-10-16: "2^n is hard to read for a %"): same log2 axes and points, ticks at 0.1 / 1 / 10 %
# with unlabelled minor ticks at 0.2-0.9, 2-9, 20-60 %; pow2 = the 2^n labels
AXIS_LAB <- Sys.getenv("AXIS_LAB", "pow2")   # ADOPTED 2026-10-18: AXIS_LAB=sqrt PANEL_FIX=17.57 OUTER_MM=0.96 -> rename _sqrt to the main Fig4F file
# pct render on the row geometry: AXIS_LAB=pct PANEL_FIX=17.57 OUTER_MM=0.96 Rscript nonA_scatter.R (checked by pixel ruler)
if (AXIS_LAB == "pct") {
  BRK_PCT <- c(0.1, 1, 10); BRK <- log2(BRK_PCT); BRK_LAB <- c("0.1", "1", "10")
  MINOR <- log2(c(seq(0.07, 0.09, 0.01), seq(0.2, 0.9, 0.1), 2:9, seq(20, 60, 10)))
  MINOR <- MINOR[MINOR >= LIM[1] & MINOR <= LIM[2]]
} else if (AXIS_LAB == "sqrt") {
  BRK <- c(0, 2, 4, 6); BRK_LAB <- c("0", "4", "16", "36"); MINOR <- c(1, 3, 5, 7)
} else if (AXIS_LAB == "int") {
  # AXIS_LAB=int (user, 2026-10-16: "highlight the positive integers"): labelled ticks only where the % is a whole
  # number on the 2^n grid (1, 4, 16, 64), every other power of two (incl. 0.5 ... 0.0625) an unlabelled minor tick
  BRK <- seq(0, LIM[2], by = 2); BRK_LAB <- format(2^BRK, trim = TRUE)
  MINOR <- setdiff(seq(LIM[1], LIM[2], by = 1), BRK)
} else { BRK_LAB <- NULL; MINOR <- NULL }
n_x <- sum(u$is_x); n_o <- sum(!u$is_x)
# group sizes in the legend (user, 2026-09-20): "Others (4,835)" / "MixT-down (101)"
LEGEND_LAB <- c(Others = sprintf("Others (%s)", format(n_o, big.mark = ",")),
                X = sprintf("MixT-down (%s)", format(n_x, big.mark = ",")))
ANCHOR <- c("Acap3", "Clstn1", "Ddn", "Git1", "Kifc2", "Ncdn", "Ppp1r9b", "Psd", "Thra", "Shank3")
# top (user, 2026-10-02): the MixT-down genes with the highest WT MixT+ %, anchor gene or not
LABEL_BY <- Sys.getenv("LABEL_BY", "top")
N_ANCHOR <- as.numeric(Sys.getenv("N_ANCHOR", "7"))   # anchor genes labelled: 7 (user, 2026-10-02; was 6) - 9 do not fit
lab <- if (LABEL_BY == "anchor") head(u[is_x == TRUE & gene_name %in% ANCHOR][order(-wt_percent)], N_ANCHOR) else
  head(u[is_x == TRUE][order(-wt_percent)], N_LAB)
if (LABEL_BY == "anchor") cat("anchor genes not in Non-(A)-down:", paste(setdiff(ANCHOR, lab$gene_name), collapse = ", "), "\n")
cat("limits", if (SQRT) "sqrt" else "2^", LIM[1], "to", LIM[2], "; labels: ", paste(sort(lab$gene_name), collapse = " "), "\n", sep = "")

TITLE <- expression("MixT"^"+"*" reads (%)");   # "reads" (user 2026-10-16: one DRS read = one RNA molecule)
 TITLE_GAP_MM <- as.numeric(Sys.getenv("TITLE_GAP", "1.16"))   # row rule (2026-10-16): 1.5 put this plotmath title 0.34 mm
# above the G+ / Tail length titles of F-J (plotmath and markdown boxes differ); 1.16 puts every title of the row on one baseline
OUTER_MM <- as.numeric(Sys.getenv("OUTER_MM", "1"))   # top / bottom figure margin
pow2 <- function(b) parse(text = sprintf("2^%d", b))
LEG_POS <- Sys.getenv("LEG_POS", "inside")          # "inside" (top left) or "bottom" (one row)
LEFT_MM <- 1
build <- function(panel_mm, right_mm = 1.5, bottom_mm = OUTER_MM, leg = LEG_POS) ggplot(u, aes(x, y)) +
  geom_point(aes(colour = grp), size = POINT_SIZE, stroke = 0, alpha = 0.7) +
  # reference lines over the dots, one style (0.5 pt, dash "22"): grey y = x, sky-blue WT = 2 %
  # (technical filter), purple Log2FC = -1
  geom_abline(slope = 1, intercept = 0, linetype = REF_LTY, linewidth = lw(LINE_PT), colour = REF_GREY, alpha = REF_ALPHA) +
  geom_vline(xintercept = FX(FLOOR), linetype = REF_LTY, linewidth = lw(LINE_PT), colour = REF_WT2, alpha = REF_ALPHA) +
  geom_abline(slope = HALF_SLOPE, intercept = HALF_INT, linetype = REF_LTY, linewidth = lw(LINE_PT), colour = COL[["X"]], alpha = REF_ALPHA) +
  scale_colour_manual(values = COL, labels = LEGEND_LAB, name = NULL) +
  guides(colour = guide_legend(ncol = if (leg == "bottom") 2 else 1,
                               override.aes = list(size = 1.4, alpha = 1))) +
  { if (AXIS_LAB %in% c("pct", "int", "sqrt")) list(scale_x_continuous(breaks = BRK, labels = BRK_LAB, minor_breaks = MINOR, guide = guide_axis(minor.ticks = TRUE)),
                                 scale_y_continuous(breaks = BRK, labels = BRK_LAB, minor_breaks = MINOR, guide = guide_axis(minor.ticks = TRUE)))
    else list(scale_x_continuous(breaks = BRK, labels = pow2(BRK)), scale_y_continuous(breaks = BRK, labels = pow2(BRK))) } +
  coord_cartesian(xlim = LIM, ylim = LIM, expand = FALSE, clip = "off") +   # labels may sit in the right margin (2026-10-02)
  labs(title = TITLE, x = "WT", y = "dCKO") +   # the unit is in the title (user)
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"), axis.minor.ticks.length = unit(0.5, "mm"),   # pct axis: minor ticks half length
        # title centred over the panel, TITLE_GAP_MM above it (user: a clear gap so it reads as a title)
        plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = TITLE_GAP_MM, unit = "mm")),
        legend.position = if (leg == "bottom") "bottom" else "inside",
        legend.position.inside = c(0.02, 1), legend.justification = if (leg == "bottom") "center" else c(0, 1),
        legend.background = element_blank(),
        legend.key.spacing.x = unit(2, "mm"),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.3, unit = "mm")),
        legend.key.size = unit(1.8, "mm"), legend.key.spacing.y = unit(0.2, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(if (leg == "bottom") 1.2 else 1, "mm"),
        panel.widths = unit(panel_mm, "mm"), panel.heights = unit(panel_mm, "mm"),
        plot.margin = margin(OUTER_MM + (1.5 - TITLE_GAP_MM), right_mm, bottom_mm, LEFT_MM, "mm"))   # title lowered, panel kept where it was   # user: title 1.5 mm above the panel, 1 mm figure margins

fixed_mm <- function(p) {          # figure size of a fixed layout (ragg = PNG device; SVG same metrics)
  ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 72); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p))
  c(w = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    h = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
# the title (wider than the panel) is centred over the panel, so the right margin must hold its overhang
TITLE_W <- local({ ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 72)
  on.exit(dev.off()); par(family = FONT, ps = FONT_PT); strwidth(TITLE, "inches") * 25.4 })
f0 <- fixed_mm(build(10, right_mm = 0))                   # widths / heights without the panel and right margin
fixed_w <- f0[["w"]] - 10 - 1                             # minus panel and left margin (1 mm)
# the legend row height is measured at the output resolution (res 72 is 0.1-0.2 mm off)
LEG_MM <- local({
  h <- function(leg) { ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 600)
    on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(build(10, leg = leg)))
    sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)) }
  h("bottom") - h("inside") })
BOTTOM_EXTRA <- as.numeric(Sys.getenv("BOTTOM_EXTRA",
  sprintf("%f", 3.85 - if (LEG_POS == "bottom") LEG_MM else 0)))   # x axis at 23.03 mm, as every Figure 4 panel
PANEL_MM <- FIG_H - (fixed_mm(build(10))[["h"]] - 10) - BOTTOM_EXTRA   # largest square by height
for (k in 1:20) {                                          # shrink until panel + title overhang fit the width
  right <- max(1.5, (TITLE_W - PANEL_MM) / 2 + 0.3)
  if (1 + fixed_w + PANEL_MM + right <= FIG_W + 1e-6) break
  PANEL_MM <- FIG_W - 1 - fixed_w - right
}
right <- FIG_W - 1 - fixed_w - PANEL_MM
# PANEL_FIX / YAXIS_X (row rule, 2026-10-16): the pct axis has shorter tick labels, which grew the panel to 18.2 mm and
# moved it; these pin the panel to the 2^n version's box (17.57 mm, y axis at 8.47 mm, x axis at 23.03 mm)
if (nzchar(Sys.getenv("PANEL_FIX"))) {
  PANEL_MM <- as.numeric(Sys.getenv("PANEL_FIX"))
  LEFT_MM <- as.numeric(Sys.getenv("YAXIS_X", "8.56")) - fixed_w   # 8.56 lands the drawn axis line at 8.47 mm
  right <- FIG_W - LEFT_MM - fixed_w - PANEL_MM
}
p <- build(PANEL_MM, right_mm = right, bottom_mm = OUTER_MM + FIG_H - (fixed_mm(build(10))[["h"]] - 10 + PANEL_MM))
cat(sprintf("figure %g x %.2f mm, panel %.2f mm\n", FIG_W, FIG_H, PANEL_MM))

# gene labels: X (purple) dots and the purple Log2FC = -1 line (a ~0.6 mm band of hard points) are hard
# obstacles, as is the inside legend; the grey Others cloud soft. Labels never cover the purple line;
# leader lines may cross it (costed). LINE_MODE=halfplane keeps labels and lines below the line.
# label centre offsets (mm) found by suggest_label_positions() for 35 mm / 6 labels (band mode, one-line
# title, panel 22.9 mm); NULL = search again. Below-the-line-only placement (LINE_MODE=halfplane) fits
# fewer than 3 labels at 35 mm, because Kifc2 / Ddn sit at the right edge.
LABEL_SPEC_ANCHOR <- data.frame(   # 35 x 35 mm, panel 17.6 mm (x axis at 23.03 mm like every panel):
  # only the 6 anchor genes with the highest WT % fit; search with max_len 14, pad_lab 0.3, Psd nudged
  Gene = c("Kifc2", "Ddn", "Ncdn", "Git1", "Psd", "Thra"),
  dx   = c(-6.35, 0.77, 1.31, -9.85, -4.31, -8.87),
  dy   = c(1.25, -3.46, -3.53, 2.44, -3.9, 0.69))
if (nzchar(Sys.getenv("SPEC_DX")))                     # trial offsets from the environment (layout tuning)
  LABEL_SPEC_ANCHOR <- transform(LABEL_SPEC_ANCHOR, dx = as.numeric(strsplit(Sys.getenv("SPEC_DX"), ",")[[1]]),
                                 dy = as.numeric(strsplit(Sys.getenv("SPEC_DY"), ",")[[1]]))
LABEL_SPEC <- if (LABEL_BY == "top" && FIG_W == 35 && N_LAB == 8 && Sys.getenv("LINE_MODE", "band") == "band") data.frame(
  Gene = c("Kifc2", "Ddn", "Panx2", "Ncdn", "Git1", "Psd", "Arhgap33", "Tomm34"),   # 2^n axes, panel 22.4 mm;
  dx   = c(0.91, 1.42, -3.51, 2.49, -3.32, 0.65, -9.3, -9.28),                     # Arhgap33 0.5 mm off the y axis
  dy   = c(1.93, -1.96, 6.01, -1.99, 4.44, -3.08, 4.42, 5.82)) else if (FALSE) LABEL_SPEC_ANCHOR else NULL          # pad_lab 0.5; Tomm34 nudged)
step <- 0.3 * diff(LIM) / PANEL_MM
line_pts <- if (Sys.getenv("LINE_MODE", "band") == "halfplane") {
  g <- expand.grid(x = seq(LIM[1], LIM[2], by = step), y = seq(LIM[1], LIM[2], by = step)); g[g$y >= half_y(g$x) - step, ]
} else {                                                   # the line itself, as a ~0.6 mm wide band
  xs <- seq(LIM[1], LIM[2], by = step); xs <- xs[half_y(xs) >= LIM[1]]
  rbind(data.frame(x = xs, y = half_y(xs)), data.frame(x = xs + step / 2, y = half_y(xs + step / 2)))
}
# the inside legend (top left, ~19 x 5 mm) plus ~1 mm around it is kept free of labels
leg <- expand.grid(x = seq(LIM[1], LIM[1] + 20 / PANEL_MM * diff(LIM), by = step),
                   y = seq(LIM[2] - 6.2 / PANEL_MM * diff(LIM), LIM[2], by = step))
dots <- rbind(data.frame(x = u$x, y = u$y, soft = !u$is_x), data.frame(line_pts, soft = FALSE),
              if (LEG_POS == "inside") data.frame(leg, soft = FALSE) else NULL)
labd <- data.frame(Gene = lab$gene_name, x = lab$x, y = lab$y, outward = 1)
# labelled dots redrawn on top with a black outline, same size (user, 2026-10-02)
LAB_DOTS <- geom_point(data = lab, aes(x, y), inherit.aes = FALSE, shape = 21, size = POINT_SIZE,
                       fill = scales::alpha(COL[["X"]], 0.7), colour = "black", stroke = lw(LINE_PT) * 0.4)   # fill alpha as the other dots
panel <- c(w = PANEL_MM, h = PANEL_MM)
# Hand-placed label offsets (mm, label centre minus dot) from the drag page (Figure_3_claude/
# label_drag_scatter.py, user 2026-10-02) win over the automatic search when the file exists.
SPEC_FILE <- file.path(HERE, if (SQRT) "nonA_scatter_label_spec_sqrt.csv" else "nonA_scatter_label_spec.csv")   # own hand layout per axis
# LABEL_SPEC_FILE (2026-11-03): a hand layout for another label set (the MixT-down 91 build)
if (nzchar(Sys.getenv("LABEL_SPEC_FILE"))) SPEC_FILE <- Sys.getenv("LABEL_SPEC_FILE")
if (file.exists(SPEC_FILE)) LABEL_SPEC <- read.csv(SPEC_FILE)
# BACKDROP draws the panel WITHOUT labels and leader lines and writes the geometry the drag page
# needs: panel size and offset in the figure, every labelled dot and its italic label box in panel
# mm, and the hard obstacles (MixT-down dots, the purple line band, the legend block).
if (nzchar(Sys.getenv("BACKDROP"))) {
  # labelled dots outlined on the backdrop too, exactly as in the final panel (user)
  ggsave(Sys.getenv("BACKDROP"), p + LAB_DOTS, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
  off <- local({
    ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 72)
    on.exit(dev.off())
    g <- suppressWarnings(ggplotGrob(p)); ly <- g$layout[g$layout$name == "panel", ]
    fx <- function(u) { u <- u[grid::unitType(u) != "null"]
                        if (!length(u)) 0 else sum(grid::convertUnit(u, "mm", valueOnly = TRUE)) }
    c(left = fx(g$widths[seq_len(ly$l - 1)]), top = fx(g$heights[seq_len(ly$t - 1)]))
  })
  mmx <- function(v) (v - LIM[1]) / diff(LIM) * PANEL_MM
  sz <- text_size_mm(labd$Gene)
  write.csv(data.frame(Gene = labd$Gene, x = mmx(labd$x), y = mmx(labd$y), w = sz[, "w"], h = sz[, "h"],
                       panel_w = PANEL_MM, panel_h = PANEL_MM, off_left = off[["left"]], off_top = off[["top"]],
                       fig_w = FIG_W, fig_h = FIG_H), Sys.getenv("BACKDROP_GEO"), row.names = FALSE)
  hard <- dots[!dots$soft, ]
  write.csv(data.frame(x = mmx(hard$x), y = mmx(hard$y)),
            sub("_geo_", "_dots_", Sys.getenv("BACKDROP_GEO")), row.names = FALSE)
  quit(save = "no")
}
spec <- if (is.null(LABEL_SPEC)) suggest_label_positions(dots, labd, LIM, LIM, panel, max_len = as.numeric(Sys.getenv("MAX_LEN", "14")), step = 0.5,
                                                        edge_pad = 0.8, line_gap = 0.5, soft_cost = 20) else LABEL_SPEC
labs_df <- place_labels_manual(dots, labd, spec, LIM, LIM, panel, edge_pad = 0.8)
p <- p +
  LAB_DOTS +
  geom_segment(data = labs_df, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE,
               linewidth = lw(0.25), colour = "grey30") +
  geom_text(data = labs_df, aes(x, y, label = Gene), inherit.aes = FALSE,
            family = FONT, fontface = "italic", size = pt(LABEL_PT))

name <- sprintf("Fig4E_DRS_nonA_scatter_X%d_%gx%gmm%s%s", n_x, FIG_W, FIG_H, if (LEG_POS == "bottom") "_legbottom" else "",
                if (AXIS_LAB != "pow2") paste0("_", AXIS_LAB) else "")
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
