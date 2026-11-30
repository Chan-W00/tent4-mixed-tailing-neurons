# ADOPTED (user, 2026-10-13): POINT_SIZE=0.7 LABEL_PT=6 GAP_W=7 Rscript rbp_scatter_flip.R 35 35 (filled dots, labels from rbp_label_spec_35x35mm.csv)
#   -> Fig5_TENT4A_candidates_RBP2GO_TPM_flip_35x35mm
# Figure 5, transposed version of rbp_scatter.R (user): RBP2GO on x, expression on y, 35 x 45 mm.
# Everything else is identical to rbp_scatter.R - same data, colours, thresholds, hollow points and
# broken axis - only the two axes (and the figure size) are swapped, so the break band is vertical.
# Data (read only): TENT4A_KI_WT_TPM_merged.xlsx, sheet "TPM sorted" (32 rows).
# Usage: Rscript rbp_scatter_flip.R [width_mm] [height_mm]   (SEARCH=1 re-runs the label search)
suppressPackageStartupMessages({ library(ggplot2); library(readxl); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT  <- HERE
SRC  <- "DATA_ROOT/inputs/Documents/Codex/2026-09-21/rna-chatgpt-conversation-6a752fe4-54a4-83ee/outputs/TENT4A_data_and_guide/TENT4A_KI_WT_TPM_merged.xlsx"
FONT <- "Arial"; FONT_PT <- 7; LABEL_PT <- as.numeric(Sys.getenv("LABEL_PT", "7")); LINE_PT <- 0.5
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 35)[!is.na(c(args[1], 35))][1]; FIG_H <- c(args[2], 45)[!is.na(c(args[2], 45))][1]
T4_COL <- "#B11225"; ZC_COL <- "#7B2CBF"; HL_COL <- "#616161"; NS_COL <- "#E0E0E0"
PA_COL <- Sys.getenv("PA_COL", "#2E8B57")   # PABPC1 in green (user, 2026-10-11)
PA <- "Pabpc1"
T4 <- "Tent4a"; ZC <- c("Zcchc14", "Zcchc2")
POINT_SIZE <- as.numeric(Sys.getenv("POINT_SIZE", "1.0")); STROKE_PT <- 0.6
FILL_ALPHA <- 0.8
# HL_ALPHA < 1 makes the dark-grey dots see-through (tried 0.55, user 2026-10-13: reverted to opaque fill 0.8 + opaque edge)
HL_ALPHA <- as.numeric(Sys.getenv("HL_ALPHA", "1"))
fa <- function(col) scales::alpha(col, FILL_ALPHA)
CEILING <- 9.965784285
LAB_X <- 1; LAB_Y <- 5        # thresholds: expression >= 1, score >= 5
LAB_EXTRA <- "Zcchc2"
TH_COL <- Sys.getenv("TH_COL", "grey82")   # threshold dashed lines (grey40 until user 2026-10-13: lighter)
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
source(file.path(HERE, "label_layout.R"))

d <- as.data.table(read_excel(SRC, sheet = "TPM sorted"))
setnames(d, c("symbol", "uniprot", "log2fc", "adj_p", "tpm", "composite"))
stopifnot(nrow(d) == 32, uniqueN(d$symbol) == 32)
d[, expr := log10(tpm + 1)]
d[, wt_detected := abs(log2fc - CEILING) > 1e-6]
d[, hl := (expr >= LAB_X & composite >= LAB_Y) | symbol %in% LAB_EXTRA]
d[, tier := factor(fifelse(symbol == T4, "t4", fifelse(symbol %in% ZC, "zc", fifelse(symbol == PA, "pa",
                    fifelse(hl, "hl", "ns")))), c("ns", "hl", "pa", "zc", "t4"))]
setorder(d, tier)

# ---- broken x axis: the break is exactly 20 -> 75, both segments at the same scale ----
S_MAX <- 20; UP_LO <- 75; UP_TOP <- 80
GAP_W <- as.numeric(Sys.getenv("GAP_W", "4"))
BAND_TOP <- S_MAX + GAP_W
UP_AT <- function(v) BAND_TOP + (v - UP_LO)
X_LIM <- c(-0.9, UP_AT(UP_TOP) + 0.7); Y_LIM <- c(-0.15, 3.25)
d[, tx := ifelse(composite <= S_MAX, composite, UP_AT(composite))]

p <- ggplot(d, aes(tx, expr)) +
  # the break: the band between the 20 and the 75 tick, pale grey, no border
  annotate("rect", xmin = S_MAX, xmax = BAND_TOP, ymin = Y_LIM[1], ymax = Y_LIM[2],
           fill = "grey92", colour = NA) +
  geom_vline(xintercept = LAB_Y, linetype = "22", linewidth = lw(LINE_PT), colour = TH_COL) +
  geom_hline(yintercept = LAB_X, linetype = "22", linewidth = lw(LINE_PT), colour = TH_COL) +
  # HOLLOW=1 restores open circles for KI-only proteins; OPEN=1 draws every dot open (user, 2026-10-13); default all filled
  geom_point(aes(colour = tier, fill = fifelse(Sys.getenv("OPEN", "0") != "1" & (wt_detected | Sys.getenv("HOLLOW", "0") != "1"), as.character(tier), NA_character_)),
             shape = 21, size = POINT_SIZE, stroke = lw(STROKE_PT)) +
  scale_colour_manual(values = c(ns = NS_COL, hl = scales::alpha(HL_COL, HL_ALPHA), pa = PA_COL, zc = ZC_COL, t4 = T4_COL), guide = "none") +
  scale_fill_manual(values = c(fa(c(ns = NS_COL, pa = PA_COL, zc = ZC_COL, t4 = T4_COL)), hl = scales::alpha(HL_COL, if (HL_ALPHA < 1) HL_ALPHA else FILL_ALPHA)),
                    na.value = NA, guide = "none") +
  scale_x_continuous(breaks = c(seq(0, S_MAX, 10), UP_AT(c(UP_LO, UP_TOP))),
                     labels = c(seq(0, S_MAX, 10), UP_LO, UP_TOP)) +
  scale_y_continuous(breaks = 0:3) +
  coord_cartesian(xlim = X_LIM, ylim = Y_LIM, expand = FALSE, clip = "off") +
  # titles (user, 2026-10-11): x "RBP2GO score", y on two lines
  labs(x = "RBP2GO score", y = "Expression<br>Log<sub>10</sub>(TPM + 1)") +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = ggtext::element_markdown(angle = 90, halign = 0.5, hjust = 0.5, family = FONT, lineheight = 1.15,
                                                size = FONT_PT, colour = "black",
                                                margin = margin(r = 0.5, unit = "mm")),
        axis.line.y = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.line.x = element_blank(),      # drawn by hand so the break stays open
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        plot.margin = margin(2, 2, 2, 2, "mm")) +
  # x axis: drawn up to 20 and again from 75, nothing over the band
  annotate("segment", x = X_LIM[1], xend = S_MAX, y = Y_LIM[1], yend = Y_LIM[1],
           linewidth = lw(LINE_PT), colour = "black") +
  annotate("segment", x = BAND_TOP, xend = X_LIM[2], y = Y_LIM[1], yend = Y_LIM[1],
           linewidth = lw(LINE_PT), colour = "black")

panel <- panel_size_mm(p, FIG_W, FIG_H)
cat(sprintf("panel %.2f x %.2f mm\n", panel[["w"]], panel[["h"]]))
dots <- data.frame(x = d$tx, y = d$expr, soft = !d$hl, noline = FALSE)
step_x <- 0.3 * diff(X_LIM) / panel[["w"]]; step_y <- 0.3 * diff(Y_LIM) / panel[["h"]]
lines_pts <- rbind(data.frame(x = LAB_Y, y = seq(Y_LIM[1], Y_LIM[2], by = step_y)),
                   data.frame(x = seq(X_LIM[1], X_LIM[2], by = step_x), y = LAB_X))
dots <- rbind(dots, data.frame(lines_pts, soft = FALSE, noline = TRUE))
lab  <- d[hl == TRUE]
labd <- data.frame(Gene = toupper(lab$symbol), x = lab$tx, y = lab$expr,
                   outward = ifelse(lab$tx > mean(X_LIM), -1, 1))
# label positions from the search below (35 x 45 mm, panel 24.81 x 34.66 mm): label centre offset
# from its dot in mm. SEARCH=1 searches again and prints a fresh table.
LABEL_SPEC <- data.frame(
  Gene = c("PABPC1", "ARPC2", "ATP5PB", "INA", "CAMK2A", "NEFL", "ENO2", "ZCCHC14", "ZCCHC2", "TENT4A"),
  dx   = c(-5.08, 2.2, 3.29, -3.07, 9.08, 0.14, 0.43, 7.17, 9.18, 9.24),
  dy   = c(5.89, 2.28, -2.62, -1.85, 0.34, 2.13, 2.03, -2.04, -7.93, -4.39))
# 45 x 45 (user, 2026-10-11: equal width and height, new titles; panel 31.98 x 34.66 mm), from SEARCH
if (FIG_W == 45 && FIG_H == 45) LABEL_SPEC <- data.frame(
  Gene = c("PABPC1", "ARPC2", "ATP5PB", "INA", "CAMK2A", "NEFL", "ENO2", "ZCCHC14", "ZCCHC2", "TENT4A"),
  dx   = c(-4.86, 4.59, 5.73, 3.22, 11.71, 4.48, 4.12, 7.25, 8.11, 15.16),
  dy   = c(5.49, 1.88, -2.22, -2.25, -0.06, 2.13, 1.63, -2.04, -6.33, -9.19))
# 40 x 40 (user, 2026-10-11), SEARCH PAD_LAB=0.9 DIAG_COST=800 ITERS=250000 KEEP=600 MAX_LEN=24
if (FIG_W == 40 && FIG_H == 40) LABEL_SPEC <- data.frame(
  Gene = c("PABPC1", "ARPC2", "ATP5PB", "INA", "CAMK2A", "NEFL", "ENO2", "ZCCHC14", "ZCCHC2", "TENT4A"),
  dx   = c(-4.39, 4.34, 2.65, -3.67, 7.78, -0.2, 0.53, 6.87, 8.86, 8.89),
  dy   = c(5.21, -2.06, 2.25, -0.74, 0.24, 1.99, 2.13, -0.4, -7.68, -4.3))
# 35 x 35 (user, 2026-10-13: ideal size), searched with LABEL_PT=6 GAP_W=7 PAD_LAB=0.8 DIAG_COST=800 ITERS=150000
if (FIG_W == 35 && FIG_H == 35) LABEL_SPEC <- data.frame(
  Gene = c("ARPC2", "ATP5PB", "INA", "CAMK2A", "NEFL", "ENO2", "PABPC1", "ZCCHC14", "ZCCHC2", "TENT4A"),
  dx   = c(4.42, 1.8, -2.76, 5.54, 3.74, 12.31, -4.26, 9.9, 7.98, 10.22),
  dy   = c(1.46, -1.81, -1.38, -0.01, 1.7, 0.1, -5.61, -4.9, -7.57, -5.95))
if (!((FIG_W == 35 && FIG_H == 45) || (FIG_W == 45 && FIG_H == 45) || (FIG_W == 40 && FIG_H == 40) || (FIG_W == 35 && FIG_H == 35))) LABEL_SPEC <- NULL   # other sizes: search
# hand-placed offsets from the drag page (label_drag_rbp.py, user 2026-10-13) win when the file exists
SPEC_FILE <- file.path(HERE, sprintf("rbp_label_spec_%gx%gmm.csv", FIG_W, FIG_H))
if (file.exists(SPEC_FILE) && !nzchar(Sys.getenv("SEARCH"))) LABEL_SPEC <- read.csv(SPEC_FILE)
# BACKDROP: the panel without labels / leaders + the geometry the drag page needs (panel mm, labelled dots,
# label boxes, hard obstacles = the labelled dots); then stop
if (nzchar(Sys.getenv("BACKDROP"))) {
  ggsave(Sys.getenv("BACKDROP"), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
  off <- local({
    ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 72); on.exit(dev.off())
    g <- suppressWarnings(ggplotGrob(p)); ly <- g$layout[g$layout$name == "panel", ]
    fx <- function(u) { u <- u[grid::unitType(u) != "null"]; if (!length(u)) 0 else sum(grid::convertUnit(u, "mm", valueOnly = TRUE)) }
    c(left = fx(g$widths[seq_len(ly$l - 1)]), top = fx(g$heights[seq_len(ly$t - 1)]))
  })
  mmx <- function(v) (v - X_LIM[1]) / diff(X_LIM) * panel[["w"]]; mmy <- function(v) (v - Y_LIM[1]) / diff(Y_LIM) * panel[["h"]]
  sz <- text_size_mm(labd$Gene)
  write.csv(data.frame(Gene = labd$Gene, x = mmx(labd$x), y = mmy(labd$y), w = sz[, "w"], h = sz[, "h"],
                       panel_w = panel[["w"]], panel_h = panel[["h"]], off_left = off[["left"]], off_top = off[["top"]],
                       fig_w = FIG_W, fig_h = FIG_H, label_pt = LABEL_PT), Sys.getenv("BACKDROP_GEO"), row.names = FALSE)
  write.csv(data.frame(x = mmx(d$tx[d$hl]), y = mmy(d$expr[d$hl])), sub("_geo_", "_dots_", Sys.getenv("BACKDROP_GEO")), row.names = FALSE)
  quit(save = "no")
}
spec <- if (!is.null(LABEL_SPEC) && !nzchar(Sys.getenv("SEARCH"))) LABEL_SPEC else
  suggest_label_positions(dots, labd, X_LIM, Y_LIM, panel,
                                step = as.numeric(Sys.getenv("STEP", "0.4")),
                                max_len = as.numeric(Sys.getenv("MAX_LEN", "20")),
                                keep = as.numeric(Sys.getenv("KEEP", "400")),
                                iters = as.numeric(Sys.getenv("ITERS", "90000")),
                                len_cost = as.numeric(Sys.getenv("LEN_COST", "14")),   # keep labels near their dot
                                vert_cost = as.numeric(Sys.getenv("VERT_COST", "0")),
                                diag_cost = as.numeric(Sys.getenv("DIAG_COST", "2500")),   # leaders diagonal, not along an axis (user)
                                par_cost = as.numeric(Sys.getenv("PAR_COST", "1500")),     # and not all pointing the same way
                                edge_pad = 0.3, line_gap = 0.4, soft_cost = 120,
                                pad_lab = as.numeric(Sys.getenv("PAD_LAB", "1.9")))   # more air between labels (user)
labs_df <- place_labels_manual(dots, labd, spec, X_LIM, Y_LIM, panel, edge_pad = 0.3)

p <- p +
  geom_segment(data = labs_df, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE,
               linewidth = lw(LINE_PT) * 0.6, colour = "grey30") +
  geom_text(data = labs_df, aes(x, y, label = Gene), inherit.aes = FALSE,
            family = FONT, size = pt(LABEL_PT), colour = "black")

name <- sprintf("Fig5_TENT4A_candidates_RBP2GO_TPM_flip%s_%gx%gmm", if (Sys.getenv("OPEN", "0") == "1") "_open" else "", FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
