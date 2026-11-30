# Figure 4: half-life change (HL_L2FC = log2 of dCKO / Ctrl half-life), CDF of dCKO-down vs Others
# with an inset violin / box plot. 45 x 35 mm (same row as the 25 x 35 half-life / RNA level panels).
# Data handling as FIgure 4/Half-life_change_CDF_modified_v8.R (inputs only read):
#   dCKO-down = CTX-HIP dCKO-down; ActD table BaseMean >= 10, HL_FL / HL_KO / HL_L2FC not NA,
#   HL_FL and HL_KO within [2.524, 60.240] h; two-sided Wilcoxon rank-sum on HL_L2FC.
# Style as half_life_wt.R: Arial 7 pt (legend, inset axis, stars 6 pt), 0.5 pt lines,
# dCKO-down #7B2CBF, Others grey (#BDBDBD line / #E0E0E0 fill), green median, stars U+2731.
# The CDF x axis shows -3 to 2 (coord only, no genes dropped); the inset shows every gene (-4.0 to 2.9).
# Usage: Rscript half_life_change_cdf.R [width_mm] [height_mm]   (default 54.2 x 35, the size used in Figure 4)
suppressPackageStartupMessages({ library(ggplot2); library(readxl); library(data.table) })

# Archive layout: <root>/code/<script>; raw inputs in <root>/raw, outputs in <root>/{png,svg,pdf,stats}.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- dirname(HERE)
RAW  <- Sys.getenv("FIG4_RAW", "DATA_ROOT/inputs/Desktop/TENT4_raw_data_claude/Figure_4_final_2026-09-21/raw/DRS_scatter_2026-09-19/data")   # archive: inputs from _external_inputs (was file.path(ROOT, "raw", "DRS_scatter_2026-09-19", "data"))
FIG3 <- RAW    # TENT4_8-week_{Cortex,Hippocampus}_RNA-seq_GRCm39.csv (byte-identical to the Figure 3 originals)
ACTD <- file.path(RAW, "ActD_mRNA_stability_assay.xlsx")
OUT  <- Sys.getenv("FIG4_OUT", file.path(ROOT, "_rebuild"))   # archive: default output <panel>/_rebuild (was ROOT)
STATS <- file.path(OUT, "stats"); dir.create(STATS, showWarnings = FALSE, recursive = TRUE)
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 54.2)[!is.na(c(args[1], 54.2))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]
# bottom margin: at FIG_H = 35 the x axis sits at the height of the 30 x 35 box panels
BOTTOM_MM <- as.numeric(Sys.getenv("BOTTOM_MM", if (identical(FIG_H, 35)) "4.69" else "0.37"))
TOP_MM <- as.numeric(Sys.getenv("TOP_MM", "1.75"))   # panel top 5.46 mm and x axis 27.01 mm: the same heights in every Figure 4 panel
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 5   # inset stars
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
ALPHA_PADJ <- 0.05; BASEMEAN_CUT <- 10; HL_RANGE <- c(2.524, 60.240)
LINE_COL <- c("Others" = "#BDBDBD", "dCKO-down" = "#7B2CBF")
FILL     <- c("Others" = "#E0E0E0", "dCKO-down" = "#7B2CBF")
VIOLIN_LINE <- c("Others" = "#BDBDBD", "dCKO-down" = "#B38BDC")
MEDIAN <- "#00FF00"
X_LIM <- c(-3, 2); INSET_Y <- c(-4.3, 4.4)          # full data range (-3.96 to 2.88) + room for the set on top

# ---- data (as v8) ----
read_deseq <- function(tissue) {
  x <- fread(file.path(FIG3, sprintf("TENT4_8-week_%s_RNA-seq_GRCm39.csv", tissue)))
  setnames(x, tolower(names(x)))
  x <- x[!is.na(gene) & gene != "", .(gene = trimws(gene), basemean, log2fc = log2foldchange, padj)]
  x[order(is.na(padj), padj)][!duplicated(gene)]
}
m <- merge(read_deseq("Cortex"), read_deseq("Hippocampus"), by = "gene", suffixes = c("_ctx", "_hip"))
m <- m[basemean_ctx >= BASEMEAN_CUT & basemean_hip >= BASEMEAN_CUT]
co_down <- m[!is.na(padj_ctx) & !is.na(padj_hip) & padj_ctx < ALPHA_PADJ & padj_hip < ALPHA_PADJ &
             log2fc_ctx < 0 & log2fc_hip < 0, unique(gene)]

iv <- as.data.table(read_excel(ACTD))
iv <- suppressWarnings(iv[, .(Gene = trimws(as.character(Gene)), BaseMean = as.numeric(BaseMean),
             HL_FL = as.numeric(HL_FL), HL_KO = as.numeric(HL_KO), HL_L2FC = as.numeric(HL_L2FC))])
iv <- iv[!is.na(Gene) & Gene != "" & !is.na(BaseMean) & BaseMean >= BASEMEAN_CUT &
         !is.na(HL_FL) & !is.na(HL_KO) & !is.na(HL_L2FC)]
iv <- iv[HL_FL >= HL_RANGE[1] & HL_FL <= HL_RANGE[2] & HL_KO >= HL_RANGE[1] & HL_KO <= HL_RANGE[2]]
iv <- iv[!duplicated(Gene)]
iv[, group := factor(ifelse(Gene %in% co_down, "dCKO-down", "Others"), names(FILL))]

w <- wilcox.test(HL_L2FC ~ group, data = iv, exact = FALSE)
summ <- iv[, .(n = .N, median_l2fc = median(HL_L2FC), mean_l2fc = mean(HL_L2FC)), by = group][order(group)]
print(summ); cat(sprintf("Wilcoxon rank-sum p = %.3g\n", w$p.value))
fwrite(cbind(summ, p_wilcoxon = w$p.value), file.path(STATS, "half_life_change_stats.csv"))
cat(sprintf("genes outside the CDF x range %g..%g (not hidden, only beyond the axis): %d\n",
            X_LIM[1], X_LIM[2], iv[HL_L2FC < X_LIM[1] | HL_L2FC > X_LIM[2], .N]))
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
lab_star <- gsub("*", STAR, stars(w$p.value), fixed = TRUE)

base_theme <- function() theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"))

# ---- inset: violin + box + median, no axis titles (same variable as the CDF x axis) ----
# BAR_Y / STAR_Y (user, 2026-10-27): the bracket and its stars move together by default, so the
# pair can be lifted clear of the inset's y axis when the inset is narrow.
bar_y <- as.numeric(Sys.getenv("BAR_Y", 3.2))
STAR_Y <- as.numeric(Sys.getenv("STAR_Y", bar_y))
inset <- ggplot(iv, aes(group, HL_L2FC)) +
  # full violins (all genes, trimmed at the data range)
  geom_violin(aes(fill = group, colour = group), alpha = 0.35, width = 0.8, trim = TRUE, linewidth = lw(0.25)) +
  geom_boxplot(aes(fill = group), width = 0.32, outlier.shape = NA, colour = "black", linewidth = lw(LINE_PT),
               median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
  annotate("segment", x = 0.85, xend = 2.15, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
  # STAR_Y (user, 2026-10-27): lift the stars clear of the inset's y axis. At the default they sit
  # just above the bracket, which is fine while the inset is wide; once it is narrow the leftmost
  # glyph runs across the axis line, so they are raised above the panel instead (clip = "off").
  annotate("text", x = 1.5, y = STAR_Y, label = lab_star, vjust = -0.3, family = STAR_FONT, size = pt(STAR_PT)) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_colour_manual(values = VIOLIN_LINE, guide = "none") +
  scale_y_continuous(breaks = c(-4, -2, 0, 2)) +
  # x range set here (expand = FALSE ignores scale expansion): groups close together,
  # violin half width 0.4 stays 0.2 clear of the inset y axis
  # clip = "off" (2026-10-27): the stars are a fixed 5-pt annotation at data x = 1.5. Once the
  # inset box is narrower than the four glyphs, clip = "on" made the inset cut off its own
  # stars - which looked like something was drawn over them.
  coord_cartesian(xlim = c(1 - 0.6, 2 + 0.6), ylim = INSET_Y, expand = FALSE,
                  clip = if (Sys.getenv("INSET_CLIP", "off") == "on") "on" else "off") +
  labs(x = NULL, y = NULL) +
  base_theme() +
  theme(axis.text.y = element_text(size = SMALL_PT), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.ticks.length = unit(0.8, "mm"),
        panel.background = element_blank(), plot.background = element_blank(),
        plot.margin = margin(0, 0, 0, 0))

# ---- CDF with the inset in the empty lower-right area ----
# legend key: CDF line running through the inset box (group fill, black 0.5 pt outline)
key_line_box <- function(data, params, size) {
  grid::grobTree(
    grid::segmentsGrob(0, 0.5, 1, 0.5, gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt")),
    grid::rectGrob(width = unit(1.3, "mm"), height = unit(1.5, "mm"),
                   gp = grid::gpar(fill = FILL[match(data$colour, LINE_COL)], col = "black", lwd = LINE_PT / 0.75)))
}

# 2026-10-27: the panel has to fit a narrower slot when the ActD schematic joins the row, and a
# smaller width alone only crops it. These three keep the 54.2 mm panel exactly as it was:
#   XLAB_SHORT=1   drop "(Cre+/Cre-)" from the x title - the figure legend already spells it out
#   INSET_BOX      the inset's place in data coordinates, "xmin,xmax,ymin,ymax"
#   LEG_POS        the inside legend's anchor, "x,y" in npc
XLAB <- if (Sys.getenv("XLAB_SHORT") == "1") expression("Half-life Log"[2]*"FC") else
  expression("Half-life Log"[2]*"FC ("*italic("Cre")*"+/"*italic("Cre")*"\u2212)")
IBOX <- as.numeric(strsplit(Sys.getenv("INSET_BOX", paste0("0.3,", X_LIM[2], ",0.05,0.90")), ",")[[1]])
LEGPOS <- as.numeric(strsplit(Sys.getenv("LEG_POS", "0.02,1"), ",")[[1]])
# NO_LEGEND=1 (user, 2026-10-27): no key inside the panel - it is drawn once in the new
# schematic panel beside it, which frees the whole upper left of the CDF for the inset.
NOLEG <- Sys.getenv("NO_LEGEND") == "1"
# LEG_TOP=1 (user, 2026-10-27): drop the panel title and put the key in the strip it used,
# above the plotting area. The plotting area itself is untouched; TOP_MM then puts the x axis
# back on the row height (26.04 mm).
LEGTOP <- Sys.getenv("LEG_TOP") == "1"
# TITLE="" removes the panel title.
TITLE <- Sys.getenv("TITLE", "ActD + RNA-seq")
# CORNER (user, 2026-10-27): the experiment is named inside the panel, top left, now that the
# title strip carries the key. Two lines, as asked. CORNER_POS = "x,y" in npc.
CORNER <- Sys.getenv("CORNER", "")
CORNER_POS <- as.numeric(strsplit(Sys.getenv("CORNER_POS", "0.03,0.97"), ",")[[1]])
CORNER_PT <- as.numeric(Sys.getenv("CORNER_PT", SMALL_PT))
# LEG_WRAP=1 (user, 2026-10-27): wrap "dCKO-down" over two lines so the inside key is narrow
# enough to clear the inset at the squared panel width.
LEGLAB <- if (Sys.getenv("LEG_WRAP") == "1") {
  c("Others" = "Others", "dCKO-down" = "dCKO-
down")
} else waiver()
# PANEL_MM (user, 2026-10-27): fix the PLOTTING AREA to this many mm square. The file then
# sizes itself around it, so FIG_W / FIG_H become upper bounds rather than the panel size.
PANEL_MM <- suppressWarnings(as.numeric(Sys.getenv("PANEL_MM", NA)))
# PANEL_H: fix the plotting-area HEIGHT as well. Needed once the key moves into the strip the
# title used (LEG_TOP), because otherwise the key takes its space out of the panel.
PANEL_H <- suppressWarnings(as.numeric(Sys.getenv("PANEL_H", NA)))

p <- ggplot(iv, aes(HL_L2FC, colour = group)) +
  stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key_line_box) +
  annotation_custom(ggplotGrob(inset), xmin = IBOX[1], xmax = IBOX[2], ymin = IBOX[3], ymax = IBOX[4]) +
  (if (nzchar(CORNER)) annotate("text",
      x = X_LIM[1] + CORNER_POS[1] * diff(X_LIM), y = CORNER_POS[2],
      label = gsub("|", "
", CORNER, fixed = TRUE), family = FONT, size = pt(CORNER_PT),
      colour = "black", hjust = 0, vjust = 1, lineheight = 0.95) else NULL) +
  # legend inside the top left (one line: at 45 mm it stays clear of the rising curves)
  scale_colour_manual(values = LINE_COL, name = NULL, labels = LEGLAB,
                      guide = guide_legend(override.aes = list(linewidth = lw(0.75)))) +
  scale_x_continuous(breaks = -3:2) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = X_LIM, ylim = c(0, 1), expand = FALSE, clip = "on") +
  # primary neurons: Cre+ (TENT4 deleted) over Cre- (control)
  labs(title = if (nzchar(TITLE)) TITLE else NULL,   # panel title (user)
       x = XLAB, y = "CDF") +   # short y title (user); spell it out in the figure legend
  base_theme() +
  # width only: the plotting area is already 20.62 mm tall and its x axis sits at 26.04 mm, the
  # same height as every other panel in the row. Setting the height too moved the axis 2 mm down
  # and broke that alignment, so PANEL_MM squares the panel by fixing the WIDTH to the existing
  # height.
  (if (!is.na(PANEL_MM)) theme(panel.widths = unit(PANEL_MM, "mm")) else NULL) +
  (if (!is.na(PANEL_H)) theme(panel.heights = unit(PANEL_H, "mm")) else NULL) +
  theme(plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1.5, unit = "mm")),
        legend.position = if (NOLEG) "none" else if (LEGTOP) "top" else "inside",
        legend.position.inside = LEGPOS,
        legend.justification = if (LEGTOP) "left" else c(0, 1),
        # LEG_JUST (2026-11-30): accepts a NUMBER as well as left/center/right. ggplot justifies the
        # key inside the full figure width, not inside the plotting area, so "center" does not put it
        # over the x axis; a number does. Strings behave exactly as before.
        legend.justification.top = local({ v <- Sys.getenv("LEG_JUST", "left")
          n <- suppressWarnings(as.numeric(v)); if (is.na(n)) v else n }),
        # a top legend is aligned to the PANEL by default, which costs it the 7 mm the y axis
        # and its labels occupy; "plot" lets one line use the whole file width.
        legend.location = if (LEGTOP) "plot" else "panel",
        # LEG_ROW=1: both keys on one line in the title strip, rather than stacked.
        legend.direction = if (LEGTOP && Sys.getenv("LEG_ROW") == "1") "horizontal" else "vertical",
        legend.text = element_text(size = SMALL_PT, colour = "black",
                                   margin = margin(l = as.numeric(Sys.getenv("LEG_TEXT_L", "0.8")), unit = "mm")),
        legend.key.spacing.x = unit(as.numeric(Sys.getenv("LEG_SPACE_X", "2")), "mm"),
        legend.key.width = unit(as.numeric(Sys.getenv("LEG_KEY_W", "3.8")), "mm"),
        legend.key.height = unit(as.numeric(Sys.getenv("LEG_KEY_H", "2.4")), "mm"),
        legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_SPACE_Y", "0")), "mm"),
        # ggplot leaves 11 pt (3.9 mm) between a top legend and the panel; at this size that
        # gap alone is as tall as the title it replaces, so LEG_BOX_SP sets it directly.
        legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_BOX_SP", "3.88")), "mm"),
        legend.background = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(TOP_MM, 1.5, BOTTOM_MM, 1, "mm"))   # panel top / x axis at the same heights as half_life_wt.R (same row)

name <- sprintf("Fig4A_HalfLife_change_CDF_dCKOdown_vs_Others_%gx%gmm", FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
