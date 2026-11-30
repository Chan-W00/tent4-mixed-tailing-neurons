# --- archive copy: every input is read from this archive's own raw/ folder ---
ARCHIVE_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), ".."))
if (!dir.exists(file.path(ARCHIVE_ROOT, "raw"))) ARCHIVE_ROOT <- normalizePath(file.path(ARCHIVE_ROOT, ".."))
RAW <- file.path(ARCHIVE_ROOT, "raw")
# outputs go to code/rebuilt/ so a re-run never overwrites the archived panels
# archive 2026-10-23: default output is now this panel's own _rebuild/ (OUTDIR overrides)
REBUILT <- Sys.getenv("OUTDIR", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILT, recursive = TRUE, showWarnings = FALSE)
# Figure 3: Cortex vs Hippocampus log2FC scatter (Tent4a/b dCKO vs WT), 40 x 40 mm
# Style (figure_style_guide.md, same as volcano_40mm.R): Arial 7 pt, 0.5 pt lines, dots size 1 / alpha 0.8;
# dCKO-down #7B2CBF, dCKO-up #8FC1D2, Opposite #4D4D4D (dark grey), Non-significant #E0E0E0.
# Axes CTX / HIP; legend shows each group with its gene count ("Non-significant" as NS).
# Data handling follows Cortex_Hippocampus_comparison/Cortex_Hippocampus_RNA-seq_comparison.R:
#   genes in both DESeq2 tables, baseMean >= 10 in both; a gene is dCKO-up / dCKO-down / Opposite
#   when padj < 0.05 in both tissues (sign of log2FC decides), otherwise Non-significant;
#   labelled: the 10 (40 mm) / 6 (35 mm) dCKO-down genes with the largest min(|log2FC CTX|, |log2FC HIP|),
#   Tent4a / Tent4b excluded (the deleted genes themselves).
# The input CSVs are only read. Output: png (600 dpi), svg, pdf in this folder.
#
# Usage: Rscript ctx_hip_scatter_40mm.R [out_dir] [height_mm, default 35 = the volcano size]
suppressPackageStartupMessages(library(ggplot2))

IN_DIR <- file.path(RAW, "deseq2")
# archive 2026-10-23: the two DESeq2 tables live in the source layer (IN_DIR overrides)
IN_DIR <- Sys.getenv("IN_DIR", "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq")
OUT <- c(commandArgs(trailingOnly = TRUE)[1], REBUILT)[1]
if (is.na(OUT)) OUT <- REBUILT

FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
SIZE_MM <- as.numeric(c(commandArgs(trailingOnly = TRUE)[2], 35)[1])   # figure height = volcano size (mm)
if (is.na(SIZE_MM)) SIZE_MM <- 35
# Panel geometry is matched to the volcano panels (volcano_40mm.R) so the panels line up in
# the figure: same panel top and height (title space kept, empty) and same panel left edge.
# Text metrics differ between output devices (PNG: ragg, SVG: svglite, PDF: cairo), so the
# volcano geometry is measured with each device just before that file is written.
LEGEND_PT <- 6                          # legend text slightly smaller than the rest (7 pt)
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
POINT_SIZE <- 1.0; POINT_ALPHA <- 0.8   # as the volcano panels (same row in the figure)
GROUP_COL <- c("dCKO-down" = "#7B2CBF", "dCKO-up" = "#8FC1D2",
               "Opposite" = "#4D4D4D", "Non-significant" = "#E0E0E0")
ALPHA_PADJ <- 0.05; BASEMEAN_CUT <- 10; LIM <- c(-3.5, 3.5)
N_LAB <- if (SIZE_MM <= 35) 6 else 10   # labelled dCKO-down genes (fewer on the smaller panel)
EDGE_PAD <- as.numeric(Sys.getenv("EDGE_PAD", "1.5"))                         # gene labels keep at least this distance (mm) from the axes
SOFT_COST <- 20     # labels may sit over the light-grey NS cloud (cheap), which keeps them off the axes
TITLE <- "DEG comparison"         # in the title line, as the volcano titles
LABEL_EXCLUDE <- c("Tent4a", "Tent4b")   # never labelled

source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
                 "label_layout.R"))

# Label positions: centre offset (dx, dy, mm) from each dot, set for a panel of
# LABEL_SPEC_PANEL_MM and scaled to PANEL_MM; checked on every run.
LABEL_SPEC_PANEL_MM <- 20.62
# NULL = propose one with suggest_label_positions() and use it.
LABEL_SPECS <- list(
  `40` = data.frame(
    Gene = c("Ddn", "Psd", "Egr2", "Hapln4", "Kctd13", "Kifc2", "Git1", "Cryz", "Pcsk1n", "Arc"),
    dx   = c(-1.34, 2.89, -1.71, -1.65, 9.17, 10.14, 6.53, -3.8, 6.66, -2.13),
    dy   = c(-2.14, -5.07, 7.57, 11.3, -5.15, 0.28, -2.49, -1.93, 11.06, 4.01)),
  `35` = data.frame(   # 6 labels (offsets in mm for the 35 mm panel); re-set 2026-10-19 for the re-quantified
    # Hippocampus table (Cryz replaced Kifc2 among the 6 strongest dCKO-down genes)
    Gene = c("Ddn", "Psd", "Egr2", "Hapln4", "Cryz", "Kctd13"),
    dx   = c(9.34, -2.4, -0.09, 6.03, -2.08, 4.91),
    dy   = c(2.48, 7.67, -3.71, -2.78, 10.06, 10.56)))
LABEL_SPEC <- LABEL_SPECS[[as.character(SIZE_MM)]]

read_deseq <- function(tissue) {
  x <- read.csv(file.path(IN_DIR, sprintf("TENT4_8-week_%s_RNA-seq_GRCm39.csv", tissue)), check.names = FALSE)
  names(x) <- tolower(names(x))
  x <- x[!is.na(x$gene) & x$gene != "", c("gene", "basemean", "log2foldchange", "padj")]
  x <- x[order(is.na(x$padj), x$padj), ]
  x[!duplicated(x$gene), ]
}

ctx <- read_deseq("Cortex"); hip <- read_deseq("Hippocampus")
m <- merge(ctx, hip, by = "gene", suffixes = c("_ctx", "_hip"))
m <- m[m$basemean_ctx >= BASEMEAN_CUT & m$basemean_hip >= BASEMEAN_CUT, ]
shared <- !is.na(m$padj_ctx) & !is.na(m$padj_hip) & m$padj_ctx < ALPHA_PADJ & m$padj_hip < ALPHA_PADJ
quad <- ifelse(m$log2foldchange_ctx > 0 & m$log2foldchange_hip > 0, "dCKO-up",
        ifelse(m$log2foldchange_ctx < 0 & m$log2foldchange_hip < 0, "dCKO-down",
        ifelse(sign(m$log2foldchange_ctx) * sign(m$log2foldchange_hip) < 0, "Opposite", "Other")))
m$grp <- ifelse(shared & quad %in% c("dCKO-up", "dCKO-down", "Opposite"), quad, "Non-significant")
m$grp <- factor(m$grp, names(GROUP_COL))
m <- m[order(-as.integer(m$grp)), ]                     # Non-significant drawn first
m$x <- m$log2foldchange_ctx; m$y <- m$log2foldchange_hip

# legend: group name + number of genes (all genes of the group, also those outside the axes)
n_grp <- table(m$grp)
LEGEND_LAB <- setNames(sprintf("%s (%s)", c("dCKO-down", "dCKO-up", "Opposite", "NS"),
                               format(as.integer(n_grp[names(GROUP_COL)]), big.mark = ",", trim = TRUE)),
                       names(GROUP_COL))
# 2026-11-08 (user): Co-Down/Co-Up became dCKO-down/dCKO-up, which is 3.13 mm wider and
# pushed the panel from 49.07 to 51.8 mm against a 2.49 mm gap on the slide. The longest
# entry wraps - its n goes to a second line - and the key symbol stays on the first line
# (legend.key.justification = "top"), so the legend column is set by "dCKO-up (26)" and the
# panel keeps its width.
# wrap whichever entry is the widest, by name, so the rule survives a later rename
LEGEND_LAB["dCKO-down"] <- sub(" (", "
(", LEGEND_LAB["dCKO-down"], fixed = TRUE)
LEGEND_LAB["dCKO-up"]   <- sub(" (", "
(", LEGEND_LAB["dCKO-up"], fixed = TRUE)

cd <- m[m$grp == "dCKO-down" & !m$gene %in% LABEL_EXCLUDE, ]
lab <- head(cd[order(-pmin(abs(cd$x), abs(cd$y))), ], N_LAB)
lab$outward <- -1

n_out <- sum(m$x < LIM[1] | m$x > LIM[2] | m$y < LIM[1] | m$y > LIM[2])
cat("genes:", nrow(m), " ", paste(names(table(m$grp)), table(m$grp), collapse = ", "),
    "  outside the axis range (not drawn):", n_out, "\n")
cat("labels:", paste(lab$gene, collapse = ", "), "\n")

# Layout is measured with ragg (PNG); svglite (SVG) uses the same text metrics, and the PDF is
# converted from the SVG, so all three formats share this layout.
DEV <- list(open = function(f, w, h) ragg::agg_png(paste0(f, ".png"), width = w, height = h, units = "mm", res = 600))

base_theme <- function() {
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5,
                                  margin = margin(0, 0, 1.5, 0, "mm")))
}

# panel position (mm) of a plot drawn on device `dv` at w x h mm: offsets from the figure
# top / left, panel height (a "null" row is filled) and total width of the fixed columns
panel_geom <- function(p, dv, w = SIZE_MM, h = SIZE_MM) {
  dv$open(tempfile(), w, h); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  hn <- grid::unitType(g$heights) == "null"; wn <- grid::unitType(g$widths) == "null"
  hh <- grid::convertHeight(g$heights, "mm", valueOnly = TRUE)
  ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)
  hh[hn] <- (h - sum(hh[!hn])) / sum(hn)
  c(top = sum(hh[seq_len(pl$t - 1)]), panel_h = sum(hh[pl$t:pl$b]),
    left = sum(ww[seq_len(pl$l - 1)]), fixed_w = sum(ww[!wn]))
}

# a stand-in with the volcano panel's layout (title line, margins, axis titles, 3-digit ticks)
volcano_ref <- ggplot(data.frame(x = c(-2.5, 2.5), y = c(0, 200)), aes(x, y)) + geom_blank() +
  scale_x_continuous(breaks = -2:2) + scale_y_continuous(breaks = c(0, 100, 200)) +
  labs(title = "Cortex", x = expression("Log"[2]*"FC (dCKO/WT)"), y = expression(-"Log"[10]~italic(p)[adj])) +
  base_theme() + theme(plot.margin = margin(3, 2, 2, 2, "mm"))

dots <- m[m$x >= LIM[1] & m$x <= LIM[2] & m$y >= LIM[1] & m$y <= LIM[2], c("x", "y", "grp")]
dots$soft <- dots$grp == "Non-significant"   # labels must not cover coloured dots; grey ones only at a cost
labd <- data.frame(Gene = lab$gene, x = lab$x, y = lab$y, outward = lab$outward)

build_scatter <- function(panel_mm, left_mm) {
  p <- ggplot(m, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
    geom_point(aes(colour = grp), size = POINT_SIZE, stroke = 0, alpha = POINT_ALPHA) +
    scale_colour_manual(values = GROUP_COL, drop = FALSE, name = NULL, labels = LEGEND_LAB) +
    guides(colour = guide_legend(ncol = 1, override.aes = list(size = 1.3, alpha = 1))) +
    scale_x_continuous(breaks = c(-2, 0, 2)) + scale_y_continuous(breaks = c(-2, 0, 2)) +
    coord_fixed(xlim = LIM, ylim = LIM, expand = FALSE) +
    labs(title = TITLE, x = expression("Log"[2]*"FC (CTX)"), y = expression("Log"[2]*"FC (HIP)")) +
    base_theme() +
    theme(legend.key.justification = "top",
          legend.position = "right", legend.justification = "center",
          legend.text = element_text(size = LEGEND_PT, colour = "black", margin = margin(l = 0.3, unit = "mm")),
          legend.key.size = unit(1.6, "mm"), legend.key.spacing.x = unit(1, "mm"),
          legend.key.spacing.y = unit(0.8, "mm"),   # gap between the legend rows
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"),
          panel.widths = unit(panel_mm, "mm"), panel.heights = unit(panel_mm, "mm"),
          plot.margin = margin(3, 1, 2, left_mm, "mm"))   # top, right, bottom as the volcano
  p
}

add_labels <- function(p, panel_mm) {
  panel <- c(w = panel_mm, h = panel_mm)
  spec <- if (is.null(LABEL_SPEC)) suggest_label_positions(dots, labd, LIM, LIM, panel, pad_lab = 0.6,
                                                         near_exempt = 1, near_lab_cost = 3000,
                                                         edge_pad = EDGE_PAD, line_gap = 0.5,
                                                         soft_cost = SOFT_COST) else if (SIZE_MM == 40)
    transform(LABEL_SPEC, dx = dx * panel_mm / LABEL_SPEC_PANEL_MM, dy = dy * panel_mm / LABEL_SPEC_PANEL_MM) else
    LABEL_SPEC
  labs_df <- place_labels_manual(dots, labd, spec, LIM, LIM, panel, edge_pad = if (SIZE_MM == 40) 0 else EDGE_PAD)
  p +
    geom_segment(data = labs_df, aes(x = x0, y = y0, xend = x1, yend = y1),
                 inherit.aes = FALSE, linewidth = lw(LINE_PT) * 0.6, colour = "grey30") +
    geom_text(data = labs_df, aes(x, y, label = Gene), inherit.aes = FALSE,
              family = FONT, fontface = "italic", size = pt(FONT_PT))
}

name <- sprintf("TENT4_8-week_Cortex_vs_Hippocampus_log2FC_scatter_%gmm", SIZE_MM)
ref <- panel_geom(volcano_ref, DEV)                       # volcano panel geometry
g0  <- panel_geom(build_scatter(ref[["panel_h"]], 0), DEV)
left_mm <- ref[["left"]] - g0[["left"]]                   # puts the panel's left edge at the volcano's
p <- build_scatter(ref[["panel_h"]], left_mm)
g1 <- panel_geom(p, DEV)
fig_w <- g1[["fixed_w"]]                                  # all widths are fixed (panel included)
cat(sprintf("figure %.1f x %g mm, panel %.2f mm at top %.3f / left %.3f (volcano %.3f / %.3f)
",
            fig_w, SIZE_MM, ref[["panel_h"]], g1[["top"]], g1[["left"]], ref[["top"]], ref[["left"]]))
if (left_mm < 0 || abs(g1[["top"]] - ref[["top"]]) > 0.01 || abs(g1[["left"]] - ref[["left"]]) > 0.01)
  warning("panel does not line up with the volcano panels")
p <- add_labels(p, ref[["panel_h"]])
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = fig_w, height = SIZE_MM, units = "mm", dpi = 600)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = fig_w, height = SIZE_MM, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT))
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
