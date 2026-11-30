# Figure 4: mRNA half-life in Cre- primary neurons (HL_FL), dCKO-down vs Others, 30 x 30 mm (W x H).
# Style: figure_style_guide.md (Arial 7 pt, 0.5 pt lines; purple #7B2CBF / grey #E0E0E0;
# green #00FF00 median; significance set = flat bar + heavy-asterisk stars in Segoe UI Symbol).
# Data handling as FIgure 4/Half-life_average.R (inputs only read):
#   dCKO-down = CTX-HIP dCKO-down (baseMean >= 10 in both, padj < 0.05 in both, log2FC < 0 in both);
#   ActD table: BaseMean >= 10, HL_FL and HL_KO within the QC range [2.524, 60.240] h;
#   test: two-sided Wilcoxon rank-sum (normal approximation), dCKO-down vs Others.
# Plot: violin (light) + narrow box + green median per group; individual genes are not drawn
# (13,500+ points would fill the panel). Output: png (600 dpi), svg, pdf (PDF from the SVG).
suppressPackageStartupMessages({ library(ggplot2); library(readxl); library(data.table) })

# Archive layout: <root>/code/<script>; raw inputs in <root>/raw, outputs in <root>/{png,svg,pdf,stats}.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- dirname(HERE)
RAW  <- Sys.getenv("FIG4_RAW", "DATA_ROOT/inputs/Desktop/TENT4_raw_data_claude/Figure_4_final_2026-09-21/raw/DRS_scatter_2026-09-19/data")   # archive: inputs from _external_inputs (was file.path(ROOT, "raw", "DRS_scatter_2026-09-19", "data"))
FIG3 <- RAW    # TENT4_8-week_{Cortex,Hippocampus}_RNA-seq_GRCm39.csv (byte-identical to the Figure 3 originals)
ACTD <- file.path(RAW, "ActD_mRNA_stability_assay.xlsx")
OUT  <- Sys.getenv("FIG4_OUT", file.path(ROOT, "_rebuild"))   # archive: default output <panel>/_rebuild (was ROOT)
STATS <- file.path(OUT, "stats"); dir.create(STATS, showWarnings = FALSE, recursive = TRUE)
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
# Usage: Rscript half_life_wt.R [width_mm, default 30 (user)] [height_mm, default 30]
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 24)[!is.na(c(args[1], 30))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 30))][1]
ANGLE <- as.numeric(Sys.getenv("ANGLE", "45"))   # x label angle (45 needs more room below)
TWO_LINE <- Sys.getenv("TWO_LINE", "1") == "1"   # "dCKO-" / "down"
SHOW_N <- Sys.getenv("SHOW_N", "0") == "1"; BOTTOM_MM <- as.numeric(Sys.getenv("BOTTOM_MM", "1.21"))   # gene counts under the names (user: not shown; n in the legend)
TOP_MM <- as.numeric(Sys.getenv("TOP_MM", "1.75"))   # panel top 5.46 mm and x axis 27.01 mm: the same heights in every Figure 4 panel
LEFT_MM <- as.numeric(Sys.getenv("LEFT_MM", "3.2"))   # y axis at 10.12 mm: one column with the DRS box panels
PANEL_W_MM <- as.numeric(Sys.getenv("PANEL_W_MM", "12.8"))   # DRS box panel width at 24 mm
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 6
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
ALPHA_PADJ <- 0.05; BASEMEAN_CUT <- 10; HL_RANGE <- c(2.524, 60.240)
FILL <- c("Others" = "#E0E0E0", "dCKO-down" = "#7B2CBF")
MEDIAN <- "#00FF00"
VIOLIN_LINE <- c("Others" = "#BDBDBD", "dCKO-down" = "#B38BDC")   # light violin outlines, 0.25 pt

# ---- dCKO-down genes (CTX-HIP dCKO-down) ----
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

# ---- ActD half-lives ----
iv <- as.data.table(read_excel(ACTD))
iv <- iv[, .(Gene = trimws(as.character(Gene)), BaseMean = as.numeric(BaseMean),
             HL_FL = as.numeric(HL_FL), HL_KO = as.numeric(HL_KO))]
iv <- iv[!is.na(Gene) & Gene != "" & !is.na(BaseMean) & BaseMean >= BASEMEAN_CUT & !is.na(HL_FL) & !is.na(HL_KO)]
iv <- iv[HL_FL >= HL_RANGE[1] & HL_FL <= HL_RANGE[2] & HL_KO >= HL_RANGE[1] & HL_KO <= HL_RANGE[2]]
iv <- iv[!duplicated(Gene)]
iv[, group := factor(ifelse(Gene %in% co_down, "dCKO-down", "Others"), names(FILL))]

w <- wilcox.test(HL_FL ~ group, data = iv, exact = FALSE)
summ <- iv[, .(n = .N, median_h = median(HL_FL), mean_h = mean(HL_FL)), by = group][order(group)]
print(summ); cat(sprintf("Wilcoxon rank-sum p = %.3g\n", w$p.value))
fwrite(cbind(summ, p_wilcoxon = w$p.value), file.path(STATS, "half_life_wt_stats.csv"))

stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
lab_star <- gsub("*", STAR, stars(w$p.value), fixed = TRUE)
# group name on the axis (7 pt), gene count below it (6 pt)
n_txt <- data.frame(group = summ$group, lab = sprintf("(n = %s)", format(summ$n, big.mark = ",", trim = TRUE)))

# ---- plot ----
y_max <- 60; y_top <- y_max * 1.13                   # data range 0-60 h; room above for the set
bar_y <- y_max * 1.03
p <- ggplot(iv, aes(group, HL_FL)) +
  geom_violin(aes(fill = group, colour = group), alpha = 0.35, width = 0.9, trim = TRUE, linewidth = lw(0.25)) +
  scale_colour_manual(values = VIOLIN_LINE, guide = "none") +
  geom_boxplot(aes(fill = group), width = 0.28, outlier.shape = NA, colour = "black",
               linewidth = lw(LINE_PT), median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
  annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
  annotate("text", x = 1.5, y = bar_y, label = lab_star, vjust = -0.35, family = STAR_FONT, size = pt(STAR_PT)) +
  scale_fill_manual(values = FILL, guide = "none") +
  { if (SHOW_N) geom_text(data = n_txt, aes(x = group, y = -Inf, label = lab), inherit.aes = FALSE, vjust = 4.3,
                          family = FONT, size = pt(6)) } +
  scale_x_discrete(labels = c("Others" = "Others",
                                "dCKO-down" = if (TWO_LINE) "dCKO-\ndown" else "dCKO-down")) +   # two lines: narrower figure
  coord_cartesian(clip = "off") +
  scale_y_continuous(breaks = c(0, 20, 40, 60), limits = c(0, y_top), expand = c(0, 0)) +
  # metric as the panel title, unit on the y axis (user)
  labs(title = "Half-life", x = NULL, y = "Cre− (h)") +   # the full title does not fit 24 mm
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),   # x and y axis lines + ticks
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        plot.title = ggtext::element_markdown(size = FONT_PT, colour = "black", hjust = 0.5, halign = 0.5, family = FONT,
                                              margin = margin(b = 1.5, unit = "mm")),
        axis.title.y = ggtext::element_markdown(angle = 90, lineheight = 0.95, halign = 0.5, family = FONT,
                                                size = FONT_PT, colour = "black", margin = margin(r = 0.5, unit = "mm")),
        axis.text.x = element_text(angle = ANGLE, hjust = if (ANGLE == 0) 0.5 else 1, vjust = 1,
                                   lineheight = 0.9, margin = margin(t = 0.8, unit = "mm")),
        # top 1.5 and x axis kept at the heights of the CDF panel (same row): the second name line takes
        # the place of the n labels
        panel.widths = unit(PANEL_W_MM, "mm"),   # same panel as the DRS box panels (shared column)
        plot.margin = margin(TOP_MM, 1, if (SHOW_N) 3.5 else BOTTOM_MM, LEFT_MM, "mm"))

name <- sprintf("Fig4B_HalfLife_WT_dCKOdown_vs_Others_%gx%gmm", FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
