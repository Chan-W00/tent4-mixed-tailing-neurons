# ADOPTED Fig 4G (user, 2026-10-19): the SLIDE layout (deck v15, 2026-10-13) = the 2026-10-02 script of
# TENT4_raw_data_claude/Figure_4_final_2026-09-21/code/drs/dcko_overlap_bar.R, unchanged except the input checks for the
# vM35 universe (U 5,153, X = MixT-down 81, Y = MixT-down ∩ dCKO-down 50) and dCKO-down 443 (Hippocampus re-quantified
# 2026-10-19). With the 2026-10-16 inputs (Y 49, dCKO-down 435) this exact code reproduces the panel on the slide
# (60.5 % / 5.6 %); with the current inputs it gives 61.7 % / 5.7 % (Fisher p 7.7e-40, OR 26.7).
# NOT used: the 2026-10-16 "row rule" layout (y title aligned to G-J, y_top = bar_y * 1.26 / 1.11), kept as
# dcko_overlap_bar_rowrule_2026-10-16.R; its panels are in superseded/2026-10-19_fig4F_rowrule_layout/.
# Usage: Rscript dcko_overlap_bar.R 24 35   ->  png|svg|pdf/Fig4F_DRS_dCKOdown_overlap_bar_24x35mm, stats/dcko_overlap_stats.csv
# ---------------------------------------------------------------------------------------------------------------
# UPDATED 2026-10-02 (user): MixT-down is now defined on the RELATIVE window - non-(A) in the 3'-most
# 20 % of the tail (start20perc), WT >= 3 % - from drs_universe_relwin.csv (export_universe_relwin.py).
# U is unchanged (4,936); X = 73, Y = 45, Z = 4,863. The published start500 / 2 % version of this script
# and its panels are in superseded/start500_2pct/. Original header follows (numbers there are start500).
# Figure 4 (DRS): share of dCKO-down genes among MixT-down genes (X, 101) and Others (Z, 4,835).
# Groups from drs_universe.csv (export_universe.py -> archived build_shared_universe(), U = 4,936);
# dCKO-down = the 435-gene set DRS_scatter_2026-09-19/data/co_down_lfc_ranking_results.csv (read only),
# i.e. Y = X and dCKO-down (57). Test: two-sided Fisher's exact test on the 2 x 2 table X/Z x dCKO-down.
# Style as the other Figure 4 panels: Arial 7 pt (percentages, n = dCKO-down/all above the bars, and stars 6 pt), 0.5 pt lines, bars with
# a black 0.5 pt outline, Others #E0E0E0 / MixT-down #7B2CBF, stars U+2731 (Segoe UI Symbol).
# 30 x 35 mm (user); panel top and x axis at the heights of nonA_scatter.R (same row).
# Output: png (600 dpi), svg, pdf (PDF from the SVG); stats in dcko_overlap_stats.csv.
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- dirname(dirname(HERE))   # <root>/code/drs -> <root>
OUT  <- Sys.getenv("FIG4_OUT", file.path(dirname(HERE), "_rebuild"))   # archive: default output <panel>/_rebuild (was ROOT)
RAW  <- Sys.getenv("FIG4_RAW", "DATA_ROOT/inputs/Desktop/Figure_4_vM35/raw/DRS_scatter_2026-09-19/data")   # archive: inputs from _external_inputs (was file.path(ROOT, "raw", ...))
STATS <- file.path(OUT, "stats"); dir.create(STATS, showWarnings = FALSE, recursive = TRUE)
DCKO <- file.path(RAW, "co_down_lfc_ranking_results.csv")
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
# Usage: Rscript dcko_overlap_bar.R [width_mm, default 30] [height_mm, default 35] (user: 30 x 35)
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 24)[!is.na(c(args[1], 30))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 6
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
FILL <- c("Others" = "#E0E0E0", "MixT-down" = "#7B2CBF")
TOP_MM <- as.numeric(Sys.getenv("TOP_MM", "1.75")); BOTTOM_MM <- as.numeric(Sys.getenv("BOTTOM_MM", "2.39"))
# same panel box as the six box panels: y axis 10.12 mm, panel 12.9 x 17.7 mm
LEFT_MM <- as.numeric(Sys.getenv("LEFT_MM", "2.27")); PANEL_W_MM <- as.numeric(Sys.getenv("PANEL_W_MM", "11.95"))

# archive 2026-11-03: MixT-down on the DRS universe alone (U 5,827 / MixT-down 91 / MixT-down ∩ dCKO-down 57); env UNIV takes
# another table of the same columns. The 81-gene table and the code that read it are in ../_superseded_MTdown81_2026-11-03/.
u <- fread(Sys.getenv("UNIV", file.path(dirname(HERE), "data", "drs_universe_drsonly_2026-11-03.csv")))
if (!nzchar(Sys.getenv("UNIV"))) stopifnot(nrow(u) == 5827, sum(u$is_x) == 91, sum(u$is_y) == 57, all(!u$is_y | u$is_x))
cd <- unique(na.omit(fread(DCKO)$gene))
stopifnot(length(cd) == 443)
# OVERLAP_U (2026-11-03): keep only genes in this list (one name per line) - the RNA-seq universe that dCKO-down
# is called on (Figure 3, 18,617), so both sides of the 2 x 2 table are genes that could be dCKO-down.
if (nzchar(Sys.getenv("OVERLAP_U"))) u <- u[gene_name %in% readLines(Sys.getenv("OVERLAP_U"))]
u[, dcko := gene_name %in% cd]
stopifnot(all(u[is_x == TRUE, dcko] == u[is_x == TRUE, is_y]))   # Y = X and dCKO-down

tab <- table(X = u$is_x, dCKO = u$dcko)
ft <- fisher.test(tab)
d <- data.table(group = factor(c("Others", "MixT-down"), names(FILL)),
                n = c(sum(!u$is_x), sum(u$is_x)), k = c(sum(!u$is_x & u$dcko), sum(u$is_x & u$dcko)))
d[, pct := 100 * k / n]
print(d); cat(sprintf("Fisher p = %.3g, odds ratio %.1f (95%% CI %.1f-%.1f)\n", ft$p.value, ft$estimate, ft$conf.int[1], ft$conf.int[2]))
fwrite(cbind(d, odds_ratio = unname(ft$estimate), ci_low = ft$conf.int[1], ci_high = ft$conf.int[2], p_fisher = ft$p.value),
       file.path(STATS, "dcko_overlap_stats.csv"))
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
lab_star <- gsub("*", STAR, stars(ft$p.value), fixed = TRUE)
d[, n_lab := sprintf("(%s/%s)", format(k, big.mark = ",", trim = TRUE), format(n, big.mark = ",", trim = TRUE))]

# set above the percentages; raised with the tallest bar (61.6 % touched the line at 72 - 2026-10-02)
# the line stays at the published height in the panel (72 of 85 = 84.7 %, user: do not move the statistics);
# the gap to the bar label is made by stretching the axis instead (+17 above the tallest bar, user)
bar_y <- max(72, max(d$pct) + 17); y_top <- bar_y * 85 / 72
p <- ggplot(d, aes(group, pct)) +
  geom_col(aes(fill = group), width = 0.6, colour = "black", linewidth = lw(LINE_PT)) +
  # percentage above each bar (6 pt); the counts go into the figure legend (user)
  geom_text(aes(label = sprintf("%.1f%%", pct)), vjust = -0.4, family = FONT, size = pt(SMALL_PT)) +
  annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
  annotate("text", x = 1.5, y = bar_y, label = lab_star, vjust = -0.35, family = STAR_FONT, size = pt(STAR_PT)) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_x_discrete(labels = c("Others" = "Others", "MixT-down" = "MixT-\ndown")) +   # two lines: the names would nearly touch
  scale_y_continuous(breaks = seq(0, 80, 20), limits = c(0, y_top), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(title = "dCKO-down", x = NULL, y = "Overlap (%)") +   # group as the title, value on the y axis (user)
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, lineheight = 0.9,
                                   margin = margin(t = 0.8, unit = "mm")),   # as the box panels
        plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1.5, unit = "mm")),
        panel.widths = unit(PANEL_W_MM, "mm"),   # same panel box as the six box panels
        plot.margin = margin(TOP_MM, 1, BOTTOM_MM, LEFT_MM, "mm"))

name <- sprintf("Fig4F_DRS_dCKOdown_overlap_bar_%gx%gmm", FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
