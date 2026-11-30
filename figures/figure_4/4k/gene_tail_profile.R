# UPDATED 2026-10-02 (user): the MixT+ and G-frequency bars now count the RELATIVE window - non-(A) in the
# 3'-most 20 % of the tail (start20perc) - from gene_tail_<gene>_counts.csv written by
# export_gene_tail_relwin.py. The script itself is unchanged; tail lengths do not depend on the window.
# Published start500 counts and panels: superseded/start500_2pct/. Original header follows.
# Figure 4 (DRS): tail profile of one gene (default Kifc2), WT vs dCKO in mouse cortex.
# Three panels, one file each, in the Figure 4 style: 24 x 35 mm, Arial 7 pt (6 pt small text),
# 0.5 pt lines, WT #E0E0E0 / dCKO #7B2CBF, green median, stars U+2731 (**** p < 1e-4).
# Data: gene_tail_<gene>_counts.csv and _tails.csv from export_gene_tail.py, which reads the
# archived DRS parquet (DRS_scatter_2026-09-19, read only) as GENE_TAIL_PROFILE_GUIDE.md defines:
#   non-(A) reads = has_spike_start500_all / eligible_start500 (Start500 reads)
#   G-frequency   = has_spike_start500_high / eligible_start500 (reads with >= 1 high spike)
#   tail length   = the tail_lengths arrays of both replicates, pooled (not Start500-only)
# Everything is molecule (read) level (user): the bars are the pooled read percentage with a
# Wilson 95% CI, the dots are the two replicates (shown for reproducibility, not the test unit),
# and the stars are a two-sided Fisher exact test on pooled reads (bars) or a two-sided
# Mann-Whitney U test on pooled read tail lengths (tail panel).
# Output: png (600 dpi), svg, pdf (PDF from the SVG); numbers in gene_tail_<gene>_stats.csv.
# Usage: Rscript gene_tail_profile.R [gene, default Kifc2]
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- normalizePath(file.path(HERE, "..", "..", "..", ".."))   # ARCHIVE: <root>/code/drs/fig4_2x3_2026-10-12/tail -> <root>
OUT  <- Sys.getenv("FIG4_OUT", file.path(dirname(HERE), "_rebuild"))   # archive: default <panel>/_rebuild (was ROOT)
TAIL_IN <- Sys.getenv("TAIL_IN", file.path(dirname(HERE), "_rebuild"))   # archive: gene_tail_* tables from steps 1-2 (were read from HERE)
RAW  <- file.path(ROOT, "raw", "DRS_scatter_2026-09-19", "data")
STATS <- file.path(OUT, "stats"); dir.create(STATS, showWarnings = FALSE, recursive = TRUE)
PANEL <- c(Ddn = "K", Kifc2 = "L", Ncdn = "M", Ranbp1 = "N")   # Figure 4 panel letters
SINGLES <- Sys.getenv("SINGLES", "0") == "1"   # the three single panels are not part of the figure
GENE <- c(commandArgs(trailingOnly = TRUE), "Kifc2")[1]
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
FIG_W <- 24; FIG_H <- 35
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 6
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
FILL <- c(WT = "#E0E0E0", dCKO = "#7B2CBF")
VIOLIN_LINE <- c(WT = "#BDBDBD", dCKO = "#B38BDC")
MEDIAN <- "#00FF00"; DOT <- "#4D4D4D"
# panel box shared with every other Figure 4 panel
PANEL_L <- 10.2; PANEL_T <- 5.54; PANEL_W <- FIG_W - PANEL_L - 1
PANEL_H <- 17.55                                  # same panel box as the other Figure 4 panels
TOP_M <- as.numeric(Sys.getenv("TOP_M", "9.56")); LEFT_M <- as.numeric(Sys.getenv("LEFT_M", "1"))
BOTTOM_M <- as.numeric(Sys.getenv("BOTTOM_M", "8.04"))
# left margins: the y axis lands at 10.12 mm, as in every Figure 4 panel (tick labels differ per panel)
LEFT_BAR <- as.numeric(Sys.getenv("LEFT_BAR", "2.96")); LEFT_TAIL <- as.numeric(Sys.getenv("LEFT_TAIL", "1.86"))

counts <- fread(file.path(TAIL_IN, sprintf("gene_tail_%s_counts.csv", GENE)))
tails  <- fread(file.path(TAIL_IN, sprintf("gene_tail_%s_tails.csv", GENE)))
counts[, condition := factor(condition, names(FILL))]
tails[, condition := factor(condition, names(FILL))]
pooled <- counts[replicate == 0]; reps <- counts[replicate > 0]

stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"   # ns written out (user, 2026-10-12)
NS_PT <- as.numeric(Sys.getenv("NS_PT", "5"))   # "ns" in Arial; stars stay Segoe at STAR_PT
stat_font <- function(lab) if (lab == "ns") FONT else STAR_FONT
stat_size <- function(lab) pt(if (lab == "ns") NS_PT else STAR_PT)
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)
wilson <- function(k, n) {                      # 95 % CI of a read proportion (in %)
  z <- qnorm(0.975); p <- k / n; d <- 1 + z^2 / n
  c(lo = (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    hi = (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d) * 100
}

base_theme <- function(left = LEFT_M) theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, colour = "black", size = FONT_PT),
        axis.title.y = ggtext::element_markdown(angle = 90, halign = 0.5, family = FONT, size = FONT_PT,
                                                colour = "black", margin = margin(r = 0.5, unit = "mm")),
        panel.widths = unit(PANEL_W, "mm"), panel.heights = unit(PANEL_H, "mm"),
        plot.margin = margin(TOP_M, 1, BOTTOM_M, left, "mm"))

save_panel <- function(p, name, w = FIG_W) {
  if (!SINGLES) return(invisible(NULL))
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = w, height = FIG_H, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = w, height = FIG_H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
}

# ---- bar panels: pooled read percentage + Wilson 95 % CI, replicate dots on top ----
bar_panel <- function(num, title, file) {
  d <- pooled[, .(condition, k = get(num), n = eligible)]
  d[, pct := 100 * k / n]
  ci <- t(mapply(wilson, d$k, d$n)); d[, `:=`(lo = ci[, 1], hi = ci[, 2])]
  r <- reps[, .(condition, pct = 100 * get(num) / eligible)]
  ft <- fisher.test(matrix(c(d$k[1], d$n[1] - d$k[1], d$k[2], d$n[2] - d$k[2]), nrow = 2))
  top <- max(d$hi, r$pct); bar_y <- top * 1.12
  p <- ggplot(d, aes(condition, pct)) +
    geom_col(aes(fill = condition), width = 0.6, colour = "black", linewidth = lw(LINE_PT)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = lw(LINE_PT)) +
    geom_point(data = r, aes(condition, pct), size = 1.2, stroke = 0, alpha = 0.5, colour = DOT) +
    # bracket + stars, or bracket + "ns" (user, 2026-10-12: write ns)
    { if (nzchar(star_lab(ft$p.value)))
        list(annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)),
             annotate("text", x = 1.5, y = bar_y, label = star_lab(ft$p.value), vjust = -0.35,
                      family = stat_font(star_lab(ft$p.value)), size = stat_size(star_lab(ft$p.value)))) } +
    scale_fill_manual(values = FILL, guide = "none") +
    scale_y_continuous(limits = c(0, top * 1.3), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = title) +
    base_theme(LEFT_BAR)
  save_panel(p, file)
  list(plot = p, p = ft$p.value, pct = d$pct, lo = d$lo, hi = d$hi, n = d$n, k = d$k)
}

non_a <- bar_panel("non_a", "MixT<sup>+</sup> reads (%)", sprintf("DRS_%s_nonA_%gx%gmm", GENE, FIG_W, FIG_H))
gfreq <- bar_panel("high", "G<sup>+</sup> reads (%)", sprintf("DRS_%s_Gfreq_%gx%gmm", GENE, FIG_W, FIG_H))

# ---- tail-length panel: violin + box over pooled reads ----
# Tail length is NOT tested at read level: reads of one library share animal, RNA quality and
# poly(A)-calling shifts, so a pooled-read Mann-Whitney is anti-conservative (88-97 % of genes
# come out "significant" on a same-genotype null).  The gene's tail log2FC is instead referred to
# the distribution of all quantified genes with comparable read depth (0.5-2x), which removes the
# shared library shift; p is the two-sided empirical percentile.
bgp <- fread(file.path(TAIL_IN, "gene_tail_bg_p.csv"))
stopifnot(GENE %in% bgp$gene)
mw <- list(p.value = bgp[gene == GENE, p][1],
           l2fc    = bgp[gene == GENE, log2FC][1],
           bg_n    = bgp[gene == GENE, bg_n][1],
           pctile  = bgp[gene == GENE, percentile][1])
lo <- min(tails$tail_length); hi <- max(tails$tail_length); span <- hi - lo
bar_y <- hi + 0.07 * span
p_tail <- ggplot(tails, aes(condition, tail_length)) +
  geom_violin(aes(fill = condition, colour = condition), alpha = 0.35, width = 0.9, trim = TRUE, linewidth = lw(0.25)) +
  geom_boxplot(aes(fill = condition), width = 0.28, outlier.shape = NA, colour = "black",
               linewidth = lw(LINE_PT), median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
  { if (nzchar(star_lab(mw$p.value)))
      list(annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)),
           annotate("text", x = 1.5, y = bar_y, label = star_lab(mw$p.value), vjust = -0.35,
                    family = stat_font(star_lab(mw$p.value)), size = stat_size(star_lab(mw$p.value)))) } +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_colour_manual(values = VIOLIN_LINE, guide = "none") +
  # expand = FALSE also drops the x expansion, so the x range is set here: the violins
  # (half width 0.45) stay clear of the y axis
  coord_cartesian(xlim = c(0.45, 2.55), ylim = c(lo - 0.03 * span, hi + 0.22 * span), expand = FALSE, clip = "off") +
  labs(x = NULL, y = "Tail length (nt)") +
  base_theme(LEFT_TAIL)
save_panel(p_tail, sprintf("DRS_%s_tail_%gx%gmm", GENE, FIG_W, FIG_H))

# ---- one file with the three panels and the gene name on top (user) ----
# The panels are drawn in three fixed 24 mm cells (not re-laid out), so each keeps exactly the
# geometry of its single-panel file: y axis 10.12 mm, panel top 5.46 mm, x axis 23.03 mm.
TITLE_Y <- as.numeric(Sys.getenv("TITLE_Y", "2.2"))   # gene name baseline from the top (mm)
# combined width (user 74.8 mm): the three 24 mm panels keep their geometry, the rest becomes two gaps
COMB_W <- as.numeric(Sys.getenv("COMB_W", "74.8")); GAP <- (COMB_W - 3 * FIG_W) / 2
draw_row <- function() {
  grid::grid.newpage()
  for (k in seq_along(panels)) {
    vp <- grid::viewport(x = grid::unit((k - 0.5) * FIG_W + (k - 1) * GAP, "mm"), y = grid::unit(0.5, "npc"),
                         width = grid::unit(FIG_W, "mm"), height = grid::unit(1, "npc"))
    print(panels[[k]], vp = vp, newpage = FALSE)
  }
  grid::grid.text(GENE, x = grid::unit(0.5, "npc"), y = grid::unit(FIG_H - TITLE_Y, "mm"),
                  gp = grid::gpar(fontfamily = FONT, fontsize = FONT_PT, fontface = "italic"))
}
panels <- list(non_a$plot, gfreq$plot, p_tail)
name <- sprintf("Fig4%s_DRS_%s_tail_profile_%gx%gmm", PANEL[[GENE]], GENE, COMB_W, FIG_H)
ragg::agg_png(file.path(OUT, "png", paste0(name, ".png")), width = COMB_W, height = FIG_H,
              units = "mm", res = 600, background = "white"); draw_row(); dev.off()
svglite::svglite(file.path(OUT, "svg", paste0(name, ".svg")), width = COMB_W / 25.4, height = FIG_H / 25.4,
                 system_fonts = list(sans = FONT), bg = "white"); draw_row(); dev.off()
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))

stats <- data.table(
  gene = GENE,
  readout = c("non-(A) reads", "G-frequency", "tail length"),
  WT = c(sprintf("%.2f%% (%d/%d)", non_a$pct[1], non_a$k[1], non_a$n[1]),
         sprintf("%.2f%% (%d/%d)", gfreq$pct[1], gfreq$k[1], gfreq$n[1]),
         sprintf("median %.1f nt (n = %d)", median(tails[condition == "WT", tail_length]), tails[condition == "WT", .N])),
  dCKO = c(sprintf("%.2f%% (%d/%d)", non_a$pct[2], non_a$k[2], non_a$n[2]),
           sprintf("%.2f%% (%d/%d)", gfreq$pct[2], gfreq$k[2], gfreq$n[2]),
           sprintf("median %.1f nt (n = %d)", median(tails[condition == "dCKO", tail_length]), tails[condition == "dCKO", .N])),
  test = c("Fisher exact (pooled reads)", "Fisher exact (pooled reads)",
           sprintf("empirical vs %d depth-matched genes (log2FC %+.3f, pctile %.2f%%)", mw$bg_n, mw$l2fc, mw$pctile)),
  p = c(non_a$p, gfreq$p, mw$p.value))
print(stats)
fwrite(stats, file.path(STATS, sprintf("gene_tail_%s_stats.csv", GENE)))
