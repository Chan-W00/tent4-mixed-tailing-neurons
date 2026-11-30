# UPDATED 2026-10-02 (user): MixT-down is now defined on the RELATIVE window - non-(A) in the 3'-most
# 20 % of the tail (start20perc), WT >= 3 % - from drs_universe_relwin.csv (export_universe_relwin.py).
# U is unchanged (4,936); X = 73, Y = 45, Z = 4,863. The published start500 / 2 % version of this script
# and its panels are in superseded/start500_2pct/. Original header follows (numbers there are start500).
# Figure 4 (DRS): readouts of Others (Z, 4,835), MixT-down (X, 101) and its dCKO-down part
# (Y = X and dCKO-down, 57): G-frequency, tail length, half-life, RNA level (plots 2-5 of
# DRS_scatter_2026-09-19/AI_REPRODUCTION_GUIDE.md), one 30 x 30 mm file per readout.
# Values and groups from drs_universe.csv (export_universe.py -> archived build_shared_universe()):
#   g_log2fc, tail_log2fc (DRS, mouse cortex, dCKO/WT); HL_L2FC (ActD, primary neurons, Cre+/Cre-);
#   rna_log2fc (cortex RNA-seq, dCKO/WT). Y is a subset of X, so X and Y share genes.
# Stats as the guide: two-sided Wilcoxon rank-sum Z vs X and Z vs Y, Holm correction over the two
# comparisons of each readout; X vs Y not tested; non-significant sets not drawn.
# Style as half_life_wt.R (user): light violin (all genes, alpha 0.35, 0.25 pt outline) + narrow box
# (0.5 pt black outline, no outlier symbols) + 1 pt green median, no individual genes; Others #E0E0E0,
# MixT-down #7B2CBF (light #B38BDC violin outline); stars U+2731 6 pt; Arial 7 pt (6 pt small text).
# Plot (user): only Others vs MixT-down (the dCKO-down part of MixT-down, Y, stays in the statistics file and in
# the overlap panel). No panel title: the y title is "<readout> Log2FC" (the ratio goes into the figure
# legend: half-life is Cre+/Cre-, the others dCKO/WT). Panel top and x axis at the heights of nonA_scatter.R.
# Output: png (600 dpi), svg, pdf (PDF from the SVG); stats in xyz_boxplot_stats.csv.
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- dirname(dirname(HERE))   # <root>/code/drs -> <root>
OUT  <- Sys.getenv("FIG4_OUT", file.path(dirname(HERE), "_rebuild"))   # archive: default output <panel>/_rebuild (was ROOT)
RAW  <- file.path(ROOT, "raw", "DRS_scatter_2026-09-19", "data")
STATS <- file.path(OUT, "stats"); dir.create(STATS, showWarnings = FALSE, recursive = TRUE)
PANEL <- c(G_frequency = "G", Tail_length = "H", Half_life = "I", RNA_level = "J")   # Figure 4 panel letters
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
# Usage: Rscript xyz_boxplots.R [size_mm, default 30 (user)]
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 24)[!is.na(c(args[1], 30))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], FIG_W))][1]
ANGLE <- as.numeric(Sys.getenv("ANGLE", "45"))   # x labels at 45 degrees (user)   # x label angle; 45 needs more room below the panel
BOTTOM <- as.numeric(Sys.getenv("BOTTOM", "11.88"))
SHOW_N <- Sys.getenv("SHOW_N", "0") == "1"   # gene counts under the names
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 6
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
FILL <- c(Z = "#E0E0E0", X = "#7B2CBF", Y = "#7B2CBF")   # MixT-down as in the scatter / overlap panels
VIOLIN_LINE <- c(Z = "#BDBDBD", X = "#B38BDC", Y = "#B38BDC")   # light violin outlines, 0.25 pt
MEDIAN <- "#00FF00"
N_ROW_MM <- 3.2                                           # space for the gene-count row
PANEL_L <- 10.2  # wide enough for the "-0.5" tick labels of Tail length
# 35 mm high: panel top as in nonA_scatter.R (same row). Other heights: a thin top margin (no title now)
PANEL_T <- as.numeric(Sys.getenv("TOP", if (FIG_H == 35) "5.54" else "2"))                            # y axis space; panel top as in nonA_scatter.R
PANEL_W <- FIG_W - PANEL_L - 1; PANEL_H <- FIG_H - PANEL_T - BOTTOM   # x axis at 26.88 mm (35 mm figure)   # panel size and place (mm), the same in every file

# archive 2026-11-03: MixT-down on the DRS universe alone (U 5,827 / MixT-down 91 / MixT-down ∩ dCKO-down 57); env UNIV takes
# another table of the same columns. The 81-gene table and the code that read it are in ../_superseded_MTdown81_2026-11-03/.
u <- fread(Sys.getenv("UNIV", file.path(dirname(HERE), "data", "drs_universe_drsonly_2026-11-03.csv")))
if (!nzchar(Sys.getenv("UNIV"))) stopifnot(nrow(u) == 5827, sum(u$is_x) == 91, sum(u$is_y) == 57, all(!u$is_y | u$is_x))

# G_SHARE=1 (user via Cell Draft, 2026-10-22; audit finding: g_log2fc = G+ reads per ELIGIBLE read re-tests the MixT-down
# selection, since G+ reads are a subset of MixT+ reads, r 0.80 with het_log2fc): the G share AMONG MixT+ reads instead,
# per gene and genotype (hi + 0.5) / (mixed + 1) - the same continuity correction as the MixT+ % - and its log2 dCKO/WT.
# hi = has_spike_start20perc_high_count (MixT+ reads whose 3'-20 % non-(A) call is G), mixed = MixT+ reads, both summed over
# the two libraries of a genotype. Every gene of the universe has mixed >= 1 in both genotypes except 68 Others (cc
# value then 0.5/1 = 0.5; kept, as the MixT+ log2FC keeps them). Writes Fig4G_DRS_XYZ_G_share_..., stats
# xyz_boxplot_stats_gshare.csv; does not touch the F-J row file or the other panels.
G_SHARE <- Sys.getenv("G_SHARE") == "1"
u[, g_share_log2fc := log2(((hi_dCKO + 0.5) / (mixed_dCKO + 1)) / ((hi_WT + 0.5) / (mixed_WT + 1)))]
READOUTS <- data.table(
  metric = c("g_log2fc", "tail_log2fc", "HL_L2FC", "rna_log2fc"),
  what   = c("G-frequency", "Tail length", "Half-life", "RNA level"),
  ratio  = c("dCKO/WT", "dCKO/WT", "<i>Cre</i>+/<i>Cre</i>−", "dCKO/WT"),
  file   = c("G_frequency", "Tail_length", "Half_life", "RNA_level"))
if (G_SHARE) READOUTS <- data.table(metric = "g_share_log2fc", what = "G share of MixT+", ratio = "dCKO/WT", file = "G_share")
PANEL <- c(PANEL, G_share = "G")

CAP <- c(tail_log2fc = as.numeric(Sys.getenv("TAIL_CAP", "0.8")))   # y-axis cap per readout (see one())
# Row rule (user, 2026-10-16): every y title of the F-J row at the same distance from its axis line. ggplot puts the
# title next to the tick labels, so a panel with narrow labels ("0", "5") had its title closer than Tail length ("-0.5").
# The title margin is padded by (widest label in the row - this panel's widest label).
text_mm <- function(s) { ragg::agg_png(tempfile(fileext = ".png"), width = 50, height = 20, units = "mm", res = 300); on.exit(dev.off())
  max(vapply(s, function(x) grid::convertWidth(grid::grobWidth(grid::textGrob(x, gp = grid::gpar(fontfamily = FONT, fontsize = FONT_PT))),
                                               "mm", valueOnly = TRUE), 0)) }
ROW_LABEL_MM <- text_mm(Sys.getenv("ROW_WIDEST_LABEL", "-0.5"))
# YTITLE_TIGHT=1 (user, 2026-10-29): the y title sits against its own tick labels instead of being
# padded out to the row's widest label ("-0.5", Tail length). Done HERE and not by shrinking
# ROW_WIDEST_LABEL: that env is read at load time and its text_mm() call perturbs the font metrics,
# which moved the Tail length panel 0.131 mm down - measured against the v18 archive. With this
# switch the four panel rectangles stay exactly where the archive has them.
YTITLE_TIGHT <- Sys.getenv("YTITLE_TIGHT") == "1"
ytitle_pad <- function(p) { if (YTITLE_TIGHT) return(0)
  y <- ggplot_build(p)$layout$panel_params[[1]]$y   # only the labels drawn (breaks inside the axis)
  lab <- y$get_labels()[!is.na(y$get_breaks())]; max(0, ROW_LABEL_MM - text_mm(lab[!is.na(lab)])) }
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""

one <- function(r) {
  v <- u[[r$metric]]; ok <- is.finite(v)   # g_share_wt: only genes with a denominator
  d <- rbind(data.table(group = "Z", value = v[!u$is_x & ok], gene = u$gene_name[!u$is_x & ok]),
             data.table(group = "X", value = v[u$is_x & ok], gene = u$gene_name[u$is_x & ok]))
  d[, group := factor(group, names(FILL))]
  raw <- c(wilcox.test(v[!u$is_x], v[u$is_x], exact = FALSE)$p.value,
           wilcox.test(v[!u$is_x], v[u$is_y], exact = FALSE)$p.value)
  st <- data.table(metric = r$metric, comparison = c("Z-X", "Z-Y"), n_Z = sum(!u$is_x & ok), n = c(sum(u$is_x & ok), sum(u$is_y & ok)),
                   median_Z = median(v[!u$is_x], na.rm = TRUE), median = c(median(v[u$is_x], na.rm = TRUE), median(v[u$is_y], na.rm = TRUE)),
                   p_raw = raw, p_holm = p.adjust(raw, "holm"))
  st[, stars := vapply(p_holm, stars, "")]

  # Y-axis cap (user, 2026-10-15): with the vM35 standard (no dCKO floor) two genes stretch the tail-length axis to
  # 4.24 (Malat1, Others; Lars2, MixT-down) and flatten the -0.01 vs -0.08 difference. Above CAP: drawn as one
  # outlined triangle per gene at the top of the data area; the violin is built from the genes inside the axis,
  # the box (quartiles, 1.5 IQR whiskers) and the Wilcoxon test from ALL genes.
  cap <- CAP[r$metric]; d[, out := !is.na(cap) & value > cap]
  if (any(d$out)) cat(sprintf("%s: %d gene(s) above the axis cap %.2f: %s
", r$metric, sum(d$out), cap,
                              paste(d$gene[d$out], collapse = ", ")))
  box <- d[, { q <- quantile(value, c(.25, .5, .75), names = FALSE); iqr <- q[3] - q[1]
               .(lower = q[1], middle = q[2], upper = q[3], ymin = min(value[value >= q[1] - 1.5 * iqr]),
                 ymax = max(value[value <= q[3] + 1.5 * iqr])) }, by = group]
  lo <- min(d[!(out)]$value); hi <- max(d[!(out)]$value); span <- hi - lo
  TRI_Y <- hi + 0.06 * span                                 # triangles just above the violins
  # CAP_MARK=0 (default, user 2026-10-16: just show a fixed range): no triangles; the axis simply ends at the data
  # inside the cap and the legend states the truncation. CAP_MARK=1 draws the triangles.
  MARK <- Sys.getenv("CAP_MARK", "0") == "1"
  top <- if (any(d$out) && MARK) TRI_Y + 0.05 * span else hi
  sets <- data.table(x1 = 1, x2 = 2, y = top + 0.07 * span, lab = gsub("*", STAR, st$stars[1], fixed = TRUE))
  sets <- sets[lab != ""]
  y_lim <- c(lo - 0.04 * span, top + 0.22 * span)   # room for the Z-X set
  tri <- d[(out) & MARK, .(n = .N), by = group][, `:=`(x = as.numeric(group) + (seq_len(.N) - 1) * 0, y = TRI_Y)]

  # With VTRIM=0 the density keeps its tails, which reach past the data range that y_lim was built
  # from - the violin would then be cut by the panel edge, and a density shape cut by an edge is a
  # data error, not a layout one (house rule). Measure the drawn violin and open the axis to it.
  if (Sys.getenv("VTRIM", "1") != "1") {
    probe <- ggplot(d[!(out)], aes(group, value)) +
      geom_violin(width = 0.9, trim = FALSE) + coord_cartesian(ylim = y_lim)
    vd <- suppressWarnings(ggplot2::ggplot_build(probe)$data[[1]])
    vlo <- min(vd$y); vhi <- max(vd$y); vspan <- vhi - vlo
    lo <- min(lo, vlo); hi <- max(hi, vhi); span <- hi - lo
    top <- if (any(d$out) && MARK) hi + 0.11 * span else hi
    sets$y <- top + 0.07 * span
    y_lim <- c(lo - 0.04 * span, top + 0.22 * span)
    stopifnot(vlo > y_lim[1], vhi < y_lim[2])   # never let a density shape touch the panel edge
  }

  # Y_FORCE_<file> (user, 2026-11-30: "Tail length +-1"): fix the axis instead of taking it from the
  # data, e.g. Y_FORCE_Tail_length="-1.05,1.05". Y_BREAKS_<file> sets the ticks, e.g. "-1,0,1".
  # The violin check is REPEATED against the forced range and is a hard stop, not a warning: the house
  # rule is that a density shape cut by the panel edge is a data error, so a range too tight to hold the
  # drawn violin is refused here rather than printed. The star bracket is checked too, since forcing a
  # range down can push it out of the panel.
  YF <- Sys.getenv(paste0("Y_FORCE_", r$file), "")
  if (nzchar(YF)) {
    yf <- as.numeric(strsplit(YF, ",")[[1]]); stopifnot(length(yf) == 2, yf[1] < yf[2])
    vd2 <- suppressWarnings(ggplot2::ggplot_build(
      ggplot(d[!(out)], aes(group, value)) + geom_violin(width = 0.9, trim = FALSE))$data[[1]])
    if (min(vd2$y) < yf[1] || max(vd2$y) > yf[2])
      stop(sprintf("Y_FORCE_%s=%s would cut the violin, which spans %.3f to %.3f",
                   r$file, YF, min(vd2$y), max(vd2$y)))
    if (nrow(sets) && any(sets$y > yf[2]))
      stop(sprintf("Y_FORCE_%s=%s would push the star bracket (y %.3f) out of the panel",
                   r$file, YF, max(sets$y)))
    y_lim <- yf
    cat(sprintf("%s: y axis forced to %.3f .. %.3f (violin %.3f .. %.3f, bracket %.3f)
",
                r$file, yf[1], yf[2], min(vd2$y), max(vd2$y), if (nrow(sets)) max(sets$y) else NA_real_))
  }

  set.seed(20260919)
  p <- ggplot(d, aes(group, value)) +
    # VTRIM=0: the density keeps its tails instead of being cut at the data range (user, 2026-10-29)
    geom_violin(data = d[!(out)], aes(fill = group, colour = group), alpha = 0.35, width = 0.9,
                trim = Sys.getenv("VTRIM", "1") == "1", linewidth = lw(0.25)) +
    scale_colour_manual(values = VIOLIN_LINE, guide = "none") +
    geom_boxplot(data = box, aes(x = group, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax,
                                 fill = group), stat = "identity", inherit.aes = FALSE, width = 0.28, colour = "black",
                 linewidth = lw(LINE_PT), median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
    geom_point(data = tri, aes(x = x, y = y, fill = group), inherit.aes = FALSE, shape = 24, size = 1.1,
               colour = "black", stroke = lw(0.25)) +
    geom_segment(data = sets, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = lw(LINE_PT)) +
    geom_text(data = sets, aes(x = (x1 + x2) / 2, y = y, label = lab), inherit.aes = FALSE, vjust = -0.3,
              family = STAR_FONT, size = pt(STAR_PT)) +
    scale_fill_manual(values = FILL, guide = "none") +
    scale_x_discrete(labels = c(Z = "Others", X = "MixT-\ndown")) +   # two lines, as the half-life panel
    # with genes above the cap, no tick above the data: the triangles then read as off the scale, not as ~0.9
    scale_y_continuous(breaks = local({ YB <- Sys.getenv(paste0("Y_BREAKS_", r$file), "")
                         if (nzchar(YB)) as.numeric(strsplit(YB, ",")[[1]])
                         else if (any(d$out)) function(l) { b <- scales::breaks_pretty(n = 4)(l); b[b <= hi] }
                         else scales::breaks_pretty(n = 4) }),
                       labels = function(b) sub("^-?0$", "0", format(b, drop0trailing = TRUE, trim = TRUE))) +
    coord_cartesian(xlim = c(0.5, 2.5), ylim = y_lim, expand = FALSE, clip = "off") +
    # metric as the panel title (user), unit on the y axis
    # G-frequency titled like the MixT+ panels (user, 2026-10-16: "G-frequency" read as jargon)
    # plotmath, as the MixT+ title of panel E (same superscript)
    labs(title = if (r$metric == "g_log2fc") expression("G"^"+"*" reads")
                 else if (r$metric == "g_share_log2fc") expression("G"^"+"*"/MT"^"+"*" reads") else r$what,
         x = NULL, y = expression("Log"[2]*"FC")) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
          # group names at 45 degrees (user), below the gene-count row
          axis.text.x = element_text(angle = ANGLE, hjust = if (ANGLE == 0) 0.5 else 1, vjust = 1,
                                     lineheight = 0.9, margin = margin(t = 0.8, unit = "mm")),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          # a plotmath title box ends at its lowest glyph: "G+ reads" has no descender, so the same 1.5 mm margin puts it on
          # the baseline of the plain titles ("G+ transcripts" needed 0.99 because of the p)
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1.5, unit = "mm")),
          axis.title.y = element_text(size = FONT_PT, colour = "black", margin = margin(r = 0.5, unit = "mm")),
          panel.widths = unit(PANEL_W, "mm"), panel.heights = unit(PANEL_H, "mm"),
          plot.margin = margin(0, 0, 0, 0, "mm"))
  pad <- ytitle_pad(p); cat(sprintf("%s: y-title pad %.2f mm
", r$metric, pad))
  p <- p + theme(axis.title.y = element_text(size = FONT_PT, colour = "black", margin = margin(r = 0.5 + pad, unit = "mm")))
  list(p = p, st = st)
}

# fixed layout sizes (ragg = PNG device; SVG shares its text metrics)
fixed_mm <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 600); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE); hh <- grid::convertHeight(g$heights, "mm", valueOnly = TRUE)
  c(left = sum(ww[seq_len(pl$l - 1)]), right = sum(ww[-seq_len(pl$r)]),
    top = sum(hh[seq_len(pl$t - 1)]), bottom = sum(hh[-seq_len(pl$b)]))
}
N_TEXT_MM <- 4.4                                          # gene counts (SHOW_N=1) under the names
xnpc <- function(x) (x - 0.5) / 2                            # x range 0.5 .. 2.5 (coord_cartesian)
n_lab <- sprintf("(%s)", format(c(sum(!u$is_x), sum(u$is_x)), big.mark = ",", trim = TRUE))
n_grob <- if (SHOW_N) do.call(grid::grobTree, lapply(1:2, function(k)
  grid::textGrob(n_lab[k], x = xnpc(k), y = unit(0, "npc") - unit(N_TEXT_MM, "mm"), vjust = 1,
                 gp = grid::gpar(fontfamily = FONT, fontsize = SMALL_PT)))) else grid::nullGrob()

# ROW_LOCK=1 (user, 2026-10-29): the four readouts are ONE ROW, so their panel rectangles must land
# on the same top and bottom. fixed_mm() measures each panel separately and the tick labels differ
# ("5" vs "0.5"), which left G+ reads 0.018 mm above the other three - small, but it is a row.
# The space above and below the panel is the same drawing in all four (title, x labels, n), so the
# top/bottom correction is taken ONCE for the row, as the median over the readouts. Left and right
# stay per panel: the y tick labels really are different widths and PANEL_L depends on that.
ROW_LOCK <- Sys.getenv("ROW_LOCK") == "1"
stats <- list()
for (i in seq_len(nrow(READOUTS))) {
  r <- READOUTS[i]; res <- one(r); stats[[i]] <- res$st
  f <- fixed_mm(res$p)
  # ROW_LOCK=1 (user, 2026-10-29): the four readouts are ONE ROW and their panel rectangles must
  # share a top and a bottom. fixed_mm() measures on a 100 x 100 mm device; the real 24 x 35 mm
  # render rounds a little differently per readout and left G+ reads 0.018 mm above the other
  # three. The residue is invisible to a second fixed_mm() pass (it reports 0), so it is corrected
  # by a measured offset read off the rendered SVG - printed below, and asserted after the render.
  # Measured off the rendered SVG, not guessed: with 0 the G+ panel sits 0.018 mm high, and the
  # value below closes it to the SVG's own rounding floor (0.01 pt = 0.0035 mm). It is tied to this
  # font and this 24 x 35 mm size - re-measure if either changes. check_row_geometry.py asserts it.
  ROW_NUDGE <- c(G_frequency = 0.0286)      # mm, panel moves DOWN by this much
  if (ROW_LOCK && !is.na(ROW_NUDGE[r$file])) f[["top"]] <- f[["top"]] - ROW_NUDGE[[r$file]]
  p <- res$p + annotation_custom(n_grob) +
    theme(plot.margin = margin(PANEL_T - f[["top"]], FIG_W - PANEL_L - PANEL_W - f[["right"]],
                               FIG_H - PANEL_T - PANEL_H - f[["bottom"]], PANEL_L - f[["left"]], "mm"))
  if (PANEL_L < f[["left"]] || FIG_H - PANEL_T - PANEL_H < f[["bottom"]]) warning(r$file, ": layout does not fit")
  name <- sprintf("Fig4%s_DRS_XYZ_%s_%gx%gmm", PANEL[[r$file]], r$file, FIG_W, FIG_H)
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
}
stats <- rbindlist(stats); print(stats)
fwrite(stats, file.path(STATS, if (G_SHARE) "xyz_boxplot_stats_gshare.csv" else "xyz_boxplot_stats.csv"))
