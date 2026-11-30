# Figure 3: primary neuron RT-qPCR heatmap, 95 x 30 mm (square cells sized to fill the width).
# Data: Primary_neuron_RT-qPCR_in_vitro/Mouse primary neuron in vitro RT-qPCR.xlsx, sheet
# "Compiled" (relative expression, control = 1, and p-value per condition); read only.
# Colour = log2(relative expression), viridis (10 steps, as the original script); stars from
# the p-values (* < 0.05, ** < 0.01, *** < 0.001, **** < 1e-4, ns otherwise), 6 pt.
# Gene blocks (gaps between them): Tent4a/b | target genes (alphabetical) | control genes, with
# category lines above the target block ("dCKO-down") and the control block.
# Genes in NEW_GENES that are not in the sheet yet are empty white cells; once their values are
# added to the sheet they are filled automatically.
# Rows: Cre (Tent4a/b dFLOX + AAV-Cre vs no Cre), RG7834 3 d, RG7834 5 d (vs DMSO).
# Output: png (600 dpi), svg, pdf (PDF from the SVG).   env: PAL=viridis|rdbu|house|pb|puor|tealmag, LIM="a,b"
suppressPackageStartupMessages({ library(ggplot2); library(readxl) })

XLSX <- "DATA_ROOT/source/Figure 3/Primary_neuron_RT-qPCR_in_vitro/Mouse primary neuron in vitro RT-qPCR.xlsx"
OUT  <- "DATA_ROOT/inputs/Desktop/Figure_3_claude"
# archive 2026-10-23: OUT still holds the sourced helpers; writes go to this panel's own folder
OUTDIR <- "DATA_ROOT/panels/Figure 3/figure 3h/_rebuild"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23
FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; GENE_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
FIG_W <- 95; FIG_H <- 30                                # mm; the cell size is set to fill FIG_W
if (nzchar(Sys.getenv("FIG_W"))) FIG_W <- as.numeric(Sys.getenv("FIG_W"))   # narrower figure keeps the cell size (user, 2026-10-13)
CELL_MM <- 3.6                                          # start value (square cells), refined below
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)

NEW_GENES <- character(0)                              # Acap3 was here (white cells); removed from all heatmaps (user, 2026-10-13)
FIRST <- c("Tent4a", "Tent4b")
LAST  <- c("Polr2a", "Ranbp1", "Tbp", "Tsc1")
CATEGORY <- c(targets = "dCKO-down", last = "Neg. Ctrl")   # negative control genes
GAP <- 0.35                                             # gap between blocks (cell widths)
CAT_PT <- 1                                             # category bar thickness (pt), as the reference schematic
# PAL=div draws the red-blue diverging scale instead of viridis (user, 2026-09-30), as
# brain_anchor_heatmap.R and cofactor_kd_heatmap.R do.  A diverging scale only means anything if
# its neutral colour sits exactly on Log2FC 0, so the stops are placed against 0 by hand rather
# than spread evenly; SYM (the default under PAL=div) widens the limits to +-max(|Log2FC|) so a
# single extreme cell cannot own one whole side of the bar.
# Diverging colour candidates (user, 2026-09-30).  Each is a (down, up) pair of end colours;
# the ramp to white in between is built the same way for all of them, so the five can be compared
# on colour alone.  A diverging scale is only honest with its neutral colour on Log2FC 0, so SYM
# is on by default and the stops are placed against 0 in `pal_values` rather than spread evenly.
#   rdbu     ColorBrewer RdBu, the usual choice in the literature
#   house    the Tent4b cKO blue and the Tent4a cKO red      [[genotype-colours]]
#   pb       the dCKO purple and the Tent4b cKO blue         [[genotype-colours]]
#   puor     ColorBrewer PuOr - purple / orange, colour-blind safe
#   tealmag  teal / magenta, the most distinct from everything else in the figure
DIV_PAIRS <- list(rdbu    = c("#2166AC", "#B2182B"),
                  house   = c("#196FB3", "#B11225"),
                  pb      = c("#7B2CBF", "#196FB3"),
                  puor    = c("#542788", "#E66101"),
                  viridiv = c("#440154", "#FDE725"),   # the two ends of viridis, neutral middle
                  virblue = c("#31688E", "#FDE725"),   # viridis blue -> yellow, softer
                  tealmag = c("#01665E", "#C51B7D"))
PAL <- Sys.getenv("PAL", "viridis")
if (PAL == "div") PAL <- "rdbu"                 # the name this panel was first drawn under
DIVERGING <- PAL %in% names(DIV_PAIRS)
# The colour scale is ALWAYS symmetric about zero (user, 2026-09-30, standing rule): equal moves
# up and down must get equal colour, whatever palette is in use.  This is enforced here rather than
# left to a switch, so a hand-set LIM="a,b" cannot quietly break it either.
sym_lim <- function(lim) {
  lim <- range(lim)
  if (abs(lim[1] + lim[2]) > 1e-9)
    cat(sprintf("limits %.2f .. %.2f are not symmetric; widened to +-%.2f
",
                lim[1], lim[2], max(abs(lim))))
  c(-1, 1) * max(abs(lim))
}
PALETTE <- if (DIVERGING) {
  ends <- DIV_PAIRS[[PAL]]
  c(grDevices::colorRampPalette(c(ends[1], "#FFFFFF"))(4),
    grDevices::colorRampPalette(c("#FFFFFF", ends[2]))(4)[-1])
} else {
  c("#440154", "#482878", "#3E4989", "#31688E", "#26828E",
    "#1F9E89", "#35B779", "#6CCE59", "#B4DE2C", "#FDE725")
}
# Gap between the colour bar and the two things attached to it: the "Log2FC" title above it and
# the numeric labels beside it.  1 mm each had them almost touching the bar (user, 2026-09-30).
LEG_TITLE_GAP <- as.numeric(Sys.getenv("LEG_TITLE_GAP", "2.0"))   # title -> bar
LEG_LAB_GAP   <- as.numeric(Sys.getenv("LEG_LAB_GAP",   "1.8"))   # bar -> numbers
pal_values <- function(lim) {
  if (!DIVERGING) return(NULL)
  n <- (length(PALETTE) - 1) / 2
  scales::rescale(c(lim[1] * (n:1) / n, 0, lim[2] * (1:n) / n), from = lim)
}
star_colour <- function(v, lim) {
  f <- (pmin(pmax(v, lim[1]), lim[2]) - lim[1]) / diff(lim)
  if (DIVERGING) ifelse(!is.na(v) & (f < 0.14 | f > 0.86), "white", "black")
  else ifelse(!is.na(v) & f < 0.35, "white", "black")
}
CONDS <- data.frame(
  expr = c("Cre_Expression", "Inhibitor_3d_Expression", "Inhibitor_5d_Expression"),
  pval = c("Cre_pvalue", "Inhibitor_3d_pvalue", "Inhibitor_5d_pvalue"),
  lab  = c("italic(Cre)", "'RG7834 3 d'", "'RG7834 5 d'"),  # rows, top to bottom
  stringsAsFactors = FALSE)

# archive 2026-10-23: the helpers are sourced from this code/ folder (the _external_inputs copy of
# rtqpcr_compiled.R still pointed its CSV folder at Desktop/, outside the archive)
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "rtqpcr_compiled.R")); d <- read_compiled(XLSX)
d$Gene <- as.character(d$Gene)
for (g in setdiff(NEW_GENES, d$Gene)) d[nrow(d) + 1, "Gene"] <- g
targets <- sort(setdiff(d$Gene, c(FIRST, LAST)))
genes <- c(FIRST, targets, LAST)
x <- c(seq_along(FIRST), length(FIRST) + GAP + seq_along(targets),
       length(FIRST) + length(targets) + 2 * GAP + seq_along(LAST))
gene_x <- setNames(x, genes)
n_rows <- nrow(CONDS)

stars <- function(p) ifelse(is.na(p), "", ifelse(p < 1e-4, "****", ifelse(p < 1e-3, "***",
                     ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))))
long <- do.call(rbind, lapply(seq_len(n_rows), function(i) {
  e <- as.numeric(d[[CONDS$expr[i]]]); p <- as.numeric(d[[CONDS$pval[i]]])
  data.frame(Gene = d$Gene, x = gene_x[d$Gene], y = n_rows + 1 - i,
             log2FC = log2(e), sig = ifelse(is.na(e), "", stars(p)))
}))
# LIM="a,b" pins the scale by hand - the way to give this panel, the brain heatmap and the
# cofactor heatmap ONE colour scale, without which the same blue means a different Log2FC in each.
lim <- sym_lim(
  if (grepl(",", Sys.getenv("LIM"))) as.numeric(strsplit(Sys.getenv("LIM"), ",")[[1]])
  else range(long$log2FC, na.rm = TRUE))
# stars white where the tile is dark: the bottom of viridis, or either end of the diverging scale
long$star_col <- star_colour(long$log2FC, lim)
cat(sprintf("Log2FC %.2f .. %.2f (%s palette)
", lim[1], lim[2], PAL))
cat("genes:", length(genes), " not measured yet:", paste(unique(long$Gene[is.na(long$log2FC)]), collapse = ", "), "\n")

build <- function(CELL_MM, top_mm = 5, bottom_mm = 1) {
  # category lines above the blocks (data units; 1 unit = one cell)
  cat_y <- n_rows + 0.5 + 1.0 / CELL_MM                   # bar 1 mm above the top row
  inset <- 0.3 / CELL_MM                                  # bar ends 0.3 mm inside the block edges
  cats <- data.frame(x0 = c(min(gene_x[targets]), min(gene_x[LAST])) - 0.5 + inset,
                     x1 = c(max(gene_x[targets]), max(gene_x[LAST])) + 0.5 - inset,
                     lab = CATEGORY[c("targets", "last")])
  x_range <- c(min(gene_x) - 0.5, max(gene_x) + 0.5)

  ggplot(long, aes(x, y)) +
    geom_tile(aes(fill = log2FC), colour = "grey60", linewidth = lw(LINE_PT), width = 1, height = 1) +
    # Arial asterisks sit high in the line: nudged down so they look centred in the cell
    geom_text(aes(label = sig, colour = star_col, y = y - ifelse(grepl("*", sig, fixed = TRUE), 0.08, 0)),
              family = FONT, size = pt(STAR_PT), vjust = 0.5) +
    geom_segment(data = cats, aes(x = x0, xend = x1, y = cat_y, yend = cat_y), inherit.aes = FALSE,
                 linewidth = lw(CAT_PT), lineend = "butt") +
    geom_text(data = cats, aes(x = (x0 + x1) / 2, y = cat_y + 0.7 / CELL_MM, label = lab), inherit.aes = FALSE,
              vjust = 0, family = FONT, size = pt(FONT_PT)) +
    scale_colour_identity() +
    scale_fill_gradientn(colours = PALETTE, values = pal_values(lim), na.value = "white",
                         name = expression("Log"[2]*"FC"), limits = lim, oob = scales::squish,
                         breaks = scales::breaks_pretty(n = 3)) +
    guides(fill = guide_colourbar(theme = theme(
             legend.key.width = unit(1.6, "mm"), legend.key.height = unit(n_rows * CELL_MM, "mm"),
             legend.ticks.length = unit(0.4, "mm"),
             legend.frame = element_rect(colour = "black", linewidth = lw(LINE_PT))))) +
    scale_x_continuous(breaks = gene_x, labels = names(gene_x), expand = c(0, 0)) +
    scale_y_continuous(breaks = rev(seq_len(n_rows)), labels = parse(text = CONDS$lab), expand = c(0, 0)) +
    coord_cartesian(xlim = x_range, ylim = c(0.5, n_rows + 0.5), clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_void(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text.x = element_text(size = GENE_PT, colour = "black", face = "italic", angle = 90,
                                     hjust = 1, vjust = 0.5, margin = margin(t = 0.8, unit = "mm")),
          axis.text.y = element_text(size = FONT_PT, colour = "black", hjust = 1, margin = margin(r = 0.8, unit = "mm")),
          axis.ticks = element_line(colour = "black", linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(0.8, "mm"),
          panel.widths = unit(diff(x_range) * CELL_MM, "mm"), panel.heights = unit(n_rows * CELL_MM, "mm"),
          legend.position = "right",
          legend.title = element_text(size = LEGEND_PT, colour = "black",
                                      margin = margin(b = LEG_TITLE_GAP, unit = "mm")),
          legend.text  = element_text(size = LEGEND_PT, colour = "black",
                                      margin = margin(l = LEG_LAB_GAP, unit = "mm")),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "mm"),
          plot.margin = margin(top_mm, 1, bottom_mm, 1, "mm"))   # top margin holds the category lines
}

# cell size so that the figure is exactly FIG_W wide; spare height split above / below
measure <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 200, height = 100, units = "mm", res = 72)
  on.exit(dev.off()); g <- ggplotGrob(p)
  c(w = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    h = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
n_cols <- diff(range(gene_x)) + 1           # columns incl. block gaps (cell widths)
for (i in 1:4) { m <- measure(build(CELL_MM)); CELL_MM <- CELL_MM + (FIG_W - m[["w"]]) / n_cols }
m <- measure(build(CELL_MM))
spare <- FIG_H - m[["h"]]
cat(sprintf("content height without spare margin: %.1f mm\n", m[["h"]]))
if (spare < 0) warning("content is taller than FIG_H")
p <- build(CELL_MM, top_mm = 5 + spare / 2, bottom_mm = 1 + spare / 2)
m2 <- measure(p)
cat(sprintf("figure %.1f x %.1f mm (target %g x %g), cell %.4f mm, n_cols %.2f\n", m2[["w"]], m2[["h"]], FIG_W, FIG_H, CELL_MM, n_cols))
fig_w <- FIG_W

name <- sprintf("RT-qPCR_primary_neuron_heatmap_%gx%gmm%s", FIG_W, FIG_H,
                paste0(if (DIVERGING) paste0("_", PAL) else "", ""))
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUTDIR, ext), recursive = TRUE, showWarnings = FALSE)
# CANVAS_W (user, 2026-10-13): drawn at FIG_W (the old cell size) on a CANVAS_W-wide panel, spare width empty on the right
CANVAS_W <- suppressWarnings(as.numeric(Sys.getenv("CANVAS_W", NA)))
if (!is.na(CANVAS_W)) {
  source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "save_padded.R"))   # archive 2026-10-23: this code/ folder
  name <- sprintf("RT-qPCR_primary_neuron_heatmap_%gx%gmm%s", CANVAS_W, FIG_H, if (DIVERGING) paste0("_", PAL) else "")
  save_padded(p, file.path(OUTDIR, "png", paste0(name, ".png")), file.path(OUTDIR, "svg", paste0(name, ".svg")),
              file.path(OUTDIR, "pdf", paste0(name, ".pdf")), fig_w, CANVAS_W, FIG_H, FONT)
} else {
ggsave(file.path(OUTDIR, "png", paste0(name, ".png")), p, width = fig_w, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTDIR, "svg", paste0(name, ".svg")), p, width = fig_w, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTDIR, "svg", paste0(name, ".svg")), file.path(OUTDIR, "pdf", paste0(name, ".pdf")))
}
