# Brain tissue anchor-gene heatmap: RT-qPCR of Tent4a cKO and Tent4b cKO together with the
# Tent4a/b dCKO RNA-seq, one panel per tissue, in the layout of the most recent anchor heatmap
# (Desktop/Prism_claude/soma_neurite_heatmap.R): the same gene blocks, the same viridis scale, the
# same star rules, and anchor genes that were not measured left as white cells.
#
# Input (read only): the combined workbook, one sheet per tissue (HIP, CTX), columns
#   <genotype>_Expression / <genotype>_pvalue   RT-qPCR fold change vs WT and its p value
#   RNAseq_dCKO_log2FoldChange / _Expression / _padj
# WT is the calibrator (Expression = 1, no p) and is not drawn as a row.
#
# Significance (user, 2026-09-28): the two cKO rows carry the RT-qPCR p value, the dCKO row carries
# the RNA-seq padj. Two different quantities on one panel, so the figure legend has to say so:
# the dCKO row is FDR-corrected across the transcriptome, the qPCR rows are uncorrected per gene.
# Colour is Log2FC throughout - log2(Expression) for the qPCR rows, the DESeq2 estimate for dCKO
# (the workbook's log2FoldChange and log2(Expression) agree, which the script checks).
#
# Usage: Rscript brain_anchor_heatmap.R [width_mm] [height_mm]   env: TISSUE=HIP|CTX|both, XLSX
# Output: png (600 dpi), svg, pdf + brain_anchor_heatmap_values.csv
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(readxl) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# outputs go to OUTDIR (default: the panel's _rebuild/), never next to the script (archive, 2026-10-23)
OUTDIR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
XLSX <- Sys.getenv("XLSX",
  "DATA_ROOT/inputs/Downloads/RT-qPCR_RNA-seq_combined_HIP_CTX_Tsc1_corrected (1).xlsx")
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 95)[!is.na(c(args[1], 95))][1]
FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
TISSUE <- Sys.getenv("TISSUE", "both")
# Colour limits. The Tent4a / Tent4b cells are knock-out validation: in the cKO of its own gene the
# transcript drops to ~2 %, i.e. Log2FC about -5.4, four times deeper than anything in the
# dCKO-down block. Letting those two cells set the scale flattens every target gene to one shade.
# LIM=targets (default) takes the limits from the dCKO-down and Neg. Ctrl blocks and clamps the
# two validation cells to the end of the bar - the figure legend must say they are off scale.
# LIM=all uses every cell, LIM="a,b" sets the limits by hand.
LIM <- Sys.getenv("LIM", "targets")
# SYM widens the limits to +-max(|Log2FC|). It matters for the diverging palette: with the raw
# targets range (-2.02 .. 0.81 in CTX) the red end is set by ONE cell, Kifc2 in Tent4a cKO at
# +0.81 with p = 0.38, so the loudest tile on the panel is a non-significant one. Symmetric limits
# spend half the bar on a range nothing reaches, which is the price of a neutral zero.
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
FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; GENE_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)

# the anchor gene set and its blocks, as [[anchor-genes]] / the Figure 3 heatmap define them
FIRST <- c("Tent4a", "Tent4b")
TARGETS <- c("Acap3", "Clstn1", "Ddn", "Git1", "Kctd13", "Kifc2", "Ncdn", "Pcsk1n",
             "Ppp1r9b", "Psd", "Shank3", "Thra")
TARGETS <- setdiff(TARGETS, "Acap3")   # Acap3 removed from every RT-qPCR / RNA-seq heatmap and box panel (user, 2026-10-13)
LAST <- c("Polr2a", "Ranbp1", "Tbp", "Tsc1")
CATEGORY <- c(targets = "dCKO-down", last = "Neg. Ctrl")
GAP <- 0.35; CAT_PT <- 1
# Diverging colour candidates (user, 2026-09-30), the same five rtqpcr_heatmap.R offers so the
# panels of this figure can be matched.  Each is a (down, up) pair of end colours and the ramp to
# white between them is built identically, so the five differ only in hue.  A diverging scale is a
# lie unless its neutral colour sits exactly on Log2FC 0 and the limits here are NOT symmetric
# (LIM=targets is driven by the dCKO-down block, which is mostly negative), so the stops are placed
# against 0 by hand in `pal_values` rather than spread evenly, and SYM is on by default.
DIV_PAIRS <- list(rdbu    = c("#2166AC", "#B2182B"),
                  house   = c("#196FB3", "#B11225"),   # Tent4b cKO / Tent4a cKO [[genotype-colours]]
                  pb      = c("#7B2CBF", "#196FB3"),   # dCKO purple / Tent4b cKO blue
                  puor    = c("#542788", "#E66101"),   # ColorBrewer PuOr, colour-blind safe
                  viridiv = c("#440154", "#FDE725"),   # the two ends of viridis, neutral middle
                  virblue = c("#31688E", "#FDE725"),   # viridis blue -> yellow, softer
                  tealmag = c("#01665E", "#C51B7D"))
PAL <- Sys.getenv("PAL", "viridis")
if (PAL == "div") PAL <- "rdbu"                 # the name this panel was first drawn under
DIVERGING <- PAL %in% names(DIV_PAIRS)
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
# Where each colour sits on the data scale.  Viridis is evenly spread; the diverging palette puts
# its middle colour on 0 and spreads the three colours on each side over that side's range alone.
pal_values <- function(lim) {
  if (!DIVERGING) return(NULL)
  n <- (length(PALETTE) - 1) / 2
  scales::rescale(c(lim[1] * (n:1) / n, 0, lim[2] * (1:n) / n), from = lim)
}
# Star colour: white only where the tile is dark enough to swallow black text - the bottom of
# viridis, or EITHER end of the diverging scale.
star_colour <- function(v, lim) {
  f <- (pmin(pmax(v, lim[1]), lim[2]) - lim[1]) / diff(lim)
  if (DIVERGING) ifelse(!is.na(v) & (f < 0.14 | f > 0.86), "white", "black")
  else ifelse(!is.na(v) & f < 0.35, "white", "black")
}
ROW_ORDER <- c("Tent4a", "Tent4b", "dCKO")
# Neither single cKO is a clean single knock-out: each carries one floxed allele of the OTHER gene
# (user, 2026-09-28), e.g. Tent4a cKO = Tent4a f/f; Tent4b +/f; Nes-Cre +/Tg. LABELS=genotype spells
# the two Tent4 alleles out in the row label; Nes-Cre +/Tg is common to all three rows and belongs
# in the figure legend, not in every label. LABELS=short keeps the plain names.
LABELS <- Sys.getenv("LABELS", "genotype")
# The dCKO row is RNA-seq, the two cKO rows are RT-qPCR - different measurements with different
# statistics (padj vs p), so the row is set apart the way the column blocks are: a gap plus, here,
# a black tile border instead of the grey one. ROW_GAP=0 turns the gap off.
ROW_GAP <- as.numeric(Sys.getenv("ROW_GAP", "0.35"))
RNASEQ_ROW <- "dCKO"
# Spelling the full genotype out makes the row labels ~28 mm wide, which squeezes the CELL WIDTH
# down to ~2.6 mm; at that size a 7 pt label with superscripts is taller than its own row and the
# three labels collide. So the cells stop being square: the width is whatever the fit leaves, the
# height is held at ROW_MM_MIN.
ROW_MM_MIN <- as.numeric(Sys.getenv("ROW_MM_MIN", "3.4"))
# The RNA-seq row's border: the gap already separates it, so the border only has to be a shade
# darker, not black - pure black next to viridis fills reads as an outline drawn around the data.
# Colour encodes the method - pink for the RT-qPCR rows, pastel blue for the RNA-seq row (user) -
# so the line weight is the same for both and carries no meaning of its own.
# Border colours mark the METHOD, so they must not be readable as a fill.  The pink / pastel-blue
# pair worked under viridis but collides head-on with a blue-to-red fill: a pale red tile inside a
# pink border, or a pale blue tile inside a pastel-blue one, cannot be told apart (user,
# 2026-09-30).  Under any diverging palette the borders therefore go GREY - no hue at all, so no
# fill colour can ever clash - and the two methods are told apart by darkness instead.
TILE_COL <- Sys.getenv("TILE_COL", if (DIVERGING) "#BDBDBD" else "#E0A8B8")   # RT-qPCR
RNA_COL  <- Sys.getenv("RNA_COL",  if (DIVERGING) "#616161" else "#9FB8C9")   # RNA-seq
TILE_LW  <- as.numeric(Sys.getenv("TILE_LW", "1.5"))
RNA_LW   <- as.numeric(Sys.getenv("RNA_LW", "1.5"))
# Border key, bottom left: the space under the row labels is empty (the rotated gene names start
# at the heatmap's left edge), so the two sample boxes go there. Positions are in cells, measured
# from the panel's left edge and from its bottom.
# The boxes are square in MILLIMETRES (the cells are not necessarily square), and their left edge
# is lined up with the left edge of the row labels, i.e. the figure's left margin - KEY_X = NA asks
# for that alignment, a number places the key that many cells left of the panel instead.
KEY_MM <- as.numeric(Sys.getenv("KEY_MM", "2.2"))
KEY_X  <- suppressWarnings(as.numeric(Sys.getenv("KEY_X", NA)))
# KEY_ALIGN=right ends the key where the row labels end (at the axis); =left starts it where the
# longest row label starts. The labels are right-aligned to the axis, so right is the tidier edge.
KEY_ALIGN <- Sys.getenv("KEY_ALIGN", "right")
KEY_PT <- as.numeric(Sys.getenv("KEY_PT", "6"))    # border key text, as the colour bar
# The tissue is not stated anywhere else on the panel, and the far bottom left corner is empty, so
# it goes there, left-aligned with the row labels.
TISSUE_LAB <- c(HIP = "Hippocampus", CTX = "Cortex")
TISSUE_PAD <- as.numeric(Sys.getenv("TISSUE_PAD", "2.5"))  # mm in from the left edge
# Where the tissue name goes. "top" puts it on the block-label line, in the empty space above the
# Tent4a / Tent4b columns; "bottom" puts it beside the border key, which only has room when the
# row labels are long enough to leave a wide left column (LABELS=genotype).
TISSUE_POS <- Sys.getenv("TISSUE_POS", "top")
KEY_Y  <- as.numeric(Sys.getenv("KEY_Y", "-0.9"))  # cells below the panel bottom
KEY_DY <- as.numeric(Sys.getenv("KEY_DY", "1.0"))
# gene names are italic wherever they appear; cKO / dCKO are not part of the gene name
ROW_LAB_SHORT <- list(
  Tent4a = bquote(italic("Tent4a") ~ "cKO"),
  Tent4b = bquote(italic("Tent4b") ~ "cKO"),
  dCKO   = bquote(italic("Tent4a/b") ~ "dCKO"))
CRE <- bquote(italic("Nes-Cre")^"+/Tg")
ROW_LAB_GT <- list(
  Tent4a = bquote(italic("Tent4a")^"f/f" * ";" ~ italic("Tent4b")^"+/f" * ";" ~ .(CRE)),
  Tent4b = bquote(italic("Tent4a")^"+/f" * ";" ~ italic("Tent4b")^"f/f" * ";" ~ .(CRE)),
  dCKO   = bquote(italic("Tent4a")^"f/f" * ";" ~ italic("Tent4b")^"f/f" * ";" ~ .(CRE)))
ROW_LAB_BOTH <- list(
  Tent4a = bquote(italic("Tent4a") ~ "cKO" ~ (italic("Tent4a")^"f/f" * ";" ~ italic("Tent4b")^"+/f")),
  Tent4b = bquote(italic("Tent4b") ~ "cKO" ~ (italic("Tent4a")^"+/f" * ";" ~ italic("Tent4b")^"f/f")),
  dCKO   = bquote(italic("Tent4a/b") ~ "dCKO" ~ (italic("Tent4a")^"f/f" * ";" ~ italic("Tent4b")^"f/f")))
ROW_LAB <- switch(LABELS, genotype = ROW_LAB_GT, both = ROW_LAB_BOTH, ROW_LAB_SHORT)

read_tissue <- function(sheet) {
  x <- as.data.table(suppressMessages(read_excel(XLSX, sheet = sheet)))
  stopifnot(all(x$WT_Expression == 1))                      # WT is the calibrator
  q <- rbindlist(lapply(c("Tent4a", "Tent4b"), function(g) data.table(
    Gene = x$Gene, group = g,
    log2FC = log2(x[[paste0(g, "_cKO_Expression")]]),
    p = x[[paste0(g, "_cKO_pvalue")]], source = "RT-qPCR", p_kind = "p")))
  r <- data.table(Gene = x$Gene, group = "dCKO", log2FC = x$RNAseq_dCKO_log2FoldChange,
                  p = x$RNAseq_dCKO_padj, source = "RNA-seq", p_kind = "padj")
  # the workbook carries both the DESeq2 estimate and a fold change; they must agree or the colour
  # and the number in the table would come from different quantities
  off <- max(abs(r$log2FC - log2(x$RNAseq_dCKO_Expression)))
  if (off > 1e-6) warning(sheet, ": log2FoldChange and log2(Expression) differ by up to ", signif(off, 3))
  cat(sprintf("%-4s %d genes | dCKO log2FC vs log2(Expression) agree to %.1e\n", sheet, nrow(x), off))
  rbind(q, r)[, tissue := sheet][]
}

stars <- function(p) ifelse(is.na(p), "", ifelse(p < 1e-4, "****", ifelse(p < 1e-3, "***",
                     ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))))
genes <- c(FIRST, TARGETS, LAST)
gx <- setNames(c(seq_along(FIRST),
                 length(FIRST) + GAP + seq_along(TARGETS),
                 length(FIRST) + length(TARGETS) + 2 * GAP + seq_along(LAST)), genes)
n_cols <- diff(range(gx)) + 1

text_w_mm <- function(s, ps) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 50, height = 50, units = "mm", res = 600)
  on.exit(dev.off()); par(family = FONT, ps = ps)
  vapply(s, function(z) if (!nzchar(z)) 0 else strwidth(z, units = "inches") * 25.4, 0)
}
build <- function(long, n_rows, CELL_MM, lim, top_mm = 5, bottom_mm = 1, key_x = KEY_X) {
  long <- copy(long)
  CELL_H <- max(CELL_MM, ROW_MM_MIN)
  lv <- unique(long$sig); w <- setNames(text_w_mm(lv, STAR_PT), lv)
  fit <- function(s) { ww <- unname(w[match(s, lv)])
                       ifelse(is.na(ww) | ww <= 0, STAR_PT, pmin(STAR_PT, STAR_PT * (CELL_MM - 0.5) / ww)) }
  long[, star_pt := pt(fit(sig))]
  cat_y <- n_rows + ROW_GAP + 0.5 + 1.0 / CELL_H
  inset <- 0.3 / CELL_MM
  cats <- data.frame(x0 = c(min(gx[TARGETS]), min(gx[LAST])) - 0.5 + inset,
                     x1 = c(max(gx[TARGETS]), max(gx[LAST])) + 0.5 - inset,
                     lab = CATEGORY[c("targets", "last")])
  x_range <- c(min(gx) - 0.5, max(gx) + 0.5)
  # the key block: box + gap + the wider of the two words
  key_gap <- 0.8
  txt_mm <- max(text_w_mm(c("RT-qPCR", "RNA-seq"), KEY_PT))
  block_mm <- KEY_MM + key_gap + txt_mm
  kx <- if (!is.na(key_x)) key_x
        else if (KEY_ALIGN == "right") (block_mm + 1.6) / CELL_MM    # 0.8 tick + 0.8 label margin
        else 7.0
  kw <- KEY_MM / CELL_MM; kh <- KEY_MM / CELL_H     # square in mm, whatever the cell aspect
  key <- data.frame(lab = c("RT-qPCR", "RNA-seq"), col = c(TILE_COL, RNA_COL),
                    bw = lw(LINE_PT) * c(TILE_LW, RNA_LW),
                    x0 = x_range[1] - kx, x1 = x_range[1] - kx + kw,
                    yc = 0.5 + KEY_Y - c(0, KEY_DY))
  ggplot(long, aes(x, y)) +
    geom_rect(data = key, aes(xmin = x0, xmax = x1, ymin = yc - kh / 2, ymax = yc + kh / 2,
                              colour = col, linewidth = bw), fill = "white", inherit.aes = FALSE) +
    geom_text(data = key, aes(x = x1 + 0.8 / CELL_MM, y = yc, label = lab), inherit.aes = FALSE,
              hjust = 0, vjust = 0.5, family = FONT, size = pt(KEY_PT), colour = "black") +
    (if (!is.null(attr(long, "tissue"))) annotate("text", x = x_range[1] - attr(long, "tissue_x"),
       y = if (TISSUE_POS == "top") cat_y + 0.7 / CELL_H else 0.5 + KEY_Y - KEY_DY / 2,
       label = attr(long, "tissue"), hjust = 0,
       vjust = if (TISSUE_POS == "top") 0 else 0.5,
       family = FONT, size = pt(FONT_PT), colour = "black") else NULL) +
    geom_tile(aes(fill = log2FC, colour = border, linewidth = bw), width = 1, height = 1) +
    scale_linewidth_identity() +
    # "****" is wider than a 3.5 mm cell at 6 pt and would run into its neighbours, so any label
    # too wide for the cell is scaled down to fit
    geom_text(aes(label = sig, colour = star_col, size = star_pt,
                  y = y - ifelse(grepl("*", sig, fixed = TRUE), 0.08, 0)),
              family = FONT, vjust = 0.5) +
    scale_size_identity() +
    geom_segment(data = cats, aes(x = x0, xend = x1, y = cat_y, yend = cat_y), inherit.aes = FALSE,
                 linewidth = lw(CAT_PT), lineend = "butt") +
    geom_text(data = cats, aes(x = (x0 + x1) / 2, y = cat_y + 0.7 / CELL_H, label = lab),
              inherit.aes = FALSE, vjust = 0, family = FONT, size = pt(FONT_PT)) +
    scale_colour_identity() +
    scale_fill_gradientn(colours = PALETTE, values = pal_values(lim), na.value = "white",
                         name = expression("Log"[2]*"FC"),
                         limits = lim, oob = scales::squish, breaks = scales::breaks_pretty(n = 3)) +
    guides(fill = guide_colourbar(theme = theme(
             legend.key.width = unit(1.6, "mm"), legend.key.height = unit((n_rows + ROW_GAP) * CELL_H, "mm"),
             legend.ticks.length = unit(0.4, "mm"),
             legend.frame = element_rect(colour = "black", linewidth = lw(LINE_PT))))) +
    scale_x_continuous(breaks = gx, labels = names(gx), expand = c(0, 0)) +
    scale_y_continuous(breaks = unique(long$y[order(long$y)]),
                       labels = rev(attr(long, "row_lab")), expand = c(0, 0)) +
    coord_cartesian(xlim = x_range, ylim = c(0.5, n_rows + ROW_GAP + 0.5), clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_void(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text.x = element_text(size = GENE_PT, colour = "black", face = "italic", angle = 90,
                                     hjust = 1, vjust = 0.5, margin = margin(t = 0.8, unit = "mm")),
          axis.text.y = element_text(size = FONT_PT, colour = "black", hjust = 1,
                                     margin = margin(r = 0.8, unit = "mm")),
          axis.ticks = element_line(colour = "black", linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(0.8, "mm"),
          panel.widths = unit(diff(x_range) * CELL_MM, "mm"),
          panel.heights = unit((n_rows + ROW_GAP) * CELL_H, "mm"),
          legend.position = "right",
          legend.title = element_text(size = LEGEND_PT, colour = "black",
                                      margin = margin(b = LEG_TITLE_GAP, unit = "mm")),
          legend.text  = element_text(size = LEGEND_PT, colour = "black",
                                      margin = margin(l = LEG_LAB_GAP, unit = "mm")),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "mm"),
          plot.margin = margin(top_mm, 1, bottom_mm, 1, "mm"))
}
left_mm <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 250, height = 150, units = "mm", res = 72)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(p))
  ly <- g$layout[g$layout$name == "panel", ]
  u <- g$widths[seq_len(ly$l - 1)]; u <- u[grid::unitType(u) != "null"]
  if (!length(u)) 0 else sum(grid::convertWidth(u, "mm", valueOnly = TRUE))
}
measure <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 250, height = 150, units = "mm", res = 72)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(p))
  c(w = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    h = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}

draw <- function(d, rows, row_lab, name, lim = NULL, tissue = NULL) {
  n_rows <- length(rows)
  long <- CJ(Gene = genes, key = rows, sorted = FALSE)
  long <- merge(long, d, by = c("Gene", "key"), all.x = TRUE)
  i <- match(long$key, rows)
  long[, `:=`(x = gx[Gene], y = n_rows + 1 - i + ifelse(i < match(RNASEQ_ROW, rows), ROW_GAP, 0),
              border = ifelse(key == RNASEQ_ROW, RNA_COL, TILE_COL),
              bw = ifelse(key == RNASEQ_ROW, lw(LINE_PT) * RNA_LW, lw(LINE_PT) * TILE_LW))]
  long[, sig := ifelse(is.na(log2FC), "", stars(p))]
  if (is.null(lim))
    lim <- if (grepl(",", LIM)) as.numeric(strsplit(LIM, ",")[[1]])
           else if (LIM == "all") range(long$log2FC, na.rm = TRUE)
           else range(long[!Gene %in% FIRST, log2FC], na.rm = TRUE)
  off <- long[!is.na(log2FC) & (log2FC < lim[1] - 1e-9 | log2FC > lim[2] + 1e-9)]
  long[, star_col := star_colour(log2FC, lim)]
  setattr(long, "row_lab", row_lab)
  miss <- sort(unique(long[is.na(log2FC), Gene]))
  cat(sprintf("%s: Log2FC %.2f .. %.2f | not measured: %s\n", name, lim[1], lim[2],
              if (length(miss)) paste(miss, collapse = ", ") else "none"))
  CELL <- 3.6
  for (i in 1:4) { m <- measure(build(long, n_rows, CELL, lim)); CELL <- CELL + (FIG_W - m[["w"]]) / n_cols }
  m <- measure(build(long, n_rows, CELL, lim))
  spare <- FIG_H - m[["h"]]
  if (spare < 0) warning(sprintf("%s: content is %.1f mm tall, taller than FIG_H = %g", name, m[["h"]], FIG_H))
  # align the key with the left edge of the row labels: everything left of the panel, minus the
  # 1 mm plot margin, converted to cells
  if (!is.null(tissue)) {
    setattr(long, "tissue", tissue)
    # left-aligned with the longest row label: everything left of the panel, minus the 1 mm margin
    setattr(long, "tissue_x", (left_mm(build(long, n_rows, CELL, lim)) - 1 - TISSUE_PAD) / CELL)
  }
  kx <- if (!is.na(KEY_X)) KEY_X
        else if (KEY_ALIGN == "right") NA_real_     # build() works it out from the text width
        else (left_mm(build(long, n_rows, CELL, lim)) - 1) / CELL
  p <- build(long, n_rows, CELL, lim, top_mm = 5 + spare / 2, bottom_mm = 1 + spare / 2, key_x = kx)
  m2 <- measure(p)
  cat(sprintf("%s: figure %.1f x %.1f mm (target %g x %g), cell %.4f mm\n",
              name, m2[["w"]], m2[["h"]], FIG_W, FIG_H, CELL))
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUTDIR, ext), recursive = TRUE, showWarnings = FALSE)
  # CANVAS_W (user, 2026-10-13): drawn at FIG_W (the old cell size) on a CANVAS_W-wide panel, spare width on the right
  CANVAS_W <- suppressWarnings(as.numeric(Sys.getenv("CANVAS_W", NA)))
  if (!is.na(CANVAS_W)) {
    source(file.path(HERE, "save_padded.R"))
    name <- sub(sprintf("_%gx%gmm", FIG_W, FIG_H), sprintf("_%gx%gmm", CANVAS_W, FIG_H), name, fixed = TRUE)
    save_padded(p, file.path(OUTDIR, "png", paste0(name, ".png")), file.path(OUTDIR, "svg", paste0(name, ".svg")),
                file.path(OUTDIR, "pdf", paste0(name, ".pdf")), FIG_W, CANVAS_W, FIG_H, FONT)
    cat("wrote", name, "\n")
  } else {
  ggsave(file.path(OUTDIR, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H,
         units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTDIR, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H,
         units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTDIR, "svg", paste0(name, ".svg")), file.path(OUTDIR, "pdf", paste0(name, ".pdf")))
  }
  long
}

d <- rbindlist(lapply(c("HIP", "CTX"), read_tissue))
fwrite(d[order(tissue, Gene, match(group, ROW_ORDER))], file.path(OUTDIR, "brain_anchor_heatmap_values.csv"))

tissues <- if (TISSUE == "both") c("HIP", "CTX") else TISSUE
# One colour scale for every panel drawn in this run, or the same shade would mean a different
# Log2FC in HIP and in CTX and the two could not be read side by side.
LIM_ALL <- sym_lim(
  if (grepl(",", LIM)) as.numeric(strsplit(LIM, ",")[[1]])
  else if (LIM == "all") range(d[tissue %in% tissues, log2FC], na.rm = TRUE)
  else range(d[tissue %in% tissues & !Gene %in% FIRST, log2FC], na.rm = TRUE))
cat(sprintf("shared colour limits %.2f .. %.2f (%s)
", LIM_ALL[1], LIM_ALL[2], LIM))
clamped <- d[tissue %in% tissues & (log2FC < LIM_ALL[1] - 1e-9 | log2FC > LIM_ALL[2] + 1e-9)]
if (nrow(clamped))
  cat(sprintf("clamped to the ends of the bar: %s
",
              paste(sprintf("%s %s %s %.2f", clamped$tissue, clamped$group, clamped$Gene,
                            clamped$log2FC), collapse = "; ")))
for (tis in tissues) {
  x <- d[tissue == tis, .(Gene, key = group, log2FC, p)]
  draw(x, ROW_ORDER, ROW_LAB[ROW_ORDER],
       sprintf("Brain_anchor_heatmap_%s_%s_%gx%gmm%s", tis, LABELS, FIG_W, FIG_H,
               paste0(if (DIVERGING) paste0("_", PAL) else "", "")), lim = LIM_ALL,
       tissue = unname(TISSUE_LAB[tis]))
}
