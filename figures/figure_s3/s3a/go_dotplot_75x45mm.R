# --- archive copy: every input is read from this archive's own raw/ folder ---
ARCHIVE_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), ".."))
if (!dir.exists(file.path(ARCHIVE_ROOT, "raw"))) ARCHIVE_ROOT <- normalizePath(file.path(ARCHIVE_ROOT, ".."))
RAW <- file.path(ARCHIVE_ROOT, "raw")
# outputs go to the panel's _rebuild/ (OUTDIR) so a re-run never overwrites the archived panels
REBUILT <- Sys.getenv("OUTDIR", file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "_rebuild"))
dir.create(REBUILT, recursive = TRUE, showWarnings = FALSE)
# Figure 3: GO enrichment dot plots (Cortex, Hippocampus), 75 x 45 mm
# Style (figure_style_guide.md, as the other Figure 3 panels): Arial 7 pt; GO term labels and
# legend text 6 pt (15 terms must fit 45 mm);
# 0.5 pt lines; colour -Log10 q with viridis (palette of the original script), dot size = gene ratio;
# dots and colour bar outlined in black, 0.5 pt (same as the other lines).
# Term selection follows Tissue_bulk_RNA-seq_GO_analysis/GO analysis.R (g:Profiler tables):
#   GO:BP / CC / MF, term size 30-500, top 5 per category by adjusted p (then gene ratio).
# Labels: term names without GO IDs (IDs are in the input CSV); names longer than LABEL_MAX_MM
# are wrapped, and each row gets height in proportion to its number of text lines.
# The input CSVs are only read. Output: png (600 dpi), svg, pdf in this folder.
#
# Usage: Rscript go_dotplot_75x45mm.R [out_dir]
suppressPackageStartupMessages({ library(ggplot2); library(readr) })

IN_DIR <- Sys.getenv("GO_IN", "DATA_ROOT/source/Figure 3/Tissue_bulk_RNA-seq_GO_analysis")   # source layer (the archive has no raw/go)
OUT <- c(commandArgs(trailingOnly = TRUE)[1], REBUILT)[1]
if (is.na(OUT)) OUT <- REBUILT

FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; TERM_PT <- 6; LINE_PT <- 0.5
PANEL_W <- 16                            # dot panel width (3 columns), mm
FIG_W <- 75; FIG_H <- 45                 # mm
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
TOP_N <- 5; TERM_SIZE <- c(30, 500)
LABEL_MAX_MM <- 40                       # longer term names are wrapped onto two lines
SIZE_RANGE <- c(0.6, 2.4)                # dot size range (ggplot size units)
OUTLINE <- Sys.getenv("OUTLINE", "1") == "1"   # outline on dots and a frame on the colour bar (OUTLINE=0: none)
OUTLINE_PT <- as.numeric(Sys.getenv("OUTLINE_PT", "0.5"))   # same width (pt) for dots and colour bar

# ---- data ----
load_go <- function(tissue) {
  f <- file.path(IN_DIR, sprintf("GO_TENT4_8-week_%s_RNA-seq_GRCm39_-0.5_30-500.csv", tissue))
  x <- as.data.frame(read_csv(f, comment = "#", show_col_types = FALSE))
  x <- x[x$source %in% c("GO:BP", "GO:CC", "GO:MF"), ]
  x$group <- sub("GO:", "", x$source)
  x$q <- as.numeric(x$adjusted_p_value)
  x$term_size <- as.integer(x$term_size)
  x$k <- as.numeric(x$intersection_size) / as.numeric(x$query_size)
  x <- x[x$term_size >= TERM_SIZE[1] & x$term_size <= TERM_SIZE[2] & !is.na(x$q) & !is.na(x$k), ]
  x <- x[order(x$group, x$q, -x$k, x$term_name), ]
  top <- do.call(rbind, lapply(split(x, x$group), head, TOP_N))
  top$group <- factor(top$group, c("BP", "CC", "MF"))
  top[order(top$group, top$q, -top$k), ]
}

# wrap a label at spaces so each line is at most max_mm wide (measured in Arial, TERM_PT)
wrap_mm <- function(s, max_mm) {
  ragg::agg_png(tempfile(), width = 100, height = 100, units = "mm", res = 72); on.exit(dev.off())
  par(family = FONT, ps = TERM_PT)
  wmm <- function(t) strwidth(t, units = "inches") * 25.4
  vapply(s, function(one) {
    words <- strsplit(one, " ")[[1]]; lines <- character(0); cur <- ""
    for (wd in words) {
      try <- if (cur == "") wd else paste(cur, wd)
      if (wmm(try) > max_mm && cur != "") { lines <- c(lines, cur); cur <- wd } else cur <- try
    }
    paste(c(lines, cur), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

TISSUE_LAB <- c(Cortex = "Cortex", Hippocampus = "Hippocampus")   # above the legends, FONT_PT as BP / CC / MF

# writes the tissue name at the top of the legend column (level with the panel top); the
# legends are centred below it, so plot and panel sizes are unchanged
add_tissue_tag <- function(p, label) {
  g <- ggplotGrob(p)
  gb <- g$layout[grepl("^guide-box", g$layout$name) & g$layout$name != "guide-box-inside", ]
  gb <- gb[vapply(seq_len(nrow(gb)), function(i) !inherits(g$grobs[[which(g$layout$name == gb$name[i])]], "zeroGrob"), logical(1)), ][1, ]
  pl <- g$layout[g$layout$name == "panel", ]
  gp <- grid::gpar(fontfamily = FONT, fontsize = FONT_PT, col = "black")
  # left-aligned with the legend titles; moved left only if it would pass 0.5 mm from the figure edge
  w_txt <- grid::convertWidth(grid::grobWidth(grid::textGrob(label, gp = gp)), "mm", valueOnly = TRUE)
  avail <- sum(grid::convertWidth(g$widths[gb$l:length(g$widths)], "mm", valueOnly = TRUE)) - 0.5
  tag <- grid::textGrob(label, x = grid::unit(min(0, avail - w_txt), "mm"), y = grid::unit(1, "npc"),
                        hjust = 0, vjust = 1, gp = gp)
  gtable::gtable_add_grob(g, tag, t = pl$t, b = pl$b, l = gb$l, r = length(g$widths), clip = "off",
                          name = "tissue-tag")
}

build_go <- function(top, left_pad = 0, right_pad = 0) {
  h <- top$n_lines
  ggplot(top, aes(group, ypos)) +
    { if (OUTLINE) geom_point(aes(size = k, fill = neglog10q), shape = 21, colour = "black", stroke = lw(OUTLINE_PT))
      else geom_point(aes(size = k, colour = neglog10q), stroke = 0) } +
    { if (OUTLINE) scale_fill_viridis_c(option = "viridis", direction = 1, name = expression(-"Log"[10]~italic(q)))
      else scale_colour_viridis_c(option = "viridis", direction = 1,          # as in the original script
                                  name = expression(-"Log"[10]~italic(q))) } +
    scale_size_continuous(range = SIZE_RANGE, name = "Gene ratio",
                          breaks = scales::breaks_pretty(n = 3)) +
    scale_x_discrete(expand = expansion(add = 0.6)) +
    scale_y_continuous(breaks = top$ypos, labels = top$label,
                       limits = c(0, sum(h)), expand = expansion(add = 0.25)) +
    guides(colour = if (OUTLINE) "none" else guide_colourbar(order = 1, theme = theme(
             legend.key.width = unit(1.6, "mm"), legend.key.height = unit(9, "mm"))),
           fill = if (OUTLINE) guide_colourbar(order = 1, theme = theme(
             legend.key.width = unit(1.6, "mm"), legend.key.height = unit(9, "mm"),
             legend.frame = element_rect(colour = "black", linewidth = lw(OUTLINE_PT)))) else "none",
           size = guide_legend(order = 2, override.aes = if (OUTLINE) list(fill = "black", colour = "black")
                                                         else list(colour = "black"))) +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text.y = element_text(size = TERM_PT, colour = "black", lineheight = 0.9),
          axis.text.x = element_text(size = FONT_PT, colour = "black"),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          legend.position = "right", legend.box = "vertical", legend.box.just = "left",
          legend.title = element_text(size = LEGEND_PT, colour = "black", margin = margin(b = 1, unit = "mm")),
          legend.text  = element_text(size = LEGEND_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
          legend.key.size = unit(2.4, "mm"), legend.key.spacing.y = unit(0.3, "mm"),
          legend.spacing.y = unit(2, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(1.5, "mm"),
          panel.widths = unit(PANEL_W, "mm"),
          plot.margin = margin(1, 1 + right_pad, 1, 1 + left_pad, "mm"))
}

prep_go <- function(tissue) {
  top <- load_go(tissue)
  top$label <- wrap_mm(top$term_name, LABEL_MAX_MM)
  top$n_lines <- lengths(strsplit(top$label, "\n"))
  h <- top$n_lines                                   # rows top -> bottom, height = text lines
  top$ypos <- rev(cumsum(rev(h)) - rev(h) / 2)
  top$neglog10q <- -log10(pmax(top$q, 1e-300))
  attr(top, "tissue") <- tissue
  cat(sprintf("%-12s %d terms, %d wrapped; q %.2g-%.2g; gene ratio %.3f-%.3f\n", tissue, nrow(top),
              sum(top$n_lines > 1), min(top$q), max(top$q), min(top$k), max(top$k)))
  top
}

# output devices, one per format (text metrics differ between them, so the layout is
# measured with the device that writes the file)
DEVICES <- list(
  png = list(open = function(f) ragg::agg_png(f, width = FIG_W, height = FIG_H, units = "mm", res = 600),
             save = list(dpi = 600)),
  svg = list(open = function(f) svglite::svglite(f, width = FIG_W / 25.4, height = FIG_H / 25.4,
                                                  system_fonts = list(sans = FONT)),
             save = list(device = svglite::svglite, system_fonts = list(sans = FONT))),
  pdf = list(open = function(f) cairo_pdf(f, width = FIG_W / 25.4, height = FIG_H / 25.4),
             save = list(device = cairo_pdf)))

# panel left edge and total width of the fixed columns (mm) on device dv
geom_w <- function(p, dv) {
  dv$open(tempfile()); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)
  c(left = sum(ww[seq_len(pl$l - 1)]), total = sum(ww[grid::unitType(g$widths) != "null"]))
}

tops <- lapply(c(Cortex = "Cortex", Hippocampus = "Hippocampus"), prep_go)
for (fmt in names(DEVICES)) {
  dv <- DEVICES[[fmt]]
  g0 <- lapply(tops, function(top) geom_w(build_go(top), dv))
  target_left <- max(sapply(g0, `[[`, "left"))       # both panels start at the same x
  for (t in names(tops)) {
    left_pad  <- target_left - g0[[t]][["left"]]
    right_pad <- FIG_W - g0[[t]][["total"]] - left_pad   # fill the 75 mm width exactly
    if (right_pad < 0) warning(sprintf("%s %s: %.1f mm too wide", fmt, t, -right_pad))
    p <- build_go(tops[[t]], left_pad, max(right_pad, 0))
    g1 <- geom_w(p, dv)
    cat(sprintf("%s %-12s panel left %.2f mm (target %.2f), width %.1f mm\n", fmt, t, g1[["left"]], target_left, g1[["total"]]))
    name <- sprintf("GO_TENT4_8-week_%s_dotplot_75x45mm", t)
    dir.create(file.path(OUT, fmt), recursive = TRUE, showWarnings = FALSE)
    dv$open(tempfile()); tagged <- add_tissue_tag(p, TISSUE_LAB[[t]]); dev.off()
    do.call(ggsave, c(list(file.path(OUT, fmt, paste0(name, ".", fmt)), tagged,
                           width = FIG_W, height = FIG_H, units = "mm"), dv$save))
  }
}
