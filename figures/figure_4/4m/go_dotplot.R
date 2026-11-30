# Figure 5: GO enrichment dot plot of the ZCCHC14-KD RNA-seq (mouse primary neurons), 75 x 45 mm.
# Same setting as Figure_3_claude/go_dotplot_75x45mm.R (user): Arial 7 pt, GO term labels and
# legend text 6 pt, 0.5 pt lines, fill = -Log10 q (viridis), dot size = gene ratio, dots outlined
# in black and the colour bar framed, 0.5 pt.
# Term selection as there: GO:BP / CC / MF only, term size 30-500, top 5 per category by adjusted
# p value (ties by gene ratio). Term names are wrapped at LABEL_MAX_MM and each row is as tall as
# its number of text lines.
# Input (read only): a g:Profiler export, by default Desktop/z14_kd_mpn_rs/z14kd_mpn_rs_go.csv.
# Output: png (600 dpi), svg, pdf in this folder, plus <name>_terms.csv with the plotted terms.
#
# Usage: Rscript go_dotplot.R [out_dir]
#   GO_CSV=<file>   another g:Profiler table
#   TAG="*Gene* KD" label above the legend (markdown, so the gene name can be italic)
#   NAME=<stem>     output file name
suppressPackageStartupMessages({ library(ggplot2); library(readr) })

IN <- Sys.getenv("GO_CSV", "DATA_ROOT/inputs/Desktop/z14_kd_mpn_rs/z14kd_mpn_rs_go.csv")
OUT <- c(commandArgs(trailingOnly = TRUE)[1], "DATA_ROOT/panels/Figure 4/figure 4n/_rebuild")[1]   # archive 2026-10-23: rebuild output stays in this panel's own folder
if (is.na(OUT)) OUT <- "DATA_ROOT/panels/Figure 4/figure 4n/_rebuild"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23
TAG <- Sys.getenv("TAG", "*Zcchc14* KD")   # above the legend column (markdown: the gene name is italic)

FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; TERM_PT <- 6; LINE_PT <- 0.5
PANEL_W <- as.numeric(Sys.getenv("PANEL_W", "16"))     # dot panel width (3 columns), mm
# Q_BREAKS="3,4,5": colour-bar labels (user 2026-10-15: the 0.5 steps were too busy); unset = ggplot default
Q_BRK <- if (nzchar(Sys.getenv("Q_BREAKS"))) as.numeric(strsplit(Sys.getenv("Q_BREAKS"), ",")[[1]]) else ggplot2::waiver()
FIG_W <- as.numeric(Sys.getenv("FIG_W", "71")); FIG_H <- as.numeric(Sys.getenv("FIG_H", "45"))   # mm
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
TOP_N <- 5; TERM_SIZE <- c(30, 500)
LABEL_MAX_MM <- 40                       # longer term names are wrapped onto two lines
SIZE_RANGE <- c(0.6, 2.4)                # dot size range (ggplot size units)
OUTLINE <- Sys.getenv("OUTLINE", "1") == "1"
OUTLINE_PT <- as.numeric(Sys.getenv("OUTLINE_PT", "0.5"))

# ---- data ----
load_go <- function() {
  x <- as.data.frame(read_csv(IN, comment = "#", show_col_types = FALSE))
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

# writes the data-set name at the top of the legend column (level with the panel top); the
# legends are centred below it, so plot and panel sizes are unchanged
add_tag <- function(p, label) {
  g <- ggplotGrob(p)
  gb <- g$layout[grepl("^guide-box", g$layout$name) & g$layout$name != "guide-box-inside", ]
  gb <- gb[vapply(seq_len(nrow(gb)), function(i) !inherits(g$grobs[[which(g$layout$name == gb$name[i])]], "zeroGrob"), logical(1)), ][1, ]
  pl <- g$layout[g$layout$name == "panel", ]
  gp <- grid::gpar(fontfamily = FONT, fontsize = FONT_PT, col = "black")
  # markdown, so that a gene name can be italic: *Zcchc14* KD
  mk <- function(x, hjust) gridtext::richtext_grob(label, x = x, y = grid::unit(1, "npc"),
                                                   hjust = hjust, vjust = 1, gp = gp,
                                                   padding = grid::unit(c(0, 0, 0, 0), "mm"))
  w_txt <- grid::convertWidth(grid::grobWidth(mk(grid::unit(0, "mm"), 0)), "mm", valueOnly = TRUE)
  avail <- sum(grid::convertWidth(g$widths[gb$l:length(g$widths)], "mm", valueOnly = TRUE)) - 0.5
  tag <- mk(grid::unit(min(0, avail - w_txt), "mm"), 0)
  gtable::gtable_add_grob(g, tag, t = pl$t, b = pl$b, l = gb$l, r = length(g$widths), clip = "off",
                          name = "data-tag")
}

build_go <- function(top, left_pad = 0, right_pad = 0) {
  h <- top$n_lines
  ggplot(top, aes(group, ypos)) +
    { if (OUTLINE) geom_point(aes(size = k, fill = neglog10q), shape = 21, colour = "black", stroke = lw(OUTLINE_PT))
      else geom_point(aes(size = k, colour = neglog10q), stroke = 0) } +
    { if (OUTLINE) scale_fill_viridis_c(option = "viridis", direction = 1, name = expression(-"Log"[10]~italic(q)), breaks = Q_BRK)
      else scale_colour_viridis_c(option = "viridis", direction = 1,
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

prep_go <- function() {
  top <- load_go()
  top$label <- wrap_mm(top$term_name, LABEL_MAX_MM)
  top$n_lines <- lengths(strsplit(top$label, "\n"))
  h <- top$n_lines                                   # rows top -> bottom, height = text lines
  top$ypos <- rev(cumsum(rev(h)) - rev(h) / 2)
  top$neglog10q <- -log10(pmax(top$q, 1e-300))
  cat(sprintf("%d terms, %d wrapped; q %.2g-%.2g; gene ratio %.3f-%.3f; query size %s\n", nrow(top),
              sum(top$n_lines > 1), min(top$q), max(top$q), min(top$k), max(top$k),
              paste(unique(top$query_size), collapse = "/")))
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

top <- prep_go()
name <- sprintf("%s_%gx%gmm", Sys.getenv("NAME", "Fig5_GO_Zcchc14KD_down_dotplot"), FIG_W, FIG_H)
for (fmt in names(DEVICES)) {
  dv <- DEVICES[[fmt]]
  g0 <- geom_w(build_go(top), dv)
  right_pad <- FIG_W - g0[["total"]]                 # fill the 75 mm width exactly
  if (right_pad < 0) warning(sprintf("%s: %.1f mm too wide", fmt, -right_pad))
  p <- build_go(top, 0, max(right_pad, 0))
  g1 <- geom_w(p, dv)
  cat(sprintf("%s panel left %.2f mm, width %.1f mm\n", fmt, g1[["left"]], g1[["total"]]))
  dir.create(file.path(OUT, fmt), recursive = TRUE, showWarnings = FALSE)
  dv$open(tempfile()); tagged <- add_tag(p, TAG); dev.off()
  do.call(ggsave, c(list(file.path(OUT, fmt, paste0(name, ".", fmt)), tagged,
                         width = FIG_W, height = FIG_H, units = "mm"), dv$save))
}
write.csv(top[, c("group", "term_id", "term_name", "q", "term_size", "query_size",
                  "intersection_size", "k")],
          file.path(OUT, paste0(name, "_terms.csv")), row.names = FALSE)
