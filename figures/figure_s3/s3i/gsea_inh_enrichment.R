# GSEA enrichment plot for the RG7834 inhibitor experiment: the three Figure 3 gene sets drawn as
# three curves in ONE panel (the tissue figure showed one panel per set with two tissues; here
# there is only one group, so the sets share a panel instead).
# Running enrichment score from fgsea::plotEnrichmentData on RG7834.rnk, the same ranked list
# gsea_inh.R used; NES and padj are read from GSEA_RG7834_M5.csv. Each set gets its own gene-hit
# barcode row under the curves and its own row in the key.
# Style as the other Figure 3 panels: Arial 7 pt, key 5.5 pt, 0.5 pt lines, all text black.
# Usage: Rscript gsea_inh_enrichment.R        env: W, H (mm), TITLE, KEY (name|name_stats)
# Output: ../png (600 dpi), ../svg, ../pdf (converted from the SVG).
suppressPackageStartupMessages({ library(ggplot2); library(fgsea); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive v17 2026-10-23: the old ../../raw and ../../stats do not exist in the panel layer.
#   RNK      ranked list      = this panel's data/RG7834.rnk
#   GSEA_CSV fgsea results    = this panel's stats/GSEA_RG7834_M5.csv
#   GMT      MSigDB M5 gmt    = the archived copy in Figure 3/figure 3e/data/ (SHA-256 a5c6919a...95fbb)
#   REBUILD  output dir       = this panel's _rebuild/
REBUILD <- Sys.getenv("REBUILD", normalizePath(file.path(HERE, "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILD, recursive = TRUE, showWarnings = FALSE)
RNK <- Sys.getenv("RNK", normalizePath(file.path(HERE, "..", "data", "RG7834.rnk"), mustWork = FALSE))
GSEA_CSV <- Sys.getenv("GSEA_CSV", normalizePath(file.path(HERE, "..", "stats", "GSEA_RG7834_M5.csv"), mustWork = FALSE))

OUT <- REBUILD
GMT <- Sys.getenv("GMT", normalizePath(file.path(HERE, "..", "..", "..", "Figure 3", "figure 3e", "data",
                                                 "m5.all.v2025.1.Mm.symbols.gmt"), mustWork = FALSE))
SETS <- c(GOBP_DENDRITE_DEVELOPMENT        = "Dendrite development",
          GOBP_DENDRITIC_SPINE_DEVELOPMENT = "Dendritic spine development",
          GOBP_POSTSYNAPSE_ORGANIZATION    = "Postsynapse organization")
# three gene sets, not genotypes, so the genotype palette is left alone; dark / light / mid keeps
# them apart in greyscale as well as in colour
# shortened names for the 35 mm panel, where the full GO term plus NES does not fit
SHORT <- c(GOBP_DENDRITE_DEVELOPMENT        = "Dendrite dev.",
           GOBP_DENDRITIC_SPINE_DEVELOPMENT = "Spine dev.",
           GOBP_POSTSYNAPSE_ORGANIZATION    = "Postsynapse org.")
# 35 mm leaves ~31 mm for a key row, so "development"/"organization" are abbreviated where the row
# would otherwise run off the figure; the leading word of each term is kept intact
MIXED <- c(GOBP_DENDRITE_DEVELOPMENT        = "Dendrite dev.",
           GOBP_DENDRITIC_SPINE_DEVELOPMENT = "Dendritic spine dev.",
           GOBP_POSTSYNAPSE_ORGANIZATION    = "Postsynapse org.")
SET_COL <- c(GOBP_DENDRITE_DEVELOPMENT        = "#233A6E",
             GOBP_DENDRITIC_SPINE_DEVELOPMENT = "#BFA57E",
             GOBP_POSTSYNAPSE_ORGANIZATION    = "#4E8C8A")

W <- as.numeric(Sys.getenv("W", "45")); H <- as.numeric(Sys.getenv("H", "35"))
TITLE <- Sys.getenv("TITLE", "RG7834")
KEY   <- Sys.getenv("KEY", "name_stats")
# The three curves sit almost on top of one another, so the panel has no clear corner big enough
# for a key naming three GO terms. LEG=bottom (default) stacks it under the x axis, which costs
# ~7 mm of height but no width; LEG=top is the same block above the panel; LEG=right costs
# ~25 mm of width; LEG=inside
# keeps the drawn-in block of the tissue panels, which only fits with short names on a wide panel.
LEG   <- Sys.getenv("LEG", "bottom")
# Where the key is anchored. "panel" lines it up with the axis, so it never reaches over the y axis
# title; it then has to FIT the panel width, which on a 35 mm figure means two-line entries.
# "plot" anchors it to the figure edge, which fits more per row but overhangs the y axis title.
LEG_ALIGN <- Sys.getenv("LEG_ALIGN", "plot")
FONT <- "Arial"; FONT_PT <- 7; KEY_PT <- 5.5; LINE_PT <- 0.5
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)

pathways <- gmtPathways(GMT)[names(SETS)]
rk <- fread(RNK, header = FALSE)
ranks <- setNames(rk$V2, rk$V1)
res <- fread(GSEA_CSV)[pathway %in% names(SETS)]

DEV_OPEN <- function(w, h) ragg::agg_png(tempfile(fileext = ".png"), width = w, height = h,
                                         units = "mm", res = 600)
text_w_mm <- function(s, ps = KEY_PT) {
  DEV_OPEN(50, 50); on.exit(dev.off()); par(family = FONT, ps = ps)
  strwidth(s, units = "inches") * 25.4
}
panel_geom <- function(p, w = W, h = H) {
  DEV_OPEN(w, h); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  hn <- grid::unitType(g$heights) == "null"; wn <- grid::unitType(g$widths) == "null"
  hh <- grid::convertHeight(g$heights, "mm", valueOnly = TRUE)
  ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)
  hh[hn] <- (h - sum(hh[!hn])) / sum(hn); ww[wn] <- (w - sum(ww[!wn])) / sum(wn)
  c(top = sum(hh[seq_len(pl$t - 1)]), panel_h = sum(hh[pl$t:pl$b]),
    left = sum(ww[seq_len(pl$l - 1)]), panel_w = sum(ww[pl$l:pl$r]),
    fixed_w = sum(ww[!wn]), fixed_h = sum(hh[!hn]))
}
fmt_p <- function(p) {                                   # 1.7e-08 -> "2e-8", typographic minus
  f <- formatC(p, format = "e", digits = 0)
  sprintf("%se\u2212%d", sub("e.*", "", f), -as.integer(sub(".*e", "", f)))
}
fmt_nes <- function(x) sub("-", "\u2212", formatC(x, format = "f", digits = 2))

KEY_MM <- 2.2; KEY_GAP_MM <- 0.7; PAD_MM <- 0.6
ROW_MM <- KEY_PT * 25.4 / 72 * 1.35
# barcode rows: thinner on a 35 mm panel, where every millimetre of curve height counts
BAR_MM <- as.numeric(Sys.getenv("BAR_MM", "1.2")); BAR_GAP_MM <- as.numeric(Sys.getenv("BAR_GAP_MM", "0.5"))

e <- lapply(names(SETS), function(s) plotEnrichmentData(pathways[[s]], ranks))
names(e) <- names(SETS)
curves <- rbindlist(lapply(names(e), function(s)
  data.table(set = s, rank = e[[s]]$curve$rank, ES = e[[s]]$curve$ES)))
ticks <- rbindlist(lapply(names(e), function(s) data.table(set = s, rank = e[[s]]$ticks$rank)))
st <- res[match(names(SETS), pathway), .(set = pathway, NES, padj)]
# KEY: what each row of the in-panel key says
#   name        the gene set only (NES / padj then belong in the figure legend)
#   name_stats  gene set, NES and padj on one row
#   two_line    gene set on one row, NES and padj indented under it
nm <- if (grepl("^short", KEY)) SHORT else if (grepl("^mixed", KEY)) MIXED else SETS
TWO <- grepl("2line$", KEY)
# name_split: the gene set names go in the key under the panel, NES and padj in a small block
# inside the panel - the only way to keep both at 35 mm, where name + NES on one row is 36 mm wide
SPLIT <- KEY == "name_split"
st[, txt := switch(KEY,
  name       = nm[set],
  short      = nm[set],
  two_line   = nm[set],
  name_split = nm[set],
  mixed_stats = sprintf("%s  %s (%s)", nm[set], fmt_nes(NES), fmt_p(padj)),
  mixed_2line = sprintf("%s
%s (%s)", nm[set], fmt_nes(NES), fmt_p(padj)),
  short_2line = sprintf("%s
%s (%s)", nm[set], fmt_nes(NES), fmt_p(padj)),
  sprintf("%s  %s (%s)", nm[set], fmt_nes(NES), fmt_p(padj)))]
st[, stat_txt := sprintf("%s (%s)", fmt_nes(NES), fmt_p(padj))]
st[, sub := if (KEY == "two_line") sprintf("NES %s, %s", fmt_nes(NES), fmt_p(padj)) else NA_character_]

build <- function(pw, ph) {
  n_max <- length(ranks); xr <- c(-0.02, 1.02) * n_max
  es_min <- min(curves$ES, 0); es_max <- max(curves$ES, 0)
  inside_txt <- if (SPLIT) st$stat_txt else c(st$txt, na.omit(st$sub))
  block_w <- max(text_w_mm(inside_txt)) + KEY_MM + KEY_GAP_MM
  block_h <- ROW_MM * nrow(st) * (if (KEY == "two_line") 2 else 1)
  draw_in <- LEG == "inside" || SPLIT
  bars_mm <- nrow(st) * (BAR_MM + BAR_GAP_MM) + BAR_GAP_MM
  # the key sits top right, just under the zero line; if it would touch a curve the y range gains
  # headroom and the key moves up into it
  for (top in if (draw_in) seq(es_max + 0.02, es_max + 3, by = 0.01) else es_max + 0.02) {
    es_mm <- ph - bars_mm
    sy <- es_mm / (top - es_min); sx <- pw / diff(xr)
    bx0 <- xr[2] - (block_w + PAD_MM) / sx
    by1 <- if (top > es_max + 0.021) top - PAD_MM / sy else -0.6 / sy
    by0 <- by1 - block_h / sy
    if (!any(curves$rank >= bx0 & curves$ES >= by0 - 0.4 / sy & curves$ES <= by1 + 0.4 / sy)) break
  }
  bottom <- es_min - bars_mm / sy
  ticks[, row := match(set, names(SETS))]
  ticks[, y1 := es_min - (BAR_GAP_MM + (row - 1) * (BAR_MM + BAR_GAP_MM)) / sy]
  ticks[, y0 := y1 - BAR_MM / sy]
  frames <- ticks[, .(y0 = y0[1], y1 = y1[1]), by = set]
  n_line <- if (KEY == "two_line") 2L else 1L
  rows <- data.table(set = rep(st$set, each = n_line),
                     lab = if (n_line == 2L) c(rbind(st$txt, st$sub))
                           else if (SPLIT) st$stat_txt else st$txt,
                     swatch = rep(c(TRUE, rep(FALSE, n_line - 1L)), nrow(st)))
  rows[, y := by1 - (seq_len(.N) - 0.5) * ROW_MM / sy]
  brk <- pretty(c(es_min, es_max), n = 3)
  brk <- brk[brk >= es_min - 1e-9 & brk <= max(es_max, 0) + 1e-9]

  p <- ggplot() +
    geom_hline(yintercept = 0, linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
    geom_line(data = curves, aes(rank, ES, colour = set), linewidth = lw(0.75)) +
    geom_segment(data = ticks, aes(x = rank, xend = rank, y = y0, yend = y1, colour = set),
                 linewidth = lw(0.1), show.legend = FALSE) +
    geom_rect(data = frames, aes(xmin = 0, xmax = n_max, ymin = y0, ymax = y1), inherit.aes = FALSE,
              fill = NA, colour = "black", linewidth = lw(LINE_PT)) +
    (if (draw_in) list(
      geom_segment(data = rows[swatch == TRUE], aes(x = bx0, xend = bx0 + KEY_MM / sx, y = y,
                   yend = y, colour = set), linewidth = lw(0.75), show.legend = FALSE),
      geom_text(data = rows, aes(x = bx0 + (KEY_MM + KEY_GAP_MM) / sx, y = y, label = lab),
                hjust = 0, vjust = 0.5, family = FONT, size = pt(KEY_PT), colour = "black"))
     else NULL) +
    # the axis must span the plotted range, not the highest break: these curves peak above 0 and
    # stopping the line at the 0.0 break leaves that part of them outside the axis
    annotate("segment", x = -Inf, xend = -Inf, y = es_min, yend = top, linewidth = lw(LINE_PT)) +
    scale_colour_manual(values = SET_COL, breaks = names(SETS),
                        labels = setNames(st$txt, st$set), name = NULL,
                        guide = if (LEG == "inside") "none"
                                else guide_legend(ncol = 1, byrow = TRUE,
                                                  override.aes = list(linewidth = lw(0.9)))) +
    scale_x_continuous(breaks = c(0, 10000, 20000), labels = c("0", "10", "20")) +
    scale_y_continuous(breaks = brk, labels = function(b) sub("-", "\u2212", format(b))) +
    coord_cartesian(xlim = xr, ylim = c(bottom, top), expand = FALSE, clip = "off") +
    labs(title = if (nzchar(TITLE)) TITLE else NULL,
         x = expression("Gene rank (" * 10^3 * ")"), y = "Enrichment score") +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
          axis.title = element_text(size = FONT_PT, colour = "black"),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"), axis.line.y = element_blank(),
          axis.title.x = element_text(margin = margin(t = 0.8, unit = "mm")),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5,
                                    margin = margin(0, 0, 1.5, 0, "mm")),
          legend.position = if (LEG == "inside") "none" else LEG,
          legend.direction = "vertical", legend.justification = "left",
          # align the key to the figure edge, not to the panel, or the longest row runs off the page
          legend.location = LEG_ALIGN,
          legend.text = element_text(size = KEY_PT, colour = "black", lineheight = 1.0,
                                     margin = margin(l = 0.6, unit = "mm")),
          legend.key.width = unit(2.2, "mm"), legend.key.height = unit(as.numeric(Sys.getenv("LEG_H", if (TWO) "3.6" else "1.9")), "mm"),
          legend.key.spacing.y = unit(0.4, "mm"), legend.margin = margin(0, 0, 0, 0),
          # gap between the key and the plot: the curves peak right at the panel top, so the key needs
          # clear air under it or the two blocks read as one
          legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_GAP", "0.4")), "mm"),
          panel.widths = unit(pw, "mm"), panel.heights = unit(ph, "mm"))
  if (draw_in && any(curves$rank >= bx0 & curves$ES >= by0 & curves$ES <= by1))
    warning("the key touches a curve")
  list(p = p, block_w = block_w, pw = pw)
}

# panel.widths/heights make the panel column fixed, so a first pass on a guessed panel gives the
# overhead (axes, titles, margins) and the real panel is the figure minus that overhead
GUESS_W <- W * 0.7; GUESS_H <- H * 0.6
MX <- as.numeric(Sys.getenv("MARG_X", "2"))
MT <- as.numeric(Sys.getenv("MARG_T", if (LEG == "top") "1" else "3"))
MB <- as.numeric(Sys.getenv("MARG_B", "2"))
MARG <- margin(MT, MX, MB, MX, "mm")
g0 <- panel_geom(build(GUESS_W, GUESS_H)$p + theme(plot.margin = MARG))
b <- build(W - (g0[["fixed_w"]] - GUESS_W), H - (g0[["fixed_h"]] - GUESS_H))
p <- b$p + theme(plot.margin = MARG)
g1 <- panel_geom(p)
leg_w <- local({
  DEV_OPEN(W, H); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); i <- grep("guide-box", g$layout$name)
  if (!length(i)) return(NA_real_)
  max(vapply(i, function(k) grid::convertWidth(grid::grobWidth(g$grobs[[k]]), "mm", valueOnly = TRUE), 0))
})
cat(sprintf("figure %g x %g mm | panel %.2f x %.2f at top %.2f / left %.2f | key block %.2f mm | legend %.2f of %.2f mm available
",
            W, H, g1[["panel_w"]], g1[["panel_h"]], g1[["top"]], g1[["left"]], b$block_w, leg_w, W - 2 * MX))
avail <- if (LEG_ALIGN == "panel") g1[["panel_w"]] else W - 2 * MX
cat(sprintf("key anchored to %s: %.2f of %.2f mm
", LEG_ALIGN, leg_w, avail))
if (!is.na(leg_w) && leg_w > avail) warning("the key is wider than what it is anchored to")
print(st[, .(set = sub("^GOBP_", "", set), NES = round(NES, 2), padj = signif(padj, 2))],
      row.names = FALSE)

name <- sprintf("GSEA_RG7834_three_sets_%gx%gmm_%s_%s_%s", W, H, LEG, LEG_ALIGN, KEY)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = W, height = H, units = "mm", dpi = 600)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = W, height = H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT))
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
