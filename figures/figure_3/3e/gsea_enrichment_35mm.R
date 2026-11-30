# --- archive copy: every input is read from this archive's own raw/ folder ---
ARCHIVE_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), ".."))
if (!dir.exists(file.path(ARCHIVE_ROOT, "raw"))) ARCHIVE_ROOT <- normalizePath(file.path(ARCHIVE_ROOT, ".."))
RAW <- file.path(ARCHIVE_ROOT, "raw")
# outputs go to code/rebuilt/ so a re-run never overwrites the archived panels
# archive 2026-10-23: default output is now this panel's own _rebuild/ (OUTDIR overrides)
REBUILT <- Sys.getenv("OUTDIR", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILT, recursive = TRUE, showWarnings = FALSE)
# Figure 3: GSEA enrichment plots, Cortex and Hippocampus in one plot per gene set, 35 mm tall.
# Style as the other Figure 3 panels (Arial 7 pt, legend 6 pt, 0.5 pt lines); panel top, height
# and left edge matched to the 35 mm volcano panels so they sit in one row.
# Running enrichment score from fgsea::plotEnrichmentData on the same ranked lists as
# gsea_ctx_hip.R (Cortex.rnk / Hippocampus.rnk); NES and padj are read from GSEA_<tissue>_M5.csv.
# Each tissue has its own gene-hit barcode row under the curves.
# Output: ../png (600 dpi), ../svg, ../pdf (PDF converted from the SVG, same layout).
suppressPackageStartupMessages({ library(ggplot2); library(fgsea); library(data.table) })

# archive 2026-10-23: the archived fgsea results are split over this panel's data/ (.rnk) and stats/ (GSEA_*_M5.csv);
# RNK_DIR / RES_DIR override (point both at ../_rebuild/gsea to use a fresh gsea_ctx_hip.R run)
RNK_DIR <- Sys.getenv("RNK_DIR", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "data")))
RES_DIR <- Sys.getenv("RES_DIR", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "stats")))
OUT  <- REBUILT
GMT  <- Sys.getenv("GMT", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "data", "m5.all.v2025.1.Mm.symbols.gmt")))   # archive 2026-10-23
SETS <- c(GOBP_DENDRITE_DEVELOPMENT        = "Dendrite development",
          GOBP_DENDRITIC_SPINE_DEVELOPMENT = "Dendritic spine development",
          GOBP_POSTSYNAPSE_ORGANIZATION    = "Postsynapse organization")
TISSUE_COL <- c(Cortex = "#7B2CBF", Hippocampus = "#8FC1D2")

FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; LINE_PT <- 0.5; SIZE_MM <- 35
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)

pathways <- gmtPathways(GMT)[names(SETS)]
ranks <- lapply(c(Cortex = "Cortex", Hippocampus = "Hippocampus"), function(t) {
  d <- fread(file.path(RNK_DIR, paste0(t, ".rnk")), header = FALSE)
  setNames(d$V2, d$V1)
})
res <- lapply(names(ranks), function(t) fread(file.path(RES_DIR, sprintf("GSEA_%s_M5.csv", t)))[pathway %in% names(SETS)])
names(res) <- names(ranks)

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

# ---- geometry matched to the volcano panels (measured with ragg, as the PNG / SVG output) ----
DEV_OPEN <- function(w, h) ragg::agg_png(tempfile(fileext = ".png"), width = w, height = h, units = "mm", res = 600)
panel_geom <- function(p, w = SIZE_MM, h = SIZE_MM) {
  DEV_OPEN(w, h); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  hn <- grid::unitType(g$heights) == "null"; wn <- grid::unitType(g$widths) == "null"
  hh <- grid::convertHeight(g$heights, "mm", valueOnly = TRUE)
  ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)
  hh[hn] <- (h - sum(hh[!hn])) / sum(hn); ww[wn] <- (w - sum(ww[!wn])) / sum(wn)
  c(top = sum(hh[seq_len(pl$t - 1)]), panel_h = sum(hh[pl$t:pl$b]),
    left = sum(ww[seq_len(pl$l - 1)]), panel_w = sum(ww[pl$l:pl$r]), fixed_w = sum(ww[!wn]))
}
volcano_ref <- ggplot(data.frame(x = c(-2.5, 2.5), y = c(0, 200)), aes(x, y)) + geom_blank() +
  scale_x_continuous(breaks = -2:2) + scale_y_continuous(breaks = c(0, 100, 200)) +
  labs(title = "Cortex", x = expression("Log"[2]*"FC (dCKO/WT)"), y = expression(-"Log"[10]~italic(p)[adj])) +
  base_theme() + theme(plot.margin = margin(3, 2, 2, 2, "mm"))
REF <- panel_geom(volcano_ref)

# ---- one plot per gene set ----
fmt_p <- function(p) {                                   # 4.6e-08 -> "4.6e−8" (typographic minus)
  f <- formatC(p, format = "e", digits = 1)             # rounds the mantissa first (no "10.0e-8")
  m <- sub("e.*", "", f); e <- as.integer(sub(".*e", "", f))
  sprintf("%se−%d", m, -e)
}
text_w_mm <- function(s, ps = LEGEND_PT) {
  DEV_OPEN(50, 50); on.exit(dev.off()); par(family = FONT, ps = ps)
  strwidth(s, units = "inches") * 25.4
}
ROW_MM <- LEGEND_PT * 25.4 / 72 * 1.25                  # stats block line height
KEY_MM <- 2; KEY_GAP_MM <- 0.6; PAD_MM <- 0.6           # colour key, gap to text, block inset

set_data <- function(set_id) {
  e <- lapply(names(ranks), function(t) plotEnrichmentData(pathways[[set_id]], ranks[[t]]))
  names(e) <- names(ranks)
  list(curves = rbindlist(lapply(names(e), function(t) data.table(tissue = t, rank = e[[t]]$curve$rank, ES = e[[t]]$curve$ES))),
       ticks  = rbindlist(lapply(names(e), function(t) data.table(tissue = t, rank = e[[t]]$ticks$rank))),
       stats  = rbindlist(lapply(names(e), function(t) res[[t]][pathway == set_id, .(tissue = t, NES, padj)])))
}

# builds the plot for one gene set on a panel of pw x ph mm; returns the ggplot
build_set <- function(set_id, pw, ph, title = TRUE, x_title = TRUE, y_title = TRUE) {
  dd <- set_data(set_id); curves <- dd$curves; ticks <- dd$ticks; st <- dd$stats
  n_max <- max(sapply(ranks, length))
  xr <- c(-0.02, 1.02) * n_max
  es_min <- min(curves$ES, 0); es_max <- max(curves$ES, 0)
  st[, txt := sprintf("%s (%s)", sub("-", "\u2212", formatC(NES, format = "f", digits = 2)), fmt_p(padj))]
  # stats block, top right under the zero line: one row per tissue (colour key, NES (padj));
  # the format "NES (padj)" is given in the figure legend
  block_w <- max(text_w_mm(st$txt)) + KEY_MM + KEY_GAP_MM
  block_h <- ROW_MM * nrow(st)
  bar_mm <- 1.2; bar_gap_mm <- 0.5                      # barcode rows (mm)
  bars_mm <- nrow(st) * (bar_mm + bar_gap_mm) + bar_gap_mm
  # block starts just under the zero line; if it would touch a curve, the top of the y range
  # is raised and the block moves up into that headroom
  for (top in seq(es_max + 0.02, es_max + 3, by = 0.01)) {
    es_mm <- ph - bars_mm                               # mm for the enrichment-score range
    sy <- es_mm / (top - es_min); sx <- pw / diff(xr)   # mm per data unit
    bx0 <- xr[2] - (block_w + PAD_MM) / sx
    by1 <- if (top > es_max + 0.021) top - PAD_MM / sy else -0.8 / sy
    by0 <- by1 - block_h / sy
    inside <- curves$rank >= bx0 & curves$ES >= by0 - 0.4 / sy & curves$ES <= by1 + 0.4 / sy
    if (!any(inside)) break
  }
  bottom <- es_min - bars_mm / sy
  ticks[, row := match(tissue, names(ranks))]
  ticks[, `:=`(y1 = es_min - (bar_gap_mm + (row - 1) * (bar_mm + bar_gap_mm)) / sy)]
  ticks[, y0 := y1 - bar_mm / sy]
  frames <- ticks[, .(y0 = y0[1], y1 = y1[1]), by = tissue]
  # stats block: header + one row per tissue (colour key, NES, padj)
  rows <- data.table(y = by1 - (seq_len(nrow(st)) - 0.5) * ROW_MM / sy,
                     lab = sprintf("'%s'", st$txt), tissue = st$tissue)
  tx <- bx0 + PAD_MM / sx * 0                           # text left edge
  keys <- rows[!is.na(tissue)]
  brk <- pretty(c(es_min, es_max), n = 3); brk <- brk[brk >= es_min - 1e-9 & brk <= max(es_max, 0) + 1e-9]

  p <- ggplot() +
    geom_hline(yintercept = 0, linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
    geom_line(data = curves, aes(rank, ES, colour = tissue), linewidth = lw(0.75)) +
    geom_segment(data = ticks, aes(x = rank, xend = rank, y = y0, yend = y1, colour = tissue),
                 linewidth = lw(0.1)) +
    geom_rect(data = frames, aes(xmin = 0, xmax = n_max, ymin = y0, ymax = y1), inherit.aes = FALSE,
              fill = NA, colour = "black", linewidth = lw(LINE_PT)) +
    geom_segment(data = keys, aes(x = tx, xend = tx + KEY_MM / sx, y = y, yend = y, colour = tissue),
                 linewidth = lw(0.75)) +
    geom_text(data = rows, aes(x = tx + ifelse(is.na(tissue), 0, (KEY_MM + KEY_GAP_MM) / sx), y = y, label = lab),
              parse = TRUE, hjust = 0, vjust = 0.5, family = FONT, size = pt(LEGEND_PT)) +
    annotate("segment", x = -Inf, xend = -Inf, y = es_min, yend = max(brk), linewidth = lw(LINE_PT)) +
    scale_colour_manual(values = TISSUE_COL, guide = "none") +
    scale_x_continuous(breaks = c(0, 10000, 20000), labels = c("0", "10", "20")) +
    scale_y_continuous(breaks = brk, labels = function(b) sub("-", "\u2212", format(b))) +
    coord_cartesian(xlim = xr, ylim = c(bottom, top), expand = FALSE, clip = "off") +
    labs(title = if (title) SETS[[set_id]] else NULL,
         x = if (x_title) expression("Gene rank (" * 10^3 * ")") else NULL,
         y = if (y_title) "Enrichment score" else NULL) +
    base_theme() +
    theme(axis.line.y = element_blank(), plot.title.position = "plot",
          panel.widths = unit(pw, "mm"), panel.heights = unit(ph, "mm"))
  if (any(curves$rank >= bx0 & curves$ES >= by0 & curves$ES <= by1)) warning(set_id, ": stats block touches a curve")
  p
}

save_fig <- function(p, name, w, h) {
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 600)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = w, height = h, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT))
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
}

# single plots, 35 x 35 mm, panel top / height / left as the volcano; width filled to 35 mm
for (set_id in names(SETS)) {
  p <- build_set(set_id, REF[["panel_w"]], REF[["panel_h"]]) + theme(plot.margin = margin(3, 0, 2, 0, "mm"))
  g0 <- panel_geom(p)
  left <- REF[["left"]] - g0[["left"]]
  p <- p + theme(plot.margin = margin(3, SIZE_MM - g0[["fixed_w"]] - left, 2, left, "mm"))
  g1 <- panel_geom(p)
  cat(sprintf("%-34s 35 x 35 mm: panel %.2f x %.2f mm at top %.3f / left %.3f (volcano %.3f / %.3f), width %.2f\n",
              set_id, REF[["panel_w"]], REF[["panel_h"]], g1[["top"]], g1[["left"]], REF[["top"]], REF[["left"]], g1[["fixed_w"]]))
  save_fig(p, sprintf("GSEA_%s_35mm", sub("^GOBP_", "", set_id)), SIZE_MM, SIZE_MM)
}

# ---- combined figure, 74 x 40 mm: the three gene sets side by side (facets), one y range and
# shared axis titles. Above each panel (under the gene set name) a black table:
#            CTX     HIP
#   NES      -2.18   -1.98
#   p_adj    1e-12   1e-7
# Tissue legend (CTX / HIP line keys, two rows) inside the first panel, lower left, where no
# curve runs (checked). Hippocampus is dark grey: teal means "up" in the other Figure 3 panels.
COMB_W <- 74; COMB_H <- 40
COMB_COL <- c(Cortex = "#233A6E", Hippocampus = "#BFA57E")   # navy / khaki: tissue colours, colour-blind safe
TISSUE_ABBR <- c(Cortex = "CTX", Hippocampus = "HIP")
TABLE_GAP_MM <- 0.5                                      # table <-> panel top
N_TAB_ROWS <- 3
TABLE_PT <- 5.5                                          # NES / padj table text (legend stays LEGEND_PT)
TABLE_ROW_MM <- TABLE_PT * 25.4 / 72 * 1.25
comb_theme <- function() base_theme() + theme(
  axis.line.y = element_blank(),
  strip.background = element_blank(),
  # the strip's bottom margin leaves room for the table drawn above each panel
  strip.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9,
                            margin = margin(0, 0, TABLE_ROW_MM * N_TAB_ROWS + TABLE_GAP_MM + 0.6, 0, "mm")),
  panel.spacing.x = unit(2.5, "mm"),
  axis.title.x = element_text(margin = margin(t = 0.8, unit = "mm")),
  legend.position = "none",
  plot.margin = margin(0.5, 1, 0.5, 1, "mm"))

fmt_p1 <- function(p) {                                  # one significant digit: 1.1e-12 -> "1e−12"
  f <- formatC(p, format = "e", digits = 0)
  sprintf("%se\u2212%d", sub("e.*", "", f), -as.integer(sub(".*e", "", f)))
}
fmt_nes <- function(x) sub("-", "\u2212", formatC(x, format = "f", digits = 2))

build_combined <- function(pw, ph) {
  n_max <- max(sapply(ranks, length)); xr <- c(-0.02, 1.02) * n_max; sx <- pw / diff(xr)
  dd <- lapply(names(SETS), set_data); names(dd) <- names(SETS)
  strip_lab <- setNames(c("Dendrite\ndevelopment", "Dendritic spine\ndevelopment", "Postsynapse\norganization"), names(SETS))
  es_min <- min(sapply(dd, function(x) min(x$curves$ES, 0)))
  es_max <- max(sapply(dd, function(x) max(x$curves$ES, 0)))
  bar_mm <- 1.2; bar_gap_mm <- 0.5; bars_mm <- length(ranks) * (bar_mm + bar_gap_mm) + bar_gap_mm
  top <- es_max + 0.02
  sy <- (ph - bars_mm) / (top - es_min)

  # table geometry (mm): label column + one right-aligned value column per tissue
  vals <- rbindlist(lapply(names(dd), function(id) dd[[id]]$stats[, .(set_id = id, tissue, nes = fmt_nes(NES), p = fmt_p1(padj))]))
  lab_w <- max(text_w_mm(c("NES", "padj"), TABLE_PT))
  col_w <- sapply(names(ranks), function(t) max(text_w_mm(c(TISSUE_ABBR[[t]], vals[tissue == t, nes], vals[tissue == t, p]), TABLE_PT)))
  GAP <- 1.2
  bx0 <- xr[1] + 0.3 / sx
  col_right <- bx0 + (lab_w + cumsum(GAP + col_w)) / sx
  by1 <- top + (TABLE_ROW_MM * N_TAB_ROWS + TABLE_GAP_MM) / sy    # table top, above the panel
  y_row <- by1 - (seq_len(N_TAB_ROWS) - 0.5) * TABLE_ROW_MM / sy

  lab_set <- function(x, id) { x[, set := factor(strip_lab[[id]], strip_lab)]; x }
  curves <- rbindlist(lapply(names(dd), function(id) lab_set(copy(dd[[id]]$curves), id)))
  ticks  <- rbindlist(lapply(names(dd), function(id) lab_set(copy(dd[[id]]$ticks), id)))
  ticks[, row := match(tissue, names(ranks))]
  ticks[, y1 := es_min - (bar_gap_mm + (row - 1) * (bar_mm + bar_gap_mm)) / sy]
  ticks[, y0 := y1 - bar_mm / sy]
  frames <- ticks[, .(y0 = y0[1], y1 = y1[1]), by = .(set, tissue)]
  bottom <- es_min - bars_mm / sy

  heads <- rbindlist(lapply(names(dd), function(id) lab_set(data.table(
    lab = c("NES", "italic(p)[adj]"), x = bx0, y = y_row[2:3]), id)))
  cells <- rbindlist(lapply(names(dd), function(id) {
    v <- vals[set_id == id]
    xcol <- col_right[match(v$tissue, names(ranks))]
    lab_set(rbind(data.table(lab = TISSUE_ABBR[v$tissue], x = xcol, y = y_row[1]),
                  data.table(lab = v$nes, x = xcol, y = y_row[2]),
                  data.table(lab = v$p,   x = xcol, y = y_row[3])), id)
  }))

  # legend in the first panel, lower left: two rows (line key + CTX / HIP)
  KEY <- 2.0; LEG_ROW <- ROW_MM; lx0 <- xr[1] + 0.8 / sx
  ly <- es_min + (c(2, 1) - 0.5) * LEG_ROW / sy + 0.4 / sy
  leg <- lab_set(data.table(tissue = names(ranks), x0 = lx0, x1 = lx0 + KEY / sx, y = ly,
                            lab = TISSUE_ABBR[names(ranks)], tx = lx0 + (KEY + 0.6) / sx), names(SETS)[1])
  leg_w <- KEY + 0.6 + max(text_w_mm(TISSUE_ABBR))
  c1 <- dd[[1]]$curves
  box_hit <- c1$rank <= lx0 + (leg_w + 0.4) / sx & c1$ES <= max(ly) + (LEG_ROW / 2 + 0.4) / sy
  if (any(box_hit)) warning("legend touches a curve in the first panel")

  brk <- pretty(c(es_min, es_max), n = 3); brk <- brk[brk >= es_min - 1e-9 & brk <= max(es_max, 0) + 1e-9]

  ggplot() +
    geom_hline(yintercept = 0, linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
    geom_line(data = curves, aes(rank, ES, colour = tissue), linewidth = lw(0.75)) +
    geom_segment(data = ticks, aes(x = rank, xend = rank, y = y0, yend = y1, colour = tissue), linewidth = lw(0.1)) +
    geom_rect(data = frames, aes(xmin = 0, xmax = n_max, ymin = y0, ymax = y1), inherit.aes = FALSE,
              fill = NA, colour = "black", linewidth = lw(LINE_PT)) +
    geom_text(data = heads, aes(x = x, y = y, label = lab), parse = TRUE, hjust = 0, vjust = 0.5,
              family = FONT, size = pt(TABLE_PT)) +
    geom_text(data = cells, aes(x = x, y = y, label = lab), hjust = 1, vjust = 0.5,
              family = FONT, size = pt(TABLE_PT)) +
    geom_segment(data = leg, aes(x = x0, xend = x1, y = y, yend = y, colour = tissue), linewidth = lw(0.75)) +
    geom_text(data = leg, aes(x = tx, y = y, label = lab), hjust = 0, vjust = 0.5, family = FONT, size = pt(LEGEND_PT)) +
    annotate("segment", x = -Inf, xend = -Inf, y = es_min, yend = max(brk), linewidth = lw(LINE_PT)) +
    facet_wrap(~ set, nrow = 1) +
    scale_colour_manual(values = COMB_COL, guide = "none") +
    scale_x_continuous(breaks = c(0, 10000, 20000), labels = c("0", "10", "20")) +
    scale_y_continuous(breaks = brk, labels = function(b) sub("-", "\u2212", format(b))) +
    coord_cartesian(xlim = xr, ylim = c(bottom, top), expand = FALSE, clip = "off") +
    labs(x = expression("Gene rank (" * 10^3 * ")"), y = "Enrichment score") +
    comb_theme()
}

# panel size of the facet layout (null units filled), then draw with that size
facet_panel_mm <- function(p) {
  DEV_OPEN(COMB_W, COMB_H); on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p))
  ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE); hh <- grid::convertHeight(g$heights, "mm", valueOnly = TRUE)
  wn <- grid::unitType(g$widths) == "null"; hn <- grid::unitType(g$heights) == "null"
  c(w = (COMB_W - sum(ww[!wn])) / sum(wn), h = (COMB_H - sum(hh[!hn])) / sum(hn))
}
pc <- build_combined(20, 15)
for (i in 1:3) { ps <- facet_panel_mm(pc); pc <- build_combined(ps[["w"]], ps[["h"]]) }
cat(sprintf("combined %d x %d mm: panels %.2f x %.2f mm\n", COMB_W, COMB_H, ps[["w"]], ps[["h"]]))
save_fig(pc, sprintf("GSEA_dendrite_spine_postsynapse_combined_%dx%dmm", COMB_W, COMB_H), COMB_W, COMB_H)
