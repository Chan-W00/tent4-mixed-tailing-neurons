# Figure 3: disease / trait enrichment of the dCKO-down genes (Enrichr) as a proper dot plot for a
# narrow column — the same data as the 150 x 40 mm panel, re-laid out (user, 2026-09-29):
#   x       gene ratio (overlap / query size), so the dot panel carries a real, readable axis
#   size    the number of dCKO-down genes in the term
#   colour  -Log10 adjusted P
# This is the usual arrangement of an over-representation dot plot. The earlier version put every
# dot at a fixed x, which left the "panel" 3-4 mm wide with no axis at all, and hung both legends
# under the plot where the colour bar and its title collided.
#
# The two libraries are stacked and EVERY facet draws its own x axis (facet_wrap(axes = "all_x")),
# so neither panel is read off the other's; the x scale itself is shared so the two stay
# comparable. Legends go on the right, stacked, where they cannot overlap the plot.
#
# Long term names wrap to two lines: insisting on one line cost ~37 mm of the figure width and left
# almost nothing for the dots.
#
# Data (read only): Disease_GO_co-down_50pct_-0.5_30-500/..._30-500.xlsx, one sheet per library.
# Top N terms per library by adjusted P.
#
# Two things about this export that are easy to get wrong:
#  - Enrichr does not report the query size, so it is solved from the odds ratios (see QUERY).
#  - Excel turned many "hits/set" overlaps into dates; they are read back from the serial.
# Odds ratio is deliberately NOT used for the dots: in this result it tracks 1/(gene-set size)
# (log-log r = -0.95), so the weakest terms would get the biggest dots.
#
# Usage: Rscript disease_enrichment_tall.R [width_mm] [height_mm]
#   env: TOP_N, TERM_PT, LABEL_MM, SIZE (count|ratio|or|off), SCALE_REF, DOT_MM
# Output: png (600 dpi), svg, pdf (PDF from the SVG).
suppressPackageStartupMessages({ library(ggplot2); library(readxl) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive v17 2026-10-23: input dir = this panel's data/ (was ../raw, which does not exist here),
# output dir = this panel's _rebuild/ (was code/rebuilt); both overridable by RAW / REBUILD
RAW <- Sys.getenv("RAW", normalizePath(file.path(HERE, "..", "data"), mustWork = FALSE))
REBUILD <- Sys.getenv("REBUILD", normalizePath(file.path(HERE, "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILD, recursive = TRUE, showWarnings = FALSE)
XLSX <- file.path(RAW, "Disease_GO_co-downregulated_bin_quantile_50pct_-0.5_30-500.xlsx")
OUT  <- REBUILD
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 50)[!is.na(c(args[1], 50))][1]
FIG_H <- c(args[2], 60)[!is.na(c(args[2], 60))][1]
FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; LINE_PT <- 0.5
TERM_PT   <- as.numeric(Sys.getenv("TERM_PT", "5.5"))
TOP_N     <- as.numeric(Sys.getenv("TOP_N", "10"))
LABEL_MM  <- as.numeric(Sys.getenv("LABEL_MM", "19"))   # term column; names wrap to fit it
SIZE      <- Sys.getenv("SIZE", "count")                # count | ratio | or | off
SCALE_REF <- Sys.getenv("SCALE_REF", "10")              # take the scales from the top-N ranking
DOT_MM    <- as.numeric(Sys.getenv("DOT_MM", "1.4"))    # dot size when SIZE=off
# X_SCALE=shared keeps one gene-ratio scale for both libraries (comparable, but ClinVar's dots then
# crowd into the left fifth of the panel); =free gives each library its own range and uses the whole
# panel width. Gene ratios from two different databases are not really comparable, so free is
# defensible - but it has to be said in the legend.
X_SCALE   <- Sys.getenv("X_SCALE", "free")
# gap between the plot and the legend column; it comes straight out of the dot panel's width
LEG_GAP   <- as.numeric(Sys.getenv("LEG_GAP", "3"))
# the library name is centred on its dot panel (hjust 0.5); strip.clip is off because "ClinVar
# 2025" is a millimetre wider than the panel and would otherwise be cut
STRIP_HJUST <- as.numeric(Sys.getenv("STRIP_HJUST", "0.5"))
SIZE_RANGE <- c(0.5, 2.0)
SHEETS <- c("DisGeNET", "ClinVar 2025")
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)

sheets <- intersect(SHEETS, excel_sheets(XLSX))
sentence_case <- function(x) ifelse(x == toupper(x), paste0(substr(x, 1, 1), tolower(substring(x, 2))), x)
# Term names are printed as the database gives them; no abbreviating (user, 2026-09-29). One term
# is far longer than the rest - "Developmental and epileptic encephalopathy" is 35.1 mm at 5.5 pt
# against 21.8 mm for the next - so that one wraps to two lines and the row height has to allow it.
# SHORTEN is left here empty as the place to put a rename if one is ever agreed.
SHORTEN <- character(0)
shorten <- function(x) ifelse(x %in% names(SHORTEN), SHORTEN[x], x)

text_w_mm <- function(x, ps = TERM_PT) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 72)
  on.exit(dev.off()); par(family = FONT, ps = ps)
  vapply(x, function(z) strwidth(z, units = "inches") * 25.4, 0, USE.NAMES = FALSE)
}
# How many x-axis labels fit: the panel is ~13 mm, so three "0.025"-style labels run together.
# PANEL_W is filled in after the first measure, then the plot is built again.
PANEL_W <- NA_real_
fit_breaks <- function(l) {
  d <- diff(l) / (1 + 2 * 0.12); lim <- c(l[1] + 0.12 * d, l[2] - 0.12 * d)
  last <- scales::breaks_extended(2)(lim)
  for (n in 3:2) {
    b <- scales::breaks_extended(n)(lim); b <- b[b >= l[1] & b <= l[2]]
    if (!length(b)) next
    last <- b
    if (is.na(PANEL_W)) return(b)
    w <- sum(text_w_mm(format(b, trim = TRUE, drop0trailing = TRUE))) + (length(b) - 1) * 1.2
    if (w <= PANEL_W) return(b)
  }
  last
}
wrap_mm <- function(s, max_mm) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 100, height = 100, units = "mm", res = 72)
  on.exit(dev.off()); par(family = FONT, ps = TERM_PT)
  wmm <- function(t) strwidth(t, units = "inches") * 25.4
  vapply(s, function(one) {
    words <- strsplit(one, " ")[[1]]; lines <- character(0); cur <- ""
    for (wd in words) { try <- if (cur == "") wd else paste(cur, wd)
      if (wmm(try) > max_mm && cur != "") { lines <- c(lines, cur); cur <- wd } else cur <- try }
    paste(c(lines, cur), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

# Excel turned some "hits/set" overlaps into dates ("4/9" -> 2026-04-09, stored as 46121). The
# month and day are the two numbers, and hits <= set, so they read straight back.
parse_overlap <- function(x) {
  x <- as.character(x)
  hits <- setn <- rep(NA_real_, length(x))
  ok <- grepl("^[0-9]+/[0-9]+$", x)
  hits[ok] <- as.numeric(sub("/.*", "", x[ok])); setn[ok] <- as.numeric(sub(".*/", "", x[ok]))
  num <- !ok & grepl("^[0-9]+([.][0-9]+)?$", x)
  if (any(num)) {
    dt <- as.Date(as.numeric(x[num]), origin = "1899-12-30")
    hits[num] <- as.numeric(format(dt, "%m")); setn[num] <- as.numeric(format(dt, "%d"))
  }
  list(hits = hits, setn = setn, repaired = sum(num))
}
REPAIRED <- 0
read_sheet <- function(s, n = Inf) {
  d <- as.data.frame(suppressMessages(read_excel(XLSX, sheet = s)))
  d <- d[order(d$`Adjusted P-value`), ]
  if (is.finite(n)) d <- d[seq_len(min(n, nrow(d))), ]
  ov <- parse_overlap(d$Overlap)
  REPAIRED <<- REPAIRED + ov$repaired
  data.frame(lib = s, term = shorten(sentence_case(d$Term)), nl = -log10(pmax(d$`Adjusted P-value`, 1e-300)),
             OR = as.numeric(d$`Odds Ratio`), hits = ov$hits, setn = ov$setn)
}

full <- do.call(rbind, lapply(sheets, read_sheet))
cat(sprintf("read %d terms; repaired %d date-mangled Overlap cells\n", nrow(full), REPAIRED))
# Enrichr's export has no query size, but its odds ratio does:
#   OR = a(N - m - q + a) / ((q - a)(m - a))   a = overlap, m = term size, q = query, N = background
QUERY <- local({
  z <- full[complete.cases(full[, c("hits", "setn", "OR")]) & full$hits > 0 & full$OR > 0, ]
  f <- function(p) sum((log(z$hits * (p[2] - z$setn - p[1] + z$hits) /
                            ((p[1] - z$hits) * (z$setn - z$hits))) - log(z$OR))^2)
  fit <- optim(c(500, 20000), f, method = "L-BFGS-B",
               lower = c(max(z$hits) + 1, 5000), upper = c(20000, 60000))
  cat(sprintf("query size solved from %d terms: %.0f genes (background %.0f, residual %.2g)\n",
              nrow(z), fit$par[1], fit$par[2], fit$value))
  if (fit$value > 1e-3) warning("the query size does not fit the odds ratios - check Overlap")
  round(fit$par[1])
})

top <- function(n) { x <- do.call(rbind, lapply(sheets, read_sheet, n = n)); x$ratio <- x$hits / QUERY; x }
all <- top(TOP_N)
ref <- if (SCALE_REF == "fit") all else top(as.numeric(SCALE_REF))
q_lim  <- range(ref$nl)
sz_lim <- switch(SIZE, count = range(ref$hits), ratio = range(ref$ratio), range(ref$OR))
# breaks must lie inside the limits or the guide silently drops the label
in_lim <- function(lim, n = 3) function(x) {
  b <- scales::breaks_pretty(n)(lim); b <- b[b >= lim[1] & b <= lim[2]]
  if (length(b) < 2) b <- signif(seq(lim[1], lim[2], length.out = 3), 2)
  b
}

build <- function(label_mm) {
  d <- all
  d$id <- factor(paste(d$lib, d$term, sep = "|"), levels = rev(paste(d$lib, d$term, sep = "|")))
  labs_v <- setNames(wrap_mm(d$term, label_mm), as.character(d$id))
  d$lib <- factor(d$lib, levels = sheets)
  xr <- range(d$ratio); pad <- diff(xr) * 0.12
  ggplot(d, aes(ratio, id)) +
    (if (SIZE == "off")
       geom_point(aes(fill = nl), shape = 21, colour = "black", stroke = lw(LINE_PT), size = DOT_MM)
     else geom_point(aes(size = .data[[switch(SIZE, count = "hits", ratio = "ratio", "OR")]],
                         fill = nl), shape = 21, colour = "black", stroke = lw(LINE_PT))) +
    facet_wrap(~ lib, ncol = 1, scales = if (X_SCALE == "free") "free" else "free_y",
               axes = "all_x") +
    scale_fill_viridis_c(option = "viridis", limits = q_lim,
                         name = expression(-"Log"[10]~italic(P)[adj]), breaks = in_lim(q_lim)) +
    (if (SIZE == "off") NULL else
       scale_size_continuous(range = SIZE_RANGE, limits = sz_lim,
                             name = switch(SIZE, count = "Genes", ratio = "Gene ratio", "Odds ratio"),
                             breaks = in_lim(sz_lim))) +
    # breaks_pretty put four labels in a 13 mm panel and they ran together. The breaks function is
    # handed the EXPANDED limits, so it is given the data range back (the 12% padding removed)
    # before extended() picks the breaks - otherwise it works on a wider range and returns more.
    (if (X_SCALE == "free")
       scale_x_continuous(breaks = fit_breaks, expand = expansion(mult = 0.12))
     else scale_x_continuous(limits = c(xr[1] - pad, xr[2] + pad),
                             breaks = scales::breaks_extended(3), expand = c(0, 0))) +
    scale_y_discrete(labels = labs_v, expand = expansion(add = 0.6)) +
    labs(x = "Gene ratio", y = NULL) +
    guides(fill = guide_colourbar(order = 1, theme = theme(
             legend.key.width = unit(1.6, "mm"), legend.key.height = unit(8, "mm"),
             legend.frame = element_rect(colour = "black", linewidth = lw(LINE_PT)))),
           size = guide_legend(order = 2, override.aes = list(fill = "black"))) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(strip.background = element_blank(), strip.clip = "off",
          strip.text = element_text(size = FONT_PT, colour = "black", hjust = STRIP_HJUST,
                                    margin = margin(0, 0, 0.8, 0, "mm")),
          axis.text.y = element_text(size = TERM_PT, colour = "black", lineheight = 0.85),
          axis.text.x = element_text(size = TERM_PT, colour = "black"),
          axis.title.x = element_text(size = FONT_PT, colour = "black",
                                      margin = margin(t = 0.8, unit = "mm")),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(0.8, "mm"),
          panel.grid.major = element_line(colour = "grey90", linewidth = lw(0.25)),
          panel.spacing.y = unit(2.5, "mm"),
          legend.position = "right", legend.box = "vertical", legend.box.just = "left",
          legend.title = element_text(size = LEGEND_PT, colour = "black",
                                      margin = margin(b = 1, unit = "mm")),
          legend.text  = element_text(size = LEGEND_PT, colour = "black",
                                      margin = margin(l = 0.5, unit = "mm")),
          legend.key.size = unit(2.2, "mm"), legend.spacing.y = unit(1.2, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(LEG_GAP, "mm"),
          plot.margin = margin(1, 1, 1, 1, "mm"))
}

measure <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 250, height = 250, units = "mm", res = 72)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(p))
  c(fixed_w = sum(grid::convertWidth(g$widths[grid::unitType(g$widths) != "null"], "mm", valueOnly = TRUE)),
    fixed_h = sum(grid::convertHeight(g$heights[grid::unitType(g$heights) != "null"], "mm", valueOnly = TRUE)))
}

p <- build(LABEL_MM)
m <- measure(p)
PANEL_W <<- FIG_W - m[["fixed_w"]]   # now the axis can choose a label count that fits
p <- build(LABEL_MM)
rows <- nrow(all)
panel_w <- FIG_W - m[["fixed_w"]]
row_mm <- (FIG_H - m[["fixed_h"]]) / rows
lines_max <- max(vapply(strsplit(wrap_mm(all$term, LABEL_MM), "\n"), length, 0L))
need_mm <- lines_max * TERM_PT * 25.4 / 72 * 0.85 + 0.15
cat(sprintf("%g x %g mm | everything but the dots: %.1f mm wide, %.1f mm tall\n",
            FIG_W, FIG_H, m[["fixed_w"]], m[["fixed_h"]]))
cat(sprintf("dot panel %.1f mm wide | %g terms/library -> %.2f mm per row (labels wrap to %d line(s), need %.2f mm)\n",
            panel_w, TOP_N, row_mm, lines_max, need_mm))
if (panel_w < 8) warning(sprintf("the dot panel is only %.1f mm wide - lower LABEL_MM", panel_w))
if (row_mm < need_mm) warning(sprintf("rows are %.2f mm but the labels need %.2f mm - lower TOP_N or TERM_PT",
                                      row_mm, need_mm))

name <- sprintf("Disease_enrichment_CoDown_dot_%gx%gmm_top%g_%sx", FIG_W, FIG_H, TOP_N, X_SCALE)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
cat(sprintf("wrote %s\n", name))
