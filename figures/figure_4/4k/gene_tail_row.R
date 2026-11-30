# ADOPTED (user, 2026-10-16; "reads" one-line y titles, panels 6.94 mm, block gap 6 mm, 3.1 mm outer margins): GENES=Ddn,Kifc2,Ncdn,Psd,Git1,Ppp1r9b FIG4_OUT=<tail>/rebuilt_vM35 STAR_PT=3.6 GRID_XB=1 GRID_W=154.6 GRID_PW=6.94 GRID_GAP=6 GRID_H=50 GRID_GY=0.5 TRIM_T=1 NAME_DN=0 TRIM_B=1 SOLO_W=46 Rscript gene_tail_row.R
#   -> DRS_tail_profile_grid_xbottom_Ddn-Kifc2-Ncdn-Git1-Thra-Psd_154.6x50mm (also rewrites the six 46-mm per-gene files; the user deleted those - remove again after a rerun)
# Figure 4L-N as ONE row, 154.6 mm wide (user, 2026-10-10): Ddn | Kifc2 | Ncdn, three panels each (MixT+ transcripts,
# G-frequency, tail length), plus Ranbp1 (N) as a separate block drawn with the same panel width; every gene is also
# written as its own file (K, L, M, N), the panel width the same as in the row.
# gene_tail_profile.R (this folder) is evaluated up to `panels`, so the data, statistics and styling are its own;
# changed here only:
#   - height 35 -> 31.6 mm: the empty bottom is cut (FIG_H and BOTTOM_M both -3.4 mm, the drawing does not move);
#     1.3 mm empty above the gene names and below the x labels
#   - the Figure 4 left margins (y axis at 10.12 mm of a 24-mm cell) are dropped; ONE panel width for all genes is
#     solved so the row is exactly ROW_W, with NO outer margin (the drawing itself spans the full 154.6 mm),
#     4 mm between genes and 1 mm between the panels of a gene
#   - stars 5 pt (6 pt is wider than a ~8-mm panel and ran into the y axis)
# Each panel is printed in its own cell, as gene_tail_profile.R's draw_row() does.
# Usage: Rscript drs/gene_tail_row.R      output png|svg|pdf/Fig4KLM_DRS_tail_profile_154.6x31.6mm and Fig4N_...
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- dirname(HERE)
OUT <- Sys.getenv("FIG4_OUT", file.path(ROOT, "_rebuild"))   # archive: default <panel>/_rebuild (was ROOT). working copy (Figure_4_claude/tail_profiles): outputs next to code/
ROW_W <- as.numeric(Sys.getenv("ROW_W", "154.6")); TRIM <- 3.4
SIDE <- 2.0      # each side of a gene boundary inside the row (4 mm between genes), mm
COL_GAP <- 1.0   # between the three panels of a gene, mm
# working copy (user, 2026-10-11): the six heatmap genes, one file each, every file FILE_W mm wide
GENES6 <- strsplit(Sys.getenv("GENES", "Ddn,Kifc2,Ncdn,Git1,Thra,Psd"), ",")[[1]]
ROW <- setNames(GENES6, GENES6); EXTRA <- character(0)
FILE_W <- as.numeric(Sys.getenv("FILE_W", "46"))
Sys.setenv(FIG4_OUT = file.path(tempdir(), "fig4_row"), BOTTOM_M = as.character(8.04 - TRIM))   # nothing written here
for (d in c("png", "svg", "pdf")) dir.create(file.path(OUT, d), showWarnings = FALSE, recursive = TRUE)
src <- readLines(file.path(HERE, "gene_tail_profile.R")); src <- src[seq_len(grep("^panels <- list", src))]
i <- grep("^FIG_W <- 24; FIG_H <- 35$", src); stopifnot(length(i) == 1)
src[i] <- sprintf("FIG_W <- 24; FIG_H <- %s", 35 - TRIM)
j <- grep("STAR_PT <- 6$", src); stopifnot(length(j) == 1); src[j] <- sub("STAR_PT <- 6$", sprintf("STAR_PT <- %s", Sys.getenv("STAR_PT", "4.2")), src[j])   # 46-mm files: 4.2 pt (5 pt ran past the ~6-mm panels)
ENV <- lapply(c(ROW, EXTRA), function(g) {
  e <- new.env(); e$commandArgs <- function(...) if (isTRUE(list(...)$trailingOnly)) g else
    c(paste0("--file=", file.path(HERE, "gene_tail_profile.R")))
  suppressMessages(eval(parse(text = src), envir = e))
  # bar panels: round y breaks (0 / 5 / 10 instead of 0 / 2.5 / ... / 12.5, whose labels widened Thra and narrowed
  # every panel); limits and expansion as gene_tail_profile.R
  for (k in 1:2) { lim <- e$panels[[k]]$scales$get_scales("y")$limits
    e$panels[[k]] <- suppressMessages(e$panels[[k]] + scale_y_continuous(limits = lim, expand = c(0, 0),
      breaks = function(l) { b <- scales::breaks_pretty(3)(l); b[b <= l[2]] })) }
  # SHORT_Y=1 (user, 2026-10-11): y titles longer than the 16-mm panels ran past the axes; short forms, full names in
  # the legend (MixT+ transcripts 21.6 mm -> "MixT+ (%)" 9.5 mm; G-frequency 18.1 mm -> "G-freq. (%)" 12.2 mm)
  # Y_TITLES=two (user, 2026-10-11: the short forms lose the meaning): full names on two lines, each line shorter than
  # the 16-mm panel ("transcripts (%)" 15.9 mm, "G-frequency" 13.6 mm); tail length stays one line (15.5 mm)
  YT <- Sys.getenv("Y_TITLES", "reads")
  # Y_TITLES=reads (default, user 2026-10-16: "reads" everywhere in Figure 4 - one DRS read is one RNA molecule):
  # one line each, like "Tail length (nt)" (MixT+ reads 16.0 mm, G+ reads 14.3 mm, tail length 15.5 mm at 7 pt)
  if (YT == "reads") {
    e$panels[[1]] <- e$panels[[1]] + labs(y = "MixT<sup>+</sup> reads (%)")
    e$panels[[2]] <- e$panels[[2]] + labs(y = "G<sup>+</sup> reads (%)") }
  if (YT == "short") {
    e$panels[[1]] <- e$panels[[1]] + labs(y = "MixT<sup>+</sup> (%)")
    e$panels[[2]] <- e$panels[[2]] + labs(y = "G-freq. (%)") }
  if (YT == "two") {
    e$panels[[1]] <- e$panels[[1]] + labs(y = "MixT<sup>+</sup><br>transcripts (%)")
    e$panels[[2]] <- e$panels[[2]] + labs(y = Sys.getenv("G_YTITLE", "G<sup>+</sup><br>transcripts (%)"))   # user 2026-10-16: as the MixT+ title and Fig 4H;
    # two lines cost ~1 mm of every panel width at 154.6 mm (6.94 -> 5.88 mm); G_YTITLE="G<sup>+</sup> (%)" keeps 6.94
    # two-line titles: a little more line spacing (the g/q descenders touched "(%)") and 0.8 mm to the tick labels
    for (k in 1:2) e$panels[[k]] <- e$panels[[k]] + theme(axis.title.y = ggtext::element_markdown(angle = 90, halign = 0.5,
      family = e$FONT, size = e$FONT_PT, colour = "black", lineheight = 1.15, margin = margin(r = 0.8, unit = "mm"))) }
  # TAIL_BRK=<n> (user, 2026-11-09): the tail panel keeps ggplot's default breaks, which pile up
  # once the panel is ~8 mm tall (Ddn showed 0/100/200/300/400 overlapping). Same rule as the bars.
  if (nzchar(Sys.getenv("TAIL_BRK", "")))
    e$panels[[3]] <- suppressMessages(e$panels[[3]] + scale_y_continuous(
      breaks = function(l) { b <- scales::breaks_pretty(as.numeric(Sys.getenv("TAIL_BRK")))(l); b[b <= l[2]] }))
  # SHARE_YT=1 (user, 2026-11-09, trying six genes in one row): only the first gene keeps the y
  # titles; the others lose the title and its width. Each gene keeps its OWN axis and ticks
  # ([[shared-axes-meaning]]: sharing means the TITLE, not the scale).
  if (Sys.getenv("SHARE_YT", "0") == "1" && g != GENES6[1])
    for (k in seq_along(e$panels)) e$panels[[k]] <- e$panels[[k]] + theme(axis.title.y = element_blank())
  e })
H <- ENV[[1]]$FIG_H; FONT <- ENV[[1]]$FONT

# a gene block's panels with the given outer margins (left of its first, right of its last panel)
panels_of <- function(key, pw, left, right) {
  e <- ENV[[key]]; pl <- e$panels; n <- length(pl)
  for (k in seq_len(n)) pl[[k]] <- pl[[k]] + theme(panel.widths = unit(pw, "mm"),
    plot.background = element_blank(),
    plot.margin = margin(e$TOP_M, if (k < n) COL_GAP else right, e$BOTTOM_M, if (k == 1) left else 0, "mm"))
  pl
}
widths_of <- function(pl) vapply(pl, function(p) sum(grid::convertWidth(ggplotGrob(p)$widths, "mm", TRUE)), 0)
row_sides <- function(j, n) c(if (j == 1) 0 else SIDE, if (j == n) 0 else SIDE)
row_width <- function(pw) sum(vapply(seq_along(ROW), function(j) {
  s <- row_sides(j, length(ROW)); sum(widths_of(panels_of(names(ROW)[j], pw, s[1], s[2]))) }, 0))
ragg::agg_png(tempfile(fileext = ".png"), width = 200, height = 100, units = "mm", res = 72)
# SOLO_W=<mm>: solve the panel width from the single-gene files instead - the widest of K-M is SOLO_W; the row file is
# then not written (its width would no longer be ROW_W)
SOLO_TARGET <- suppressWarnings(as.numeric(Sys.getenv("SOLO_W", NA)))
solo_max <- function(pw) max(vapply(names(ROW), function(key) sum(widths_of(panels_of(key, pw, 0, 0))), 0))
fit <- if (is.na(SOLO_TARGET)) list(f = row_width, target = ROW_W) else list(f = solo_max, target = SOLO_TARGET)
w <- sapply(c(6, 12), fit$f)                        # both widths are linear in the panel width
PW <- 6 + (fit$target - w[1]) * (12 - 6) / (w[2] - w[1])
stopifnot(abs(fit$f(PW) - fit$target) < 0.01)
# single-gene files (user, 2026-10-10: "just output them separately"): every gene alone, same panel width, no outer
# margin, so each file is exactly its drawing
SOLO_W <- vapply(names(ENV), function(key) sum(widths_of(panels_of(key, PW, 0, 0))), 0)
# (N_W of the archive script dropped: no Ranbp1 block here)
dev.off()
cat(sprintf("panel width %.2f mm (Figure 4: %.2f); single files %s mm\n", PW, ENV[[1]]$PANEL_W,
            paste(sprintf("%s %.2f", names(SOLO_W), SOLO_W), collapse = ", ")))

# draw a block from x0 (mm); the italic gene name is centred over the block's own width
draw_block <- function(key, x0, left, right) {
  e <- ENV[[key]]; pl <- panels_of(key, PW, left, right); cw <- widths_of(pl); x <- x0
  for (k in seq_along(pl)) {
    print(pl[[k]], vp = grid::viewport(x = grid::unit(x, "mm"), y = grid::unit(0.5, "npc"), width = grid::unit(cw[k], "mm"),
                                       height = grid::unit(1, "npc"), just = c(0, 0.5)), newpage = FALSE)
    x <- x + cw[k]
  }
  grid::grid.text(e$GENE, x = grid::unit(x0 + sum(cw) / 2, "mm"), y = grid::unit(H - e$TITLE_Y, "mm"),
                  gp = grid::gpar(fontfamily = FONT, fontsize = e$FONT_PT, fontface = "italic"))
  x
}
save3 <- function(name, w, fn) {
  ragg::agg_png(file.path(OUT, "png", paste0(name, ".png")), width = w, height = H, units = "mm", res = 600,
                background = "white"); grid::grid.newpage(); fn(); dev.off()
  svglite::svglite(file.path(OUT, "svg", paste0(name, ".svg")), width = w / 25.4, height = H / 25.4,
                   system_fonts = list(sans = FONT), bg = "white"); grid::grid.newpage(); fn(); dev.off()
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
  cat("wrote", name, "\n")
}
if (is.na(SOLO_TARGET)) save3(sprintf("Fig4%s_DRS_tail_profile_%gx%gmm", paste(names(ROW), collapse = ""), ROW_W, H), ROW_W, function() {
  x <- 0
  for (j in seq_along(ROW)) { s <- row_sides(j, length(ROW)); x <- draw_block(names(ROW)[j], x, s[1], s[2]) }
})
# one panel width for all genes (widest file = FILE_W); a narrower drawing is centred in a FILE_W-wide file
for (key in names(ENV)) save3(sprintf("DRS_%s_tail_profile_%gx%gmm", ENV[[key]]$GENE, FILE_W, H),
                              FILE_W, function() draw_block(key, (FILE_W - SOLO_W[[key]]) / 2, 0, 0))

# SINGLE=1 (user, 2026-10-11: "output each plot separately"): every panel of every gene as its own file in single/,
# same panel width as the 46-mm files, 0.3 mm side margins, the italic gene name above the panel
if (Sys.getenv("SINGLE", "0") == "1") {
  SOUT <- file.path(OUT, "single"); for (d in c("png", "svg", "pdf")) dir.create(file.path(SOUT, d), recursive = TRUE, showWarnings = FALSE)
  READOUT <- c("MTplus", "Gfreq", "tail")
  ragg::agg_png(tempfile(fileext = ".png"), width = 200, height = 100, units = "mm", res = 72)
  jobs <- list()
  for (key in names(ENV)) { e <- ENV[[key]]; pl <- panels_of(key, PW, 0, 0)
    for (k in seq_along(pl)) { p <- pl[[k]] + theme(plot.margin = margin(e$TOP_M, 0.3, e$BOTTOM_M, 0.3, "mm"))
      jobs[[length(jobs) + 1]] <- list(e = e, p = p, w = round(widths_of(list(p)), 1), r = READOUT[k]) } }
  dev.off()
  for (j in jobs) {
    name <- sprintf("DRS_%s_%s_%gx%gmm", j$e$GENE, j$r, j$w, H)
    fn <- function() { print(j$p, newpage = FALSE)
      grid::grid.text(j$e$GENE, x = grid::unit(0.5, "npc"), y = grid::unit(H - j$e$TITLE_Y, "mm"),
                      gp = grid::gpar(fontfamily = FONT, fontsize = j$e$FONT_PT, fontface = "italic")) }
    ragg::agg_png(file.path(SOUT, "png", paste0(name, ".png")), width = j$w, height = H, units = "mm", res = 600,
                  background = "white"); grid::grid.newpage(); fn(); dev.off()
    svglite::svglite(file.path(SOUT, "svg", paste0(name, ".svg")), width = j$w / 25.4, height = H / 25.4,
                     system_fonts = list(sans = FONT), bg = "white"); grid::grid.newpage(); fn(); dev.off()
    rsvg::rsvg_pdf(file.path(SOUT, "svg", paste0(name, ".svg")), file.path(SOUT, "pdf", paste0(name, ".pdf")))
    cat("wrote single/", name, "\n", sep = "")
  }
}

# GRID=1 (user, 2026-10-11, option A): the six 46-mm packages unchanged in a 2 x 3 grid, genes in the spike heatmap's
# positions (Ddn Kifc2 Ncdn / Git1 Thra Psd); GRID_GX mm between columns, GRID_GY mm between rows
if (Sys.getenv("GRID", "0") == "1") {
  GNCOL <- as.numeric(Sys.getenv("GRID_NCOL", "3")); GNROW <- ceiling(length(ENV) / GNCOL)
  GX <- as.numeric(Sys.getenv("GRID_GX", "4")); GY <- as.numeric(Sys.getenv("GRID_GY", "1"))
  GW <- GNCOL * FILE_W + (GNCOL - 1) * GX; GH <- GNROW * H + (GNROW - 1) * GY
  draw_grid <- function() {
    for (i in seq_along(ENV)) { key <- names(ENV)[i]; r <- (i - 1) %/% GNCOL; cc <- (i - 1) %% GNCOL
      grid::pushViewport(grid::viewport(x = grid::unit(cc * (FILE_W + GX), "mm"), y = grid::unit(GH - r * (H + GY), "mm"),
                                        width = grid::unit(FILE_W, "mm"), height = grid::unit(H, "mm"), just = c(0, 1)))
      draw_block(key, (FILE_W - SOLO_W[[key]]) / 2, 0, 0); grid::popViewport() }
  }
  name <- sprintf("DRS_tail_profile_grid_%s_%gx%gmm", paste(names(ENV), collapse = "-"), GW, GH)
  ragg::agg_png(file.path(OUT, "png", paste0(name, ".png")), width = GW, height = GH, units = "mm", res = 600,
                background = "white"); grid::grid.newpage(); draw_grid(); dev.off()
  svglite::svglite(file.path(OUT, "svg", paste0(name, ".svg")), width = GW / 25.4, height = GH / 25.4,
                   system_fonts = list(sans = FONT), bg = "white"); grid::grid.newpage(); draw_grid(); dev.off()
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
  cat("wrote", name, "\n")
}

# GRID_XB=1 (user, 2026-10-11: "x text on the bottom row only, rows closer"): as GRID, but the top row drops its
# WT / dCKO tick labels (ticks kept) and the empty bottom margin under them, so the second row moves up
if (Sys.getenv("GRID_XB", "0") == "1") {
  GNCOL <- as.numeric(Sys.getenv("GRID_NCOL", "3")); GNROW <- ceiling(length(ENV) / GNCOL)
  GX <- as.numeric(Sys.getenv("GRID_GX", "4")); GY <- as.numeric(Sys.getenv("GRID_GY", "1"))
  XB_BOTTOM <- as.numeric(Sys.getenv("XB_BOTTOM", "0.3"))   # mm under the top row's axis ticks
  heights_of <- function(p) sum(grid::convertHeight(ggplotGrob(p)$heights, "mm", TRUE))
  # GRID_H=<mm> (user: "154.6 x 53"): TRIM_T mm off the empty strip above the first row's gene names, TRIM_B mm off
  # the strip below the last row's x labels, then one panel height PH (all panels) solved for the exact height
  TRIM_T <- as.numeric(Sys.getenv("TRIM_T", "0")); TRIM_B <- as.numeric(Sys.getenv("TRIM_B", "0")); PH <- NA
  # GRP_LEGEND=1 (user, 2026-11-09): the twelve repeats of the rotated "WT / dCKO" x labels become
  # ONE genotype legend under the row. The x-label strip is given back to the panels and LEG_H mm
  # are reserved at the bottom of the canvas for the legend.
  LEG <- Sys.getenv("GRP_LEGEND", "0") == "1"
  LEG_H <- if (LEG) as.numeric(Sys.getenv("LEG_H", "3.4")) else 0
  # ALIGN_COLS=1 (default; user, 2026-10-12: Ncdn and Ppp1r9b panels did not line up): within a column, panel k of every
  # gene gets the same cell width (the column's widest), the difference added as LEFT margin, so the y axes and panels
  # sit at the same x in both rows. Blocks are no longer centred. ALIGN_COLS=0 = the old centred layout.
  ALIGN <- Sys.getenv("ALIGN_COLS", "1") == "1"
  col_of <- function(key) (match(key, names(ENV)) - 1) %% GNCOL + 1
  # FIX_YTITLE=1 (default; user, 2026-10-12: "fix the title position"): the y tick-label column (gtable "axis-l") of
  # panel k is set to the widest one among ALL genes, so the y title stands at the same distance from its axis
  # everywhere - Ppp1r9b's one-digit labels had pulled its "G-freq. (%)" title towards the axis.
  FIXY <- Sys.getenv("FIX_YTITLE", "1") == "1"
  axw_of <- function(p) { g <- ggplotGrob(p); i <- g$layout$l[g$layout$name == "axis-l"]
    grid::convertWidth(g$widths[i], "mm", TRUE) }
  AXW <- NULL
  fixg <- function(p, k) { g <- ggplotGrob(p); if (FIXY) { i <- g$layout$l[g$layout$name == "axis-l"]
    g$widths[i] <- grid::unit(AXW[k], "mm") }; g }
  widths_fx <- function(pl) vapply(seq_along(pl), function(k) sum(grid::convertWidth(fixg(pl[[k]], k)$widths, "mm", TRUE)), 0)
  colmax <- function(cc, pw) { ks <- names(ENV)[seq(cc, length(ENV), by = GNCOL)]
    apply(sapply(ks, function(k) widths_fx(panels_of(k, pw, 0, 0))), 1, max) }
  cell_panels <- function(key, r) {
    xlab <- r == GNROW; tt <- if (r == 1) TRIM_T else 0
    e <- ENV[[key]]; pl <- panels_of(key, PW, 0, 0); n <- length(pl)
    pad <- if (ALIGN) colmax(col_of(key), PW) - widths_fx(pl) else rep(0, n)
    # the source panels are taller than the 31.6-mm cell they are printed in (centred, OFF mm cut at top and bottom);
    # the same OFF is taken off the margins here so the drawing keeps its place under the gene name
    for (k in seq_len(n)) pl[[k]] <- pl[[k]] + theme(plot.margin = margin(e$TOP_M - OFF - tt, if (k < n) COL_GAP else 0,
      if (xlab && !LEG) e$BOTTOM_M - OFF - TRIM_B else XB_BOTTOM, pad[k], "mm")) + (if (!xlab || LEG) theme(axis.text.x = element_blank()) else NULL) +
      (if (!is.na(PH)) theme(panel.heights = unit(PH, "mm")) else NULL)
    pl
  }
  ragg::agg_png(tempfile(fileext = ".png"), width = 200, height = 100, units = "mm", res = 72)
  AXW <- apply(sapply(names(ENV), function(k) vapply(panels_of(k, 8, 0, 0), axw_of, 0)), 1, max)
  OFF <- 0; OFF <- (heights_of(cell_panels(names(ENV)[1], GNROW)[[1]]) - H) / 2
  # GRID_W=<mm> (user: "154.6 wide"): one panel width for all genes, solved so the grid spans exactly GRID_W with no
  # outer margin - each column as wide as its wider gene block, GX mm between columns
  col_w <- function(pw) vapply(seq_len(GNCOL), function(cc) { ks <- names(ENV)[seq(cc, length(ENV), by = GNCOL)]
    if (ALIGN) sum(colmax(cc, pw)) else max(vapply(ks, function(k) sum(widths_fx(panels_of(k, pw, 0, 0))), 0)) }, 0)
  GRID_W <- suppressWarnings(as.numeric(Sys.getenv("GRID_W", NA))); XM <- 0
  if (!is.na(GRID_W)) {
    tw <- function(pw) sum(col_w(pw)) + (GNCOL - 1) * GX
    a <- sapply(c(6, 12), tw); PW <- 6 + (GRID_W - a[1]) * 6 / (a[2] - a[1]); stopifnot(abs(tw(PW) - GRID_W) < 0.01)
    # GRID_PW=<mm> (user 2026-10-16, option a): keep this panel width and give the rest of GRID_W to the gaps between
    # gene blocks (the one-line "reads" titles free ~1 mm per panel; the panels stay as before)
    GPW <- suppressWarnings(as.numeric(Sys.getenv("GRID_PW", NA)))
    if (!is.na(GPW)) { PW <- GPW; GX <- (GRID_W - sum(col_w(PW))) / (GNCOL - 1); stopifnot(GX > 0)
      # GRID_GAP=<mm> (user 2026-10-16: "the gap is too wide"): fixed block gap; what is left of GRID_W becomes equal
      # white margins left and right, so panel width and canvas width both stay
      GGAP <- suppressWarnings(as.numeric(Sys.getenv("GRID_GAP", NA)))
      if (!is.na(GGAP)) { XM <- (GX - GGAP) * (GNCOL - 1) / 2; GX <- GGAP; stopifnot(XM >= 0) }
      cat(sprintf("GRID_PW %.2f: gap between gene blocks %.2f mm, outer margins %.2f mm
", PW, GX, XM)) }
    # GRID_XM=<mm> (user, 2026-11-09): an explicit white margin on each side. The shared y title is
    # drawn at the very left of the first cell and was being cut by the canvas edge. Solve with
    # GRID_W = <canvas> - 2*GRID_XM so the finished canvas is still the width you asked for.
    XMe <- suppressWarnings(as.numeric(Sys.getenv("GRID_XM", NA))); if (!is.na(XMe)) XM <- XMe
    SOLO_W <- vapply(names(ENV), function(k) sum(widths_of(panels_of(k, PW, 0, 0))), 0)
    cat(sprintf("GRID_W %.1f: panel width %.2f mm
", GRID_W, PW))
  }
  CWS <- if (!is.na(GRID_W)) col_w(PW) else rep(FILE_W, GNCOL)
  row_h <- function() vapply(seq_len(GNROW), function(r) {
    ks <- names(ENV)[(r - 1) * GNCOL + seq_len(GNCOL)]; ks <- ks[!is.na(ks)]
    max(vapply(ks, function(k) max(vapply(cell_panels(k, r), heights_of, 0)), 0)) }, 0)
  GRID_H <- suppressWarnings(as.numeric(Sys.getenv("GRID_H", NA)))
  if (!is.na(GRID_H)) {
    th <- function(ph) { PH <<- ph; sum(row_h()) + (GNROW - 1) * GY }
    P0 <- ENV[[1]]$PANEL_H; a <- sapply(c(P0, P0 - 2), th); PH <- P0 + (GRID_H - a[1]) * (-2) / (a[2] - a[1])
    stopifnot(abs(th(PH) - GRID_H) < 0.01)
    cat(sprintf("GRID_H %.1f: panel height %.2f mm (Figure 4: %.2f)
", GRID_H, PH, P0))
  }
  ROWH <- row_h()
  dev.off()
  GW <- round(sum(CWS) + (GNCOL - 1) * GX + 2 * XM, 1); GH <- round(sum(ROWH) + (GNROW - 1) * GY, 1)
  # NAME_DN mm (user, 2026-10-11: gene name closer to its plots): the name moves down; pass TRIM_T + NAME_DN so the
  # first row loses the same empty strip above the name and the height goes back into the panels
  NAME_DN <- as.numeric(Sys.getenv("NAME_DN", "0"))
  RULE_DY <- as.numeric(Sys.getenv("RULE_DY", "1.5"))   # mm from the gene-name centre down to the rule
  RULE_IN <- as.numeric(Sys.getenv("RULE_IN", "0"))      # mm the rule stops short of the block edges
  draw_grid2 <- function() {
    for (i in seq_along(ENV)) { key <- names(ENV)[i]; e <- ENV[[key]]; r <- (i - 1) %/% GNCOL + 1; cc <- (i - 1) %% GNCOL
      top <- GH - sum(ROWH[seq_len(r - 1)]) - (r - 1) * GY; ch <- ROWH[r]
      pl <- cell_panels(key, r); cw <- widths_fx(pl); x <- XM + sum(CWS[seq_len(cc)]) + cc * GX + (if (ALIGN) 0 else (CWS[cc + 1] - SOLO_W[[key]]) / 2); x0 <- x
      for (k in seq_along(pl)) {
        grid::pushViewport(grid::viewport(x = grid::unit(x, "mm"), y = grid::unit(top, "mm"), width = grid::unit(cw[k], "mm"),
                                          height = grid::unit(ch, "mm"), just = c(0, 1)))
        grid::grid.draw(fixg(pl[[k]], k)); grid::popViewport()
        x <- x + cw[k] }
      ty <- top - e$TITLE_Y - NAME_DN + (if (r == 1) TRIM_T else 0)
      grid::grid.text(e$GENE, x = grid::unit(x0 + sum(cw) / 2, "mm"), y = grid::unit(ty, "mm"),
                      gp = grid::gpar(fontfamily = FONT, fontsize = e$FONT_PT, fontface = "italic"))
      # RULE=1 (user tried it 2026-10-11, then preferred NO line - default 0): a 0.5-pt line under the gene name across its three panels, to show what belongs to it
      if (Sys.getenv("RULE", "0") == "1") grid::grid.segments(grid::unit(x0 + RULE_IN, "mm"), grid::unit(ty - RULE_DY, "mm"),
        grid::unit(x0 + sum(cw) - RULE_IN, "mm"), grid::unit(ty - RULE_DY, "mm"),
        gp = grid::gpar(lwd = e$LINE_PT / 0.75, col = "black", lineend = "butt")) }
  }
  FILL2 <- ENV[[1]]$FILL; LPT <- ENV[[1]]$LINE_PT
  draw_legend <- function() {
    SW <- as.numeric(Sys.getenv("LEG_SW", "2.0"))       # swatch side, mm
    GAPS <- as.numeric(Sys.getenv("LEG_GAP", "1.0"))    # swatch -> its label, mm
    GAPE <- as.numeric(Sys.getenv("LEG_ENTRY", "3.5"))  # between the two entries, mm
    labs <- names(FILL2)
    tw <- vapply(labs, function(l) grid::convertWidth(grid::grobWidth(grid::textGrob(
      l, gp = grid::gpar(fontfamily = FONT, fontsize = ENV[[1]]$FONT_PT))), "mm", TRUE), 0)
    total <- sum(SW + GAPS + tw) + GAPE
    x <- (GW - total) / 2; yc <- LEG_H / 2
    for (j in seq_along(labs)) {
      grid::grid.rect(grid::unit(x, "mm"), grid::unit(yc, "mm"), grid::unit(SW, "mm"), grid::unit(SW, "mm"),
                      just = c(0, 0.5), gp = grid::gpar(fill = FILL2[[labs[j]]], col = "black", lwd = LPT / 0.75))
      grid::grid.text(labs[j], grid::unit(x + SW + GAPS, "mm"), grid::unit(yc, "mm"), just = c(0, 0.5),
                      gp = grid::gpar(fontfamily = FONT, fontsize = ENV[[1]]$FONT_PT, col = "black"))
      x <- x + SW + GAPS + tw[j] + GAPE }
  }
  draw_all <- function() {
    grid::pushViewport(grid::viewport(y = grid::unit(LEG_H, "mm"), height = grid::unit(GH, "mm"), just = c(0.5, 0)))
    draw_grid2(); grid::popViewport()
    if (LEG) draw_legend()
  }
  CH <- GH + LEG_H
  name <- sprintf("DRS_tail_profile_grid_xbottom_%s_%gx%gmm", paste(names(ENV), collapse = "-"), GW, CH)
  ragg::agg_png(file.path(OUT, "png", paste0(name, ".png")), width = GW, height = CH, units = "mm", res = 600,
                background = "white"); grid::grid.newpage(); draw_all(); dev.off()
  svglite::svglite(file.path(OUT, "svg", paste0(name, ".svg")), width = GW / 25.4, height = CH / 25.4,
                   system_fonts = list(sans = FONT), bg = "white"); grid::grid.newpage(); draw_all(); dev.off()
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
  cat(sprintf("row heights %s mm\n", paste(round(ROWH, 2), collapse = ", "))); cat("wrote", name, "\n")
}
