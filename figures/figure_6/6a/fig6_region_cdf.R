# Region control as CDFs (the "motif density CDF" format), loop definitions A / B / C x 5'UTR / CDS / 3'UTR (2026-10-19)
#
# Same genes, same CNGGN, same fold - only the part of the transcript differs. TENT4A/B act at the 3' end, so an excess
# that belongs to the element should be in the 3'UTR and not in the CDS or 5'UTR of the same genes.
# Data: data/region_control.csv (per gene x region: CNGGN sites, A_n, B_n, region length; from the server master table)
#       for the Chaewon and Chan-Woo rules; the Seonghan rule (200-nt pentaloop) = 3'UTR from data/sites_3utr_for_screen.csv (kept_C) and CDS / 5'UTR
#       from data/sites200_cds_5utr.parquet (server scripts/09_fold200_other_regions.py, the same 200-nt EternaFold call,
#       window and '((.....))' test as 02_master_table.py, run for the genes of the four groups).
# Genes enter a region when it is >= 100 nt and carries >= 1 CNGGN (region_control.py rule), so the 3'UTR panels here
# hold 77 MixT-down genes (78 in the 3'UTR-only motif density CDF).
# Groups and statistics as fig6ce_cdf.R: MixT-down vs Expression/GC/length-matched (3'UTR GC x length x brain expression,
# expression_matched_check.py; Fig 6 standard since 2026-10-19), Axon-translated, Others;
# Mann-Whitney, BH over the 3 tests of each panel; stars in-panel. x axis limited per definition for reading only.
# Usage: Rscript fig6_region_cdf.R  -> png|svg|pdf/Fig6_region_control_CDF_*, stats/fig6_region_cdf_stats.csv
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork); library(ggtext) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
# archive 2026-11-08: the statistics table used to be written into ../stats - the LIVE panel folder -
# with no override, so a re-run silently rewrote an adopted record. It now goes to <panel>/_rebuild/stats
# like every other output, and STATS_DIR overrides it. This is the generation figure s6c's copy of
# fig6ce_cdf.R already had; the two copies of that filename disagreed only in WHERE they wrote, which is
# a hazard and not a cosmetic difference (Motif prediction / Cell Ver. Draft, 2026-11-08).
STD <- Sys.getenv("STATS_DIR", file.path(OUTR, "stats"))
dir.create(STD, recursive = TRUE, showWarnings = FALSE)
SCR <- Sys.getenv("SCR", file.path(HERE, "..", "data"))   # 2026-11-03: was a hardcoded _external_inputs path, a STALE v17-era mirror. The panel folder's own data/ is the input of record; SCR overrides it.
PW <- as.numeric(Sys.getenv("PANEL_W", 32)); PH <- as.numeric(Sys.getenv("PANEL_H", 30))
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 7; LINE_PT <- 0.5; STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 6
# house style (figure_style_guide.md; user 2026-10-13 and 2026-10-20): every text 7 pt, legend and key included; stars 6 pt as Figure 4
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
EXPR <- Sys.getenv("MATCHED", "expr") == "expr"   # MATCHED=gclen: the 3 x 3 GC/length set, outputs "_gclenmatched"
SUF <- if (EXPR) "" else "_gclenmatched"; SUF <- paste0(SUF, Sys.getenv("MATCHED_SUF", ""))   # MATCHED_FILE / MATCHED_SUF: an alternative matched set, outputs suffixed (2026-10-22)
GRP <- c("MixT-down", if (EXPR) "Expression/GC/length-matched" else "GC/length-matched", "Axon-translated", "Others")
# MATCHED_COL: the matched control was black and did not separate from Others / Axon (user 2026-10-20);
# orange is a different hue from purple, blue and grey and stays distinct under colour-vision deficiency
LINE_COL <- setNames(c("#7B2CBF", Sys.getenv("MATCHED_COL", "#E69F00"), "#4A9BB8", "#C8C8C8"), GRP)   # matched black, Others pale grey (user: the two greys did not separate)
# legend text only (user 2026-10-20: the long name crowded the legend). The group is still called
# "Expression/GC/length-matched" in the data and in the stats files - definition_comparison.py filters on it -
# and the figure legend text has to define "Matched" as matched on brain expression, 3'UTR GC and 3'UTR length.
DISP <- setNames(GRP, GRP); DISP[grepl("matched", GRP)] <- Sys.getenv("MATCHED_LABEL", "Matched")
DISP[grepl("^Axon", GRP)] <- Sys.getenv("AXON_LABEL", "Axon")   # user 2026-10-20: legend text only, data keeps "Axon-translated"
# FIX_PANEL="WxH" (mm): the PLOTTING AREA of every panel is fixed at exactly that size, and the file is cut to its
# content - so Fig 6B's three CDFs and Fig 6C come out with identical boxes however long their tick labels are
# (user 2026-10-20: "b, c의 패널들의 사이즈가 맞아야 해"). Each panel is saved on its own; panel letters are the user's.
# PM="t,r,b,l" (mm): plot margins; the default right margin of 2.5 mm per panel cost a 3-panel row 6 mm of white
PM <- as.numeric(strsplit(Sys.getenv("PM", "1,2.5,1,1"), ",")[[1]])
LBS <- as.numeric(Sys.getenv("LEG_BOX_SPACE", 2))   # mm between the x title and the legend
# LEG_BOX=1: the legend in a thin black box (user 2026-10-20), LEG_PAD="t,r,b,l" mm inside the box
LEG_BOX <- Sys.getenv("LEG_BOX") == "1"
LPAD <- as.numeric(strsplit(Sys.getenv("LEG_PAD", "0.6,0.4,0.6,0.8"), ",")[[1]])
leg_bg <- function() if (LEG_BOX) element_rect(fill = "white", colour = "black", linewidth = lw(LINE_PT)) else element_blank()
leg_mg <- function() if (LEG_BOX) margin(LPAD[1], LPAD[2], LPAD[3], LPAD[4], "mm") else margin(0, 0, 0, 0)
FIX <- Sys.getenv("FIX_PANEL", "")
FX <- if (nzchar(FIX)) as.numeric(strsplit(FIX, "x")[[1]]) else NULL
size_of <- function(p) {                       # exact width / height in mm of a patchwork with fixed panels
  # measured on the device the PNG is written with: pdf(NULL) font metrics made the file ~5 mm wider than its ink
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 600); on.exit(grDevices::dev.off())
  g <- patchwork::patchworkGrob(p)
  ceiling(10 * c(grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE),
                 grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE))) / 10
}
REG <- c(`5-utr` = "5\u2032 UTR", cds = "CDS", `3-utr` = "3\u2032 UTR")
DEF_LAB <- c(A = "A: 35-nt fold", B = "B: loop = CNGGN", C = "C: 200-nt pentaloop")
XMAX <- c(A = as.numeric(Sys.getenv("XMAX_A", 8)), B = as.numeric(Sys.getenv("XMAX_B", 4)), C = as.numeric(Sys.getenv("XMAX_C", 2)))

g04 <- fread(file.path(SCR, "group_membership_04.tsv")); gv2 <- fread(file.path(SCR, "group_membership.tsv"))
gm <- if (EXPR) fread(file.path(SCR, Sys.getenv("MATCHED_FILE", "mouse_gc_len_expr_matched.tsv")))[, group := "Matched to MixT-down"] else
  fread(file.path(SCR, "mouse_gc_matched_sets.tsv"))
OTH <- setdiff(gv2[group == "Others (non-dCKO-down)", gene], gv2[group == "Axon (cleaned)", gene])
SETS <- setNames(list(g04[group == "MixT-down", gene], gm[group == "Matched to MixT-down", gene],
                      gv2[group == "Axon (cleaned)", gene], OTH), GRP)
member <- rbindlist(lapply(GRP, function(k) data.table(grp = k, gene = SETS[[k]])))

rc <- fread(file.path(SCR, "region_control.csv"))[region %in% names(REG) & region_len >= 100 & sites > 0]
DEFS <- strsplit(Sys.getenv("DEFS", "A,B,C"), ",")[[1]]   # DEFS=A,B draws without C (before the CDS / 5'UTR folds exist)
if ("C" %in% DEFS) {
  c3 <- fread(file.path(SCR, "sites_3utr_for_screen.csv"), select = c("gene", "kept_C"))[, .(C_n = sum(kept_C == TRUE)), by = gene]
  c3[, region := "3-utr"]
  # the 47 genes that entered with the expression-matched set were folded in a second run (_add47); both are read
  o <- rbindlist(lapply(c("sites200_cds_5utr.parquet", "sites200_cds_5utr_add47.parquet"), function(f) as.data.table(arrow::read_parquet(file.path(SCR, f)))))
  co <- o[, .(C_n = sum(snu_loop200 == TRUE, na.rm = TRUE)), by = .(gene, region)]
  rc <- merge(rc, rbind(c3, co), by = c("gene", "region"), all.x = TRUE)
  # a CDS / 5'UTR region of a group gene with sites but no fold row would be a gap in the server run - fail loudly
  miss <- rc[region != "3-utr" & gene %in% member$gene & is.na(C_n), .N]
  if (miss > 0) stop(sprintf("%d CDS/5'UTR regions of group genes have no 200-nt fold", miss))
  rc[is.na(C_n), C_n := 0]
}

stars <- function(q) ifelse(q < 1e-4, "****", ifelse(q < 1e-3, "***", ifelse(q < 1e-2, "**", ifelse(q < 0.05, "*", "ns"))))
# STAT_TOP=1 (user 2026-10-20): the significance of MixT-down against each control is written as ONE line above the
# panel - a short line in the control's colour, then its stars (black, Segoe UI Symbol) or "ns" (Arial) - instead of
# the three-row key inside the panel, so the panel interior is free for the curves and the legend
STAT_TOP <- Sys.getenv("STAT_TOP") == "1"
STAT_DASH <- Sys.getenv("STAT_DASH", "\u25AC")      # the coloured mark: a short heavy bar (an em dash was too thin to show its colour)
stat_md <- function(q) {
  lab <- stars(q)
  parts <- vapply(seq_along(q), function(i) {
    sym <- if (lab[i] == "ns") "ns" else
      sprintf("<span style='font-family:\"%s\"; font-size:%gpt'>%s</span>", STAR_FONT, STAR_PT, gsub("*", STAR, lab[i], fixed = TRUE))
    # the colour mark in Segoe UI Symbol so a short heavy bar renders; a thin space before the stars
    # STAT_DASH_FONT: the mark's font. Segoe UI Symbol renders a heavy bar but with wide side bearings, which
    # pushed the 3'UTR line past the panel; a bold Arial en dash keeps the line short
    sprintf("<span style='color:%s; font-family:\"%s\"; font-size:%gpt'><b>%s</b></span>%s%s",
            LINE_COL[[GRP[i + 1]]], Sys.getenv("STAT_DASH_FONT", FONT), as.numeric(Sys.getenv("STAT_DASH_PT", 7)),
            STAT_DASH, if (lab[i] == "ns") "&#8202;" else "", sym)
  }, "")
  paste(parts, collapse = Sys.getenv("STAT_SEP", "&ensp;"))
}
# KEY_TOP (mm): the key line sits that far below the top of its key, i.e. on the FIRST line of a wrapped
# label (user 2026-10-20); unset = centred on the label
KEY_TOP <- suppressWarnings(as.numeric(Sys.getenv("KEY_TOP", NA)))
key_line <- function(data, params, size) {
  y <- if (is.na(KEY_TOP)) grid::unit(0.5, "npc") else grid::unit(1, "npc") - grid::unit(KEY_TOP, "mm")
  grid::segmentsGrob(0, y, 1, y,
  gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt"))
}
cdf_panel <- function(d, xlim, q, title, xlab, ylab, key_x = 0.46, leg_in = NULL) {
  key <- data.table(grp = factor(GRP[-1], GRP), lab = gsub("*", STAR, stars(q), fixed = TRUE), ns = stars(q) == "ns",
                    y = c(0.35, 0.21, 0.07) + as.numeric(Sys.getenv("KEY_DY", 0)))   # KEY_DY: lift the key (user 2026-10-20)   # 0.14 apart: 7-pt keys do not touch at a 28-mm panel
  # key x: 0.46 of the span, so four stars still fit inside a 30-mm panel (at 0.56 the last one was clipped)
  span <- diff(xlim); x0 <- xlim[1] + key_x * span; x1 <- x0 + 0.12 * span; xt <- x1 + 0.04 * span
  ggplot(d, aes(v, colour = grp)) +
    stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key_line) +
    (if (!STAT_TOP) annotate("segment", x = x0, xend = x1, y = key$y, yend = key$y, colour = LINE_COL[as.character(key$grp)], linewidth = lw(0.75))) +
    (if (!STAT_TOP) annotate("text", x = xt, y = key$y, label = key$lab, hjust = 0, vjust = 0.45,
             family = ifelse(key$ns, FONT, STAR_FONT), size = pt(ifelse(key$ns, SMALL_PT, STAR_PT)), colour = "black")) +
    scale_colour_manual(values = LINE_COL, breaks = GRP, labels = DISP, name = NULL) +
    scale_x_continuous(breaks = pretty(xlim, 3)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = xlim, ylim = c(0, 1), expand = FALSE, clip = "on") +
    labs(x = xlab, y = ylab, title = title, subtitle = if (STAT_TOP) stat_md(q) else NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black", lineheight = 0.9),
          axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(1, "mm"),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1, unit = "mm")),
          plot.subtitle = ggtext::element_markdown(size = FONT_PT, colour = "black", hjust = 0.5,
                                                   margin = margin(b = 1, r = as.numeric(Sys.getenv("STAT_SHIFT", 0)),
                                                                   unit = "mm")),
          legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.6, r = as.numeric(Sys.getenv("LEG_TXT_R", 1.2)), unit = "mm")),
          legend.key.width = unit(2.4, "mm"), legend.key.height = unit(2.3, "mm"),
          legend.background = leg_bg(), legend.margin = leg_mg(),
          legend.box.spacing = unit(LBS, "mm"),
          plot.margin = margin(PM[1], PM[2], PM[3], PM[4], "mm")) +
    # leg_in = c(x, y): the group legend drawn INSIDE this panel, one column, its bottom-left corner at (x, y) in
    # panel fractions (user 2026-10-20: legend in the first panel, where the curves leave the lower part empty)
    (if (!is.null(leg_in)) list(theme(legend.position = "inside", legend.position.inside = leg_in,
                                      legend.justification = c(0, 0), legend.key.spacing.y = unit(0, "mm"),
                                      legend.key.width = unit(2, "mm")),
                                guides(colour = guide_legend(ncol = 1))) else NULL)
}

ST <- list(); P <- list()
for (D in DEFS) for (R in names(REG)) {
  d <- merge(member, rc[region == R, .(gene, v = 1000 * get(paste0(D, "_n")) / region_len)], by = "gene")
  d[, grp := factor(grp, GRP)]
  st <- rbindlist(lapply(GRP[-1], function(k) data.table(def = D, region = REG[[R]], vs = k,
          n_MT = d[grp == "MixT-down", .N], n_ctrl = d[grp == k, .N], MT = mean(d[grp == "MixT-down", v]), ctrl = mean(d[grp == k, v]),
          pct0_MT = 100 * mean(d[grp == "MixT-down", v] == 0), pct0_ctrl = 100 * mean(d[grp == k, v] == 0),
          p = wilcox.test(d[grp == "MixT-down", v], d[grp == k, v])$p.value)))
  st[, `:=`(ratio = MT / ctrl, q = p.adjust(p, "BH"))]
  ST[[paste(D, R)]] <- st
  # LEG_IN_FIRST=1: the legend sits inside the 5'UTR panel (lower right) and that panel's star key moves to the
  # lower left (KEY_X1) - the 5'UTR curves stay above 0.7, so the whole lower part is free
  first_in <- Sys.getenv("LEG_IN_FIRST") == "1" && R == "5-utr"
  P[[paste(D, R)]] <- cdf_panel(d, c(0, XMAX[[D]]), st$q, if (D == DEFS[1]) REG[[R]] else NULL,
                                if (D == tail(DEFS, 1) && R == "cds") Sys.getenv("XLAB_REGION", "Stem-loops per kb of region") else NULL,   # XLAB_REGION: user 2026-10-21 CNGG(N) naming
                                if (R == "5-utr") (if (length(DEFS) > 1) paste0(DEF_LAB[[D]], "\nCDF") else "CDF") else NULL,   # paper = the Chan-Woo rule only: no rule label
                                key_x = if (first_in) as.numeric(Sys.getenv("KEY_X1", 0.04)) else 0.46,
                                leg_in = if (first_in) as.numeric(strsplit(Sys.getenv("LEG_IN", "0.40,0.06"), ",")[[1]]) else NULL)
  cat(sprintf("%s %s: beyond x = %g not visible: %s\n", D, R, XMAX[[D]],
              paste(d[, .(k = sum(v > XMAX[[D]])), by = grp][, paste0(grp, " ", k)], collapse = ", ")))
}
S <- rbindlist(ST)
print(S[, .(def, region, vs, n_MT, n_ctrl, MT = signif(MT, 3), ctrl = signif(ctrl, 3), ratio = round(ratio, 2),
            pct0_MT = round(pct0_MT, 1), pct0_ctrl = round(pct0_ctrl, 1), p = signif(p, 2), q = signif(q, 2))])
fwrite(S, file.path(STD, sprintf("fig6_region_cdf_stats_def%s%s.csv", paste(DEFS, collapse = ""), SUF)))

rows <- lapply(DEFS, function(D) wrap_plots(P[paste(D, names(REG))], nrow = 1))
grid <- wrap_plots(rows, ncol = 1) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
# LEG_ROWS=2: the 7-pt legend in two rows (one row does not fit under an 88-mm panel)
if (Sys.getenv("LEG_ROWS", "1") != "1")
  grid <- grid & guides(colour = guide_legend(nrow = as.integer(Sys.getenv("LEG_ROWS")), byrow = TRUE))
# LEGEND_OUT=<width mm>: the panel without a legend, plus the legend alone as a one-row strip that width wide - it
# sits under the whole figure row (region + conservation CDF share it). A 7-pt legend in two rows inside an 88 x 34 mm
# panel left ~10 mm for the curves (user 2026-10-20 asked for 7-pt text throughout).
LEG_OUT <- suppressWarnings(as.numeric(Sys.getenv("LEGEND_OUT", NA)))
if (!is.na(LEG_OUT)) {
  leg <- cowplot::get_plot_component(P[[1]] + theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                                                    legend.text = element_text(size = SMALL_PT, colour = "black",
                                                                               margin = margin(l = 0.8, r = 3.5, unit = "mm")),
                                                    legend.key.width = unit(3, "mm")) +
                                       guides(colour = guide_legend(nrow = 1)), "guide-box-bottom", return_all = TRUE)
  leg_name <- sprintf("Fig6_group_legend_%gx4mm", LEG_OUT)
  ggsave(file.path(OUTR, "png", paste0(leg_name, ".png")), cowplot::ggdraw(leg), width = LEG_OUT, height = 4,
         units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTR, "svg", paste0(leg_name, ".svg")), cowplot::ggdraw(leg), width = LEG_OUT, height = 4,
         units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(leg_name, ".svg")), file.path(OUTR, "pdf", paste0(leg_name, ".pdf")))
  cat("wrote", leg_name, "\n")
  grid <- grid & theme(legend.position = "none")
}
LEG_H <- as.numeric(Sys.getenv("LEG_H", 0))     # mm added for a legend kept under the panels
W <- 3 * PW + 4; H <- length(DEFS) * PH + 6 + LEG_H
if (!is.null(FX)) {
  stopifnot(length(DEFS) == 1)
  # B_GAP (mm): extra space between the three panels, as fixed-width spacers (user 2026-10-20)
  BG <- as.numeric(Sys.getenv("B_GAP", 0)); pp <- P[paste(DEFS, names(REG))]
  LIF <- Sys.getenv("LEG_IN_FIRST") == "1"
  # PM_LAST (mm): extra right margin on the 3'UTR panel only - its four-star significance line is wider than a
  # 17-mm panel and was cut at the file edge; inside the row the neighbours' cells take the overflow
  PL <- as.numeric(Sys.getenv("PM_LAST", 0))
  if (PL > 0) pp[[3]] <- pp[[3]] + theme(plot.margin = margin(PM[1], PM[2] + PL, PM[3], PM[4], "mm"))
  if (LIF) pp[2:3] <- lapply(pp[2:3], function(x) x + theme(legend.position = "none"))
  # Y_LAB_FIRST=1: y tick labels on the 5'UTR panel only (user 2026-10-20); CDS and 3'UTR keep the axis line and ticks
  if (Sys.getenv("Y_LAB_FIRST") == "1") pp[2:3] <- lapply(pp[2:3], function(x) x + theme(axis.text.y = element_blank()))
  grid <- if (BG > 0)
    # a bare plot_spacer() carries the theme's 5.5-pt margins on both sides, so the gap came out ~4 mm wider than asked
    wrap_plots(pp[[1]], plot_spacer() + theme(plot.margin = margin(0, 0, 0, 0)), pp[[2]],
               plot_spacer() + theme(plot.margin = margin(0, 0, 0, 0)), pp[[3]], nrow = 1) +
      plot_layout(widths = unit(c(FX[1], BG, FX[1], BG, FX[1]), "mm"), heights = unit(FX[2], "mm"),
                  guides = if (LIF) "keep" else "collect")
  else wrap_plots(pp, nrow = 1) +
      plot_layout(widths = unit(rep(FX[1], 3), "mm"), heights = unit(FX[2], "mm"), guides = if (LIF) "keep" else "collect")
  # B_LEG_POS=right: the collected legend outside, right of the 3'UTR panel, so it covers no curve (user 2026-10-20)
  if (!LIF) grid <- grid & theme(legend.position = Sys.getenv("B_LEG_POS", "bottom"),
                                 legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_VSPACE", 0)), "mm"), legend.key.width = unit(2, "mm"),
                                 legend.box.spacing = unit(LBS, "mm"))
  # LEG_ROWS=2 under the panels (user 2026-10-20), filled row by row: MixT-down, Matched / Axon, Others
  if (!LIF && Sys.getenv("LEG_ROWS", "1") != "1")
    grid <- grid & guides(colour = guide_legend(nrow = as.integer(Sys.getenv("LEG_ROWS")), byrow = TRUE))
  # LEG_ABOVE=<mm>: the collected legend in its own strip ABOVE the region titles (user 2026-10-20 "윗 쪽으로");
  # a plain legend.position = "top" put it between the titles and the plotting areas
  LA <- suppressWarnings(as.numeric(Sys.getenv("LEG_ABOVE", NA)))
  # (guide_area() did not collect from the nested row, so the legend is cut out of panel 1 and stacked on top)
  if (!is.na(LA)) {
    leg <- cowplot::get_plot_component(grid[[1]] + theme(legend.position = "top", legend.key.spacing.y = unit(0, "mm"),
                                                         legend.key.width = unit(2, "mm"), legend.box.spacing = unit(0, "mm")) +
                                         guides(colour = guide_legend(nrow = as.integer(Sys.getenv("LEG_ROWS", 2)), byrow = TRUE)),
                                       "guide-box-top")
    grid <- wrap_plots(wrap_elements(full = leg), grid & theme(legend.position = "none"), ncol = 1) +
      plot_layout(heights = unit(c(LA, FX[2]), "mm")) + plot_annotation(theme = theme(plot.margin = margin(PM[1], PM[2], PM[3], PM[4], "mm")))
  }
  WH <- size_of(grid); W <- WH[1]; H <- WH[2]
  cat(sprintf("plotting area %g x %g mm per panel -> file %g x %g mm
", FX[1], FX[2], W, H))
}
name <- sprintf("Fig6_region_control_CDF_def%s%s_%gx%gmm", paste(DEFS, collapse = ""), SUF, W, H)
for (e in c("png", "svg", "pdf")) dir.create(file.path(HERE, "..", e), showWarnings = FALSE)
ggsave(file.path(OUTR, "png", paste0(name, ".png")), grid, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), grid, width = W, height = H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
