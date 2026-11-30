# Figure 6C / 6E as CDFs, one per loop rule - the "A" / "B" / "C" values of the `definition`
# column: "A" the Chaewon rule, "B" the Chan-Woo rule, "C" the Seonghan rule (2026-10-19)
#
# Why CDFs. Both readouts are hard to show as boxes or violins: 3'UTR motif density is zero-inflated (52-66 % of the
# control genes carry no Chan-Woo-rule motif, 75-97 % none under the Seonghan rule), so medians and quartiles sit on 0; per-motif
# phastCons piles up at 0 and at 1. A CDF shows both on a linear axis: the height where a curve starts is the
# fraction at 0, and a curve lying to the right / below is the higher distribution. Same format as Figure 4A / 5.
# The x axis of the density panel is limited for reading only; every gene is in the curve and in the test.
#
# Groups (as Fig6C / 6E): MixT-down (78 analysable of 81), its 3'UTR GC x length matched set (3 x 3 bins, 10 per gene),
# Axon-translated ('Axon (cleaned)' 167), Others (analysable, not MixT-down / dCKO-down / Axon).
# The matched set (expression_matched_check.py) is drawn from g04 'Others' = every analysable gene except MixT-down, so,
# unlike the Others curve, it includes dCKO-down: 101 of its 742 genes. Kept on purpose (user, 2026-10-21): the readout is
# MixT-down vs background and dCKO-down in the control only makes it conservative.
# Loop definitions (all three kept side by side, B this study, A co-author definition, C collaborating laboratory):
#   A  35-nt fold, co-author rule as written (loop may start at window index 15-17)
#   B  A + the loop is exactly the CNGGN
#   C  200-nt fold, CNGGN exactly the pentaloop closed by >= 2 bp
# Statistics: density - Mann-Whitney, MixT-down vs each control, BH over 3; phastCons per motif - gene-cluster bootstrap of
# the difference in motif-weighted means (genes resampled within group, 10,000 x), BH over 3. Stars in the legend = the
# control vs MixT-down.
# Usage: Rscript fig6ce_cdf.R   -> png|svg|pdf/Fig6C_density_CDF_def{A,B,C}_*, Fig6E_phastCons_motif_CDF_def{A,B,C}_*,
#                                  Fig6CE_definition_comparison_*; stats/fig6ce_cdf_stats.csv
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork); library(ggtext) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# DATA_DIR (user, 2026-10-30): render the same panel from a different input folder without touching
# the adopted one. Default is the adopted data/, so every existing recipe reproduces unchanged.
# archive 2026-11-03: the default input is this panel folder's own data/ (the phyloP-substituted
# sites table), not the Desktop working copy, so the folder reproduces itself. DATA_DIR overrides it.
SCR <- Sys.getenv("DATA_DIR", file.path(HERE, "..", "data"))
# archive 2026-11-03: a re-run from the archive writes to <panel>/_rebuild, never back into the panel
# folder. OUT_BASE / STATS_DIR override it.
OUTB <- Sys.getenv("OUT_BASE", file.path(HERE, "..", "_rebuild"))
STD <- Sys.getenv("STATS_DIR", file.path(OUTB, "stats"))
# archive 2026-11-08: STD was never CREATED, so a run from a genuinely clean checkout aborted at the
# fwrite below with "Unable to create new file for writing". The RUN.txt note claiming a byte-identical
# rebuild held only because _rebuild/stats happened to exist from an earlier run. Same defect this
# archive already fixed for figure 6e on 2026-11-04.
dir.create(STD, recursive = TRUE, showWarnings = FALSE)
PW <- as.numeric(Sys.getenv("PANEL_W", 32)); PH <- as.numeric(Sys.getenv("PANEL_H", 30))
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 7; LINE_PT <- 0.5; STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 6
# house style (figure_style_guide.md; user 2026-10-13 and 2026-10-20): every text 7 pt, legend and key included; stars 6 pt as Figure 4
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
DENS_XMAX <- as.numeric(Sys.getenv("DENS_XMAX", 4))

# MATCHED=expr swaps the matched control for the expression/GC/length-matched set (expression_matched_check.py,
# 3 x 3 x 3 bins incl. brain expression); outputs then carry "_exprmatched". Default = GC/length (3 x 3).
EXPR <- Sys.getenv("MATCHED", "expr") == "expr"   # default since 2026-10-19 (user): expression/GC/length
MLAB <- if (EXPR) "Expression/GC/length-matched" else "GC/length-matched"; SUF <- if (EXPR) "" else "_gclenmatched"; SUF <- paste0(SUF, Sys.getenv("MATCHED_SUF", ""))   # MATCHED_FILE / MATCHED_SUF: an alternative matched set, outputs suffixed (2026-10-22)
GRP <- c("MixT-down", MLAB, "Axon-translated", "Others")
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
DEF_TITLE <- c(A = "A: 35-nt fold", B = "B: loop = CNGGN", C = "C: 200-nt pentaloop")

m <- fread(file.path(SCR, "gene_metrics.tsv")); setnames(m, 1, "gene")
g04 <- fread(file.path(SCR, "group_membership_04.tsv")); gv2 <- fread(file.path(SCR, "group_membership.tsv"))
gm <- if (EXPR) fread(file.path(SCR, Sys.getenv("MATCHED_FILE", "mouse_gc_len_expr_matched.tsv")))[, group := "Matched to MixT-down"] else
  fread(file.path(SCR, "mouse_gc_matched_sets.tsv"))
OTH <- setdiff(gv2[group == "Others (non-dCKO-down)", gene], gv2[group == "Axon (cleaned)", gene])
SETS <- setNames(list(g04[group == "MixT-down", gene], gm[group == "Matched to MixT-down", gene],
                      gv2[group == "Axon (cleaned)", gene], OTH), GRP)
member <- rbindlist(lapply(GRP, function(k) data.table(grp = k, gene = SETS[[k]])))   # matched set may repeat genes: kept
sites <- fread(file.path(SCR, "sites_3utr_for_screen.csv"), select = c("gene", "kept_A", "kept_B", "kept_C", "mean_phastCons"))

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
lab_md <- function(g, q) {   # legend label: group name in Arial, stars in Segoe UI Symbol (ns in Arial)
  if (is.na(q)) return(g)
  s <- stars(q)
  if (s == "ns") sprintf("%s  ns", g)
  else sprintf("%s  <span style='font-family:\"%s\"; font-size:%gpt'>%s</span>", g, STAR_FONT, 5, gsub("*", STAR, s, fixed = TRUE))
}
# KEY_TOP (mm): the key line sits that far below the top of its key, i.e. on the FIRST line of a wrapped
# label (user 2026-10-20); unset = centred on the label
KEY_TOP <- suppressWarnings(as.numeric(Sys.getenv("KEY_TOP", NA)))
key_line <- function(data, params, size) {
  y <- if (is.na(KEY_TOP)) grid::unit(0.5, "npc") else grid::unit(1, "npc") - grid::unit(KEY_TOP, "mm")
  grid::segmentsGrob(0, y, 1, y,
  gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt"))
}
# Significance key inside each panel: a short line in the control's colour + the stars vs MixT-down (black), stacked in the
# empty lower-right corner. Group names live in ONE legend for the whole figure (top), so no panel carries a long legend.
cdf_panel <- function(d, xlab, xlim, xbreaks, q, title, show_x = TRUE, show_y = TRUE, legend = FALSE) {
  key <- data.table(grp = factor(GRP[-1], GRP), lab = gsub("*", STAR, stars(q), fixed = TRUE), ns = stars(q) == "ns",
                    y = c(0.35, 0.21, 0.07) + as.numeric(Sys.getenv("KEY_DY", 0)))   # KEY_DY: lift the key (user 2026-10-20)   # 0.14 apart: 7-pt keys do not touch
  span <- diff(xlim); x0 <- xlim[1] + as.numeric(Sys.getenv("KEY_X", 0.56)) * span; x1 <- x0 + 0.12 * span; xt <- x1 + 0.04 * span
  ggplot(d, aes(v, colour = grp)) +
    stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key_line) +
    (if (!STAT_TOP) annotate("segment", x = x0, xend = x1, y = key$y, yend = key$y, colour = LINE_COL[as.character(key$grp)],
             linewidth = lw(0.75))) +
    (if (!STAT_TOP) annotate("text", x = xt, y = key$y, label = key$lab, hjust = 0, vjust = 0.45,
             family = ifelse(key$ns, FONT, STAR_FONT), size = pt(ifelse(key$ns, SMALL_PT, STAR_PT)), colour = "black")) +
    scale_colour_manual(values = LINE_COL, breaks = GRP, labels = DISP, name = NULL,
                        guide = guide_legend(nrow = as.integer(Sys.getenv("SINGLE_LEG_ROWS", 1)),
                                           byrow = Sys.getenv("LEG_BYROW") == "1")) +
    scale_x_continuous(breaks = xbreaks) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = xlim, ylim = c(0, 1), expand = FALSE, clip = "on") +
    labs(x = if (show_x) xlab else NULL, y = if (show_y) "CDF" else NULL, title = title,
         subtitle = if (STAT_TOP) stat_md(q) else NULL) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
          axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(1, "mm"),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1, unit = "mm")),
          plot.subtitle = ggtext::element_markdown(size = FONT_PT, colour = "black", hjust = 0.5,
                                                   margin = margin(b = 1, r = as.numeric(Sys.getenv("STAT_SHIFT", 0)),
                                                                   unit = "mm")),
          legend.position = if (legend) Sys.getenv("SINGLE_LEG_POS", "top") else "none",
          # SINGLE_LEG_POS=inside + LEG_IN="x,y": legend inside the panel, bottom-left corner at (x, y)
          legend.position.inside = as.numeric(strsplit(Sys.getenv("LEG_IN", "0.40,0.06"), ",")[[1]]),
          # LEG_GAP: mm after each legend label; the default 2 plus the default key spacing left a 7-mm gap between the
          # two columns of a 2 x 2 legend, which clipped "Axon-translated" in a 38-mm panel
          legend.text = element_text(size = SMALL_PT, colour = "black",
                                     margin = margin(l = 0.8, r = as.numeric(Sys.getenv("LEG_GAP", 2)), unit = "mm")),
          legend.key.spacing.x = unit(as.numeric(Sys.getenv("LEG_KEYSPACE", 2)), "mm"),
          legend.justification = (function(j) if (grepl(",", j)) as.numeric(strsplit(j, ",")[[1]]) else j)(Sys.getenv("LEG_JUST", "center")),
          legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_VSPACE", 0)), "mm"),   # LEG_VSPACE: mm between legend rows
          # LEG_LOC=plot: align the legend to the whole panel, not to the plotting area - the y axis otherwise
          # costs a narrow single panel ~9 mm of legend width
          legend.location = Sys.getenv("LEG_LOC", "panel"),
          legend.key.width = unit(as.numeric(Sys.getenv("LEG_KEY_W", 3)), "mm"), legend.key.height = unit(2.3, "mm"),
          legend.background = leg_bg(), legend.margin = leg_mg(), legend.box.spacing = unit(LBS, "mm"),
          # PLOT_TOP: top margin in mm - set it to the region CDF's title height so the two panels' y = 1 lines line up
          plot.margin = margin(as.numeric(Sys.getenv("PLOT_TOP", PM[1])), PM[2], PM[3], PM[4], "mm"))
}
XLAB_C <- "Stem-loops per kb of 3′ UTR"; XLAB_E <- Sys.getenv("XLAB_E", "phastCons per motif")   # 2026-10-22 audit: "phastCons score" (no bare "motif")
# XLIM_E / XBRK_E (2026-11-02): the conservation panel's x range. phastCons is a 0-1 probability, so the
# default is unchanged; phyloP is a signed -log p and needs its own range. Comma-separated, e.g.
# XLIM_E=-1,3 XBRK_E=-1,1,3. With both unset every existing recipe reproduces byte for byte.
ELIM <- if (nzchar(Sys.getenv("XLIM_E"))) as.numeric(strsplit(Sys.getenv("XLIM_E"), ",")[[1]]) else c(0, 1)
EBRK <- if (nzchar(Sys.getenv("XBRK_E"))) as.numeric(strsplit(Sys.getenv("XBRK_E"), ",")[[1]]) else c(0, 0.5, 1)
# READOUT=fold (2026-11-02): the left panel becomes the FOLD RATE PER CNGGN SITE - folded sites over
# the CNGGN sites of the same 3' UTR - instead of stem-loops per kb. It is a rate per site, so
# carrying more CNGGN cannot produce it and the 3'UTR GC argument has nowhere to enter. Groups,
# matched set, test and style are unchanged; with READOUT unset every existing recipe reproduces.
FOLD <- Sys.getenv("READOUT") == "fold"
if (FOLD) { XLAB_C <- Sys.getenv("XLAB_C", "Folded fraction of CNGG(N) sites")
            DENS_XMAX <- as.numeric(Sys.getenv("DENS_XMAX", 0.2)) }
XBRK <- if (FOLD) seq(0, DENS_XMAX, DENS_XMAX / 2) else seq(0, DENS_XMAX, 1)
CNAME <- if (FOLD) "Fig6S_foldrate_CDF" else "Fig6C_density_CDF"

set.seed(20261019); B <- 10000
boot_mean <- function(s, n) { i <- sample.int(length(s), replace = TRUE); sum(s[i]) / sum(n[i]) }
ST <- list(); DD <- list()
for (D in c("A", "B", "C")) {
  # density (or, with READOUT=fold, the fold rate per CNGGN site), every gene of every group
  dd <- if (FOLD) merge(member, sites[, .(v = mean(get(paste0("kept_", D)))), by = gene], by = "gene")[is.finite(v)]
        else merge(member, m[, .(gene, v = get(paste0(D, "_per_kb")))], by = "gene")[is.finite(v)]
  dd[, grp := factor(grp, GRP)]
  qd <- rbindlist(lapply(GRP[-1], function(k) data.table(def = D, readout = if (FOLD) "fold rate per CNGGN site" else "density", vs = k,
          n_MT = dd[grp == "MixT-down", .N], n_ctrl = dd[grp == k, .N],
          MT = mean(dd[grp == "MixT-down", v]), ctrl = mean(dd[grp == k, v]),
          pct0_MT = 100 * mean(dd[grp == "MixT-down", v] == 0), pct0_ctrl = 100 * mean(dd[grp == k, v] == 0),
          p = wilcox.test(dd[grp == "MixT-down", v], dd[grp == k, v])$p.value)))
  qd[, q := p.adjust(p, "BH")]
  # phastCons, one value per motif
  s <- sites[get(paste0("kept_", D)) == TRUE & is.finite(mean_phastCons), .(gene, v = mean_phastCons)]
  dm <- merge(member, s, by = "gene", allow.cartesian = TRUE); dm[, grp := factor(grp, GRP)]
  bg <- dm[, .(s = sum(v), n = .N), by = .(grp, gene)]
  qm <- rbindlist(lapply(GRP[-1], function(k) {
    a <- bg[grp == "MixT-down"][order(gene)]; b <- bg[grp == k][order(gene)]
    set.seed(20261019 + match(k, GRP[-1]))   # genes in name order, one seed per control: same numbers as fig6e_conservation.R
    obs <- sum(a$s) / sum(a$n) - sum(b$s) / sum(b$n)
    bd <- replicate(B, boot_mean(a$s, a$n) - boot_mean(b$s, b$n))
    data.table(def = D, readout = "phastCons per motif", vs = k, n_MT = sum(a$n), n_ctrl = sum(b$n),
               MT = sum(a$s) / sum(a$n), ctrl = sum(b$s) / sum(b$n), pct0_MT = NA_real_, pct0_ctrl = NA_real_,
               p = min(1, 2 * min(mean(bd <= 0), mean(bd >= 0)) + 1 / B)) }))
  qm[, q := p.adjust(p, "BH")]
  ST[[D]] <- rbind(qd, qm)
  cat(sprintf("definition %s: density beyond x = %g not visible: %s\n", D, DENS_XMAX,
              paste(dd[, .(k = sum(v > DENS_XMAX)), by = grp][, paste0(grp, " ", k)], collapse = ", ")))
  DD[[D]] <- list(dd = dd, dm = dm, qd = qd$q, qm = qm$q)
}
S <- rbindlist(ST); print(S[, .(def, readout, vs, n_MT, n_ctrl, MT = signif(MT, 3), ctrl = signif(ctrl, 3),
                               pct0_MT = round(pct0_MT, 1), pct0_ctrl = round(pct0_ctrl, 1), p = signif(p, 2), q = signif(q, 2))])
fwrite(S, file.path(STD, paste0("fig6ce_cdf_stats", SUF, ".csv")))

save3 <- function(p, name, w, h) {
  # archive 2026-11-04: recursive, so the folder can rebuild itself from scratch - without it
# dir.create cannot make <panel>/_rebuild/png when _rebuild does not exist yet and ggsave aborts.
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUTB, e), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUTB, "png", paste0(name, ".png")), p, width = w, height = h, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTB, "svg", paste0(name, ".svg")), p, width = w, height = h, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTB, "svg", paste0(name, ".svg")), file.path(OUTB, "pdf", paste0(name, ".pdf")))
  cat("wrote", name, "\n")
}
# single panels: group legend on top (adds ~4 mm); grid: one collected legend, x titles on the middle column, y on the first
# SINGLE_LEGEND=0: no legend on the single panels - for the assembled figure, where the region-control CDF carries the one
# legend for the whole figure (at 32-36 mm the top legend did not fit and its text was clipped)
SL <- Sys.getenv("SINGLE_LEGEND", "1") == "1"
EH <- if (SL) as.numeric(Sys.getenv("SINGLE_EH", 4)) else 0   # SINGLE_EH: mm the legend takes
# SINGLE_DEFS=B: only that definition's single panels, and without the "B: loop = CNGGN" title - the paper uses
# the Chan-Woo rule only (user, 2026-10-20); the three-rule comparison is drawn on request, for the co-authors
SDEF <- strsplit(Sys.getenv("SINGLE_DEFS", "A,B,C"), ",")[[1]]
TT <- function(D) if (length(SDEF) > 1) DEF_TITLE[[D]] else NULL
# BLANK_TITLE=1: an empty 7-pt title, the same height as Fig 6B's region titles, so the two plotting areas start
# at the same height when the user places the files top-aligned
if (Sys.getenv("BLANK_TITLE") == "1") TT <- function(D) " "
for (D in SDEF) {
  x <- DD[[D]]
  save3(cdf_panel(x$dd, XLAB_C, c(0, DENS_XMAX), XBRK, x$qd, TT(D), legend = SL),
        sprintf("%s_def%s%s%s_%gx%gmm", CNAME, D, SUF, if (SL) "" else "_noleg", PW, PH + EH), PW, PH + EH)
  pe <- cdf_panel(x$dm, XLAB_E, ELIM, EBRK, x$qm, TT(D), legend = SL)
  if (!is.null(FX)) {
    pe <- wrap_plots(pe) + plot_layout(widths = unit(FX[1], "mm"), heights = unit(FX[2], "mm"))
    # LEG_ABOVE=<mm>: legend in a strip above the (blank) title, as in Fig 6B
    LA <- suppressWarnings(as.numeric(Sys.getenv("LEG_ABOVE", NA)))
    if (!is.na(LA)) {
      leg <- cowplot::get_plot_component(pe[[1]] + theme(legend.position = "top", legend.box.spacing = unit(0, "mm")),
                                         "guide-box-top")
      pe <- wrap_plots(wrap_elements(full = leg), pe & theme(legend.position = "none"), ncol = 1) +
        plot_layout(heights = unit(c(LA, FX[2]), "mm")) + plot_annotation(theme = theme(plot.margin = margin(PM[1], PM[2], PM[3], PM[4], "mm")))
    }
    WH <- size_of(pe)
    cat(sprintf("plotting area %g x %g mm -> file %g x %g mm
", FX[1], FX[2], WH[1], WH[2]))
    save3(pe, sprintf("Fig6E_phastCons_motif_CDF_def%s%s_%gx%gmm", D, SUF, WH[1], WH[2]), WH[1], WH[2])
  } else
  save3(pe, sprintf("Fig6E_phastCons_motif_CDF_def%s%s%s_%gx%gmm", D, SUF, if (SL) "" else "_noleg", PW, PH + EH), PW, PH + EH)
}
if (Sys.getenv("SKIP_GRID") == "1") quit(save = "no")
G <- list()
for (D in c("A", "B", "C")) {
  x <- DD[[D]]; mid <- D == "B"; first <- D == "A"
  G[[paste0("C", D)]] <- cdf_panel(x$dd, XLAB_C, c(0, DENS_XMAX), seq(0, DENS_XMAX, 1), x$qd, DEF_TITLE[[D]], mid, first, TRUE)
  G[[paste0("E", D)]] <- cdf_panel(x$dm, XLAB_E, ELIM, EBRK, x$qm, "", mid, first, TRUE)
}
grid <- ((G$CA | G$CB | G$CC) / (G$EA | G$EB | G$EC)) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom")
save3(grid, sprintf("Fig6CE_definition_comparison%s_%gx%gmm", SUF, 3 * PW, 2 * PH + 4), 3 * PW, 2 * PH + 4)
