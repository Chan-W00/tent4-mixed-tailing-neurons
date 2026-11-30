# Human cells, TENT4A/B inhibition: do the orthologs of our mouse target sets fall? (2026-10-18; 4 groups 2026-10-19)
# Public GSE150596 - human embryonic stem cells, RG7834 1 uM vs DMSO, 3 vs 3 (our drug, 10x our dose).
# Drawn as the Figure 5 knockdown CDFs (CDF + violin/box inset), with the four groups of the Figure 6 mouse CDFs
# (user, 2026-10-19): the target set (dCKO-down = Table S1 dCKO-down, 443; 404 human orthologs expressed here), its
# matched background, Axon-translated orthologs ('Axon (cleaned)', not in the target set) and Others (every other gene
# expressed here, CPM >= 1, excluding the Axon-translated and MixT-down orthologs, as the mouse Others).
# Matched background: hESC expression + 3'UTR length + 3'UTR GC (human_hesc_panel_stats.py - in these cells abundance and
# 3'UTR GC both predict the RG7834 response, so this panel needs its own human-side matching); its p is the two-sided
# empirical p of the set median against 10,000 matched draws, READ from stats/human_hesc_panel_stats.csv.
# vs Axon-translated and vs Others: Mann-Whitney. BH over the 3 tests; all three brackets drawn.
# Colours as the Fig 6 mouse CDFs: target purple, matched black, Axon-translated teal, Others pale grey.
# Usage: SET=dCKO-down|MixT-down Rscript fig6_human_hesc_cdf.R [w h]   (default 54.2 x 35, as Figure 5)
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
ST <- file.path(HERE, "..", "stats"); SCR <- file.path(HERE, "..", "data")
# archive 2026-11-08: ST is an INPUT directory - the three fread() calls below read this panel's own
# archived statistics from it - but it was also the WRITE target, so a re-run rewrote a live record in
# the panel folder. Reads stay on ST; the write goes to <panel>/_rebuild/stats, with STATS_DIR to
# override. Same split as figures 6a, 6b and s6c got the same day. Do not point ST at _rebuild: the
# inputs are not there.
STD <- Sys.getenv("STATS_DIR", file.path(HERE, "..", "_rebuild", "stats"))
dir.create(STD, recursive = TRUE, showWarnings = FALSE)
SET <- Sys.getenv("SET", "dCKO-down")
# archive 2026-11-08: the output STEM was built from SET, so renaming the term to MixT silently renamed
# every file this script writes - breaking every manifest, RUN.txt and recorded md5 that names them, and
# adding a second stats file beside the first instead of replacing it. The ruling is that FILE NAMES ARE
# NOT RENAMED, and that covers a name a script generates as much as one typed by hand. So the label and
# the file-name token are now separate: SET is the TEXT DRAWN in the panel, TAG is the TOKEN USED IN FILE
# NAMES, and TAG defaults to the historical token (MixT-down -> MTdown, dCKO-down -> dCKOdown). SET_TAG
# overrides it (MixTdown -> MTdown; a set without the prefix is untouched). Do not reunite them: the drawn term and the archived filename move on different clocks.
TAG <- Sys.getenv("SET_TAG", sub("^MixT", "MT", gsub("-", "", SET)))
PS <- fread(file.path(ST, "human_hesc_panel_stats.csv"))[gene_set == SET]
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- c(args[1], 54.2)[!is.na(c(args[1], 54.2))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 5
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
MB <- "Matched"; AX <- "Axon-translated"
# Axon-translated left out by default (user, 2026-10-19): hESC have no axons, and the question here - do TENT4A/B-
# dependent transcripts fall specifically - is answered by the matched background; AXON=1 draws the 4-group version.
# Without it Others = every other gene expressed here (Axon / MixT-down orthologs are excluded only when Axon is drawn).
WITH_AXON <- Sys.getenv("AXON", "0") == "1"
GRP <- if (WITH_AXON) c("Others", AX, MB, SET) else c("Others", MB, SET)   # inset order, target on the right
# NO_MATCH=1 (user 2026-10-22, 6H and S6G): no matched group. The panel asks whether the genes we call targets respond in
# another cell type, so the comparison is targets vs every other gene measured; the matched background was built on hESC
# expression / 3'UTR length / GC, properties of these cells, not of our biology. Its result is kept for the record
# (stats/human_hesc_panel_stats.csv; audit 2026-10-22: 67 observed vs 64 matched; like-for-like p 0.05-0.18).
NO_MATCH <- Sys.getenv("NO_MATCH") == "1"
if (NO_MATCH) GRP <- setdiff(GRP, MB)
LINE_COL <- c(Others = "#C8C8C8", `Axon-translated` = "#4A9BB8", Matched = "#000000", "#7B2CBF")
FILL     <- c(Others = "#EEEEEE", `Axon-translated` = "#8FC1D2", Matched = "#616161", "#7B2CBF")
VIOLIN   <- c(Others = "#C8C8C8", `Axon-translated` = "#8FC1D2", Matched = "#616161", "#B38BDC"); MEDIAN <- "#00FF00"
names(LINE_COL)[4] <- names(FILL)[4] <- names(VIOLIN)[4] <- SET
LINE_COL <- LINE_COL[GRP]; FILL <- FILL[GRP]; VIOLIN <- VIOLIN[GRP]
X_LIM <- as.numeric(strsplit(Sys.getenv("XLIM", "-0.5,0.5"), ",")[[1]])

g <- fread(file.path(ST, "human_hesc_genes.csv"))
setnames(g, make.names(names(g)))
col <- make.names(SET)
gv2 <- fread(file.path(SCR, "group_membership.tsv"))
axon <- toupper(gv2[group == "Axon (cleaned)", gene])
g[, is_axon := toupper(gene) %in% axon]
tgt <- g[get(col) == TRUE, l2fc]
ax  <- g[get(col) == FALSE & is_axon, l2fc]
oth <- if (WITH_AXON) g[get(col) == FALSE & !is_axon & MixT.down == FALSE, l2fc] else g[get(col) == FALSE, l2fc]
mat <- fread(file.path(ST, "human_hesc_matched_draws_full.csv"))[gene_set == SET, l2fc]
x <- rbind(data.table(v = oth, group = "Others"), if (WITH_AXON) data.table(v = ax, group = AX),
           if (!NO_MATCH) data.table(v = mat, group = MB), data.table(v = tgt, group = SET))
x[, group := factor(group, GRP)]

S <- data.table(vs = c(MB, AX, "Others"), n_target = length(tgt), n_ctrl = c(PS$n_matched, length(ax), length(oth)),
                median_target = median(tgt), median_ctrl = c(PS$background, median(ax), median(oth)),
                test = c("empirical, 100,000 matched draws", "Mann-Whitney", "Mann-Whitney"),
                p = c(PS$p_matched, wilcox.test(tgt, ax)$p.value, wilcox.test(tgt, oth)$p.value))
if (!WITH_AXON) S <- S[vs != AX]
if (NO_MATCH) S <- S[vs != MB]
S[, q := p.adjust(p, "BH")]
print(S); fwrite(S, file.path(STD, sprintf("human_hesc_panel_%dgroup_stats_%s.csv", length(GRP), TAG)))
cat(sprintf("outside x range: %d of %d\n", x[v < X_LIM[1] | v > X_LIM[2], .N], nrow(x)))

stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
LAB <- c(Others = "Others", `Axon-translated` = AX, Matched = "Expression/GC/\nlength-matched", SET)
N_LAB <- c(Others = format(length(oth), big.mark = ","), `Axon-translated` = length(ax), Matched = PS$n_matched, length(tgt))
names(LAB)[4] <- names(N_LAB)[4] <- SET
LAB <- LAB[GRP]; N_LAB <- N_LAB[GRP]

base_theme <- function() theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(1, "mm"))
# inset y from the bulk of the data, so the boxes do not collapse to a line; three brackets from the target
qq <- quantile(x$v, c(0.01, 0.99)); sp <- diff(qq)
K <- length(GRP)                                       # target sits at position K; brackets to K-1, ..., 1
br <- data.table(lo = (K - 1):1, hi = K, y = qq[2] + (0.08 + as.numeric(Sys.getenv("BR_STEP", 0.32)) * (0:(K - 2))) * sp,   # BR_STEP: bracket spacing
                 lab = sapply(S$q, stars))
br[, ns := lab == "ns"][, lab := ifelse(ns, "ns", gsub("*", STAR, lab, fixed = TRUE))]
IN_Y <- c(qq[1] - 0.04 * sp, max(br$y) + 0.30 * sp)
inset <- ggplot(x, aes(group, v)) +
  geom_violin(aes(fill = group, colour = group), alpha = 0.35, width = 0.85, trim = TRUE, linewidth = lw(0.25)) +
  geom_boxplot(aes(fill = group), width = 0.34, outlier.shape = NA, colour = "black", linewidth = lw(LINE_PT),
               median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
  geom_segment(data = br, aes(x = lo - 0.15, xend = hi + 0.15, y = y, yend = y), inherit.aes = FALSE, linewidth = lw(LINE_PT)) +
  geom_text(data = br[ns == FALSE], aes(x = (lo + hi) / 2, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.3, family = STAR_FONT, size = pt(STAR_PT)) +
  geom_text(data = br[ns == TRUE], aes(x = (lo + hi) / 2, y = y, label = lab), inherit.aes = FALSE,
            vjust = -0.4, family = FONT, size = pt(SMALL_PT)) +
  scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = VIOLIN, guide = "none") +
  scale_x_discrete(labels = N_LAB) +   # n per group (legend says "n under the inset")
  scale_y_continuous(breaks = 0) +   # one reference tick: the CDF axis carries the values, the inset the comparison
  coord_cartesian(xlim = c(0.5, K + 0.5), ylim = IN_Y, expand = FALSE, clip = "on") +
  labs(x = NULL, y = NULL) + base_theme() +
  theme(axis.text.y = element_text(size = SMALL_PT),
        axis.text.x = element_text(size = 5, colour = "black", margin = margin(t = 0.4, unit = "mm")), axis.ticks.x = element_blank(),
        axis.ticks.length = unit(0.8, "mm"), panel.background = element_blank(), plot.background = element_blank(),
        plot.margin = margin(0, 0, 0, 0))
key_line_box <- function(data, params, size) grid::grobTree(
  grid::segmentsGrob(0, 0.5, 1, 0.5, gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt")),
  grid::rectGrob(width = unit(1.3, "mm"), height = unit(1.5, "mm"),
                 gp = grid::gpar(fill = FILL[match(data$colour, LINE_COL)], col = "black", lwd = LINE_PT / 0.75)))
p <- ggplot(x, aes(v, colour = group)) +
  stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key_line_box) +
  annotation_custom(ggplotGrob(inset), xmin = 0.03, xmax = X_LIM[2], ymin = 0.02, ymax = 0.70) +
  scale_colour_manual(values = LINE_COL, name = NULL, breaks = intersect(c(SET, MB, AX, "Others"), GRP), labels = LAB,
                      guide = guide_legend(override.aes = list(linewidth = lw(0.75)))) +
  scale_x_continuous(breaks = seq(X_LIM[1], X_LIM[2], 0.5)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = X_LIM, ylim = c(0, 1), expand = FALSE, clip = "on") +
  labs(title = "Human ESC, RG7834", x = bquote("Log"[2]*"FC (RG7834/DMSO)"), y = "CDF") +
  base_theme() +
  theme(plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1.5, unit = "mm")),
        legend.position = "inside", legend.position.inside = c(0.02, 1), legend.justification = c(0, 1),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.8, unit = "mm")),
        legend.key.width = unit(3.8, "mm"), legend.key.height = unit(2.4, "mm"), legend.key.spacing.y = unit(0, "mm"),
        legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(1.75, 1.5, 4.69, 1, "mm"))
name <- sprintf("Fig6_human_hESC_RG7834_%s_CDF%s_%gx%gmm", TAG, if (WITH_AXON) "_withAxon" else "", FIG_W, FIG_H)
for (e in c("png", "svg", "pdf")) dir.create(file.path(HERE, "..", e), showWarnings = FALSE)
ggsave(file.path(OUTR, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")

# SQUARE=1 (user 2026-10-20): same row as the loop-retention curve (Fig 6F), so the same form - square FIX_PANEL-mm
# plotting area, boxed legend on the right (full names wrapped, key on the first line, n under each name), Matched
# orange. A violin/box inset does not fit a 20-mm panel, so the comparison is the in-panel key of Fig 6A/B (coloured
# line + stars vs the target; same q as above). The dataset goes into the x title instead of a plot title, so the
# plotting area lines up with Fig 6F when the two files are top-aligned.
if (Sys.getenv("SQUARE") == "1") {
  library(patchwork)
  FXP <- as.numeric(Sys.getenv("FIX_PANEL", 20.3)); KT <- as.numeric(Sys.getenv("KEY_TOP", 1.2))
  COL2 <- LINE_COL; COL2[["Matched"]] <- "#E69F00"
  LAB2 <- c(Others = sprintf("Others\nn = %s", N_LAB[["Others"]]),
            Matched = sprintf("Expression/\nGC/length-\nmatched\nn = %s", N_LAB[["Matched"]]))
  LAB2[[SET]] <- sprintf("%s\nn = %s", SET, N_LAB[[SET]])
  if (WITH_AXON) LAB2[[AX]] <- sprintf("Axon-\ntranslated\nn = %s", N_LAB[[AX]])
  key_line2 <- function(data, params, size) {
    y <- grid::unit(1, "npc") - grid::unit(KT, "mm")
    grid::segmentsGrob(0, y, 1, y, gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt"))
  }
  span <- diff(X_LIM); KX <- as.numeric(Sys.getenv("KEY_X", 0.45))   # with an 8 %-of-span key line the fourth star still fits a 20-mm panel
  kk <- data.table(grp = S$vs, lab = sapply(S$q, stars))[, y := rev(seq(0.07, by = 0.14, length.out = .N)) +
    as.numeric(Sys.getenv("KEY_DY", 0))]   # rows at 0.21 / 0.07: the curves stay above 0.3 right of the key
  kk[, ns := lab == "ns"][, txt := ifelse(ns, "ns", gsub("*", STAR, lab, fixed = TRUE))]
  x0 <- X_LIM[1] + KX * span; x1 <- x0 + as.numeric(Sys.getenv("KEY_LEN", 0.08)) * span; xt <- x1 + 0.04 * span
  brk <- intersect(c(SET, MB, AX, "Others"), GRP)
  # INSET=1 (user 2026-10-20: "the CDF here is meant to carry its inset"): the violin/box inset of the default version,
  # rebuilt with the orange Matched, house medians (black) and 7-pt / 6-pt text; n moves to the legend, so the inset
  # x axis carries no labels. INSET_BOX = "xmin,xmax,ymin,ymax" in data units of the CDF.
  INSET <- Sys.getenv("INSET", "1") == "1"
  if (INSET) {
    FILL2 <- FILL; FILL2[["Matched"]] <- "#E69F00"; VIO2 <- VIOLIN; VIO2[["Matched"]] <- "#F2C66D"
    br2 <- copy(br)
    inset2 <- ggplot(x, aes(group, v)) +
      geom_violin(aes(fill = group, colour = group), alpha = 0.35, width = 0.85, trim = TRUE, linewidth = lw(0.25)) +
      geom_boxplot(aes(fill = group), width = 0.34, outlier.shape = NA, colour = "black", linewidth = lw(LINE_PT),
                   median.colour = Sys.getenv("MEDIAN_COL", "white"), median.linewidth = lw(LINE_PT * 2)) +
      geom_segment(data = br2, aes(x = lo - 0.15, xend = hi + 0.15, y = y, yend = y), inherit.aes = FALSE, linewidth = lw(LINE_PT)) +
      # glyph centre a fixed distance above the line (a bottom-anchored vjust let the stars sit on it)
      geom_text(data = br2[ns == FALSE], aes(x = (lo + hi) / 2, y = y + as.numeric(Sys.getenv("STAR_GAP", 0.09)) * sp, label = lab),
                inherit.aes = FALSE, vjust = 0.5, family = STAR_FONT, size = pt(6)) +
      geom_text(data = br2[ns == TRUE], aes(x = (lo + hi) / 2, y = y, label = lab), inherit.aes = FALSE,
                vjust = -0.3, family = FONT, size = pt(FONT_PT)) +
      scale_fill_manual(values = FILL2, guide = "none") + scale_colour_manual(values = VIO2, guide = "none") +
      scale_y_continuous(breaks = 0) +
      coord_cartesian(xlim = c(0.5, K + as.numeric(Sys.getenv("INSET_RPAD", 0.75))), ylim = c(IN_Y[1], IN_Y[2] + as.numeric(Sys.getenv("INSET_TOP", 0.05)) * sp),   # RPAD: room for the 4 stars of the last bracket
                      expand = FALSE, clip = "on") +
      labs(x = NULL, y = NULL) + base_theme() +
      theme(axis.text.y = element_text(size = FONT_PT), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            axis.ticks.length = unit(0.8, "mm"), panel.background = element_blank(), plot.background = element_blank(),
            plot.margin = margin(0, 0, 0, 0))
    IB <- as.numeric(strsplit(Sys.getenv("INSET_BOX", "0.02,0.5,0.03,0.62"), ",")[[1]])
  }
  p2 <- ggplot(x, aes(v, colour = group)) +
    stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key_line2) +
    (if (INSET) annotation_custom(ggplotGrob(inset2), xmin = IB[1], xmax = IB[2], ymin = IB[3], ymax = IB[4]) else
      list(annotate("segment", x = x0, xend = x1, y = kk$y, yend = kk$y, colour = COL2[kk$grp], linewidth = lw(0.75)),
           annotate("text", x = xt, y = kk$y, label = kk$txt, hjust = 0, vjust = 0.45,
                    family = ifelse(kk$ns, FONT, STAR_FONT), size = pt(ifelse(kk$ns, FONT_PT, 6))))) +
    scale_colour_manual(values = COL2, name = NULL, breaks = brk, labels = LAB2[brk]) +
    guides(colour = guide_legend(ncol = 1)) +
    scale_x_continuous(breaks = seq(X_LIM[1], X_LIM[2], 0.5)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = X_LIM, ylim = c(0, 1), expand = FALSE, clip = "on") +
    labs(x = "hESC Log<sub>2</sub>FC<br>(RG7834/DMSO)", y = "CDF") +   # markdown: atop() left a full blank line
    base_theme() +
    theme(axis.title.x = ggtext::element_markdown(size = FONT_PT, colour = "black", lineheight = 1.1, halign = 0.5),
          legend.position = "right", legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_BOX_SPACE", 3)), "mm"),
          legend.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9, margin = margin(l = 0.6, r = 0.2, unit = "mm")),
          legend.key.width = unit(2, "mm"), legend.key.height = unit(2.3, "mm"),
          legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_VSPACE", 0.7)), "mm"),
          legend.background = element_rect(fill = "white", colour = "black", linewidth = lw(LINE_PT)),
          legend.margin = margin(0.6, 0.3, 0.6, 0.3, "mm"),
          plot.margin = margin(0.5, 0.3, 0.3, 0.3, "mm"))
  gr <- wrap_plots(p2) + plot_layout(widths = unit(FXP, "mm"), heights = unit(FXP, "mm"))
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 600)
  gg <- patchwork::patchworkGrob(gr)
  W2 <- ceiling(10 * grid::convertWidth(sum(gg$widths), "mm", valueOnly = TRUE)) / 10
  H2 <- ceiling(10 * grid::convertHeight(sum(gg$heights), "mm", valueOnly = TRUE)) / 10
  grDevices::dev.off()
  name2 <- sprintf("Fig6_human_hESC_RG7834_%s_CDF_legright%s_%gx%gmm", TAG, if (INSET) "_inset" else "", W2, H2)
  ggsave(file.path(OUTR, "png", paste0(name2, ".png")), gr, width = W2, height = H2, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTR, "svg", paste0(name2, ".svg")), gr, width = W2, height = H2, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name2, ".svg")), file.path(OUTR, "pdf", paste0(name2, ".pdf")))
  cat("wrote", name2, "\n")
}

# WIDE=1 (user 2026-10-20): the original form - legend inside top-left with the line+box key, violin/box inset with n
# under it - but the plotting area is FIX_W x FIX_H mm so the panel sits in one row with Fig 6F (20.3 mm tall): only
# the width grows. Matched orange as in every Fig 6 panel; text 7 pt, stars 6 pt. The dataset is in the x title (a plot
# title would push the plotting area below 6F's).
if (Sys.getenv("WIDE") == "1") {
  library(patchwork)
  FW <- as.numeric(Sys.getenv("FIX_W", 60)); FH <- as.numeric(Sys.getenv("FIX_H", 20.3))
  LINE3 <- LINE_COL; FILL3 <- FILL; VIO3 <- VIOLIN
  LINE3[["Matched"]] <- "#E69F00"; FILL3[["Matched"]] <- "#E69F00"; VIO3[["Matched"]] <- "#F2C66D"
  # VIOLIN_TRIM=1 (user 2026-10-20: the brackets sat on the violins): violins drawn from the pooled 1st-99th percentile
  # (qq, the same window the inset axis already shows), so the brackets just above qq[2] clear them. Boxes, medians and
  # every test still use all the data. The figure legend states the trim.
  xv <- if (Sys.getenv("VIOLIN_TRIM") == "1") x[v >= qq[1] & v <= qq[2]] else x
  inset3 <- ggplot(x, aes(group, v)) +
    geom_violin(data = xv, aes(fill = group, colour = group), alpha = 0.35, width = as.numeric(Sys.getenv("VIOLIN_W", 0.85)), trim = TRUE, linewidth = lw(0.25)) +
    geom_boxplot(aes(fill = group), width = 0.34, outlier.shape = NA, colour = "black", linewidth = lw(LINE_PT),
                 median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
    geom_segment(data = br, aes(x = lo - 0.15, xend = hi + 0.15, y = y, yend = y), inherit.aes = FALSE, linewidth = lw(LINE_PT)) +
    geom_text(data = br[ns == FALSE], aes(x = (lo + hi) / 2, y = y + as.numeric(Sys.getenv("STAR_GAP", 0.10)) * sp, label = lab),
              inherit.aes = FALSE, vjust = 0.5, family = STAR_FONT, size = pt(6)) +
    geom_text(data = br[ns == TRUE], aes(x = (lo + hi) / 2, y = y, label = lab), inherit.aes = FALSE,
              vjust = -0.4, family = FONT, size = pt(FONT_PT)) +
    scale_fill_manual(values = FILL3, guide = "none") + scale_colour_manual(values = VIO3, guide = "none") +
    # N_IN_LEG=1: n moves to the legend, the inset x axis carries no labels; INSET_RPAD: room right of the last box for
    # the stars of the shortest bracket
    scale_x_discrete(labels = if (Sys.getenv("N_IN_LEG") == "1") NULL else N_LAB) + scale_y_continuous(breaks = 0) +
    coord_cartesian(xlim = c(1 - as.numeric(Sys.getenv("INSET_LPAD", 0.5)), K + as.numeric(Sys.getenv("INSET_RPAD", 0.5))),
                    ylim = c(IN_Y[1], IN_Y[2] + as.numeric(Sys.getenv("INSET_TOP", 0.05)) * sp),
                    expand = FALSE, clip = "on") +
    labs(x = NULL, y = NULL) + base_theme() +
    theme(axis.text.y = element_text(size = FONT_PT),
          # N1_HJUST: the long Others n ("15,211") is pushed left of its box so it clears the next label at 7 pt
          axis.text.x = suppressWarnings(element_text(size = FONT_PT, colour = "black", margin = margin(t = 0.4, unit = "mm"),
                                                      hjust = c(as.numeric(Sys.getenv("N1_HJUST", 0.5)), rep(0.5, K - 1)))),
          axis.ticks.x = element_blank(), axis.ticks.length = unit(0.8, "mm"),
          panel.background = element_blank(), plot.background = element_blank(), plot.margin = margin(0, 0, 0, 0))
  key3 <- function(data, params, size) grid::grobTree(
    grid::segmentsGrob(0, 0.5, 1, 0.5, gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt")),
    grid::rectGrob(width = unit(1.3, "mm"), height = unit(1.5, "mm"),
                   gp = grid::gpar(fill = FILL3[match(data$colour, LINE3)], col = "black", lwd = LINE_PT / 0.75)))
  IB3 <- as.numeric(strsplit(Sys.getenv("INSET_BOX", "0.03,0.5,0.02,0.72"), ",")[[1]])
  inset_grob <- ggplotGrob(inset3)
  # STAT_OUT=1 (user 2026-10-20): the violins are drawn whole (no trim; the y window = the full data range of the three
  # groups) and the brackets + stars sit in their own strip ABOVE the violin panel, outside its axes; the strip shares the
  # violin panel's x scale (patchwork), so a bracket still spans its two boxes. STAT_H = strip height as a share of the
  # inset; INSET_BOX keeps the whole inset clear of the CDF curves.
  if (Sys.getenv("STAT_OUT") == "1") {
    XL <- c(1 - as.numeric(Sys.getenv("INSET_LPAD", 0.5)), K + as.numeric(Sys.getenv("INSET_RPAD", 0.5)))
    # VIO_WIN=q: the violin window is the pooled 1st-99th percentile (qq) - the violins are drawn from ALL data (not
    # trimmed) and only their thin tails run past the window edge; full range (default) squeezes the boxes to ~1 mm
    yr <- if (Sys.getenv("VIO_WIN") == "q") qq + c(-0.06, 0.06) * sp else range(x$v)
    yr <- yr + c(-0.03, 0.03) * diff(yr)
    # MID_TARGET=1 (user 2026-10-20: G much narrower): the target sits between its two controls (Others | target | Matched),
    # so both brackets are adjacent and fit ONE row - the 20.3-mm-tall panel had no room for two stacked rows
    MID <- Sys.getenv("MID_TARGET") == "1" && K == 3
    xi <- copy(x); if (MID) xi[, group := factor(as.character(group), c("Others", SET, MB))]
    vio <- ggplot(xi, aes(group, v)) +
      geom_violin(aes(fill = group, colour = group), alpha = 0.35, width = as.numeric(Sys.getenv("VIOLIN_W", 0.85)),
                  trim = TRUE, linewidth = lw(0.25)) +
      geom_boxplot(aes(fill = group), width = 0.34, outlier.shape = NA, colour = "black", linewidth = lw(LINE_PT),
                   median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
      scale_fill_manual(values = FILL3, guide = "none") + scale_colour_manual(values = VIO3, guide = "none") +
      # NO_N=1 (user 2026-10-20): no n under the boxes - n goes to the figure legend text - so the inset can be narrow and tall
      scale_x_discrete(labels = if (Sys.getenv("NO_N") == "1") NULL else N_LAB) + scale_y_continuous(breaks = 0) +
      coord_cartesian(xlim = XL, ylim = yr, expand = FALSE, clip = "on") +
      labs(x = NULL, y = NULL) + base_theme() +
      theme(axis.text.y = element_text(size = FONT_PT),
            axis.text.x = element_text(size = FONT_PT, colour = "black", margin = margin(t = 0.4, unit = "mm")),
            axis.ticks.x = element_blank(), axis.ticks.length = unit(0.8, "mm"),
            panel.background = element_blank(), plot.background = element_blank(), plot.margin = margin(0, 0, 0, 0))
    b2 <- copy(br)[, yy := seq(0.12, by = as.numeric(Sys.getenv("BR_STEP2", 0.5)), length.out = .N)]   # br row 1 = the short bracket (bottom)
    SG <- as.numeric(Sys.getenv("STAR_GAP2", 0.22))
    brk <- ggplot() +
      geom_segment(data = b2, aes(x = lo - 0.15, xend = hi + 0.15, y = yy, yend = yy), linewidth = lw(LINE_PT)) +
      geom_text(data = b2[ns == FALSE], aes(x = (lo + hi) / 2, y = yy + SG, label = lab), vjust = 0.5,
                family = STAR_FONT, size = pt(6)) +
      geom_text(data = b2[ns == TRUE], aes(x = (lo + hi) / 2, y = yy + SG, label = lab), vjust = 0.5,
                family = FONT, size = pt(FONT_PT)) +
      # clip OFF: the strip panel cut the tops of the stars (user 2026-10-20 "the stars are still cut")
      coord_cartesian(xlim = XL, ylim = c(0, max(b2$yy) + SG + 0.35), expand = FALSE, clip = "off") +
      theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
    SH <- as.numeric(Sys.getenv("STAT_H", 0.42))
    if (!MID && Sys.getenv("STRIP2_MM") != "") {
      # two stacked rows laid out in mm (user 2026-10-20: original order, stats in two rows): short bracket
      # (Matched-target) below, long one (Others-target) above; line, then the star centre 1.4 mm higher, rows 3 mm apart
      IN_MM <- (IB3[4] - IB3[3]) * FH; ST_MM <- as.numeric(Sys.getenv("STRIP2_MM")); SH <- ST_MM / IN_MM
      b2 <- copy(br)[order(hi - lo)][, yl := (0.5 + 3.0 * (seq_len(.N) - 1)) / ST_MM]
      brk <- ggplot(b2) +
        geom_segment(aes(x = lo - 0.15, xend = hi + 0.15, y = yl, yend = yl), linewidth = lw(LINE_PT)) +
        geom_text(aes(x = (lo + hi) / 2, y = yl + 1.4 / ST_MM, label = lab), vjust = 0.5,
                  family = ifelse(b2$ns, FONT, STAR_FONT), size = pt(ifelse(b2$ns, FONT_PT, 6))) +
        coord_cartesian(xlim = XL, ylim = c(0, 1), expand = FALSE, clip = "off") +
        theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
    }
    if (MID) {
      # strip laid out in mm: line 0.5 mm above the strip bottom, star centre 1.4 mm above the line, 1 mm headroom
      IN_MM <- (IB3[4] - IB3[3]) * FH; ST_MM <- as.numeric(Sys.getenv("STRIP_MM", 3.4)); SH <- ST_MM / IN_MM
      qv <- setNames(S$q, S$vs)
      b2 <- data.table(x0 = c(0.82, 2.08), x1 = c(1.92, 3.18), xm = c(1.5, 2.5),
                       lab = sapply(qv[c("Others", MB)], stars))[, ns := lab == "ns"][
                       , lab := ifelse(ns, "ns", gsub("*", STAR, lab, fixed = TRUE))]
      brk <- ggplot(b2) +
        geom_segment(aes(x = x0, xend = x1, y = 0.5 / ST_MM, yend = 0.5 / ST_MM), linewidth = lw(LINE_PT)) +
        geom_text(aes(x = xm, y = 1.9 / ST_MM, label = lab), vjust = 0.5,
                  family = ifelse(b2$ns, FONT, STAR_FONT), size = pt(ifelse(b2$ns, FONT_PT, 6))) +
        coord_cartesian(xlim = XL, ylim = c(0, 1), expand = FALSE, clip = "off") +
        theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
    }
    inset_grob <- patchwork::patchworkGrob(brk / vio + plot_layout(heights = c(SH, 1 - SH)) +
                                          plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0), plot.background = element_blank())))   # default margin ate half the inset; white background hid the CDF
  }
  # LEG_RIGHT=1 (user 2026-10-20): the legend outside on the right in a box, as Fig 6F - full names wrapped, key line
  # on the first line of each name
  LR <- Sys.getenv("LEG_RIGHT") == "1"
  if (LR) {
    KT3 <- as.numeric(Sys.getenv("KEY_TOP", 1.2))
    # line + filled box (the box = the inset fill, user 2026-10-20: an inset needs the box in the key), on the first line
    key3 <- function(data, params, size) {
      y <- grid::unit(1, "npc") - grid::unit(KT3, "mm")
      grid::grobTree(
        grid::segmentsGrob(0, y, 1, y, gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt")),
        grid::rectGrob(y = y, width = unit(1.3, "mm"), height = unit(1.5, "mm"),
                       gp = grid::gpar(fill = FILL3[match(data$colour, LINE3)], col = "black", lwd = LINE_PT / 0.75)))
    }
    LAB[["Matched"]] <- "Expression/\nGC/length-\nmatched"
    # LEG_BELOW=1 (user 2026-10-21: F and G side by side under the top of the C row): legend under the plot in two
    # rows, the Matched name in two lines instead of three
    if (Sys.getenv("LEG_BELOW") == "1") LAB[["Matched"]] <- "Expression/GC/\nlength-matched"
    # LEG_1LINE=1 (user 2026-10-21): the Matched name in one line, the legend in two lines
    if (Sys.getenv("LEG_BELOW") == "1" && Sys.getenv("LEG_1LINE") == "1") LAB[["Matched"]] <- "Expression/GC/length-matched"
    # MATCH_CTRL=1 (user 2026-10-21): the matched set is named "Matched control", as in main Fig 6
    if (Sys.getenv("MATCH_CTRL") == "1") LAB[["Matched"]] <- if (Sys.getenv("LEG_BELOW") == "1") "Matched control" else "Matched\ncontrol"
    if (Sys.getenv("N_IN_LEG") == "1") LAB <- setNames(sprintf("%s\nn = %s", LAB, N_LAB[names(LAB)]), names(LAB))
    LAB <- LAB[intersect(names(LAB), GRP)]   # the Matched name set above is dropped again under NO_MATCH
  }
  p3 <- ggplot(x, aes(v, colour = group)) +
    stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key3) +
    annotation_custom(inset_grob, xmin = IB3[1], xmax = IB3[2], ymin = IB3[3], ymax = IB3[4]) +
    scale_colour_manual(values = LINE3, name = NULL, breaks = intersect(c(SET, MB, AX, "Others"), GRP), labels = LAB,
                        guide = guide_legend(override.aes = list(linewidth = lw(0.75)))) +
    scale_x_continuous(breaks = seq(X_LIM[1], X_LIM[2], 0.5)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = X_LIM, ylim = c(0, 1), expand = FALSE, clip = "on") +
    # CELL_TAG=1 (user 2026-10-20): the cell type as a label inside the panel, top-left; the x title in two lines
    (if (Sys.getenv("CELL_TAG") == "1") annotate("text", x = X_LIM[1] + 0.03 * diff(X_LIM), y = 0.97, label = "hESC",
                                                 hjust = 0, vjust = 1, family = FONT, size = pt(FONT_PT)) else NULL) +
    labs(x = if (Sys.getenv("CELL_TAG") == "1") "Log<sub>2</sub>FC (RG7834/DMSO)" else "hESC Log<sub>2</sub>FC (RG7834/DMSO)",   # capital L always (user)
         y = "CDF",
         # PANEL_TITLE / TITLE_GAP (user 2026-10-21, S6G as S6A/S6F): title centred over the plotting area; unset = old file
         title = if (nzchar(Sys.getenv("PANEL_TITLE"))) Sys.getenv("PANEL_TITLE") else NULL) +
    base_theme() +
    theme(axis.title.x = ggtext::element_markdown(size = FONT_PT, colour = "black", lineheight = 1.1, halign = 0.5),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5,
                                    margin = margin(b = as.numeric(Sys.getenv("TITLE_GAP", 1)), unit = "mm")),
          # NOLEG=1: no legend (user 2026-10-20) - the colours are the Fig 6 groups, named in the figure legend
          legend.position = if (Sys.getenv("NOLEG") == "1") "none" else "inside", legend.position.inside = c(0.02, 1), legend.justification = c(0, 1),
          # (overridden below when LEG_RIGHT=1)
          legend.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9, margin = margin(l = 0.8, unit = "mm")),
          legend.key.width = unit(3.8, "mm"), legend.key.height = unit(2.4, "mm"), legend.key.spacing.y = unit(0, "mm"),
          legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
          plot.margin = margin(0.5, 1.5, 0.3, 0.3, "mm"))
  if (LR) p3 <- p3 + theme(legend.position = "right", legend.justification = "center",
                           legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_BOX_SPACE", 3)), "mm"),
                           legend.key.width = unit(3.2, "mm"), legend.key.height = unit(2.3, "mm"),
                           legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_VSPACE", 0.7)), "mm"),
                           legend.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9,
                                                      margin = margin(l = 0.6, r = 0.2, unit = "mm")),
                           legend.background = element_rect(fill = "white", colour = "black", linewidth = lw(LINE_PT)),
                           legend.margin = margin(0.6, 0.3, 0.6, 0.3, "mm"))
  if (Sys.getenv("LEG_BELOW") == "1") p3 <- p3 +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = lw(0.75)))) +
    theme(legend.position = "bottom", legend.direction = "horizontal", legend.justification = "left",
          legend.location = "plot",   # from the panel's left edge (y-axis text), not the plotting area: narrower file
          legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_BOX_SPACE", 1.5)), "mm"),
          legend.key.spacing.x = unit(1.5, "mm"), legend.key.spacing.y = unit(0.5, "mm"),
          # labels top-aligned with their keys (the key sits at the top of a two-line entry)
          legend.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9, vjust = 1,
                                     margin = margin(l = 0.6, r = 0.2, unit = "mm")))
  # LEG_V2=1 (user 2026-10-21, with S6F): no frame, the two-line Matched entry last; the key already sits on the first line
  V2 <- Sys.getenv("LEG_BELOW") == "1" && Sys.getenv("LEG_V2") == "1"
  if (V2) p3 <- p3 +
    scale_colour_manual(values = LINE3, name = NULL, breaks = intersect(c(SET, AX, "Others", MB), GRP), labels = LAB,
                        guide = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = lw(0.75)))) +
    theme(legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0))
  # LEG_FLOW=1 (user 2026-10-21: S6G at most 44.3 mm wide, legend in two text lines): row 1 = the other groups, row 2 =
  # the one-line Matched name alone, drawn as a second legend so the two rows do not share column widths
  if (V2 && Sys.getenv("LEG_FLOW") == "1") {
    keyM <- function(data, params, size) { data$colour <- data$fill; data$linewidth <- lw(0.75); key3(data, params, size) }
    # with MATCH_CTRL=1 row 2 = Others, Matched control (as S6F); row 1 = the gene set
    R1 <- if (Sys.getenv("MATCH_CTRL") == "1") intersect(c(SET, AX), GRP) else intersect(c(SET, AX, "Others"), GRP)
    R2 <- if (Sys.getenv("MATCH_CTRL") == "1") c("Others", MB) else MB
    R2 <- intersect(R2, GRP)
    p3 <- p3 +
      scale_colour_manual(values = LINE3, name = NULL, breaks = R1, labels = LAB[R1],
                          guide = guide_legend(order = 1, nrow = 1, override.aes = list(linewidth = lw(0.75)))) +
      geom_point(data = data.frame(v = NA_real_, m = factor(R2, R2)), aes(x = v, y = 0, fill = m), inherit.aes = FALSE,
                 na.rm = TRUE, key_glyph = keyM) +
      scale_fill_manual(values = LINE3[R2], labels = LAB[R2], name = NULL, guide = guide_legend(order = 2)) +
      guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(linewidth = lw(0.75))),
             fill = guide_legend(order = 2, nrow = 1)) +   # (guides() wins over the scales' guide argument)
      theme(legend.box = "vertical", legend.box.just = "left",
              # LEG_JUST=right (user 2026-10-21): the legend block moved right until its longest row ends at the right edge
              legend.justification = if (Sys.getenv("LEG_JUST") == "right") "right" else "left",
              # LEG_TOP=1 (user 2026-10-21): the legend above the plot instead of under it
              legend.position = if (Sys.getenv("LEG_TOP") == "1") "top" else "bottom",
              legend.box.margin = margin(0, -as.numeric(Sys.getenv("LEG_DX", 0)), 0, 0, "mm"),   # LEG_DX: further right, mm
            legend.spacing.y = unit(as.numeric(Sys.getenv("LEG_ROW_GAP", 0.5)), "mm"))
  }
  gr3 <- wrap_plots(p3) + plot_layout(widths = unit(FW, "mm"), heights = unit(FH, "mm"))
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 600)
  g3 <- patchwork::patchworkGrob(gr3)
  W3 <- ceiling(10 * grid::convertWidth(sum(g3$widths), "mm", valueOnly = TRUE)) / 10
  H3 <- ceiling(10 * grid::convertHeight(sum(g3$heights), "mm", valueOnly = TRUE)) / 10
  if (nzchar(Sys.getenv("OUT_W3"))) W3 <- as.numeric(Sys.getenv("OUT_W3"))   # a legend wider than the panel is not in the grob widths: render wider, then fit_width
  grDevices::dev.off()
  name3 <- sprintf("Fig6_human_hESC_RG7834_%s_CDF_wide%s%s%s_%gx%gmm", TAG, if (Sys.getenv("NOLEG") == "1") "_noleg" else if (LR) "_legright" else "", if (nzchar(Sys.getenv("PANEL_TITLE"))) "_title" else "", if (Sys.getenv("LEG_BELOW") == "1") paste0("_legbelow", if (V2) "2" else "", if (Sys.getenv("LEG_1LINE") == "1") "_1line" else "", if (Sys.getenv("LEG_FLOW") == "1") "_flow" else "", if (Sys.getenv("LEG_TOP") == "1") "_top" else "", if (Sys.getenv("MATCH_CTRL") == "1") "_mc" else "") else "", W3, H3)
  if (NO_MATCH) name3 <- sub("_CDF_wide", "_CDF_wide_nomatch", name3)
  ggsave(file.path(OUTR, "png", paste0(name3, ".png")), gr3, width = W3, height = H3, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTR, "svg", paste0(name3, ".svg")), gr3, width = W3, height = H3, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name3, ".svg")), file.path(OUTR, "pdf", paste0(name3, ".pdf")))
  cat("wrote", name3, "\n")
}
