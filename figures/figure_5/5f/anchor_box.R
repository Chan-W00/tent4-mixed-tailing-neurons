# dCKO-down anchor genes as box plots, one dot per gene, each treatment beside its own control.
#   PANEL=cofactor  shRNA-ctrl vs shSamd4a/shSamd4b/shElavl1/shFmr1/shCpeb1 (cofactor_kd_heatmap_values.csv,
#                   i.e. the user's sheet via cofactor_kd_heatmap.R - the two figures cannot disagree)
#   PANEL=rg7834    DMSO vs RG7834 3 d and 5 d (primary neurons, "Compiled" sheet of the RT-qPCR workbook)
# Every value is relative to its own control; the controls (all 1) are not drawn - the dashed line at 1.
# Test per pair: two-sided exact Wilcoxon signed-rank on log2 fold change against 0 (genes paired with
# their own control; as rtqpcr_boxplot.R). No correction across pairs - each is its own experiment.
# Statistics: stars alone over each box, no line (user: each box is tested against 1, there is no
# second group for a line to join) (U+2731,
# Segoe UI Symbol); ns written out (user, 2026-10-01). All bars of a panel at one height.
# Dots are spread by a deterministic swarm in millimetres so they do not overlap (user, 2026-10-01).
# Usage: PANEL=cofactor|rg7834 Rscript anchor_box.R [width_mm] [height_mm]
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(readxl); library(grid)})
HERE <- "DATA_ROOT/inputs/Desktop/Figure_3_claude"
XLSX <- "DATA_ROOT/source/Figure 3/Primary_neuron_RT-qPCR_in_vitro/Mouse primary neuron in vitro RT-qPCR.xlsx"
PANEL <- Sys.getenv("PANEL", "cofactor")
# master archive 2026-10-23: inputs stay in HERE (_external_inputs mirror, read only); every output goes to OUTDIR,
# default <panel>/_rebuild beside this code/ folder, so a re-run never writes into the input mirror
OUTDIR <- Sys.getenv("OUTDIR", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "_rebuild"), mustWork = FALSE))
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUTDIR, e), recursive = TRUE, showWarnings = FALSE)
YLOG2 <- Sys.getenv("YLOG2", "1") == "1"   # user, 2026-10-15: log2 labels are the DEFAULT ("Log2FC", 0 = control); YLOG2=0 = old fold labels (file suffix _fold)
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- if (length(args) >= 1 && !is.na(args[1])) args[1] else if (PANEL == "cofactor") 81.5 else 30
FIG_H <- if (length(args) >= 2 && !is.na(args[2])) args[2] else if (PANEL == "cofactor") 45 else 30   # cofactor FINAL 81.5 x 45, legend right (user, 2026-10-19: variant A of five; was 100 x 40)
FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; NS_PT <- if (PANEL == "cofactor") 6 else 5; LINE_PT <- 0.5   # cofactor: ns 6 pt (user, 2026-10-13)
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- if (PANEL == "cofactor") 5 else 3.8   # cofactor: stars 5 pt (user, 2026-10-13)
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
DOT_MM <- as.numeric(Sys.getenv("DOT_MM", "1.1"))        # dot diameter
LEGEND <- !identical(Sys.getenv("LEGEND", if (PANEL == "cofactor") "1" else "0"), "0")

TARGETS <- c("Acap3", "Clstn1", "Ddn", "Git1", "Kctd13", "Kifc2", "Ncdn", "Pcsk1n",
             "Ppp1r9b", "Psd", "Shank3", "Thra")
TARGETS <- setdiff(TARGETS, "Acap3")   # Acap3 removed from every RT-qPCR / RNA-seq heatmap and box panel (user, 2026-10-13)
# Paul Tol "muted" + two, assigned to the anchor list in order: a gene has the same colour in every
# panel, whichever genes a panel happens to have
# user, 2026-10-15: some Tol-muted pairs looked alike (Clstn1/Shank3 blues, Kctd13/Thra olive-lime, Ncdn/Pcsk1n/Ppp1r9b
# reds) -> Okabe-Ito hues + 4 distinct extras, one per gene (min CIEDE2000 between dots 10.8 -> 17.6); Acap3 is not drawn
GENE_PAL <- setNames(c("#332288", "#56B4E9", "#009E73", "#E69F00", "#F0E442", "#0072B2",
                       "#E31A1C", "#CC79A7", "#6A3D9A", "#8C564B", "#B2DF8A", "#8C8C8C"), c("Acap3", TARGETS))
# (2nd pass, user: Ncdn vermillion -> red, apart from Git1 orange; Thra -> mid grey #8C8C8C, the only neutral dot; black vanished on the black median and turquoise looked like Clstn1 sky blue at print size, user)
# ^ names over the FULL anchor list (Acap3 first): after Acap3 was dropped from TARGETS the 12 colours were named with
#   11 genes and every gene took its neighbour's colour (Clstn1 drew in Acap3's navy) - fixed 2026-10-13

if (PANEL == "cofactor") {
  KD <- c("shCpeb1", "shElavl1", "shFmr1", "shSamd4a", "shSamd4b", "shZcchc2", "shZcchc14")   # alphabetical (natural order)
  RNASEQ_KD <- c("shZcchc2", "shZcchc14")   # bulk RNA-seq (DESeq2), the rest RT-qPCR
  v <- fread(file.path(HERE, "cofactor_kd_heatmap_values.csv"))[key %in% KD & Gene %in% TARGETS]
  d <- v[, .(cond = key, Gene, log2FC)]
  COND <- KD
  COND_LAB <- lapply(KD, function(k) bquote("sh" * italic(.(sub("^sh", "", k)))))
  # REF (user, 2026-10-13: the box plot goes to the main figure and needs the TENT4A/B-loss references): the same anchor
  # genes in the Figure 3 primary-neuron RT-qPCR - Tent4a/b dFLOX + AAV-Cre (DIV 7-14) and RG7834 5 d (DIV 9-14, the same
  # window as the shRNA knockdowns) - as the first columns. REF="" drops them.
  REF <- strsplit(Sys.getenv("REF", "Cre,Inhibitor_5d"), ",")[[1]]; REF <- REF[nzchar(REF)]
  if (length(REF)) {
    source(file.path(HERE, "rtqpcr_compiled.R")); xr <- as.data.table(read_compiled(XLSX))[Gene %in% TARGETS]
    dr <- rbindlist(lapply(REF, function(r) xr[, .(cond = r, Gene, log2FC = log2(as.numeric(get(paste0(r, "_Expression")))))]))[!is.na(log2FC)]
    d <- rbind(dr, d); COND <- c(REF, KD)
    REF_LAB <- list(Cre = quote(plain("Cre")),   # italic as in the Figure 3 heatmap rows
                     Inhibitor_3d = quote("RG7834 3 d"), Inhibitor_5d = quote("RG7834 5 d"))   # 5 d named (user)
    COND_LAB <- c(unname(REF_LAB[REF]), COND_LAB)
  }
} else {
  source(file.path(HERE, "rtqpcr_compiled.R")); x <- as.data.table(read_compiled(XLSX))[Gene %in% TARGETS]
  d <- rbind(x[, .(cond = "3d", Gene, log2FC = log2(as.numeric(Inhibitor_3d_Expression)))],
             x[, .(cond = "5d", Gene, log2FC = log2(as.numeric(Inhibitor_5d_Expression)))])[!is.na(log2FC)]
  COND <- c("3d", "5d"); RNASEQ_KD <- character(0)
  COND_LAB <- list(quote("3 d"), quote("5 d"))
}
genes <- intersect(TARGETS, d$Gene)
# the controls are not drawn (user, 2026-10-01): every value is relative to its own control, so a
# control box is 1 by construction and carries no information - the dashed line at 1 stands for it
d[, pair := match(cond, COND)]
# equal spacing; RNA-seq and RT-qPCR columns are NOT told apart here (user, 2026-10-01 - the
# heatmap carries the method, by border colour)
d[, x0 := pair]

st <- d[, .(n = .N, median_FC = 2^median(log2FC),
            p = wilcox.test(log2FC, mu = 0, exact = TRUE)$p.value,
            p_t = t.test(log2FC)$p.value), by = .(cond, pair, x0)]
st[, star := fifelse(p < 1e-4, strrep(STAR, 4), fifelse(p < 1e-3, strrep(STAR, 3),
             fifelse(p < 0.01, strrep(STAR, 2), fifelse(p < 0.05, STAR, "ns"))))]
fwrite(st[, .(panel = PANEL, cond, n, median_FC, p_wilcoxon = p, p_t)],
       file.path(OUTDIR, sprintf("anchor_box_%s_stats.csv", PANEL)))
print(st[, .(cond, n, median_FC = round(median_FC, 3), p = signif(p, 3), star)])

# ---- geometry: the panel size in mm decides the swarm and the bar height ---------------------
YMIN <- floor(min(d$log2FC) * 4) / 4 - 0.25
X_LIM <- c(0.5, max(d$x0) + 0.5)
panel_mm <- function(p) {
  pdf(NULL, width = FIG_W / 25.4, height = FIG_H / 25.4); on.exit(dev.off())
  gt <- ggplotGrob(p); pc <- gt$layout[gt$layout$name == "panel", ]
  c(w = FIG_W - sum(convertWidth(gt$widths[-pc$l], "mm", TRUE)),
    h = FIG_H - sum(convertHeight(gt$heights[-pc$t], "mm", TRUE)))
}
# greedy swarm: lowest point first, each placed at the smallest |offset| that clears every dot
# already placed in its column (distances in mm)
swarm <- function(y, sx, sy, lo = SW_LO, hi = SW_HI) {
  o <- order(y); off <- numeric(length(y)); placed <- integer(0)
  step <- DOT_MM * 0.2 / sx
  cand <- c(0, as.vector(rbind(seq_len(80), -seq_len(80)))) * step
  cand <- cand[cand >= lo & cand <= hi]
  for (i in o) {
    gap <- vapply(cand, function(c0) if (!length(placed)) Inf else
      min(sqrt(((c0 - off[placed]) * sx)^2 + ((y[i] - y[placed]) * sy)^2)), 0)
    ok <- which(gap >= DOT_MM * 1.02)
    off[i] <- if (length(ok)) cand[ok[1]] else cand[which.max(gap)]   # ok[1] = smallest |offset|
    placed <- c(placed, i)
  }
  off
}
# the swarm stays inside its own pair: not over the control box on the left, not into the next pair
SW_LO <- -0.42; SW_HI <- 0.42                           # stay inside the column

draw <- function(y_top, bar_y, sx = 3, sy = 4) {
  d[, xj := x0 + swarm(log2FC, sx, sy), by = cond]
  ggplot() +
    geom_hline(yintercept = 1, linewidth = lw(0.4), linetype = "22", colour = "grey60") +
    geom_boxplot(data = d, aes(x0, 2^log2FC, group = cond), width = 0.65, coef = Inf,
                 outlier.shape = NA, fill = "#E0E0E0", colour = "black", linewidth = lw(LINE_PT),
                 median.colour = "black", median.linewidth = lw(LINE_PT * 2)) +
    geom_point(data = d, aes(xj, 2^log2FC, fill = Gene), shape = 21, size = DOT_MM,
               stroke = lw(0.3), colour = "black") +
    geom_text(data = st[star != "ns"], aes(x0, 2^bar_y, label = star),
              family = STAR_FONT, size = pt(STAR_PT), vjust = -0.35) +
    geom_text(data = st[star == "ns"], aes(x0, 2^bar_y, label = star),
              family = FONT, size = pt(NS_PT), vjust = -0.25) +
    scale_y_continuous(trans = "log2", breaks = c(0.125, 0.25, 0.5, 1, 2, 4),
                       labels = if (YLOG2) { if (PANEL == "cofactor") c("", "-2", "", "0", "", "2") else c("-3", "-2", "-1", "0", "1", "2") } else
                                if (PANEL == "cofactor") c("", "0.25", "", "1", "", "4") else c("0.125", "0.25", "0.5", "1", "2", "4"),   # cofactor: 1.95 mm per log2 step - every label overlapped its neighbour; ticks kept
                       limits = 2^c(YMIN, y_top), expand = c(0, 0),
                       oob = scales::oob_keep) +   # keeps the pair names drawn below the floor
    # one column per treatment (box grey, outline and median black - the dots carry the colour)
    # breaks in COND order, the order COND_LAB is in - st$x0 follows the input rows and once paired
    # every label with the wrong column
    scale_x_continuous(breaks = seq_along(COND), labels = as.expression(COND_LAB),
                       limits = X_LIM, expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    # GROUP_BAR=1 (cofactor panel; user, 2026-10-13: why were only Zcchc14 / Zcchc2 profiled by RNA-seq): a labelled
    # bar over each group of columns, above the stars - literature candidate RBPs (RT-qPCR) vs the TENT4A IP-MS hits
    # (RNA-seq). Positions in mm above the panel top: bar GB_MM, text just above it.
    { if (GROUP_BAR) { gy <- y_top + GB_MM / sy
        list(annotate("segment", x = GROUPS$x0, xend = GROUPS$x1, y = 2^gy, yend = 2^gy, linewidth = lw(LINE_PT)),
             annotate("text", x = (GROUPS$x0 + GROUPS$x1) / 2, y = 2^gy, label = GROUPS$lab, vjust = -0.35, lineheight = 0.9,
                      family = FONT, size = pt(FONT_PT))) } } +   # group names 7 pt like the axis text (user, 2026-10-13)
    scale_fill_manual(values = GENE_PAL[genes], breaks = genes,
                      labels = lapply(genes, function(g) bquote(italic(.(g))))) +
    labs(x = NULL, y = if (YLOG2) expression("Log"[2]*"FC") else "RNA level (a.u.)", fill = NULL,
         title = if (PANEL == "rg7834") "RG7834" else NULL) +
    guides(fill = if (LEGEND) guide_legend(override.aes = list(size = DOT_MM),
                                           keyheight = unit(1.9, "mm"), keywidth = unit(1.9, "mm"),
                                           nrow = if (LEG_POS == "bottom") LEG_NROW else NULL,
                                           ncol = if (LEG_POS == "right") LEG_NCOL else NULL, byrow = LEG_POS == "bottom")
                  else "none") +
    theme_classic(base_family = FONT, base_size = FONT_PT) +
    theme(axis.text = element_text(colour = "black", size = FONT_PT),
          axis.text.x = if (PANEL == "cofactor" && X_ANGLE == 90) element_text(angle = 90, hjust = 1, vjust = 0.5,
                                                              margin = margin(t = 0.5, unit = "mm"))
                        else if (PANEL == "cofactor") element_text(angle = 45, hjust = 1, vjust = 1,
                                                              margin = margin(t = 0.5, unit = "mm"))
                        else element_text(margin = margin(t = 0.5, unit = "mm")),
          plot.title = element_text(colour = "black", size = FONT_PT, hjust = 0.5,
                                    margin = margin(b = 0.5, unit = "mm")),
          axis.title = element_text(colour = "black", size = FONT_PT),
          axis.line.y = element_line(linewidth = lw(LINE_PT)),
          axis.line.x = element_line(linewidth = lw(LINE_PT)),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          legend.text = element_text(colour = "black", size = LEGEND_PT),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1, "mm"),
          legend.key.spacing.y = unit(0, "mm"), legend.location = "plot",
          legend.position = LEG_POS, legend.justification = if (LEG_POS == "bottom") c(0.5, 1) else c(0, 1),
          legend.key.spacing.x = unit(if (LEG_POS == "bottom" || LEG_NCOL > 1) 1.2 else 0, "mm"),
          plot.margin = margin(if (GROUP_BAR) 1 + GB_TOP else 1, 1, 1, 1, "mm"))
}
GROUP_BAR <- PANEL == "cofactor" && Sys.getenv("GROUP_BAR", "1") == "1"
# layout variants (user, 2026-10-19: fit 81.5 x 45, legend may move below): LEG_POS right|bottom, LEG_NROW (bottom),
# LEG_NCOL (right), X_ANGLE 45|90, TAG = file-name suffix
LEG_POS <- Sys.getenv("LEG_POS", "right"); LEG_NROW <- as.integer(Sys.getenv("LEG_NROW", "2"))
LEG_NCOL <- as.integer(Sys.getenv("LEG_NCOL", "1")); X_ANGLE <- as.numeric(Sys.getenv("X_ANGLE", "45"))
TAG <- Sys.getenv("TAG", "")
GB_MM <- 0.6; GB_TOP <- if (PANEL == "cofactor" && length(REF) > 0) 6 else 3.2   # bar 0.6 mm above the panel top; extra top margin for bar + text (two lines over the TENT4 pair: "TENT4 loss of function" is wider than its two columns)
NR <- if (PANEL == "cofactor") length(REF) else 0
# the screen is ORTHOGONAL to the IP-MS (user, 2026-10-13): no IP-MS grouping - one bar over all seven knockdowns
GROUPS <- data.frame(x0 = c(if (NR) 1, NR + 1) - 0.35, x1 = c(if (NR) NR, NR + 7) + 0.35,
                     lab = c(if (NR) "TENT4 loss\nof function", "Candidate cofactor\nknockdown"))   # "loss" alone does not fit RG7834, an activity inhibitor (user, 2026-10-19)
# pass 1 with provisional limits, then with the real mm scale; bar 0.68 mm over the top dot's edge,
# 2.2 mm of star room above it (figure_style_guide.md spacing)
top <- max(d$log2FC, 0);   # the control boxes sit at 0
 y_top <- top + 1.2; bar_y <- top + 0.3; sx <- 3; sy <- 4
for (it in 1:3) {
  mm <- panel_mm(draw(y_top, bar_y, sx, sy))
  sy <- mm[["h"]] / (y_top - YMIN); sx <- mm[["w"]] / diff(X_LIM)
  bar_y <- top + (if (top > max(d$log2FC)) 0.68 else DOT_MM / 2 + 0.68) / sy
  y_top <- bar_y + 2.2 / sy
}
p <- draw(y_top, bar_y, sx, sy)
cat(sprintf("panel %.1f x %.1f mm; %.2f mm per x unit, %.2f mm per log2 unit\n", mm[["w"]], mm[["h"]], sx, sy))
name <- sprintf("Anchor_box_%s_%gx%gmm%s%s", PANEL, FIG_W, FIG_H, if (YLOG2) "" else "_fold", if (nzchar(TAG)) paste0("_", TAG) else "")
for (e in c("png", "svg")) ggsave(file.path(OUTDIR, e, paste0(name, ".", e)), p, width = FIG_W,
                                  height = FIG_H, units = "mm", dpi = 600, bg = "white")
rsvg::rsvg_pdf(file.path(OUTDIR, "svg", paste0(name, ".svg")), file.path(OUTDIR, "pdf", paste0(name, ".pdf")))
cat(name, "\n")
