# Figure 5 candidate (2026-10-13): do the TENT4A/B targets fall when a cofactor is knocked down? Same panel as Figure 4B
# (CDF + inset violin/box, Wilcoxon rank-sum), applied to the primary-neuron knockdown RNA-seq.
#   KD   shZcchc14 (Desktop/z14_kd_mpn_rs) or shZcchc2 (paralog control, Desktop/z2_kd_mpn_rs); DESeq2 3 vs 3, baseMean >= 10
#   SET  codown: the 435 dCKO-down genes of Figure 3 (dCKO-down in cortex AND hippocampus), others = all other genes
#        mtdown: the MixT-down genes of Figure 4F (TENT4-dependent mixed tailing, DRS cortex), others = the rest of the
#                DRS universe. Since 2026-10-21 the vM35 universe (81 of 5,153; Figure_4_vM35/code/drs);
#                UNIVERSE=<csv> for another (the old 73 / 4,936 table: Figure_4_final_2026-09-21/code/drs)
#   COMPACT=1  for a 30-mm row (S5, user 2026-10-21): the set name as the title, legend "Matched" for the
#              abundance-matched background (MB_LAB=... to change), smaller inset
#   LEG=none   no legend in the panel (35-mm S5 pair, user 2026-10-21: one legend shared by the two panels);
#   LEG=only   writes just that shared legend, one row, the purple entry named SET_LAB (default "Gene set"),
#              as Fig5S_KD_CDF_shared_legend_<W>x<H>mm (W x H from the command line)
# Usage: KD=Zcchc14|Zcchc2 SET=codown|mtdown Rscript kd_target_cdf.R [w h]   (default 54.2 x 35 = Figure 4B)
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUTDIR", file.path(dirname(HERE), "_rebuild"))   # archive 2026-10-23: output dir (was this code folder)
if (!interactive()) pdf(NULL)   # archive 2026-10-23: no stray Rplots.pdf in the working (code) folder
A4 <- "DATA_ROOT/inputs/Desktop/TENT4_raw_data_claude/Figure_4_final_2026-09-21"
KD <- Sys.getenv("KD", "Zcchc14"); SET <- Sys.getenv("SET", "codown")
SRC <- c(Zcchc14 = "DATA_ROOT/inputs/Desktop/z14_kd_mpn_rs/z14_kd_mpn_tri_rs_GRCm39.csv",
         Zcchc2  = "DATA_ROOT/inputs/Desktop/z2_kd_mpn_rs/z2_kd_mpn_tri_rs_GRCm39.csv")[[KD]]
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- c(args[1], 54.2)[!is.na(c(args[1], 54.2))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- as.numeric(Sys.getenv("STAR_PT", "5"))
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
TGT <- c(codown = "dCKO-down", mtdown = "MixT-down")[[SET]]
COMPACT <- identical(Sys.getenv("COMPACT"), "1"); LEG <- Sys.getenv("LEG", "panel")
MB <- Sys.getenv("MB_LAB", if (COMPACT) "Matched" else "Abundance-matched")   # expression-matched background drawn from Others
GRP <- c("Others", MB, TGT)
LINE_COL <- setNames(c("#BDBDBD", "#616161", "#7B2CBF"), GRP); FILL <- setNames(c("#E0E0E0", "#BDBDBD", "#7B2CBF"), GRP)
VIOLIN_LINE <- setNames(c("#BDBDBD", "#9E9E9E", "#B38BDC"), GRP); MEDIAN <- "#00FF00"
# MATCHED_COL (user 2026-11-03: the two greys looked the same): the matched control in its own colour, as Figure 6
# (line and box #E69F00, violin outline #F2C66D). Unset = the original two greys.
if (nzchar(Sys.getenv("MATCHED_COL"))) { LINE_COL[[2]] <- Sys.getenv("MATCHED_COL"); FILL[[2]] <- Sys.getenv("MATCHED_COL")
  VIOLIN_LINE[[2]] <- Sys.getenv("MATCHED_VIOLIN", "#F2C66D") }
# OTHERS_TEST=1 (user 2026-11-03): a second inset bracket, gene set vs Others (two-sided Wilcoxon, the p already in
# the stats file), above the matched-control bracket.
OTHERS_TEST <- identical(Sys.getenv("OTHERS_TEST"), "1")
X_LIM <- c(-3, as.numeric(Sys.getenv("X_MAX", "2")))   # X_MAX=3 leaves room on the right for a larger inset
MATCH_WIN <- 0.05; B_P <- 10000; B_CURVE <- 200   # +-0.05 log10 baseMean; draws for the p value / for the drawn curve
set.seed(20261015)

x <- fread(SRC)[!is.na(log2FoldChange) & baseMean >= 10][!duplicated(Gene)]
if (SET == "codown") {
  S <- fread(file.path(A4, "raw/DRS_scatter_2026-09-19/data/co_down_lfc_ranking_results.csv"))$gene
} else {
  u <- fread(Sys.getenv("UNIVERSE", "DATA_ROOT/inputs/Desktop/Figure_4_vM35/code/drs/drs_universe_relwin.csv"))
  S <- u[is_x == TRUE, gene_name]; cat(sprintf("MixT-down %d of %d genes in the universe
", length(S), nrow(u)))
  x <- x[Gene %in% u$gene_name]
}
x[, group := factor(ifelse(Gene %in% S, TGT, "Others"), c("Others", TGT))]
w <- wilcox.test(log2FoldChange ~ group, data = x, exact = FALSE)

# --- expression-matched background -------------------------------------------------------------------
# The target sets are far more abundant than the transcriptome (dCKO-down baseMean median ~1,150 vs ~40),
# and in this RNA-seq the most abundant genes fall on their own. So "Others" is not the right reference:
# for every target gene we draw a non-target gene of the same abundance (+-MATCH_WIN in log10 baseMean) and
# ask how often such a matched set reaches the target set's median - the same background-referenced
# empirical p used for poly(A) tail length in Figures 4 and S4.
tgt <- x[group == TGT]; pool <- x[group == "Others"][order(baseMean)]
plv <- log10(pool$baseMean); pl2 <- pool$log2FoldChange
lo <- findInterval(log10(tgt$baseMean) - MATCH_WIN, plv) + 1L
hi <- findInterval(log10(tgt$baseMean) + MATCH_WIN, plv)
# a target with no non-target inside the window (vM35 MixT-down: Lars2, baseMean 2.6e5, nearest 0.47 log10 away)
# draws from its K_NEAR nearest non-targets by abundance instead - it is kept, not dropped
K_NEAR <- 10L; wide <- which(hi < lo)
for (i in wide) { o <- order(abs(plv - log10(tgt$baseMean[i])))[seq_len(K_NEAR)]; lo[i] <- min(o); hi[i] <- max(o) }
if (length(wide)) cat(sprintf("no candidate within +-%g log10: %s -> %d nearest non-targets used
", MATCH_WIN,
                              paste(tgt$Gene[wide], collapse = ", "), K_NEAR))
stopifnot(all(hi >= lo))
draw <- function(B) matrix(pl2[lo + floor(runif(B * length(lo)) * (hi - lo + 1L))], nrow = B, byrow = TRUE)
obs <- median(tgt$log2FoldChange)
null_med <- apply(draw(B_P), 1, median)
p_matched <- max(2 * min(mean(null_med <= obs), mean(null_med >= obs)), 1 / B_P)
mb <- data.table(log2FoldChange = as.vector(draw(B_CURVE)), group = factor(MB, GRP))
cat(sprintf("%s KD, %s: target median %+.3f | matched background %+.3f (95%% %+.3f to %+.3f) | empirical p %s%.4g\n",
            KD, SET, obs, mean(null_med), quantile(null_med, 0.025), quantile(null_med, 0.975),
            if (p_matched <= 1 / B_P) "<= " else "", p_matched))

x[, group := factor(as.character(group), GRP)]
summ <- x[, .(n = .N, median_l2fc = median(log2FoldChange)), by = group][order(group)]
print(summ); cat(sprintf("%s KD, %s: Wilcoxon vs Others p = %.3g; outside x range: %d\n", KD, SET, w$p.value,
                         x[log2FoldChange < X_LIM[1] | log2FoldChange > X_LIM[2], .N]))
dir.create(file.path(OUT, "stats"), recursive = TRUE, showWarnings = FALSE)
fwrite(data.table(
         group = c("Others", "Matched background", TGT),
         n = c(sum(x$group == "Others"), nrow(tgt), nrow(tgt)),
         median_l2fc = c(median(x[group == "Others", log2FoldChange]), mean(null_med), obs),
         matched_null_lo = c(NA, quantile(null_med, 0.025), NA),
         matched_null_hi = c(NA, quantile(null_med, 0.975), NA),
         p_wilcoxon_vs_Others = c(w$p.value, NA, w$p.value),
         p_matched_background = c(NA, NA, p_matched),
         match_window_log10_baseMean = c(NA, MATCH_WIN, NA), draws = c(NA, B_P, NA)),
       file.path(OUT, "stats", sprintf("kd_cdf_%s_%s.csv", KD, SET)))
x <- rbind(x[, .(log2FoldChange, group)], mb)                   # the matched background joins the panel
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
lab <- if (p_matched <= 1 / B_P) "****" else stars(p_matched); lab_star <- gsub("*", STAR, lab, fixed = TRUE)

INSET_BOX <- if (nzchar(Sys.getenv("INSET"))) as.numeric(strsplit(Sys.getenv("INSET"), ",")[[1]]) else
  c(if (!COMPACT) 0.45 else if (FIG_W < 40) 0.15 else 0.55, if (COMPACT) 0.66 else 0.70)
base_theme <- function() theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"))
yr <- range(x$log2FoldChange); sp <- diff(yr); bar_y <- yr[2] + 0.06 * sp; INSET_Y <- c(yr[1] - 0.04 * sp, yr[2] + 0.3 * sp)   # headroom for the star / ns
bar_y2 <- bar_y + 0.36 * sp; if (OTHERS_TEST) INSET_Y[2] <- bar_y2 + 0.24 * sp
lab2 <- stars(w$p.value); lab2_star <- gsub("*", STAR, lab2, fixed = TRUE)
inset <- ggplot(x, aes(group, log2FoldChange)) +
  geom_violin(aes(fill = group, colour = group), alpha = 0.35, width = 0.8, trim = TRUE, linewidth = lw(0.25)) +
  geom_boxplot(aes(fill = group), width = 0.32, outlier.shape = NA, colour = "black", linewidth = lw(LINE_PT),
               median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
  annotate("segment", x = 1.85, xend = 3.15, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
  annotate("text", x = 2.5, y = bar_y, label = lab_star, vjust = if (lab == "ns") -0.4 else -0.3,
           family = if (lab == "ns") FONT else STAR_FONT, size = pt(if (lab == "ns") SMALL_PT else STAR_PT)) +
  (if (OTHERS_TEST) list(annotate("segment", x = 0.85, xend = 3.15, y = bar_y2, yend = bar_y2, linewidth = lw(LINE_PT)),
    annotate("text", x = 2, y = bar_y2, label = lab2_star, vjust = if (lab2 == "ns") -0.4 else -0.3,
             family = if (lab2 == "ns") FONT else STAR_FONT, size = pt(if (lab2 == "ns") SMALL_PT else STAR_PT))) else NULL) +
  scale_fill_manual(values = FILL, guide = "none") + scale_colour_manual(values = VIOLIN_LINE, guide = "none") +
  scale_y_continuous(breaks = function(l) { if (OTHERS_TEST) l[2] <- min(l[2], yr[2]); for (st in c(1, 2, 5, 10)) { b <- seq(ceiling(l[1] / st) * st, floor(l[2] / st) * st, by = st); if (length(b) <= (if (OTHERS_TEST) 4 else 5)) return(b) }; b }) +   # OTHERS_TEST: data range only, at most 4 labels (the inset is shorter)   # whole-number steps 1/2/5/10, at most 5 labels (the small inset showed -2.5 / 5.0, then a lone 0)
  coord_cartesian(xlim = c(0.4, 3.6), ylim = INSET_Y, expand = FALSE, clip = if (COMPACT) "off" else "on") +
  labs(x = NULL, y = NULL) + base_theme() +
  theme(axis.text.y = element_text(size = SMALL_PT), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.ticks.length = unit(0.8, "mm"), panel.background = element_blank(), plot.background = element_blank(),
        plot.margin = margin(0, 0, 0, 0))
key_line_box <- function(data, params, size) grid::grobTree(
  grid::segmentsGrob(0, 0.5, 1, 0.5, gp = grid::gpar(col = data$colour, lwd = data$linewidth * .pt, lineend = "butt")),
  grid::rectGrob(width = unit(1.3, "mm"), height = unit(1.5, "mm"),
                 gp = grid::gpar(fill = FILL[match(data$colour, LINE_COL)], col = "black", lwd = LINE_PT / 0.75)))
p <- ggplot(x, aes(log2FoldChange, colour = group)) +
  stat_ecdf(linewidth = lw(0.75), pad = FALSE, key_glyph = key_line_box) +
  # INSET="xmin,ymax" (data units) overrides the inset box
  annotation_custom(ggplotGrob(inset), xmin = INSET_BOX[1], xmax = X_LIM[2], ymin = 0.04, ymax = INSET_BOX[2]) +   # lower right, below the curves (they overlapped at 0.3-2 x 0.05-0.90)
  scale_colour_manual(values = LINE_COL, name = NULL, breaks = GRP,
                      guide = guide_legend(override.aes = list(linewidth = lw(0.75)))) +
  scale_x_continuous(breaks = -3:floor(X_LIM[2])) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = X_LIM, ylim = c(0, 1), expand = FALSE, clip = "on") +
  # with a shared legend the set name goes inside, top left (the curves are near 0 there), so the band above the
  # panels holds only that legend
  (if (LEG == "none") annotate("text", x = X_LIM[1] + 0.12, y = 0.98, label = TGT, hjust = 0, vjust = 1,
                               family = FONT, size = pt(FONT_PT)) else NULL) +
  labs(title = if (LEG == "none") NULL else if (COMPACT) TGT else bquote("sh"*italic(.(KD))*" RNA-seq"),
       x = bquote("Log"[2]*"FC (sh"*italic(.(KD))*"/shRNA-ctrl)"), y = "CDF") +
  base_theme() +
  theme(plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5, margin = margin(b = 1.5, unit = "mm")),
        legend.position = if (LEG == "none") "none" else "inside", legend.position.inside = c(0.02, 1),
        legend.justification = c(0, 1),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.8, unit = "mm")),
        legend.key.width = unit(3.8, "mm"), legend.key.height = unit(2.4, "mm"), legend.key.spacing.y = unit(0, "mm"),
        legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
        # PAD_T / PAD_B (mm) push the panel edges onto those of a neighbour in the same row (S5: the KD bars)
        plot.margin = if (COMPACT) margin(0.6 + as.numeric(Sys.getenv("PAD_T", "0")), 1,
                                          0.4 + as.numeric(Sys.getenv("PAD_B", "0")), 0.6, "mm")
                      else margin(1.75, 1.5, 4.69, 1, "mm"))
if (nzchar(Sys.getenv("SAVE_RDS"))) { saveRDS(p, Sys.getenv("SAVE_RDS")); cat("saved plot", Sys.getenv("SAVE_RDS"), "
"); quit(save = "no") }   # for kd_cdf_pair.R
if (LEG == "only") {
  lp <- p + scale_colour_manual(values = LINE_COL, name = NULL, breaks = GRP,
                                labels = c("Others", MB, Sys.getenv("SET_LAB", "Gene set")),
                                guide = guide_legend(nrow = 1, override.aes = list(linewidth = lw(0.75)))) +
    theme(legend.position = "top", legend.justification = "center", legend.key.spacing.x = unit(2, "mm"))
  g <- ggplotGrob(lp); leg <- g$grobs[[grep("^guide-box-top", g$layout$name)]]
  name <- sprintf("Fig5S_KD_CDF_shared_legend_%gx%gmm", FIG_W, FIG_H)
  for (e in c("png", "svg", "pdf")) dir.create(file.path(OUT, e), recursive = TRUE, showWarnings = FALSE)
  ragg::agg_png(file.path(OUT, "png", paste0(name, ".png")), width = FIG_W, height = FIG_H, units = "mm", res = 600,
                background = "white"); grid::grid.draw(leg); dev.off()
  svglite::svglite(file.path(OUT, "svg", paste0(name, ".svg")), width = FIG_W / 25.4, height = FIG_H / 25.4,
                   system_fonts = list(sans = FONT), bg = "white"); grid::grid.draw(leg); dev.off()
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
  cat("wrote", name, "
"); quit(save = "no")
}
name <- sprintf("Fig5_KD_%s_%s_CDF_%gx%gmm", KD, SET, FIG_W, FIG_H)
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUT, e), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
