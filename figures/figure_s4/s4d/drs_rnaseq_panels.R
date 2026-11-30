# Figure S4. Cortex dCKO/WT, DRS vs RNA-seq: (a) shrunken log2FC scatter, (b) Pearson r vs minimum DRS baseMean
# House style (figure_style_guide.md, ctx_hip_scatter_40mm.R): Arial 7 pt, 0.5 pt lines, 1 mm ticks,
# black text; NS #E0E0E0. Both figures 30 mm tall with the same panel box.
# PAL=house recolours Down/Up to the paper's up/down pair, blue #196FB3 down and red #B11225 up -
# the same two colours and the same direction as the volcanoes (volcano_40mm.R, volcano_inh_35mm.R)
# and the RRHO2 rank bars, which the user moved to this pair on 2026-09-30. This panel was missed
# then and kept the earlier teal pair (Down #7B2CBF, Up #8FC1D2); the user caught it on 2026-10-30.
# The default is left at the teal pair so any older RUN.txt still reproduces its own panel, exactly
# as PAL works in volcano_40mm.R. The r-by-depth CURVE stays #7B2CBF - it is not an up/down colour.
# Input: shrunken_lfc_merged.csv (shrunk_scatter.R), drs_cortex_deseq2.csv (drs_rnaseq_cor.R).
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
setwd(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))

FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; SIZE_MM <- 30; LINE_PT <- 0.5; FIG_H <- 30; FIG_W <- 30
lw <- function(x) x / (.pt * 0.75)
PAL <- Sys.getenv("PAL", "original")
COL <- c(NS = "#E0E0E0",
         Down = if (PAL == "house") "#196FB3" else "#7B2CBF",
         Up   = if (PAL == "house") "#B11225" else "#8FC1D2")
# archive 2026-10-23: output to OUTDIR (default: the panel's _rebuild/); the two DESeq2-level tables are read from IN_DIR
# (default: the _external_inputs mirror of Desktop/Figure_4_vM35/code/S4, where this script used to read them from its own folder)
IN_DIR <- Sys.getenv("IN_DIR", "DATA_ROOT/inputs/Desktop/Figure_4_vM35/code/S4")
OUT <- Sys.getenv("OUTDIR", "../_rebuild")   # was "../../S4" = Desktop/Figure_4_vM35/S4                                   # Desktop/Figure_S4_claude: png/ and pdf/ (the SVG is only a step to the PDF)
SVG_DIR <- tempfile("svg"); dir.create(SVG_DIR)
for (e in c("png", "pdf")) dir.create(file.path(OUT, e), recursive = TRUE, showWarnings = FALSE)

base_theme <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        plot.margin = margin(1, 1.5, 1, 1, "mm"))

s <- fread(file.path(IN_DIR, "shrunken_lfc_merged.csv"))
m <- merge(s, fread(file.path(IN_DIR, "drs_cortex_deseq2.csv"))[, .(Gene, drs_base = baseMean)], by = "Gene")
# DEG as the Figure 3 volcano (volcano_40mm.R): padj < 0.05 and |log2FC| > 0.5 (published, unshrunken LFC)
m[, grp := fifelse(!is.na(padj_rs) & padj_rs < 0.05 & abs(lfc_rs) > 0.5, fifelse(lfc_rs < 0, "Down", "Up"), "NS")]
m[, grp := factor(grp, levels = c("NS", "Up", "Down"))]
setorder(m, grp)                                    # NS underneath
# Figure 4 DRS gene filter, vM35 standard (2026-10-15): pooled WT eligible_start20perc tail reads >= 300, no dCKO floor.
el <- fread("DATA_ROOT/inputs/shared/gene_sample_statistics (3).tsv",
            select = c("gene_id", "gene_name", "tissue", "condition", "eligible_start20perc_tail_read_count"))[tissue == "cortex"]
el <- dcast(el[, .(e = sum(eligible_start20perc_tail_read_count)), by = .(gene_id, gene_name, condition)],
            gene_id + gene_name ~ condition, value.var = "e")
el_all <- el[order(-(WT + dCKO))][!duplicated(gene_name)]          # duplicated symbols: keep the larger (as the guide)
el <- el_all[WT >= 300]
# Scatter = the genes the DRS analysis itself uses (user): Fig. 4 DRS read filter + Fig. 4 RNA-seq QC (baseMean > 10)
rs_bm <- fread("DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq/TENT4_8-week_Cortex_RNA-seq_GRCm39.csv")[, .(Gene, rs_base = baseMean)]
m <- merge(m, rs_bm, by = "Gene", all.x = TRUE); setorder(m, grp)
ms <- m[Gene %in% el$gene_name & rs_base > 10]
cat(sprintf("scatter set: %d genes (DRS filter, in both tables: %d); Down %d, Up %d, NS %d\n",
            nrow(ms), m[Gene %in% el$gene_name, .N], ms[grp == "Down", .N], ms[grp == "Up", .N], ms[grp == "NS", .N]))
ct <- cor.test(ms$shr_rs, ms$shr_drs)
cat(sprintf("scatter: n = %d, r = %.3f (95%% CI %.3f-%.3f)\n", nrow(ms), ct$estimate, ct$conf.int[1], ct$conf.int[2]))

LIM <- c(-2.1, 1.7)   # top band y > 1 is empty (max DRS 0.98): the r value lives there
stopifnot(ms[shr_rs < LIM[1] | shr_rs > LIM[2] | shr_drs < LIM[1] | shr_drs > LIM[2], .N] == 0)
p_sc <- ggplot(ms, aes(shr_rs, shr_drs)) +
  geom_hline(yintercept = 0, linewidth = lw(0.25), colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = lw(0.25), colour = "grey60") +
  geom_point(aes(colour = grp), size = 0.6, alpha = 0.6, stroke = 0, show.legend = FALSE) +
  scale_colour_manual(values = COL) +
  # r (top left); the boxed Down / Up key is added once the panel size is known
  annotate("text", x = LIM[1] + 0.1, y = LIM[2] - 0.05, hjust = 0, vjust = 1, family = FONT,
           size = FONT_PT / .pt, parse = TRUE, label = sprintf("italic(r)==%.2f", ct$estimate)) +

  scale_x_continuous(breaks = -2:1) + scale_y_continuous(breaks = -2:1) +
  coord_cartesian(xlim = LIM, ylim = LIM, expand = FALSE, clip = "off") +   # coord, not scale limits: the key lives outside
  labs(x = expression("Log"[2]*"FC (RNA-seq)"), y = expression("Log"[2]*"FC (DRS)")) +
  base_theme +
  theme()

# r-by-depth curve in the Fig. 4 unit (user): x = WT pooled eligible tail reads (vM35 standard: the filter is on WT only), so the
# Fig. 4 filter sits exactly at log10(300) and the curve passes through the scatter's own r there
CUT <- 300; XMAX <- as.numeric(Sys.getenv("XMAX", "3.5"))
mc <- merge(m[rs_base > 10], el_all[, .(Gene = gene_name, tail_min = WT)], by = "Gene")
R_CUT <- cor(mc[tail_min >= CUT]$shr_rs, mc[tail_min >= CUT]$shr_drs)
stopifnot(mc[tail_min >= CUT, .N] == nrow(ms), abs(R_CUT - ct$estimate) < 1e-12)
TH <- 10^seq(0, XMAX, by = 0.1)
cur <- rbindlist(lapply(TH, function(t) { a <- mc[tail_min >= t]; c2 <- cor.test(a$shr_rs, a$shr_drs)
  data.table(threshold = t, n = nrow(a), r = c2$estimate, lo = c2$conf.int[1], hi = c2$conf.int[2]) }))
print(cur[c(1, 11, 21, 25, 26, 31, .N), .(log10 = round(log10(threshold), 1), n, r = round(r, 3))])
fwrite(cur, file.path(OUT, "FigS4_r_curve_values.csv"))
p_cu <- ggplot(cur, aes(log10(threshold), r)) +      # x in log10 units (user: plain log10 axis)
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#E0E0E0") +
  # Fig. 4 filter: dashed guides from the x and y axes meeting on the curve (no key; explained in the legend)
  annotate("segment", x = log10(CUT), xend = log10(CUT), y = 0, yend = R_CUT,
           linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
  annotate("segment", x = 0, xend = log10(CUT), y = R_CUT, yend = R_CUT,
           linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
  geom_line(linewidth = lw(LINE_PT * 1.5), colour = "#7B2CBF") +
  scale_x_continuous(limits = c(0, XMAX), breaks = 0:floor(XMAX), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) +
  labs(x = expression("Log"[10]*" tail reads"), y = expression("Pearson"~italic(r))) +   # min(WT, dCKO) pooled eligible tail reads
  base_theme

# same panel box in both figures: fixed panel, y axes padded to the same width, 30 mm tall
measure <- function(pp) {   # mm of fixed rows / columns before and after the panel
  ragg::agg_png(tempfile(), width = 80, height = 60, units = "mm", res = 300); on.exit(dev.off())
  g <- ggplotGrob(pp); pl <- g$layout[g$layout$name == "panel", ]
  hh <- grid::convertHeight(g$heights, "mm", valueOnly = TRUE); ww <- grid::convertWidth(g$widths, "mm", valueOnly = TRUE)
  hh[grid::unitType(g$heights) == "null"] <- 0; ww[grid::unitType(g$widths) == "null"] <- 0
  c(top = sum(hh[seq_len(pl$t - 1)]), bottom = sum(hh[-seq_len(pl$b)]),
    left = sum(ww[seq_len(pl$l - 1)]), right = sum(ww[-seq_len(pl$r)]))
}

RIGHT_MIN <- c(FigS4_DRS_vs_RNAseq_scatter = 1.5, FigS4_DRS_vs_RNAseq_r_by_depth = 3.2)   # curve: x title (~24 mm) overhangs the panel
plots <- list(FigS4_DRS_vs_RNAseq_scatter = p_sc, FigS4_DRS_vs_RNAseq_r_by_depth = p_cu)
geo <- lapply(plots, measure)
LEFT  <- max(sapply(geo, function(g) g["left"]))
PANEL <- min(FIG_H - max(sapply(geo, function(g) g["top"] + g["bottom"])), FIG_W - LEFT - max(RIGHT_MIN))
# gene labels on the scatter: leader lines, italic, laid out by the Figure 3 helper (label_layout.R, read only)
LABEL_GENES <- c("Ddn", "Kifc2", "Ncdn", "Thra", "Git1")   # Git1 added (user, 2026-10-11)
source("DATA_ROOT/inputs/Desktop/Figure_3_claude/label_layout.R")
dots <- data.frame(x = ms$shr_rs, y = ms$shr_drs, soft = ms$grp == "NS")
labd <- ms[Gene %in% LABEL_GENES, .(Gene, x = shr_rs, y = shr_drs, outward = -1)]
labd <- as.data.frame(labd[match(LABEL_GENES, Gene)])
panel <- c(w = PANEL, h = PANEL)
# hand-set label centres, offset (mm) from each dot; Ddn / Kifc2 below (staggered), Ncdn / Thra into the empty
# lower right; labelled dots get a thin black ring so they can be found inside the Down cloud
# label centres in data units (so they survive a change of panel size), turned into mm offsets from each dot
lab_xy <- data.frame(Gene = c("Ddn", "Kifc2", "Ncdn", "Thra", "Git1"),
                     cx = c(-1.402, -0.281, 0.839, 0.924, -0.50), cy = c(-1.677, -1.339, -0.500, -1.050, 0.60))   # Ncdn kept below Hap1 (Up, 0.81 / -0.21)
k <- PANEL / diff(LIM)
spec <- data.frame(Gene = lab_xy$Gene, dx = (lab_xy$cx - labd$x[match(lab_xy$Gene, labd$Gene)]) * k,
                   dy = (lab_xy$cy - labd$y[match(lab_xy$Gene, labd$Gene)]) * k)
lab_df <- place_labels_manual(dots, labd, spec, LIM, LIM, panel, edge_pad = 1)
plots$FigS4_DRS_vs_RNAseq_scatter <- plots$FigS4_DRS_vs_RNAseq_scatter +
  geom_point(data = ms[Gene %in% LABEL_GENES], aes(shr_rs, shr_drs), shape = 21, size = 0.6,   # same size as every other dot (user); ring only
             fill = COL[as.character(ms[Gene %in% LABEL_GENES]$grp)], colour = "black", stroke = lw(0.25)) +
  geom_segment(data = lab_df, aes(x = x0, y = y0, xend = x1, yend = y1), inherit.aes = FALSE,
               linewidth = lw(LINE_PT) * 0.6, colour = "grey30") +
  geom_text(data = lab_df, aes(x, y, label = Gene), inherit.aes = FALSE, family = FONT, fontface = "italic",
            size = FONT_PT / .pt)

# the panel is limited by the width, so share the spare height above and below (same for both figures)
# boxed keys, laid out in mm (6 pt text widths measured with ragg: Down 5.41, Up 2.71, "Fig. 4 filter" 9.89)
KEY_LW <- lw(0.25); PADK <- 0.3; ROW <- 1.7
# KEY_PT (user, 2026-10-30): the diameter of the two key dots. It was 1.3 against a data point of 0.6,
# so the key read as a bigger thing than anything in the plot. The key BOX is sized from the same
# number (its glyph slot and the dot centre), so the box shrinks with the dot and the layout checks
# below still hold. Default 1.3 keeps the earlier render reproducible.
KEY_PT <- as.numeric(Sys.getenv("KEY_PT", 1.3))
key_box <- function(right, top, w, h, ux, uy)            # right/top edge of the box in data units, size in mm
  annotate("rect", xmin = right - w * ux, xmax = right, ymin = top - h * uy, ymax = top,
           fill = "white", colour = "black", linewidth = KEY_LW)
# scatter: boxed Down / Up key (two rows) in the top-right corner, allowed to run past the panel - its right edge
# lines up with the right end of the x title (user)
u <- diff(LIM) / PANEL
n_r <- ms[shr_rs <= -0.1 & shr_drs >= 1.05, .N]; stopifnot(n_r == 0)          # nothing under the r value
ragg::agg_png(tempfile(), width = 60, height = 60, units = "mm", res = 300)
xt_w <- grid::convertWidth(grid::grobWidth(grid::textGrob(expression("Log"[2]*"FC (RNA-seq)"),
          gp = grid::gpar(fontfamily = FONT, fontsize = FONT_PT))), "mm", valueOnly = TRUE)
dev.off()
xt_right <- PANEL / 2 + xt_w / 2                                               # mm from the panel's left edge
stopifnot(xt_right <= FIG_W - LEFT - 0.2)
kw <- PADK + KEY_PT + 0.3 + 5.41 * 1.1 + PADK; kh <- PADK + 2 * ROW + PADK
kr <- LIM[1] + xt_right * u; kt <- LIM[2]
kb <- c(kr - kw * u, kr, kt - kh * u, kt)
n_in <- ms[shr_rs >= kb[1] - 0.3 * u & shr_drs >= kb[3] - 0.3 * u, .N]
cat(sprintf("x title %.1f mm wide, ends %.2f mm right of the panel; dots under the key: %d
", xt_w, xt_right - PANEL, n_in))
stopifnot(n_in == 0, kb[1] > 0)
ky <- kt - (PADK + ROW / 2 + c(0, ROW)) * u; kx <- kb[1] + (PADK + KEY_PT / 2) * u
plots$FigS4_DRS_vs_RNAseq_scatter <- plots$FigS4_DRS_vs_RNAseq_scatter +
  annotate("rect", xmin = kb[1], xmax = kb[2], ymin = kb[3], ymax = kb[4], fill = "white", colour = "black", linewidth = KEY_LW) +
  annotate("point", x = kx, y = ky, colour = COL[c("Down", "Up")], size = KEY_PT, stroke = 0) +
  annotate("text", x = kx + (0.65 + 0.3) * u, y = ky, label = c("Down", "Up"), hjust = 0, vjust = 0.5,
           family = FONT, size = LEGEND_PT / .pt)
# curve: the r value centred on the horizontal dashed guide, just above it
plots$FigS4_DRS_vs_RNAseq_r_by_depth <- plots$FigS4_DRS_vs_RNAseq_r_by_depth +
  annotate("text", x = log10(CUT) / 2, y = R_CUT + 0.3 / PANEL, label = sprintf("%.2f", R_CUT), hjust = 0.5, vjust = 0,
           family = FONT, size = FONT_PT / .pt)

SLACK <- FIG_H - PANEL - max(sapply(geo, function(g) g["top"] + g["bottom"]))
TOP_SHARE <- 1      # all spare height above the panels (user: more top margin, less bottom); same for every panel of the row
cat(sprintf("spare height %.2f mm, %.2f mm of it on top
", SLACK, SLACK * TOP_SHARE))
for (nm in names(plots)) {   # every figure exactly FIG_W x FIG_H; same panel box, tops aligned
  g <- geo[[nm]]
  pp <- plots[[nm]] + theme(panel.widths = unit(PANEL, "mm"), panel.heights = unit(PANEL, "mm"),
                            plot.margin = margin(1 + SLACK * TOP_SHARE, FIG_W - LEFT - PANEL, 1 + FIG_H - PANEL - g["top"] - g["bottom"] - SLACK * TOP_SHARE,
                                                 1 + LEFT - g["left"], "mm"))
  ggsave(file.path(OUT, "png", paste0(nm, ".png")), pp, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, device = ragg::agg_png)
  ggsave(file.path(SVG_DIR, paste0(nm, ".svg")), pp, width = FIG_W, height = FIG_H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT))
  rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUT, "pdf", paste0(nm, ".pdf")))
  # the SVG used to live only in a tempfile, so vector/ could hold a PDF but no current SVG and the
  # archived one silently went stale. Keep it (user, 2026-10-30; same fix as Figures 6J and 6K).
  dir.create(file.path(OUT, "svg"), showWarnings = FALSE, recursive = TRUE)
  file.copy(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUT, "svg", paste0(nm, ".svg")), overwrite = TRUE)
  cat(sprintf("%s: %d x %d mm, panel %.2f mm
", nm, FIG_W, FIG_H, PANEL))
}

# DRS replicate concordance (QC, user 2026-10-11), one 60 x 30 figure: WT | dCKO with SHARED axes (one y title, one x
# title), all genes detected with >= 10 reads summed over the genotype's two libraries (not the Fig. 4 analysis filter,
# which cut the low end off). Panel height and top match the scatter row; the y axis sits at the same x as the scatter.
rq <- fread("DATA_ROOT/inputs/shared/gene_sample_statistics (3).tsv",
            select = c("gene_id", "sample", "tissue", "cpm", "expression_count"))[tissue == "cortex"]
rw <- dcast(rq, gene_id ~ sample, value.var = c("cpm", "expression_count"), fill = 0)
rep_dt <- rbindlist(lapply(c("WT", "dCKO"), function(g) {
  a <- paste0("Cortex_", g, "1"); b <- paste0("Cortex_", g, "2")
  ok <- rw[[paste0("expression_count_", a)]] + rw[[paste0("expression_count_", b)]] >= 10
  data.table(geno = g, x = log10(rw[[paste0("cpm_", a)]][ok] + 1), y = log10(rw[[paste0("cpm_", b)]][ok] + 1)) }))
rep_dt[, geno := factor(geno, levels = c("WT", "dCKO"))]
rr <- rep_dt[, .(r = cor(x, y), n = .N), by = geno]; print(rr)
QLIM <- c(0, 5.2); stopifnot(rep_dt[x > QLIM[2] | y > QLIM[2], .N] == 0)
rr[, lab := sprintf("%s~~italic(r)==%.2f", geno, r)]
p_rep <- ggplot(rep_dt, aes(x, y)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = lw(0.35), colour = "grey40") +
  geom_point(aes(colour = geno), size = 0.4, alpha = 0.35, stroke = 0, show.legend = FALSE) +
  geom_text(data = rr, aes(x = QLIM[1] + 0.4, y = QLIM[2] - 0.1, label = geno), hjust = 0, vjust = 1,
            family = FONT, size = FONT_PT / .pt, inherit.aes = FALSE) +                       # two lines: genotype, r
  geom_text(data = rr, aes(x = QLIM[1] + 0.4, y = QLIM[2] - 0.8, label = sprintf("italic(r)==%.2f", r)), hjust = 0,
            vjust = 1, parse = TRUE, family = FONT, size = FONT_PT / .pt, inherit.aes = FALSE) +
  facet_wrap(~geno, nrow = 1, axes = "all", axis.labels = "all") +   # every panel draws its own axes; titles shared
  scale_colour_manual(values = c(WT = "#9E9E9E", dCKO = "#7B2CBF")) +
  scale_x_continuous(breaks = 0:5) + scale_y_continuous(breaks = 0:5) +
  coord_cartesian(xlim = QLIM, ylim = QLIM, expand = FALSE) +
  # CPM1=1 (user 2026-10-21): the plotted values are log10(CPM + 1), so the titles say so; outputs get "_cpm1"
  (if (Sys.getenv("CPM1") == "1") labs(x = expression("Log"[10]*"(CPM + 1), rep. 1"), y = expression("Log"[10]*"(CPM + 1), rep. 2"))
   else labs(x = expression("Log"[10]*" CPM, rep. 1"), y = expression("Log"[10]*" CPM, rep. 2"))) + base_theme +
  theme(strip.background = element_blank(), strip.text = element_blank(), panel.spacing.x = unit(1.5, "mm"))
REP_W <- 2 * FIG_W
ragg::agg_png(tempfile(), width = REP_W, height = FIG_H, units = "mm", res = 300)
gr <- ggplotGrob(p_rep); pl <- gr$layout[grepl("^panel", gr$layout$name), ]
wl <- grid::convertWidth(gr$widths, "mm", valueOnly = TRUE); wl[grid::unitType(gr$widths) == "null"] <- 0
hl <- grid::convertHeight(gr$heights, "mm", valueOnly = TRUE); hl[grid::unitType(gr$heights) == "null"] <- 0
dev.off()
rep_left <- sum(wl[seq_len(min(pl$l) - 1)]); rep_mid <- sum(wl[(min(pl$l) + 1):(max(pl$l) - 1)])
rep_right <- sum(wl[-seq_len(max(pl$l))]); rep_tb <- sum(hl[seq_len(min(pl$t) - 1)]) + sum(hl[-seq_len(max(pl$b))])
PW <- PANEL                                                    # square panels (user), same size as the scatter's
REP_W <- LEFT + 2 * PW + rep_mid + 1.5                        # width follows; y axis at the scatter's x, 1.5 mm right margin
p_rep <- p_rep + theme(panel.widths = unit(rep(PW, 2), "mm"), panel.heights = unit(PANEL, "mm"),
                       plot.margin = margin(1 + SLACK * TOP_SHARE, 1.5 + 1 - rep_right, 1 + FIG_H - PANEL - rep_tb - SLACK * TOP_SHARE,
                                            1 + LEFT - rep_left, "mm"))
nm <- paste0("FigS4_DRS_replicate_QC", if (Sys.getenv("CPM1") == "1") "_cpm1" else "")
ggsave(file.path(OUT, "png", paste0(nm, ".png")), p_rep, width = REP_W, height = FIG_H, units = "mm", dpi = 600, device = ragg::agg_png)
ggsave(file.path(SVG_DIR, paste0(nm, ".svg")), p_rep, width = REP_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT))
rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUT, "pdf", paste0(nm, ".pdf")))
cat(sprintf("%s: %.1f x %d mm, panels %.2f x %.2f mm
", nm, REP_W, FIG_H, PW, PANEL))
