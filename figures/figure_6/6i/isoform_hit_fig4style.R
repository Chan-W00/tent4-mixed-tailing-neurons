# ADOPTED 2026-10-20: X_PAD=0.6 FIG_W=49 SCHEMATIC=1 SHARED=1 (49 mm per gene; violins clear the y axis; schematic SCH_LEFT 0.8 mm)
# The neuronal one-isoform hits (Timp2, Agap3, Mef2c) in the Figure 4 tone (user, 2026-10-02: "draw
# them like the Ddn tail profile"): gene_tail_profile.R of the Figure 4 archive is the model.
#   * ONE FILE PER GENE (user), gene name in italics on top; four plots: MixT+ transcripts,
#     G-frequency, tail length, RNA level; no panel titles - the y title says what is shown
#   * no legend (user: the key sat too far from the data): every bar is labelled WT / dCKO on the x
#     axis at 45 degrees, exactly as the Ddn panel, and the isoform (PAS1 / PAS2) is a second label
#     row below - one facet per isoform, strips placed outside under the axis
#   * facet box FACET_W x 17.55 mm (17.55 = every Figure 4 panel)
#   * bars = pooled-read value with a 95 % CI (Wilson for the read percentages, exact Poisson for
#     RNA), replicate dots grey #4D4D4D alpha 0.5 on top
#   * tail length: violin (alpha 0.35) + box with the green #00FF00 median, every read pooled
#   * statistics as Figure 4: a flat line (no tips) between WT and dCKO with U+2731 stars above;
#     non-significant pairs are not drawn. All read-level, replicates pooled: Fisher (MT, G),
#     Mann-Whitney (tail), exact binomial against library size (RNA)
#   * isoforms are named PAS1 / PAS2 only - no 3'UTR lengths (user)
# Data: dcko_screen_reads.parquet (isoform_dcko_screen.py) and library sizes from the DRS sample table.
# Usage: Rscript isoform_hit_fig4style.R            env: FACET_W (mm, default 9), GAP_MM
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(arrow)})
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: inputs from IN_DIR (default: the panel's data/), outputs to OUTDIR (default: the panel's _rebuild/);
# the script used to read and write next to itself. pas_schematic.R reads apa_wt_usage.csv from the same IN_DIR.
IN_DIR <- Sys.getenv("IN_DIR", file.path(HERE, "..", "data"))
OUTDIR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 5   # 5 pt (user, 2026-10-02; Figure 4 keeps 6)
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
FILL <- c(WT = "#E0E0E0", dCKO = "#7B2CBF")
VIOLIN_LINE <- c(WT = "#BDBDBD", dCKO = "#B38BDC")
MEDIAN <- "#00FF00"; DOT <- "#4D4D4D"
PANEL_H <- 17.55
FACET_W <- as.numeric(Sys.getenv("FACET_W", "6"))
X_ANGLE <- as.numeric(Sys.getenv("X_ANGLE", "45"))   # tilted (user: easier to read)
# x room left and right of the two bars of a facet, in category units: 0.45 instead of ggplot's 0.6
# puts more of the 5-mm facet between WT and dCKO, which is what keeps 45-degree labels from touching
X_PAD <- as.numeric(Sys.getenv("X_PAD", "0.45"))
FACET_GAP <- as.numeric(Sys.getenv("FACET_GAP", "1.8"))   # mm between the PAS1 and PAS2 boxes
HITS <- list(Timp2 = c("PAS1", "PAS2"), Agap3 = c("PAS1", "PAS2"), Mef2c = c("PAS1", "PAS2"))
SAMPLES <- c("Cortex_WT1", "Cortex_WT2", "Cortex_dCKO1", "Cortex_dCKO2")
STATS_PQ <- "DATA_ROOT/inputs/shared/gene_sample_statistics.parquet"   # vM35 table (2026-10-19); library sizes only
# vM35 copy (Figure_4_vM35/code/S4/apa): inputs from apa_vM35.py (SNU 83-gene subset); run FIG_W=47 SCHEMATIC=1 SHARED=1

# WIN = start500 (the published window) or rel20 / rel30 ...: the MixT+ and G calls on the 3'-most
# 20 % of the tail, from isoform_reads_relwin.py (user, 2026-10-02: match the Figure 4 window).
# Tail length and RNA level do not depend on the window.
WIN <- Sys.getenv("WIN", "rel20")
READS <- if (WIN == "start500") as.data.table(read_parquet(file.path(IN_DIR, "dcko_screen_reads.parquet"))) else {
  r <- as.data.table(read_parquet(file.path(IN_DIR, sprintf("dcko_screen_reads_%s.parquet", WIN))))
  r[, `:=`(eligible = eligible_rel, mt = mt_rel, g = g_rel)][]
}
WIN_TAG <- if (WIN == "start500") "" else paste0("_", WIN)
LIB <- as.data.table(read_parquet(STATS_PQ, col_select = c("sample", "expression_count", "cpm")))
LIB <- LIB[sample %in% SAMPLES & cpm > 0, .(lib = median(expression_count / cpm * 1e6)), by = sample]
LW <- LIB[grepl("WT", sample), sum(lib)]; LK <- LIB[grepl("dCKO", sample), sum(lib)]

star_lab <- function(p) {
  if (p < 1e-4) strrep(STAR, 4) else if (p < 1e-3) strrep(STAR, 3)
  else if (p < 0.01) strrep(STAR, 2) else if (p < 0.05) STAR else ""
}
wilson <- function(k, n) {
  z <- qnorm(0.975); p <- k / n; d <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d,
    (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d) * 100
}

base_theme <- function() theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        # 90 deg, not the Ddn panel's 45: at 45 mm a category is ~2.3 mm wide and tilted labels overlap
        axis.text.x = element_text(angle = X_ANGLE, hjust = 1, vjust = if (X_ANGLE == 90) 0.5 else 1,
                                   colour = "black", size = FONT_PT),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        axis.title.y = ggtext::element_markdown(angle = 90, halign = 0.5, family = FONT, size = FONT_PT,
                                                colour = "black", margin = margin(r = 0.5, unit = "mm")),
        # the isoform name is a second x label row: strip outside, under the WT / dCKO labels
        strip.placement = "outside", strip.background = element_blank(),
        strip.text = element_text(size = FONT_PT, colour = "black", margin = margin(t = 0, b = 0.8, unit = "mm")),
        panel.spacing.x = unit(FACET_GAP, "mm"),
        # one width per facet: a single unit is split across the facets
        panel.widths = unit(rep(FACET_W, 2), "mm"), panel.heights = unit(PANEL_H, "mm"),
        strip.clip = "off",
        plot.margin = margin(1, 1, 1, 1, "mm")) +
  # XLABELS=0 (default with SCHEMATIC, user 2026-10-10): no WT / dCKO under every bar pair - a legend says it once
  (if (XLABELS) theme() else theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()))
# PAS label above each facet, under the gene title (user, 2026-10-02)
facets <- facet_wrap(~isoform, nrow = 1, strip.position = "top")
sig_layer <- function(sig, y) {
  sig <- sig[nzchar(lab)]
  if (!nrow(sig)) return(NULL)
  sig[, y := y]
  list(geom_segment(data = sig, aes(x = 1, xend = 2, y = y, yend = y), linewidth = lw(LINE_PT),
                    inherit.aes = FALSE),
       geom_text(data = sig, aes(x = 1.5, y = y, label = lab), vjust = -0.35, family = STAR_FONT,
                 size = pt(STAR_PT), inherit.aes = FALSE))
}

gene_plots <- function(gene, iso) {
  r <- READS[gene_name == gene & isoform %in% iso]
  r[, condition := factor(condition, names(FILL))]
  r[, isoform := factor(isoform, iso)]
  out <- list(); stat <- list()

  # MixT+ and G+ transcripts: pooled eligible reads, Wilson 95 % CI, Fisher
  for (f in c("mt", "g")) {
    e <- r[eligible == TRUE]
    d <- e[, .(k = sum(get(f)), n = .N), by = .(isoform, condition)]
    d[, pct := 100 * k / n]
    # pmax: with k = 0 the Wilson lower bound comes out as -1e-17, below the axis limit, and the
    # error bar loses its stem
    ci <- t(mapply(wilson, d$k, d$n)); d[, `:=`(lo = pmax(ci[, 1], 0), hi = ci[, 2])]
    rp <- e[, .(pct = 100 * mean(get(f))), by = .(isoform, condition, replicate)]
    sig <- d[, {w <- .SD[condition == "WT"]; k <- .SD[condition == "dCKO"]
                p <- fisher.test(matrix(c(w$k, w$n - w$k, k$k, k$n - k$k), 2))$p.value
                .(p = p, lab = star_lab(p))}, by = isoform]
    top <- max(d$hi, rp$pct)
    out[[f]] <- ggplot(d, aes(condition, pct)) +
      geom_col(aes(fill = condition), width = 0.6, colour = "black", linewidth = lw(LINE_PT)) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = lw(LINE_PT)) +
      geom_point(data = rp, aes(condition, pct), size = 1.2, stroke = 0, alpha = 0.5, colour = DOT) +
      sig_layer(sig, top * 1.12) + facets + scale_x_discrete(expand = expansion(add = X_PAD)) +
      scale_fill_manual(values = FILL, guide = "none") +
      scale_y_continuous(limits = c(0, top * 1.3), expand = c(0, 0), breaks = scales::breaks_pretty(3)) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = if (f == "mt") "MixT<sup>+</sup> reads (%)" else "G<sup>+</sup> reads (%)") +
      base_theme()
    stat[[f]] <- sig[, .(gene, readout = f, isoform, p)]
  }

  # tail length: every read, violin + box, Mann-Whitney
  # Tail length is NOT tested at read level (same change as Figure 4L, 2026-10-12): reads of one
  # library share animal, RNA quality and poly(A)-calling shifts, so a pooled-read Mann-Whitney is
  # anti-conservative (88-97 % of genes are "significant" on a same-genotype null).  The isoform's
  # tail log2FC is referred instead to the distribution of all genes of comparable read depth
  # (0.5-2x); p is the two-sided empirical percentile.  Values from isoform_tail_bg_p.csv.
  BGP <- fread(file.path(IN_DIR, "isoform_tail_bg_p.csv"))
  .bgp <- function(k) { v <- BGP$p[BGP$gene == gene & BGP$isoform == k]; if (length(v)) v[1] else NA_real_ }
  sig <- data.table(isoform = unique(r$isoform))
  sig[, p := vapply(isoform, .bgp, 0)]
  stopifnot(!any(is.na(sig$p)))
  sig[, lab := vapply(p, star_lab, "")]
  lo <- min(r$tail_length); hi <- max(r$tail_length); span <- hi - lo
  out$tail <- ggplot(r, aes(condition, tail_length)) +
    geom_violin(aes(fill = condition, colour = condition), alpha = 0.35, width = 0.9, trim = TRUE,
                linewidth = lw(0.25)) +
    geom_boxplot(aes(fill = condition), width = 0.28, outlier.shape = NA, colour = "black",
                 linewidth = lw(LINE_PT), median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)) +
    sig_layer(sig, hi + 0.07 * span) + facets +
    scale_fill_manual(values = FILL, guide = "none") +
    scale_colour_manual(values = VIOLIN_LINE, guide = "none") +
    # expand = FALSE drops the x expansion too, so the x range is set here (violin half width 0.45)
    coord_cartesian(xlim = c(1 - X_PAD, 2 + X_PAD), ylim = c(lo - 0.03 * span, hi + 0.22 * span), expand = FALSE,
                    clip = "off") +
    labs(x = NULL, y = "Tail length (nt)") + base_theme()
  stat$tail <- sig[, .(gene, readout = "tail", isoform, p)]

  # RNA level: pooled reads per library, relative to the WT pooled value; exact Poisson 95 % CI;
  # exact binomial of dCKO among all reads against the library-size share
  n <- r[, .N, by = .(isoform, condition)]
  n[, L := ifelse(condition == "WT", LW, LK)]
  n[, wt_rate := N[condition == "WT"] / LW, by = isoform]
  n[, `:=`(v = (N / L) / wt_rate,
           lo = (qchisq(0.025, 2 * N) / 2 / L) / wt_rate,
           hi = (qchisq(0.975, 2 * (N + 1)) / 2 / L) / wt_rate)]
  rp <- merge(r[, .N, by = .(isoform, condition, sample)], LIB, by = "sample")
  rp <- merge(rp, unique(n[, .(isoform, wt_rate)]), by = "isoform")
  rp[, v := (N / lib) / wt_rate]
  sig <- n[, {w <- .SD[condition == "WT"]; k <- .SD[condition == "dCKO"]
              p <- binom.test(k$N, k$N + w$N, LK / (LK + LW))$p.value
              .(p = p, lab = star_lab(p))}, by = isoform]
  top <- max(n$hi, rp$v)
  out$rna <- ggplot(n, aes(condition, v)) +
    geom_col(aes(fill = condition), width = 0.6, colour = "black", linewidth = lw(LINE_PT)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = lw(LINE_PT)) +
    geom_point(data = rp, aes(condition, v), size = 1.2, stroke = 0, alpha = 0.5, colour = DOT) +
    sig_layer(sig, top * 1.12) + facets + scale_x_discrete(expand = expansion(add = X_PAD)) +
    scale_fill_manual(values = FILL, guide = "none") +
    scale_y_continuous(limits = c(0, top * 1.3), expand = c(0, 0), breaks = scales::breaks_pretty(3)) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = "RNA level (a.u.)") + base_theme()
  stat$rna <- sig[, .(gene, readout = "rna", isoform, p)]

  # PANEL3=usage (draft, user 2026-10-20: "show PAS usage instead of tail length"): share of the gene's PAS1 + PAS2 reads
  # ending at each PAS, pooled per genotype, Wilson 95 % CI, replicate dots; one Fisher test per gene (PAS2 vs PAS1 x
  # WT vs dCKO), so both facets carry the same star. The two facets are complements (PAS1 + PAS2 = 100 %).
  if (Sys.getenv("PANEL3", "tail") == "usage") {
    u <- r[, .N, by = .(isoform, condition)][, tot := sum(N), by = condition]
    u[, pct := 100 * N / tot]
    ci <- t(mapply(wilson, u$N, u$tot)); u[, `:=`(lo = pmax(ci[, 1], 0), hi = ci[, 2])]
    ur <- r[, .N, by = .(isoform, condition, replicate)][, pct := 100 * N / sum(N), by = .(condition, replicate)]
    tab <- dcast(u, condition ~ isoform, value.var = "N")
    pu <- fisher.test(as.matrix(tab[, -1]))$p.value
    sig <- data.table(isoform = factor(iso, iso), p = pu, lab = star_lab(pu))
    out$tail <- ggplot(u, aes(condition, pct)) +
      geom_col(aes(fill = condition), width = 0.6, colour = "black", linewidth = lw(LINE_PT)) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = lw(LINE_PT)) +
      geom_point(data = ur, aes(condition, pct), size = 1.2, stroke = 0, alpha = 0.5, colour = DOT) +
      sig_layer(sig, 112) + facets + scale_x_discrete(expand = expansion(add = X_PAD)) +
      scale_fill_manual(values = FILL, guide = "none") +
      scale_y_continuous(limits = c(0, 130), expand = c(0, 0), breaks = c(0, 50, 100)) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = "PAS usage (%)") + base_theme()
    stat$tail <- sig[, .(gene, readout = "usage", isoform, p)]
    cat(sprintf("%s usage: %s | Fisher p %.2g
", gene, paste(sprintf("%s %s %.1f%%", u$isoform, u$condition, u$pct), collapse = ", "), pu))
  }
  list(panels = list(out$mt, out$g, out$tail, out$rna), gene = gene, stat = rbindlist(stat))
}

# ---- one file per gene: the plots have fixed boxes, so each has an absolute size; they are measured
# and placed side by side in mm (as gene_tail_profile.R does), gene name centred on top ----------------
# Each gene figure is FIG_W mm wide (user, 2026-10-02: 50 mm), the four plots 2 x 2 (MixT+ | G-frequency
# over tail length | RNA level). patchwork lays them out, which aligns the panels AND the y-axis titles
# of one column (user: same column, same title x). The facet width is then solved so that the whole
# figure comes out at exactly FIG_W: width is linear in FACET_W (4 facet boxes across), so two
# measurements fix it. Spacing (user: groups and PAS boxes sat too close): FACET_GAP between PAS1 and
# PAS2, COL_GAP between the two columns, ROW_GAP between the rows; almost no margin left of the y titles.
FIG_W <- as.numeric(Sys.getenv("FIG_W", "46"))   # 46 mm (user, 2026-10-02; was 45)   # 50 -> 45 (user, 2026-10-02)
COL_GAP <- as.numeric(Sys.getenv("COL_GAP", "3.2")); ROW_GAP <- as.numeric(Sys.getenv("ROW_GAP", "2"))
TITLE_GAP <- as.numeric(Sys.getenv("TITLE_GAP", "2.5"))   # gene name to the PAS strips (user: more)
RIGHT_MM <- 1.5   # right edge: "PAS2" and four stars overhang a narrow facet
# SCHEMATIC=1 (user, 2026-10-10): the PAS1 / PAS2 gene-model strip of pas_schematic.R (46 x SCH_H mm) between the gene
# name and the panels. The panels are assembled exactly as without it (no title) and measured; gene name, strip and
# panels are then stacked in mm with grid. pas_schematic.R is sourced into its own environment so its constants
# cannot overwrite this script's. Output names get "_schematic".
SCHEMATIC <- Sys.getenv("SCHEMATIC", "0") == "1"
SCH_H <- as.numeric(Sys.getenv("SCH_H", "12"))
SCH_GAP <- as.numeric(Sys.getenv("SCH_GAP", "2.0"))   # strip -> panels (user, 2026-10-10: more than 0.6)
TITLE_H <- 2.6                                   # 7 pt italic gene name, mm
XLABELS <- Sys.getenv("XLABELS", "1") == "1"   # WT / dCKO x labels ON (user, 2026-10-10: keep them, no legend); 0 = legend instead
KEY_MM <- 1.6                                    # legend key square, mm
NOLAB_ROW_GAP <- 3.5; NOLAB_BOTTOM <- 1.2          # row gap / bottom margin when the x labels are off, mm
# SHARED=1 (user, 2026-10-11: short of space in the full layout): the 2 x 2 panels share their labels - PAS1 / PAS2 only
# above the top row, WT / dCKO only under the bottom row (top row keeps its x ticks) - and the rows sit closer
SHARED <- Sys.getenv("SHARED", "0") == "1"
SHARED_ROW_GAP <- as.numeric(Sys.getenv("SHARED_ROW_GAP", "2.2"))   # top row's x axis -> bottom row's stars, mm
SCH_TITLE_GAP <- as.numeric(Sys.getenv("SCH_TITLE_GAP", "0.5"))   # name -> strip (the strip has ~2.3 mm of its own white on top)
if (SCHEMATIC) {
  SCH <- new.env(); assign("PAS_SCHEMATIC_NO_SAVE", TRUE, envir = SCH)
  sys.source(file.path(HERE, "pas_schematic.R"), envir = SCH)
  SCH$W <- FIG_W                                            # the strip spans the figure width
  SCH$S_ALL <- min(sapply(SCH$genes, SCH$gene_scale))      # one nt -> mm scale for the three genes, for that width
}
assemble <- function(gp, title = TRUE) {
  pl <- gp$panels
  # without the WT / dCKO labels the lowest y tick label ("0") hangs below the axis and the next row's PAS strip
  # would touch the axis above it: more row gap and a bottom margin then
  rg <- if (XLABELS) ROW_GAP else NOLAB_ROW_GAP; bm <- if (XLABELS) 0.2 else NOLAB_BOTTOM
  if (SHARED) {
    rg <- SHARED_ROW_GAP
    for (k in 1:2) pl[[k]] <- pl[[k]] + theme(axis.text.x = element_blank())   # WT / dCKO once, under the bottom row
    for (k in 3:4) pl[[k]] <- pl[[k]] + theme(strip.text = element_blank())    # PAS1 / PAS2 once, above the top row
  }
  pl[[1]] <- pl[[1]] + theme(plot.margin = margin(0, COL_GAP, rg, 0.2, "mm"))
  pl[[2]] <- pl[[2]] + theme(plot.margin = margin(0, RIGHT_MM, rg, 0, "mm"))
  pl[[3]] <- pl[[3]] + theme(plot.margin = margin(0, COL_GAP, bm, 0.2, "mm"))
  pl[[4]] <- pl[[4]] + theme(plot.margin = margin(0, RIGHT_MM, bm, 0, "mm"))
  if (!title) return(patchwork::wrap_plots(pl, ncol = 2))      # SCHEMATIC: the panels alone
  patchwork::wrap_plots(pl, ncol = 2) +
    patchwork::plot_annotation(title = gp$gene, theme = theme(
      plot.title = element_text(family = FONT, size = FONT_PT, face = "italic", hjust = 0.5,
                                margin = margin(b = TITLE_GAP, unit = "mm")),
      plot.margin = margin(0.6, 0, 0, 0, "mm")))
}
measure <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 72)
  on.exit(dev.off()); g <- patchwork::patchworkGrob(p)
  c(w = sum(grid::convertWidth(g$widths, "mm", TRUE)), h = sum(grid::convertHeight(g$heights, "mm", TRUE)))
}
save_stacked <- function(gene, body, wb, hb, name) {
  # top margin | gene name | TITLE_GAP | schematic | SCH_GAP | panels
  hs <- c(0.6, TITLE_H, SCH_TITLE_GAP, SCH_H, SCH_GAP, hb); W <- max(wb, SCH$W); H <- round(sum(hs), 1)
  draw_all <- function() {
    # the panel grob is built INSIDE the open device: the markdown y titles (ggtext) measure their words when the
    # grob is made, and a grob made on another device came out with broken word spacing
    bg <- patchwork::patchworkGrob(body + patchwork::plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0))))
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(length(hs), 1, heights = grid::unit(hs, "mm"))))
    grid::grid.text(gene, vp = grid::viewport(layout.pos.row = 2), gp = grid::gpar(fontfamily = FONT, fontface = "italic",
                                                                                     fontsize = FONT_PT))
    if (!XLABELS) {                                          # legend: square keys, right end of the name row
      grid::pushViewport(grid::viewport(layout.pos.row = 2))
      tw <- function(t) systemfonts::string_width(t, family = FONT, size = FONT_PT, res = 72) * 25.4 / 72
      x <- W - 0.3                                           # mm from the left, moving leftwards
      for (g in rev(names(FILL))) {
        x <- x - tw(g)
        grid::grid.text(g, x = grid::unit(x, "mm"), hjust = 0, gp = grid::gpar(fontfamily = FONT, fontsize = FONT_PT))
        x <- x - 0.7 - KEY_MM
        grid::grid.rect(x = grid::unit(x, "mm"), width = grid::unit(KEY_MM, "mm"), height = grid::unit(KEY_MM, "mm"),
                        just = "left", gp = grid::gpar(fill = FILL[[g]], col = "black", lwd = LINE_PT / 0.75))
        x <- x - 1.8
      }
      grid::popViewport()
    }
    print(SCH$draw(SCH$genes[[gene]], SCH$UTR[[gene]]),
          vp = grid::viewport(layout.pos.row = 4, width = grid::unit(SCH$W, "mm")))
    grid::pushViewport(grid::viewport(layout.pos.row = 6)); grid::grid.draw(bg); grid::popViewport()
  }
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUTDIR, ext), recursive = TRUE, showWarnings = FALSE)
  ragg::agg_png(file.path(OUTDIR, "png", paste0(name, ".png")), width = W, height = H, units = "mm", res = 600,
                background = "white"); draw_all(); dev.off()
  svglite::svglite(file.path(OUTDIR, "svg", paste0(name, ".svg")), width = W / 25.4, height = H / 25.4,
                   system_fonts = list(sans = FONT), bg = "white"); draw_all(); dev.off()
  rsvg::rsvg_pdf(file.path(OUTDIR, "svg", paste0(name, ".svg")), file.path(OUTDIR, "pdf", paste0(name, ".pdf")))
  c(W, H)
}
save_gene <- function(gene, iso) {
  w <- sapply(c(5, 7), function(fw) { FACET_W <<- fw; measure(assemble(gene_plots(gene, iso)))[["w"]] })
  FACET_W <<- 5 + (FIG_W - w[1]) * (7 - 5) / (w[2] - w[1])
  gp <- gene_plots(gene, iso); p <- assemble(gp); m <- measure(p)
  W <- round(m[["w"]], 1); H <- round(m[["h"]], 1)
  if (SCHEMATIC) {
    body <- assemble(gp, title = FALSE)
    mb <- measure(body + patchwork::plot_annotation(theme = theme(plot.margin = margin(0, 0, 0, 0))))
    hs <- c(0.6, TITLE_H, SCH_TITLE_GAP, SCH_H, SCH_GAP, mb[["h"]])
    name <- sprintf("DRS_isoform_hit_%s_fig4style%s_schematic%s%s%s_%gx%gmm", gene, WIN_TAG, if (SHARED) "_shared" else "",
                    if (Sys.getenv("ANNOT") == "vM35") "_vM35" else "",   # ANNOT=vM35: gene models from vM35 (pas_schematic.R)
                    if (Sys.getenv("PANEL3", "tail") == "usage") "_usage" else "",
                    round(max(mb[["w"]], SCH$W), 1),
                    round(sum(hs), 1))
    wh <- save_stacked(gene, body, mb[["w"]], mb[["h"]], name)
    cat(sprintf("wrote %s (panels %.1f x %.1f mm)\n", name, mb[["w"]], mb[["h"]]))
    cat(sprintf("  facet %.3f mm, x pad %.2f
", FACET_W, X_PAD))
    return(gp$stat)
  }
  cat(sprintf("%s: facet %.2f mm -> figure %.1f x %.1f mm\n", gene, FACET_W, W, H))
  name <- sprintf("DRS_isoform_hit_%s_fig4style%s_%gx%gmm", gene, WIN_TAG, W, H)
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUTDIR, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUTDIR, "png", paste0(name, ".png")), p, width = W, height = H, units = "mm", dpi = 600,
         bg = "white")
  ggsave(file.path(OUTDIR, "svg", paste0(name, ".svg")), p, width = W, height = H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTDIR, "svg", paste0(name, ".svg")), file.path(OUTDIR, "pdf", paste0(name, ".pdf")))
  cat(sprintf("wrote %s\n", name))
  gp$stat
}

st <- rbindlist(lapply(names(HITS), function(g) save_gene(g, HITS[[g]])))
print(st[, .(gene, readout, isoform, p = signif(p, 3))])
fwrite(st, file.path(OUTDIR, sprintf("isoform_hit_fig4style_stats%s.csv", WIN_TAG)))
