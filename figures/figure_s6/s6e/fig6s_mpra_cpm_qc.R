# Figure S6 MPRA QC on the barcode RECOUNT (2026-10-21; replaces Chaewon's Prism MPRA_DNA-RNA_CPM, which was built on the
# old count sheet that used ~1 % of the reads - see code/server/mpra_recount.py). Counts: data/mpra/mpra_counts_fixed.csv
# (984 oligos x 12 libraries, barcode read right before the adapter; 93-95 % of read pairs).
# CPM per library, then the mean of the 3 replicates per condition (as in her Prism file).
#  (1) Fig6S_MPRA_cpm_distribution: CDF of per-oligo log10(mean CPM + 1) for DNA / RNA x DMSO / RG7834 - every oligo is
#      represented in the plasmid and in the RNA, and RG7834 does not shift the library as a whole.
#  (2) Fig6S_MPRA_dmso_vs_rg: per-oligo log10(mean CPM + 1), DMSO (x) vs RG7834 (y), DNA and RNA side by side; dashed
#      line y = x; Pearson r on the log scale (on linear CPM a handful of oligos above 5,000 CPM drive r).
#      This is DMSO vs RG7834 agreement of replicate means, NOT replicate reproducibility (state that in the legend).
# House style of main Fig 6: Arial 7 pt, 0.5-pt lines, 20.3-mm square plotting areas, boxed legend right; DMSO grey,
# RG7834 purple (as the main reporter qPCR); DNA dashed, RNA solid.
# Usage: Rscript fig6s_mpra_cpm_qc.R -> png|svg|pdf/Fig6S_MPRA_{cpm_distribution,dmso_vs_rg}_<W>x<H>mm, stats/mpra_cpm_qc_recount.csv
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))); setwd(HERE)
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5; PANEL <- as.numeric(Sys.getenv("PANEL", 20.3))
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
COL <- c(DMSO = "#9E9E9E", RG7834 = "#7B2CBF")

raw <- fread("../data/mpra/mpra_counts_fixed.csv"); setnames(raw, 1, "oligo")
libs <- setdiff(names(raw), "oligo")
cpm <- copy(raw); for (l in libs) set(cpm, j = l, value = raw[[l]] / sum(raw[[l]]) * 1e6)
long <- melt(cpm, id.vars = "oligo", variable.name = "lib", value.name = "cpm")
long[, c("mol", "cond", "rep") := tstrsplit(as.character(lib), "_")][, cond := fifelse(cond == "RG", "RG7834", cond)]
m <- long[, .(cpm = mean(cpm)), by = .(oligo, mol, cond)][, v := log10(cpm + 1)]
m[, grp := factor(paste(mol, cond), levels = c("DNA DMSO", "DNA RG7834", "RNA DMSO", "RNA RG7834"))]

th <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
        axis.ticks.length = unit(1, "mm"), plot.title = element_text(size = FONT_PT, hjust = 0.5, margin = margin(b = 1, unit = "mm")),
        legend.text = element_text(size = FONT_PT, colour = "black", margin = margin(l = 0.8, unit = "mm")),
        legend.background = element_rect(fill = "white", colour = "black", linewidth = lw(LINE_PT)),
        legend.margin = margin(0.6, 0.3, 0.6, 0.3, "mm"), legend.box.spacing = unit(3, "mm"),
        legend.key.width = unit(3, "mm"), legend.key.height = unit(2.3, "mm"), legend.key.spacing.y = unit(0.7, "mm"),
        plot.margin = margin(0.5, 0.5, 0.3, 0.3, "mm"))
save_fixed <- function(p, stem, widths, heights) {
  g <- p + plot_layout(widths = unit(widths, "mm"), heights = unit(heights, "mm"))
  ragg::agg_png(tempfile(fileext = ".png"), width = 200, height = 200, units = "mm", res = 600)
  gg <- patchwork::patchworkGrob(g)
  W <- ceiling(10 * grid::convertWidth(sum(gg$widths), "mm", valueOnly = TRUE)) / 10
  H <- ceiling(10 * grid::convertHeight(sum(gg$heights), "mm", valueOnly = TRUE)) / 10
  grDevices::dev.off()
  name <- sprintf("%s_%gx%gmm", stem, W, H)
  ggsave(file.path(OUTR, "png", paste0(name, ".png")), g, width = W, height = H, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), g, width = W, height = H, units = "mm", device = svglite::svglite,
         system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")), file.path(OUTR, "pdf", paste0(name, ".pdf")))
  cat("wrote", name, "\n")
}

# S6FIT=1 (user 2026-10-21: S6 D / E above F / G, each at most 44.3 mm wide and ~36 mm tall): ticks all as powers of 10;
# D legend unboxed and split (colour = DMSO / RG7834, line type = DNA / RNA) so it is narrow; E panels DNA | RNA at
# E_PANEL mm (each with its own axes), ticks 10^0 / 10^2 / 10^4. Writes *_s6_* files; the default run is unchanged.
if (Sys.getenv("S6FIT") == "1") {
  P10 <- function(b) parse(text = paste0("10^", b))
  m[, `:=`(c2 = factor(cond, c("DMSO", "RG7834")), m2 = factor(mol, c("DNA", "RNA")))]
  d1 <- ggplot(m, aes(v, colour = c2, linetype = m2, group = grp)) +
    stat_ecdf(linewidth = lw(0.75), pad = FALSE) +
    scale_colour_manual(values = COL, name = NULL, guide = guide_legend(order = 1)) +
    scale_linetype_manual(values = c(DNA = "22", RNA = "solid"), name = NULL,
                          guide = guide_legend(order = 2, override.aes = list(colour = "black"))) +
    scale_x_continuous(breaks = 0:4, labels = P10(0:4)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    coord_cartesian(xlim = c(0, 4.2), ylim = c(0, 1), expand = FALSE) +
    labs(x = "CPM + 1 per oligo\n(mean of 3 replicates)", y = "CDF") + th +
    theme(legend.position = "right", legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "mm"), legend.spacing.y = unit(1.5, "mm"),
          legend.text = element_text(size = FONT_PT, colour = "black", margin = margin(l = 0.6, unit = "mm")),
          axis.title = element_text(size = FONT_PT, colour = "black", lineheight = 0.9))
  # LEG_IN=1 (user 2026-10-21): legend inside the panel, top-left (the curves stay low there until 10^2)
  LEG_IN <- Sys.getenv("LEG_IN") == "1"
  if (LEG_IN) d1 <- d1 + theme(legend.position = "inside", legend.position.inside = c(0.03, 0.98),
                               legend.justification = c(0, 1), legend.box.just = "left",
                               legend.spacing.y = unit(0.8, "mm"), legend.key.spacing.y = unit(0.2, "mm"),
                               legend.key.height = unit(2.2, "mm"))
  # D_W (user 2026-10-21: D filled to 44.3 mm): plotting-area width; XT_SHORT=1: one-line x title (the replicate mean
  # goes to the figure legend)
  if (Sys.getenv("XT_SHORT") == "1") d1 <- d1 + labs(x = "CPM + 1 per oligo")
  DW <- as.numeric(Sys.getenv("D_W", PANEL))
  save_fixed(wrap_plots(d1), paste0("Fig6S_MPRA_cpm_distribution_s6", if (LEG_IN) "_legin" else "",
                                    if (Sys.getenv("XT_SHORT") == "1") "_xshort" else ""), DW, PANEL)
  EP <- as.numeric(Sys.getenv("E_PANEL", 14.4))
  w <- dcast(m, oligo + mol ~ cond, value.var = "v"); r <- w[, .(r_log = cor(DMSO, RG7834)), by = mol]
  sc6 <- function(mo) {
    d <- w[mol == mo]
    ggplot(d, aes(DMSO, RG7834)) +
      geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = lw(LINE_PT), colour = "black") +
      geom_point(size = 0.25, stroke = 0, colour = COL[["RG7834"]], alpha = 0.6) +
      annotate("text", x = 0.15, y = 4.05, label = sprintf("r = %.2f", r[mol == mo, r_log]), hjust = 0, vjust = 1,
               family = FONT, size = pt(FONT_PT)) +
      scale_x_continuous(breaks = c(0, 2, 4), labels = P10(c(0, 2, 4))) +
      scale_y_continuous(breaks = c(0, 2, 4), labels = P10(c(0, 2, 4))) +
      coord_cartesian(xlim = c(0, 4.2), ylim = c(0, 4.2), expand = FALSE) +
      labs(title = mo, x = "DMSO (CPM + 1)", y = if (mo == "DNA") "RG7834
(CPM + 1)" else NULL) + th +
      theme(axis.title = element_text(size = FONT_PT, colour = "black", lineheight = 0.9),
            plot.margin = margin(0.5, if (mo == "DNA") as.numeric(Sys.getenv("E_GAP", 2)) else 0.5, 0.3, 0.3, "mm"))
  }
  # one shared x title (the panels keep their own axes)
  save_fixed(sc6("DNA") + sc6("RNA") + plot_layout(axis_titles = "collect_x"), "Fig6S_MPRA_dmso_vs_rg_s6", c(EP, EP), EP)
  quit(save = "no")
}

# (1) CPM distribution
LT <-c("DNA DMSO" = "22", "DNA RG7834" = "22", "RNA DMSO" = "solid", "RNA RG7834" = "solid")
CL <- c("DNA DMSO" = COL[["DMSO"]], "DNA RG7834" = COL[["RG7834"]], "RNA DMSO" = COL[["DMSO"]], "RNA RG7834" = COL[["RG7834"]])
p1 <- ggplot(m, aes(v, colour = grp, linetype = grp)) +
  stat_ecdf(linewidth = lw(0.75), pad = FALSE) +
  scale_colour_manual(values = CL, name = NULL) + scale_linetype_manual(values = LT, name = NULL) +
  scale_x_continuous(breaks = 0:4, labels = c("1", "10", expression(10^2), expression(10^3), expression(10^4))) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = c(0, 4.2), ylim = c(0, 1), expand = FALSE) +
  labs(x = "CPM + 1 per oligo\n(mean of 3 replicates)", y = "CDF") + th + theme(legend.position = "right")
save_fixed(wrap_plots(p1), "Fig6S_MPRA_cpm_distribution", PANEL, PANEL)

# (2) DMSO vs RG7834
w <- dcast(m, oligo + mol ~ cond, value.var = "v")
r <- w[, .(r_log = cor(DMSO, RG7834), n = .N), by = mol]
lin <- dcast(m, oligo + mol ~ cond, value.var = "cpm")[, .(r_linear = cor(DMSO, RG7834), r_spearman = cor(DMSO, RG7834, method = "spearman")), by = mol]
zero <- long[, .(zero_oligos = sum(cpm == 0)), by = lib]
fwrite(merge(r, lin, by = "mol"), "../stats/mpra_cpm_qc_recount.csv"); print(merge(r, lin, by = "mol")); print(zero)
sc <- function(mo) {
  d <- w[mol == mo]; rr <- r[mol == mo, r_log]
  ggplot(d, aes(DMSO, RG7834)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = lw(LINE_PT), colour = "black") +
    geom_point(size = 0.25, stroke = 0, colour = COL[["RG7834"]], alpha = 0.6) +
    annotate("text", x = 0.15, y = 4.05, label = sprintf("r = %.2f", rr), hjust = 0, vjust = 1, family = FONT, size = pt(FONT_PT)) +
    scale_x_continuous(breaks = 0:4, labels = c("1", "10", expression(10^2), expression(10^3), expression(10^4))) +
    scale_y_continuous(breaks = 0:4, labels = c("1", "10", expression(10^2), expression(10^3), expression(10^4))) +
    coord_cartesian(xlim = c(0, 4.2), ylim = c(0, 4.2), expand = FALSE) +
    labs(title = mo, x = "DMSO (CPM + 1)", y = if (mo == "DNA") "RG7834 (CPM + 1)" else NULL) + th
}
save_fixed(sc("DNA") + sc("RNA"), "Fig6S_MPRA_dmso_vs_rg", c(PANEL, PANEL), PANEL)
