# Figure 3 (REBUILT LISTS, 2026-10-18): copy of Desktop/Figure_3_claude/previous_lists_dotplot_70x40mm.R.
# Only the list input changed: the eight lists come from results/261018_prior_lists/lists_rebuilt.csv
# (rebuilt from the original supplementary tables with one identifier rule set, see README.md), and the
# first-name citations are corrected (Toshiaki -> Shigeoka, Ezgi -> Hacisuleyman). Statistics and style unchanged.
# Original header follows.
# Figure 3: overlap of dCKO-down / dCKO-up genes with previously reported compartment-enriched
# gene lists, 70 x 40 mm, in the tone of the GO dot plots (go_dotplot_75x45mm.R):
# Arial 7 pt (list labels and legend 6 pt), 0.5 pt lines, viridis fill, dots outlined 0.5 pt.
# Statistics follow Previously_reported_comparison/Previously_reported_compartment_specifically_
# enriched_gene_comparison.R (unchanged):
#   universe = genes in both DESeq2 tables with baseMean >= 10 in both;
#   dCKO-down / dCKO-up = padj < 0.05 in both tissues, same sign of log2FC;
#   each list is intersected with the universe; one-sided hypergeometric test; BH-FDR within
#   each direction; x = -log10 FDR, fill = overlap / input genes, size = overlap.
# Inputs are only read. Output: png (600 dpi), svg, pdf (PDF from the SVG) + stats table (csv).
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

IN_RNA  <- "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq"
IN_LIST <- "DATA_ROOT/inputs/Documents/Data analysis hub/TENT4 MPRA - Claude/Motif_density_conservation_analysis/results/261018_prior_lists/lists_rebuilt.csv"
OUT <- "DATA_ROOT/panels/Figure 3/figure 3f/_rebuild"   # archive 2026-10-23: rebuild output stays in this panel's own folder
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23

FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; LABEL_PT <- 6; LINE_PT <- 0.5
FIG_W <- as.numeric(c(commandArgs(trailingOnly = TRUE)[1], 70)[1]); if (is.na(FIG_W)) FIG_W <- 70   # mm
FIG_H <- 40
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
ALPHA_PADJ <- 0.05; BASEMEAN_CUT <- 10; FDR_CUT <- 0.05
# Header over the row-label column, which was empty (user, 2026-09-30).  It is set as the plot
# title with plot.title.position = "plot", so hjust = 0 is the LEFT EDGE OF THE FIGURE rather than
# of the panel - that is what puts it above the list names instead of above the dots.  Two lines,
# to match the two-line facet strips beside it.  HEADER="" drops it; HEADER_GAP may be negative to
# tuck it down into the strip row.
# Tried a header over the list column and dropped it again (user, 2026-09-30): it crowds the
# facet strips.  Set HEADER to a two-line string to bring it back.
HEADER <- Sys.getenv("HEADER", "")
HEADER_PT <- as.numeric(Sys.getenv("HEADER_PT", "7"))
# -5 mm pulls the title row back up level with the facet strips, so the header costs no height:
# measured 6.57 mm above the first dot row against 6.78 mm with no header at all.
HEADER_GAP <- as.numeric(Sys.getenv("HEADER_GAP", "-5"))
SIZE_RANGE <- c(0.6, 2.4)                # same dot size range as the GO dot plots

# ---- statistics (as the original script) ----
read_deseq <- function(tissue) {
  x <- fread(file.path(IN_RNA, sprintf("TENT4_8-week_%s_RNA-seq_GRCm39.csv", tissue)))
  setnames(x, tolower(names(x)))
  x <- x[!is.na(gene) & gene != "", .(gene = trimws(gene), basemean, log2fc = log2foldchange, padj)]
  x <- x[order(is.na(padj), padj)][!duplicated(gene)]
  x
}
m <- merge(read_deseq("Cortex"), read_deseq("Hippocampus"), by = "gene", suffixes = c("_ctx", "_hip"))
m <- m[basemean_ctx >= BASEMEAN_CUT & basemean_hip >= BASEMEAN_CUT]
shared <- !is.na(m$padj_ctx) & !is.na(m$padj_hip) & m$padj_ctx < ALPHA_PADJ & m$padj_hip < ALPHA_PADJ
# BG=testable (user via Cell Draft, 2026-10-23; audit C3): the background = genes TESTED in both tissues (padj not NA in
# either; DESeq2 independent filtering sets padj NA), so both sides of the test are drawn from the same set - the 18,617
# baseMean universe held 4,679 genes that could never enter dCKO-down / dCKO-up. Default (unset) reproduces the old panel.
BG <- Sys.getenv("BG", "")
if (BG == "testable") m <- m[!is.na(padj_ctx) & !is.na(padj_hip)]
shared <- !is.na(m$padj_ctx) & !is.na(m$padj_hip) & m$padj_ctx < ALPHA_PADJ & m$padj_hip < ALPHA_PADJ
universe <- unique(m$gene); M <- length(universe)
cat(sprintf("background %s: %d genes
", if (BG == "testable") "testable (padj in both)" else "baseMean >= 10 in both", M))
input <- list(`dCKO-down` = m$gene[shared & m$log2fc_ctx < 0 & m$log2fc_hip < 0],
              `dCKO-up`   = m$gene[shared & m$log2fc_ctx > 0 & m$log2fc_hip > 0])

# rebuilt lists (long format) -> the same wide shape the original script used; labels keep the original
# descriptors, citation names corrected
LABEL <- c("Hale 2021, Dendrite-present"                    = "Hale et al., 2021, Dendrite-present",
           "Hale 2021, Dendrite-enriched"                   = "Hale et al., 2021, Dendrite-enriched",
           "Hale 2021, Dendritic FMRP target"               = "Hale et al., 2021, Dendritic FMRP target",
           "Hacisuleyman 2024, PSD95 proximity (PL-CLIP)"   = Sys.getenv("HACI_LABEL", "Hacisuleyman et al., 2024, TurboID-PSD95"),
           "Tushev 2018, Neuropil-enriched"                 = "Tushev et al., 2018, Neuropil-enriched",
           "Stickels 2021, Dendrite-enriched"               = "Stickels et al., 2021, Dendrite-enriched",
           "Shigeoka 2016, Axon (adult-only translated)"    = "Shigeoka et al., 2016, Axon-translated",
           "Glock 2021, Neuropil-translated"                = "Glock et al., 2021, Neuropil-translated")
rb <- fread(IN_LIST, encoding = "UTF-8")[list %in% names(LABEL) & !is.na(mouse_name) & mouse_name != ""]
lists <- lapply(split(rb$mouse_name, LABEL[rb$list]), unique)
lists <- lists[unname(LABEL)]

res <- rbindlist(lapply(names(input), function(dir) {
  inp <- intersect(unique(trimws(input[[dir]])), universe); K <- length(inp)
  rbindlist(lapply(names(lists), function(col) {
    s <- unique(trimws(na.omit(as.character(lists[[col]])))); s <- s[s != ""]   # (list input, unchanged)
    s <- intersect(s, universe); n <- length(s); ov <- length(intersect(inp, s))
    data.table(Direction = dir, List = col, Overlap = ov, ListSize = n, InputSize = K, Universe = M,
               Fraction = ov / K,
               p = if (n > 0 && K > 0) phyper(ov - 1, K, M - K, n, lower.tail = FALSE) else NA_real_)
  }))
}))
res[, FDR := p.adjust(p, "BH"), by = Direction]
res[, neglog10FDR := -log10(pmax(FDR, .Machine$double.xmin))]
fwrite(res, file.path(OUT, if (BG == "testable") "previous_lists_overlap_stats_rebuilt_testable.csv" else "previous_lists_overlap_stats_rebuilt.csv"))
print(res[, .(Direction, List, Overlap, ListSize, Fraction = round(Fraction, 3), FDR = signif(FDR, 2))])

# ---- plot ----
ord <- res[Direction == "dCKO-down"][order(neglog10FDR), List]           # bottom -> top
# one-line labels, citation shortened to fit 70 mm: "Hale et al., 2021, Dendrite-present" ->
# "Hale 2021, Dendrite-present" (full references in the figure legend)
two_line <- function(x) sub(" et al\\.,", "", x)
res[, List := factor(two_line(List), two_line(ord))]
n_in <- sapply(input, function(g) length(intersect(g, universe)))
lab_dir <- function(d, n) sprintf("%s
(n = %d)", d, n)          # two lines: the panels are narrow
res[, Dir := factor(lab_dir(Direction, n_in[Direction]), lab_dir(names(n_in), n_in))]

p <- ggplot(res, aes(neglog10FDR, List)) +
  geom_vline(xintercept = -log10(FDR_CUT), linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
  geom_point(aes(size = Overlap, fill = Fraction), shape = 21, colour = "black", stroke = lw(LINE_PT)) +
  facet_wrap(~ Dir, nrow = 1) +
  scale_fill_viridis_c(option = "viridis", name = "Fraction", labels = scales::percent_format(accuracy = 1),
                       breaks = scales::breaks_pretty(n = 3)) +
  scale_size_continuous(range = SIZE_RANGE, name = "Overlap", breaks = scales::breaks_pretty(n = 3)) +
  scale_x_continuous(breaks = c(0, 100), expand = expansion(mult = c(0.1, 0.16))) +
  guides(fill = guide_colourbar(order = 1, theme = theme(
           legend.key.width = unit(1.6, "mm"), legend.key.height = unit(8, "mm"),
           legend.frame = element_rect(colour = "black", linewidth = lw(LINE_PT)))),
         size = guide_legend(order = 2, override.aes = list(fill = "black", colour = "black"))) +
  labs(x = expression(-"Log"[10]~"FDR"), y = NULL,
       title = if (nzchar(HEADER)) HEADER else NULL) +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text.y = element_text(size = LABEL_PT, colour = "black"),
        axis.text.x = element_text(size = FONT_PT, colour = "black"),
        axis.title  = element_text(size = FONT_PT, colour = "black"),
        axis.line   = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        strip.background = element_blank(),
        strip.text = element_text(size = FONT_PT, colour = "black", lineheight = 0.9, margin = margin(0, 0, 1, 0, "mm")),
        strip.clip = "off",
        panel.spacing.x = unit(3, "mm"),
        legend.position = "right", legend.box = "vertical", legend.box.just = "left",
        legend.title = element_text(size = LEGEND_PT, colour = "black", margin = margin(b = 1, unit = "mm")),
        legend.text  = element_text(size = LEGEND_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        legend.key.size = unit(2.4, "mm"), legend.key.spacing.y = unit(0.3, "mm"),
        legend.spacing.y = unit(2, "mm"), legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(1.5, "mm"),
        plot.title.position = "plot",
        plot.title = element_text(size = HEADER_PT, colour = "black", hjust = 0, vjust = 1,
                                  lineheight = 0.9,
                                  margin = margin(b = HEADER_GAP, unit = "mm")),
        plot.margin = margin(1, 1, 1, 1, "mm"))

measure <- function(pp) {
  ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 72)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(pp))
  ly <- g$layout[g$layout$name == "panel-1-1", ]
  fx <- function(u) { u <- u[grid::unitType(u) != "null"]
                      if (!length(u)) 0 else sum(grid::convertUnit(u, "mm", valueOnly = TRUE)) }
  c(left = fx(g$widths[seq_len(ly$l - 1)]), top = fx(g$heights[seq_len(ly$t - 1)]))
}
geo <- measure(p)
cat(sprintf("label column %.2f mm wide, %.2f mm above the first dot row
", geo[["left"]], geo[["top"]]))

name <- sprintf("Previous_lists_vs_CoDown_CoUp_rebuilt%s%s_%gx%gmm", Sys.getenv("SUFFIX", ""), if (BG == "testable") "_testable" else "", FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT))
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
