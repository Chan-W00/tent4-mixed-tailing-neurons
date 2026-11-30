# deepTools-style panel: a profile curve over a binned heatmap, with the colour bar underneath.
#
# Input, from gene_heatmap_matrix.py:
#   gene_heatmap_<GENE>_<mode>.csv          row bin x column bin, value = spike coverage
#   gene_heatmap_<GENE>_<mode>_profile.csv  the column totals of the same matrix
# Rows are all reads sorted by tail length and grouped into row bins, so the whole set is used
# rather than the thinned sample the segment raster needs.
#
# WT and dCKO share ONE colour scale - the point of the figure is that dCKO is nearly empty
# (peak column mean 0.008 against 0.060), which a per-panel scale would hide.
#
# Style: Arial 7 pt, 0.5 pt lines, all text black.
# Usage: Rscript gene_heatmap_panel.R [width_mm] [height_mm]
#   env: GENE, X_MODE (absolute|relative), PAL (plasma|viridis|magma|inferno), CAP, PROF_FRAC
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
HM_IN <- Sys.getenv("HM_IN", file.path(dirname(HERE), "_rebuild"))   # archive: matrices from the matrix step (were read from HERE); HM_IN=../data reads the archived ones
OUTDIR <- Sys.getenv("OUTDIR", file.path(dirname(HERE), "_rebuild"))   # archive: outputs to <panel>/_rebuild (were written to HERE)
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
GENE <- Sys.getenv("GENE", "Ddn")
MODE <- Sys.getenv("X_MODE", "relative")
PAL <- Sys.getenv("PAL", "plasma")
REL <- MODE == "relative"
MAX_POS <- as.numeric(Sys.getenv("MAX_POS", "150"))   # absolute mode: x range in nt from the 3' end (match the matrix)
FIG_W <- if (length(args) >= 1 && !is.na(args[1])) args[1] else 55
FIG_H <- if (length(args) >= 2 && !is.na(args[2])) args[2] else 62
PROF_FRAC <- as.numeric(Sys.getenv("PROF_FRAC", "0.22"))
HDR_FRAC <- as.numeric(Sys.getenv("HDR_FRAC", "0.09"))
# Row bins now hold the same number of reads in both conditions, so the condition with fewer
# reads has fewer bins.  ROW_SCALE=free lets each block fill the panel height (a row is then
# taller in the smaller condition); ROW_SCALE=fixed keeps one row the same height everywhere,
# so the block height shows how many reads there are and the rest of the panel stays empty.
# SHARE_Y=1: the profile carries its y axis ONCE, on the right of the dCKO facet, and WT reads
# off it.  The per-facet axis that SHARE_Y=0 draws is taken out of each facet's own width, so
# dropping it lets the two blocks sit closer together.
S500 <- identical(Sys.getenv("START500"), "1")   # 1 draws the 3' 16 nt window edge
SHARE_Y <- Sys.getenv("SHARE_Y", "0") == "1"
ROW_SCALE <- Sys.getenv("ROW_SCALE", "free")
stopifnot(ROW_SCALE %in% c("free", "fixed"))
FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 7; LINE_PT <- 0.5
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)

tag <- sprintf("%s_%s", GENE, MODE)
m <- fread(file.path(HM_IN, sprintf("gene_heatmap_%s.csv", tag)))
pr <- fread(file.path(HM_IN, sprintf("gene_heatmap_%s_profile.csv", tag)))
for (dt in list(m, pr)) dt[, condition := factor(condition, c("WT", "dCKO"))]
pr[, pct := 100 * covered / reads]
# built anchored on the 3' end; the figure runs 5' -> 3', so flip (relative mode only - an
# absolute nucleotide axis has no common 5' origin across reads of different length)
if (REL) { m[, mid := 1 - mid]; pr[, mid := 1 - mid] }
# absolute mode drawn 5' -> 3' too (user, 2026-10-02): the 3' end sits at the RIGHT edge, x = MAX_POS,
# and the tick labels count nt back from it, so both modes read in the same direction
if (!REL) { m[, mid := MAX_POS - mid]; pr[, mid := MAX_POS - mid] }
# The first tenth of the tail is masked out (user, 2026-10-01).  The signal there is not mixed
# tailing: it does not depend on TENT4 (WT/dCKO 1.07 across genes against 3.37 at the 3' end), it
# sits a fixed 3-8 nt from the boundary whatever the tail length while the 3' signal moves 6 -> 26
# nt, and it is 66 % negative spikes where the 3' end is 60 % positive.  It is 3'UTR bases falling
# inside a tail_start called slightly early - see check_5p_peak.py.  MASK=0 keeps them.
MASK <- as.numeric(Sys.getenv("MASK", "0"))     # MASK=0.10 hides the 3'UTR bleed-through
if (REL && MASK > 0) {
  m[mid < MASK, value := NA_real_]
  pr[mid < MASK, `:=`(covered = NA_real_, reads = NA_real_, pct = NA_real_)]
  cat(sprintf("masked the 5' %.0f %% of the tail (3'UTR bleed-through)
", 100 * MASK))
}

# The cell value is the FRACTION of the reads in that row bin whose residue is covered by a spike;
# it is shown as a percentage, which makes it the same quantity and the same units as the profile
# above (the profile is this matrix's column mean).  The scale runs over the full range with the
# default breaks - a capped scale cannot be labelled honestly.  CAP= still caps it if wanted.
m[, value := 100 * value]
CAP <- suppressWarnings(as.numeric(Sys.getenv("CAP", NA)))
# fixed at 31 % (user, 2026-10-01) so the four gene panels share one scale AND nothing is
# squished: the per-gene maxima run 16.0-30.8 %.  CAP=0 falls back to this gene's own maximum.
if (is.na(CAP)) CAP <- 31
if (CAP == 0) CAP <- max(m$value, na.rm = TRUE)
cat(sprintf("%s (%s): %d cells, max %.3f, scale capped at %.3f\n",
            GENE, MODE, nrow(m), max(m$value, na.rm = TRUE), CAP))

# 4 default breaks run together in a 22 mm facet, so the relative axis gets 0 / 0.5 / 1
ABS_TICKS <- if (!REL) scales::breaks_pretty(3)(c(0, MAX_POS)) else NULL
ABS_TICKS <- ABS_TICKS[ABS_TICKS >= 0 & ABS_TICKS <= MAX_POS]
XBRK <- if (REL) c(0, 0.5, 1) else MAX_POS - ABS_TICKS
XLABS <- if (REL) c("0", "0.5", "1") else as.character(ABS_TICKS)
XRANGE <- if (REL) c(0, 1) else c(0, MAX_POS)
# With ROW_SCALE=free the two blocks fill the same height although they hold different numbers of
# row bins, so ONE ROW IS THICKER in the condition with fewer reads - 27 reads is 1/200 of the WT
# block and 1/79 of the dCKO one.  A scale bar of a fixed number of reads makes that explicit: it
# comes out 2.5x longer in dCKO.  SCALE_READS=0 removes it.
SCALE_READS <- as.numeric(Sys.getenv("SCALE_READS", "500"))
SCALE_PT <- as.numeric(Sys.getenv("SCALE_PT", "5.5"))
XLIM <- if (REL) 1 else MAX_POS
sb <- merge(m[, .(nrow = max(row) + 1), by = condition],
            pr[, .(n = max(reads)), by = condition], by = "condition")
sb[, per_bin := n / nrow]
sb[, rows := SCALE_READS / per_bin]
sb[, `:=`(x = XLIM * 1.05, y0 = nrow - 1, y1 = nrow - 1 - rows)]
cat(sprintf("reads per row bin: %s | %g-read bar = %s rows
",
            paste(sprintf("%s %.1f", sb$condition, sb$per_bin), collapse = ", "), SCALE_READS,
            paste(sprintf("%s %.0f", sb$condition, sb$rows), collapse = ", ")))

# The Start500 window of the upstream analysis keeps only spikes within 500 signal samples of
# the 3' terminus.  Its edge is a fixed number of SAMPLES, so in relative coordinates it falls at a
# different fraction for every read and traces a curve once the rows are sorted by tail length -
# which is exactly why long tails lose signal to it.  START500=0 hides it.

s5 <- NULL
if (REL && S500) {
  f <- file.path(HM_IN, sprintf("gene_heatmap_%s_%s_start500.csv", GENE, MODE))
  if (file.exists(f)) {
    s5 <- fread(f)
    s5[, condition := factor(condition, c("WT", "dCKO"))]
    cat(sprintf("Start500 edge drawn at x = %.3f (median)
", median(s5$x5to3)))
  }
}

# REL_WIN=0.30 draws the RELATIVE window instead (user, 2026-10-02: redraw with the current data, the
# co-author's start30perc): the 3'-most 30 % of every tail, i.e. a straight edge at x = 1 - 0.30 on
# the 5'->3' axis, the same for every read - which is the point of a relative window.
REL_WIN <- suppressWarnings(as.numeric(Sys.getenv("REL_WIN", NA)))
if (!is.na(REL_WIN)) s5 <- NULL
rw <- if (REL && !is.na(REL_WIN)) data.frame(x = 1 - REL_WIN) else NULL

x_lab <- if (REL) "Relative position (5′ to 3′)" else "Distance from 3′ end (nt)"
base <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(margin = margin(r = 0.8, unit = "mm"), lineheight = 0.9),
        axis.line = element_blank(),
        panel.border = element_rect(fill = NA, colour = "black", linewidth = lw(LINE_PT)),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(0.8, "mm"),
        strip.background = element_blank(),
        strip.text = element_text(size = FONT_PT, colour = "black",
                                  margin = margin(b = 0.5, unit = "mm")),
        panel.spacing.x = unit(if (SHARE_Y) 2.8 else 3, "mm"),
        plot.margin = margin(0.5, 2.5, 0.5, 1, "mm"))

top <- ggplot(pr, aes(mid, pct)) +
  geom_line(linewidth = lw(LINE_PT), colour = "black") +
  # axes = "all_y" so BOTH facets carry the y axis; position = "right" puts it outside the box
  # on the right, where it does not sit between the two blocks
  facet_wrap(~ condition, nrow = 1, axes = if (SHARE_Y) "margins" else "all_y") +
  (if (!is.null(s5)) geom_vline(data = s5[, .(x = median(x5to3)), by = condition],
                                aes(xintercept = x), inherit.aes = FALSE,
                                linetype = "22", linewidth = lw(LINE_PT), colour = "grey45")
   else NULL) +
  (if (!is.null(rw)) geom_vline(data = rw, aes(xintercept = x), inherit.aes = FALSE,
                                linetype = "22", linewidth = lw(LINE_PT), colour = "grey45") else NULL) +
  scale_x_continuous(breaks = XBRK, labels = XLABS, limits = XRANGE, expand = c(0, 0)) +
  scale_y_continuous(breaks = scales::breaks_pretty(2), limits = c(0, NA),
                     expand = expansion(mult = c(0, 0.1)),
                     sec.axis = dup_axis(name = NULL)) +
  labs(x = NULL, y = "Mean (%)") + base +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y.left = element_blank(), axis.ticks.y.left = element_blank())

mid <- ggplot(m, aes(mid, row, fill = pmin(value, CAP))) +
  geom_raster() +
  facet_wrap(~ condition, nrow = 1,
             scales = if (ROW_SCALE == "free") "free_y" else "fixed") +
  scale_fill_viridis_c(option = PAL, na.value = "#D9D9D9", name = "Reads with spike (%)",
                       limits = c(0, CAP), breaks = scales::breaks_pretty(3)) +
  (if (!is.null(s5)) geom_path(data = s5, aes(x = x5to3, y = row), inherit.aes = FALSE,
                               linetype = "22", linewidth = lw(LINE_PT), colour = "white")
   else NULL) +
  (if (!is.null(rw)) geom_vline(data = rw, aes(xintercept = x), inherit.aes = FALSE,
                                linetype = "22", linewidth = lw(LINE_PT), colour = "white") else NULL) +
  (if (SCALE_READS > 0) list(
     geom_segment(data = sb, aes(x = x, xend = x, y = y0, yend = y1), inherit.aes = FALSE,
                  colour = "black", linewidth = lw(0.9), lineend = "butt"),
     NULL) else NULL) +
  coord_cartesian(xlim = XRANGE, clip = "off") +
  scale_x_continuous(breaks = XBRK, labels = XLABS, oob = scales::oob_keep,
                     expand = c(0, 0)) +
  scale_y_reverse(expand = c(0, 0),
                  # matches the width the profile's per-facet axis takes; with SHARE_Y that axis
                  # is outside the facets and patchwork aligns the two on its own
                  sec.axis = if (SHARE_Y) waiver() else
                             dup_axis(name = NULL, breaks = c(0, max(m$row)),
                                      labels = c("5", "0"))) +
  labs(x = x_lab, y = "Read bins") +
  guides(fill = guide_colourbar(theme = theme(
           legend.key.width = unit(1.6, "mm"), legend.key.height = unit(14, "mm"),
           legend.ticks.length = unit(0.4, "mm"),
           legend.frame = element_rect(colour = "black", linewidth = lw(LINE_PT))))) +
  base +
  theme(axis.text.y.left = element_blank(), axis.ticks.y.left = element_blank(),
        axis.text.y.right = element_text(size = FONT_PT, colour = NA),
        axis.ticks.y.right = element_line(colour = NA),
        axis.title.x = element_text(margin = margin(t = 0.6, unit = "mm")),
        strip.text = element_blank(),
        legend.position = "right", legend.direction = "vertical",
        # the title is 24 mm across; laid horizontally above a vertical bar it squeezes the two
        # blocks to nothing on a 50 mm figure, so it is rotated alongside the bar instead
        legend.title.position = "left",
        legend.title = element_text(size = LEGEND_PT, angle = 90, hjust = 0.5,
                                    margin = margin(r = 0.8, unit = "mm")),
        legend.text = element_text(size = LEGEND_PT, colour = "black",
                                   margin = margin(l = 0.6, unit = "mm")),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(1.5, "mm"))

# the header is its own strip so the rule can run the width of the panels; patchwork aligns its
# panel with theirs.  The gene is italic and the rest upright ([[gene-names-italic]]).
hdr <- ggplot() +
  annotate("text", x = 0.5, y = 0.16, label = list(bquote(italic(.(GENE)) ~ "poly(A) tail")),
           family = FONT, size = pt(FONT_PT), colour = "black", vjust = 0) +
  annotate("segment", x = 0, xend = 1, y = 0.02, yend = 0.02,
           linewidth = lw(LINE_PT), colour = "black") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void(base_size = FONT_PT, base_family = FONT) +
  theme(plot.margin = margin(0, 2.5, 0, 1, "mm"))

p <- hdr / top / mid +
  plot_layout(heights = c(HDR_FRAC, PROF_FRAC, 1 - PROF_FRAC - HDR_FRAC), guides = "collect") +
  # the gene name sits above the facet strips; italic, as every gene name is ([[gene-names-italic]])
  plot_annotation(theme = theme(plot.margin = margin(0.5, 0, 0, 0, "mm"))) &
  theme(legend.position = "right")

name <- sprintf("DRS_%s_heatmap_%s_%s%s_%gx%gmm", GENE, MODE, PAL,
                paste0(if (SHARE_Y) "_sharedy" else "", if (!is.null(rw)) sprintf("_rel%g", 100 * REL_WIN) else if (S500) "_s500" else ""),
                FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUTDIR, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUTDIR, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H,
       units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTDIR, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H,
       units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTDIR, "svg", paste0(name, ".svg")), file.path(OUTDIR, "pdf", paste0(name, ".pdf")))
cat(sprintf("wrote %s\n", name))
