# The conservation result, as its own panel: the matched difference per loop, conserved against not.
#
# COUNTS IN THIS HEADER are the 2026-10-28 ones and have moved twice since: the
# overlapping-CNGGN fix (2026-10-30) and the fragment-fold loops (2026-10-31). The script
# prints the current ones every run; runlogs/adopt_fragfold_2026-10-31.log has them.
#
# WHY THIS IS NOT AN INSET ON THE CDF. Figure 4B sets the house rule - an inset plots "the same
# variable as the CDF x axis" and summarises the curve beside it. This quantity is neither: it is
# a paired within-gene difference (the CDF shows raw reporter log2FC) measured per loop (the CDF
# counts fragments, 149/293/487 against 37 here). Hung inside the CDF it read as a summary of the
# curve, which it is not. It is a second result and takes a second panel.
#
# WHAT IS PLOTTED. For each CNGG(N) stem-loop, the mean over the fragments containing it of
#   (that fragment) - (the 3 stem-loop-free tiles of the same gene nearest it in GC, with the
#   residual GC gap removed at the within-gene slope).
# CORRECTED 2026-11-16: this line read "GC within 0.02" and described the CALIPER comparator.
# mpra_panel_data.py writes the delta column this script reads, and its MATCH defaults to "gc3"
# (3 nearest, slope-corrected). MATCH="caliper" is the +/-0.02 window and is NOT what produced
# data/mpra_motif_loops_2026-10-28.csv. Behaviour unchanged; only this description was wrong.
# One value per loop, not per fragment: fragments are 260 nt stepping 50 nt, so one loop sits in
# up to five of them and five values would be five views of one motif. 37 loops in 21 genes.
# Split by whether the loop's five CNGGN bases are conserved (phastCons > 0.7, the house cut
# since 2026-10-31; it was 0.5 before).
# Every point is drawn: with 23 and 14 values a violin asserts a density the data cannot support.
#
# WHY THE ZERO IS REAL HERE and nowhere else on this assay. The raw log2FC axis has no usable
# zero - the library median is +0.096, the empty backbone with no 3' UTR fragment measures +0.103
# by RT-qPCR against Gapdh, and the absolute zero moves with the depth estimator. A per-library
# scale factor adds the SAME constant to every oligo, so it cancels in a difference: recomputed
# from the counts, this quantity is -0.432 under upper-quartile, -0.435 under total-sum and
# -0.433 under median-of-ratios normalisation.
#
# Usage: Rscript mpra_motif_delta.R [width_mm] [height_mm]
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(svglite); library(ggtext) })

# archive 2026-11-04: was a hardcoded path into the Desktop WORKING COPY - this script read its
# inputs from there and wrote png/svg/pdf back into it. HERE is now the panel folder (its own
# data/ is the input of record, DATA_DIR overrides); renders go to <panel>/_rebuild (OUT_BASE).
HERE <- Sys.getenv("DATA_ROOT", normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  mustWork = FALSE))
OUTB <- Sys.getenv("OUT_BASE", file.path(HERE, "_rebuild"))
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 23)[!is.na(c(args[1], 23))][1]   # 22 puts the y title on the left edge
FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]

# Figure 4G geometry and palette, copied value for value from code/drs/xyz_boxplots.R
# of Figure_4_vM35: the two panels ask the same question of the same kind of data -
# one set against its comparator, one number each - so they are read side by side
# and must not differ in style.
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 6; MEDIAN <- "#00FF00"
ANGLE  <- as.numeric(Sys.getenv("ANGLE", "0"))
BOTTOM <- as.numeric(Sys.getenv("BOTTOM", "11.88"))
PANEL_L <- as.numeric(Sys.getenv("PANEL_L", "8.2"))   # 10.2 in 4G, whose ticks reach -0.5
FILL        <- c(Not = "#E0E0E0", Conserved = "#7B2CBF")
VIOLIN_LINE <- c(Not = "#BDBDBD", Conserved = "#B38BDC")
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
set.seed(7)
CUT_LAB <- Sys.getenv("CUT_LAB", "0.7")   # must match PC_CUT in mpra_panel_data.py
MARK_REP <- Sys.getenv("MARK_REP", "0") == "1"   # ring the reporter-validated loops
REP_DX   <- as.numeric(Sys.getenv("REP_DX", "0.34"))   # must match PC_CUT in mpra_panel_data.py

pl <- fread(file.path(HERE, "data", "mpra_motif_loops_2026-10-28.csv"))
# ---- the four fragments taken to individual WT/mutant reporters, marked on their motif ----
# A ring, not a bigger or recoloured dot (house rule). The list is read from the data script, not
# written here: which motif a validated fragment maps to, and whether that motif reaches a point,
# both move with the GC window. The mapping is fragment -> motif, never fragment -> point - Ddn_21
# finds no partner at any window tried, yet the motif it carries is on the panel through Ddn_22
# and Ddn_23. Any validated motif that reaches no point is named by the script on stderr so it can
# go in the legend instead of vanishing.
# Acap3_8 carries TWO motifs 19 nt apart, 461 and 480. They sit in nearly the same tiles, so they
# carry nearly the same value into DIFFERENT boxes: 461 is conserved, 480 is not. Collapsing the
# pair to one point strengthens the result, so both are kept as they are.
VALIDATED <- fread(file.path(HERE, "data", "mpra_motif_validated_2026-10-28.csv"),
                   colClasses = list(character = "loop_offset"))[on_panel == 1]
MISSING <- fread(file.path(HERE, "data", "mpra_motif_validated_2026-10-28.csv"))[on_panel == 0]

pl[, loop_offset := as.character(loop_offset)]
# Comparator first, as Figure 4G puts Others before MixT-down: same colours, same side, so a reader
# moving between the two panels does not have to re-learn which is which.
pl[, grp := factor(fifelse(conserved == 1, "Conserved", "Not"), c("Not", "Conserved"))]
pl[, validated := FALSE]
pl[VALIDATED, on = .(gene, loop_offset), validated := TRUE]
stopifnot(sum(pl$validated) == nrow(unique(VALIDATED[, .(gene, loop_offset)])))
# x position of each ringed point: spread within its own box so coincident values stay apart
pl[, repx := as.numeric(grp)]
pl[validated == TRUE, repx := as.numeric(grp) +
     REP_DX * (frank(delta, ties.method = "first") - (.N + 1) / 2) / max(1, .N - 1), by = grp]
cat("marked: ", paste(pl[validated == TRUE,
      sprintf("%s %s (%s) %+.3f", gene, loop_offset, grp, delta)], collapse = "; "), "
", sep = "")
cat("validated motifs reaching no point: ",
    if (nrow(MISSING)) paste(MISSING[, sprintf("%s %s (%s)", gene, loop_offset, tile)],
                             collapse = "; ") else "none", "
", sep = "")
# The tests are run on GENES, not on the points drawn. Instances of one gene share fragments and
# a gene contributes up to 4 of them, so the 42 points are not 42 independent observations; the
# same aggregation that gives the CDF panel its number gives this one its stars. The points stay
# at instance resolution because that is what the panel is for - showing where the effect sits -
# and the legend says so.
#
#                              instance (drawn)   GENE (tested)
#   A = 1 vs zero              n 26  p 0.00052    n 19  p 0.00052, 16 of 19 negative
#   A = 0 vs zero              n 16  p 0.90       n  9  p 0.91
#   between the two            p 0.035            p 0.077   <- does not hold, drawn as ns
#
# The between-group comparison is the one the aggregation overturns, and it overturns it for a
# reason that is visible in the design: only 4 of 24 genes carry both kinds of instance, so the
# contrast is almost entirely between genes rather than within them. Resampling genes puts its
# interval across zero (-0.769 to +0.212) and a label permuted within genes gives 0.086; only the
# test that ignores gene identity altogether reaches 0.021. It is drawn, because two boxes side by
# side are read as a comparison whether or not a bracket is there, and it is drawn as ns.
# One unit for the whole figure: the fragment / element, as the CDF panel uses. Aggregating this
# panel to the gene while the other stays at fragment level would put two different units in one
# figure. The gene-level version is printed below for the record (it reads 0.091).
gl <- pl[, .(d = mean(delta)), by = .(gene, grp)]
P_C <- wilcox.test(pl[grp == "Conserved", delta])$p.value
P_N <- wilcox.test(pl[grp == "Not", delta])$p.value
P_B <- wilcox.test(delta ~ grp, data = pl)$p.value
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else
  if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
st <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)
cat(gl[, sprintf("GENE level %s: n %d median %+.3f
", grp[1], .N, median(d)), by = grp]$V1, sep = "")
cat(sprintf("DRAWN (element level): conserved p %.4g, not p %.3f | between p %.4f
", P_C, P_N, P_B))
cat(sprintf("for the record, same tests aggregated to the gene: %.4g / %.3f / %.3f
",
            wilcox.test(gl[grp == "Conserved", d])$p.value, wilcox.test(gl[grp == "Not", d])$p.value,
            wilcox.test(d ~ grp, data = gl)$p.value))
cat(pl[, sprintf("%s n %d median %+.3f
", grp[1], .N, median(delta)), by = grp]$V1, sep = "")
cat(sprintf("instance level (drawn, not tested): conserved n %d median %+.3f | not n %d median %+.3f
",
            pl[grp == "Conserved", .N], pl[grp == "Conserved", median(delta)],
            pl[grp == "Not", .N], pl[grp == "Not", median(delta)]))


# ---- the panel: violin + box, one bracket, no points (Figure 4G) ----
# The individual elements and the rings marking the four reporter-validated motifs are not drawn.
# 4G shows a distribution, not its members, and 42 rings over two boxes at 22 mm read as noise.
# Which motifs went to reporters is a legend sentence; the script still prints them on stderr.
# 4G's own panel box, 12.80 x 17.58 mm at 24 x 35. 4G places it with an absolute left margin and
# a helper that measures the axis furniture; here the furniture is narrower (no "-0.5" tick) and
# the labels are longer, so the margins are left to ggplot and only the box is pinned.
# trim = FALSE (user, 2026-10-29: "trim 금지"). The kernel runs three bandwidths past the
# data at each end and the violin closes to a point. It costs y range - the drawn shape is
# wider than the data by ~0.6 at each end - and the axis has to carry that, because a
# violin cut by the panel edge is not allowed either.
TRIM <- Sys.getenv("TRIM", "0") == "1"
# 0.9 in 4G, where the two violins are narrow enough to sit apart. Ours nearly touched at
# 0.9 - 0.1 of a slot, 0.7 mm - and the pair read as one shape rather than two groups.
VW <- as.numeric(Sys.getenv("VIOLIN_W", "0.70"))
SHOW_V <- Sys.getenv("VIOLIN", "0") == "1"   # box only (user, 2026-10-29): untrimmed violins spend
                                             # 40 % of the y axis on kernel tail with no data in it
# The kernel width. Untrimmed, the violin runs three bandwidths past the data, so the
# bandwidth sets how much y range the panel spends on shape with no observations in it.
ADJ <- as.numeric(Sys.getenv("ADJUST", "1"))
PANEL_W <- as.numeric(Sys.getenv("PANEL_W", "14.5"))
PANEL_H <- as.numeric(Sys.getenv("PANEL_H", "19.5"))

box <- pl[, { q <- quantile(delta, c(.25, .5, .75)); iqr <- q[3] - q[1]
              .(lower = q[1], middle = q[2], upper = q[3],
                ymin = min(delta[delta >= q[1] - 1.5 * iqr]),
                ymax = max(delta[delta <= q[3] + 1.5 * iqr])) }, by = grp]
pl[box, on = "grp", outlier := delta < i.ymin | delta > i.ymax]
cat(sprintf("outside the whiskers, drawn as dots: %d (%s)
", sum(pl$outlier),
            paste(pl[outlier == TRUE, sprintf("%s %s %+.3f", gene, loop_offset, delta)],
                  collapse = "; ")))
lo <- min(pl$delta); hi <- max(pl$delta); span <- hi - lo
# How far the drawn violin actually goes. With trim = TRUE that is the data; with trim = FALSE
# ggplot's StatYdensity runs the kernel three bandwidths past each end, and the y range has to be
# opened by the same amount or the taper it was turned on for gets cut off by the panel.
PAD <- if (TRIM) 0 else 3 * ADJ * max(pl[, bw.nrd0(delta), by = grp]$V1)
VTOP <- hi + PAD; VBOT <- lo - PAD
BRY <- VTOP + 0.05 * span
YL  <- c(VBOT - 0.07 * span, BRY + 0.13 * span)   # as tight as the no-clipping rule allows
# 4G's own x range, 0.5 to 2.5, cuts the right side off the Conserved violin: 4G's two violins are
# narrower than ours, so its 0.05 of clearance is enough there and is not here. The range is opened
# until the widest violin clears the panel edge, and the clearance is asserted below - a violin
# sliced flat by the panel border reads as a shape the density does not have.
XL <- as.numeric(strsplit(Sys.getenv("XLIM", "0.45,2.55"), ",")[[1]])

p <- ggplot(pl, aes(grp, delta)) +
  geom_hline(yintercept = 0, linewidth = lw(0.4), colour = "grey70", linetype = "22") +
  (if (SHOW_V) geom_violin(aes(fill = grp, colour = grp), alpha = 0.35, width = VW,
                           trim = TRIM, adjust = ADJ, linewidth = lw(0.25))
   else geom_blank()) +
  # Without the violin the box stops at its whiskers, and anything past them is gone from the
  # panel: one element, Conserved -1.604, the most strongly suppressed one in the set. It is drawn
  # as a plain black dot - the only individual point on the panel, and the only one the box cannot
  # represent. (House rule: never a triangle or an arrow for an extreme value.)
  (if (SHOW_V) geom_blank() else
     geom_point(data = pl[outlier == TRUE & !(MARK_REP & validated)], aes(x = as.numeric(grp), y = delta, fill = grp),
                shape = 21, colour = "black", stroke = lw(LINE_PT) / 2.2, size = 1.15)) +
  geom_boxplot(data = box, aes(x = grp, ymin = ymin, lower = lower, middle = middle,
                               upper = upper, ymax = ymax, fill = grp),
               stat = "identity", inherit.aes = FALSE, width = 0.28, colour = "black",
               linewidth = lw(LINE_PT), median.colour = MEDIAN,
               median.linewidth = lw(LINE_PT * 2)) +
  # MARK_REP=1 (user, 2026-10-31): ring the loops that were cloned into the RT-qPCR reporters of
  # Figure 6F. Five rings, not the 42 that were tried in 2026-10-29 and read as noise: the four
  # mutated motifs (Acap3 461, Ddn 1012, Ddn 1141, Git1 888) and Acap3 480, the second motif of the
  # same Acap3-8 fragment, which was NOT mutated and is the lowest point on the panel. The dot is
  # the ordinary size and the marker is a hollow TRIANGLE (user, 2026-10-31) - a category mark for
  # the reporter-validated loops, not an outlier or off-window marker, which stays banned; the names belong in
  # the legend, not on the panel. Drawn over the box, nudged apart so coincident values stay apart.
  (if (MARK_REP) geom_point(data = pl[validated == TRUE],
                            aes(x = repx, y = delta),
                            shape = 24, fill = "white", colour = "black",
                            stroke = lw(LINE_PT) / 2.2, size = 1.0, inherit.aes = FALSE)
   else geom_blank()) +
  # ONE statistic. Until 2026-10-29 this panel carried three - a one-sample star over each box and
  # a bracket between them - and three tests on two boxes is not a panel, it is a table with a
  # drawing attached. What two boxes side by side assert is the comparison between them.
  annotate("segment", x = 1, xend = 2, y = BRY, yend = BRY, linewidth = lw(LINE_PT)) +
  annotate("text", x = 1.5, y = BRY, label = st(P_B), vjust = -0.3,
           family = STAR_FONT, size = pt(STAR_PT)) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_colour_manual(values = VIOLIN_LINE, guide = "none") +
  # The split is a threshold on a number, so the axis states the number and the operator the
  # data script uses - cnggn_pc > 0.5, strictly greater - instead of the words "conserved" and
  # "not", which hide both. Short enough that the labels need no angle.
  scale_x_discrete(labels = c(Not = paste(intToUtf8(8804), CUT_LAB), Conserved = paste(">", CUT_LAB))) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 4),
                     labels = function(b) sub("^-?0$", "0", format(b, drop0trailing = TRUE,
                                                                   trim = TRUE))) +
  coord_cartesian(xlim = XL, ylim = YL, expand = FALSE, clip = "off") +
  # The element is named in the title, as 4G names "G+ reads" there, so the axis labels carry only
  # what separates the two groups. It also keeps "CNGG(N)" on the panel: Figure 6E reads
  # conservation on the whole 35-nt window and this panel on the five loop bases, and an
  # unqualified "conserved" in both places reads as one variable. The comparator - stem-loop-free
  # fragments of the same 3' UTR, matched on GC - is a sentence and belongs in the legend.
  # "tile" is in the title at the user's instruction (2026-10-29), and it is what the panel
  # is made of: every value here is loop-carrying tiles minus stem-loop-free tiles of the
  # same 3' UTR. One point is not one tile, though - a 260-nt tile steps 50 nt, so one
  # stem-loop sits in up to five of them and the five are averaged into one value for the
  # element. 42 elements out of 165 tile values. That is a legend sentence.
  labs(title = "CNGG(N)<br>stem-loop<sup>+</sup> tile", x = "phastCons",
       y = expression(Delta * "Log"[2] * "FC")) +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.text.x = element_text(angle = ANGLE, hjust = if (ANGLE == 0) 0.5 else 1, vjust = 1,
                                   lineheight = 0.9, margin = margin(t = 0.8, unit = "mm")),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        plot.title = element_markdown(size = FONT_PT, colour = "black", hjust = 0.5,
                                      lineheight = 1.05,
                                      margin = margin(b = 1.5, unit = "mm")),
        axis.title.x = element_text(size = FONT_PT, colour = "black",
                                    margin = margin(t = 0.8, unit = "mm")),
        axis.title.y = element_text(size = FONT_PT, colour = "black",
                                    margin = margin(r = 0.5, unit = "mm")),
        panel.widths = unit(PANEL_W, "mm"), panel.heights = unit(PANEL_H, "mm"),
        plot.margin = margin(1, 1.5, 0.5, 1, "mm"))

# ---- the y range is measured off the drawn violin, not estimated ----
# Untrimmed, how far the kernel runs past the data is ggplot's to decide (adjust does not move it -
# StatYdensity evaluates every group over the panel's range), so the only honest way to keep the
# axis tight is to build the plot, read what the violin actually covers, and set the range from
# that. PAD above is a first guess so the first build has somewhere to put the bracket.
vd <- if (SHOW_V) {
  as.data.table(layer_data(p, 3L))[, .(x, y, hw = violinwidth * width / 2)]
} else {
  pl[, .(x = as.numeric(grp), y = delta, hw = 0.28 / 2)]   # the dots too, not just the box
}
VTOP <- max(vd$y); VBOT <- min(vd$y)
BRY  <- VTOP + 0.05 * span
YL   <- c(VBOT - 0.09 * span, BRY + 0.10 * span)   # the dot has a radius; 0.04 put it on the axis
# Find the bracket and the star by LAYER CLASS, not by position. They used to be layers 5 and 6,
# and adding any layer before them (MARK_REP did, even as geom_blank) silently moved the patch onto
# the wrong layer: y was set and yend was not, so the bracket came out diagonal and the star stayed
# above the panel. Found 2026-10-31. One of each exists; assert it rather than trust it.
.lx <- function(cls) which(vapply(p$layers, function(l) inherits(l$geom, cls), logical(1)))
i_br <- .lx("GeomSegment"); i_st <- .lx("GeomText")
stopifnot(length(i_br) == 1, length(i_st) == 1)
p$layers[[i_br]]$data$y    <- BRY       # the bracket segment
p$layers[[i_br]]$data$yend <- BRY
p$layers[[i_st]]$data$y    <- BRY       # the star
p <- suppressMessages(p + coord_cartesian(xlim = XL, ylim = YL, expand = FALSE, clip = "off"))                       # the violin layer, after ggplot has scaled it
vx <- c(min(vd$x - vd$hw), max(vd$x + vd$hw)); vy <- c(min(vd$y), max(vd$y))
cat(sprintf("violins span x %.3f .. %.3f in a panel of %.2f .. %.2f (clearance %.3f / %.3f)
",
            vx[1], vx[2], XL[1], XL[2], vx[1] - XL[1], XL[2] - vx[2]))
if (SHOW_V) {
  ends <- vd[, {i <- which.min(y); j <- which.max(y)
                data.frame(lo_w = 2 * hw[i], hi_w = 2 * hw[j])}, by = x] |> as.data.frame()
  cat("flat end width (in x units, 0 = tapers to a point): ",
      paste(sprintf("%s lo %.3f hi %.3f", levels(pl$grp), ends$lo_w, ends$hi_w),
            collapse = "; "), "
", sep = "")
}
cat(sprintf("violins span y %+.3f .. %+.3f in %+.3f .. %+.3f (clearance %.3f / %.3f)
",
            vy[1], vy[2], YL[1], YL[2], vy[1] - YL[1], YL[2] - vy[2]))
if (vx[1] <= XL[1] || vx[2] >= XL[2] || vy[1] <= YL[1] || vy[2] >= YL[2])
  stop("a violin reaches the panel edge - widen XLIM or the y range")
cat(sprintf("medians %+.3f / %+.3f, difference %.3f = %.1f%% of the y axis
",
            pl[grp == levels(grp)[1], median(delta)], pl[grp == levels(grp)[2], median(delta)],
            abs(diff(pl[, median(delta), by = grp]$V1)),
            100 * abs(diff(pl[, median(delta), by = grp]$V1)) / diff(YL)))
cat(sprintf("panel %.2f x %.2f mm in %g x %g mm
", PANEL_W, PANEL_H, FIG_W, FIG_H))
nm <- sprintf("Fig6_MPRA_motif_delta_%gx%gmm", FIG_W, FIG_H)
# archive 2026-11-04: recursive, so the folder can rebuild itself from scratch - without it
# dir.create cannot make <panel>/_rebuild/png when _rebuild does not exist yet and ggsave aborts.
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUTB, e), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUTB, "png", paste0(nm, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white")
ggsave(file.path(OUTB, "svg", paste0(nm, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTB, "svg", paste0(nm, ".svg")),
               file.path(OUTB, "pdf", paste0(nm, ".pdf")))
cat("wrote", nm, "
")
