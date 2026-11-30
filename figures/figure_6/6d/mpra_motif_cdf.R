# MPRA x CNGG(N) stem-loop: fragments carrying a conserved loop against matched fragments.
#
# COUNTS IN THIS HEADER are the 2026-10-28 ones and have moved twice since: the
# overlapping-CNGGN fix (2026-10-30) and the fragment-fold loops (2026-10-31). The script
# prints the current ones every run; runlogs/adopt_fragfold_2026-10-31.log has them.
#
# WHAT EACH GROUP IS, which is the argument of the panel
#   CNGG(N) stem-loop  the fragment fully contains a CNGG(N) stem-loop: a CNGGN whose 35-nt
#                      window folds with the hairpin loop starting exactly at that C. This is the
#                      one definition the manuscript uses - 6A counts these per kb, 6B plots their
#                      conservation - so the functional panel tests the same object, with no
#                      threshold of its own. A window cut by the fragment end is not counted: it
#                      cannot fold in the reporter either. Conservation is a separate panel.
#   CNGG(N), no        fragments of the SAME gene with no stem-loop and GC within 0.02. Every one
#   stem-loop          of them still carries CNGGN (293 of 293, median 6 sites), so the contrast is
#                      the fold, not the sequence. Gene identity and
#                      GC have to be held together - a CNGG needs two Gs, so loop-carrying
#                      fragments are GC-rich by construction.
#   Other fragments    the rest of the library. It differs from the element's fragments in gene,
#                      in GC (0.511 vs 0.569) and in CNGGN content all at once, so the test
#                      against it establishes that the element's fragments sit lower and nothing
#                      about why. 342 of its 552 are no-stem-loop fragments of the Loop+ genes
#                      that fell outside the GC window, so it is not an independent set either.
#
# ONLY ONE OF THE TWO AXES HAS A ZERO. The CDF axis is the MPRAnalyze log2FC and its zero is not
# "no change": the library median is +0.096, the empty backbone with no 3' UTR fragment measures
# +0.103 by RT-qPCR against Gapdh, and the absolute zero moves with the depth estimator
# (-0.012 to +0.093). No line is drawn there. The inset is the DIFFERENCE between a loop-carrying
# fragment and its matched partners, in which every per-library scale factor cancels exactly -
# checked by recomputing from the counts under three normalisations (-0.432 / -0.435 / -0.433) -
# so its zero does mean "no different from the matched control", and it carries the line.
#
# WHAT THE INSET IS. The same three groups, the same raw Log2FC, the same fragments as the curve
# - the house rule from Figure 4B, where the inset "plots the same variable as the CDF x axis".
# It carries the test legibly; it adds no data. The per-motif analysis is a separate panel
# (mpra_motif_delta.R), because its quantity and its unit are both different from this curve's.
# LAYOUT (user, 2026-10-28). The file is 35 mm tall and the plotting area is grown to fill it
# rather than sitting in the middle of 6 mm of white. The key has symbols. The inset has a y axis
# title and no title above it. The four validated fragments are labelled in the free wedge under
# the curves with short grey leaders, at 5.5 pt - the label block cannot sit on the points
# themselves, which are 0.2-0.5 x-units and 0.04-0.06 y-units apart.
#
# Usage: Rscript mpra_motif_cdf.R [width_mm] [height_mm]
suppressPackageStartupMessages({
  library(ggplot2); library(data.table); library(svglite); library(ggtext)
})

# archive 2026-11-04: the working copy hardcodes the Desktop path here - this script read its input
# table from there and wrote png/svg/pdf back into it. HERE is the panel folder (its own data/ is the
# input of record, DATA_ROOT overrides); renders go to <panel>/_rebuild (OUT_BASE).
HERE <- Sys.getenv("DATA_ROOT", normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."),
  mustWork = FALSE))
OUTB <- Sys.getenv("OUT_BASE", file.path(HERE, "_rebuild"))
args <- as.numeric(commandArgs(trailingOnly = TRUE))
W <- c(args[1], 62.5)[!is.na(c(args[1], 62.5))][1]   # 6.25 cm, main 6D (user, 2026-10-29)
H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]       # 3 cm (user, 2026-10-29)
PW <- as.numeric(# 38 mm: the labels and the inset both need the lower-right wedge, and the inset now
# carries a rotated y title of its own, which needs 1.9 mm before its axis labels
# the four reporter marks and their labels are gone, so the plotting area no longer
# has to hold them; 28 mm is what the curves and the inset need
# 36 mm: three boxes in the inset need about 4 mm of slot each for their tick labels,
# and at 32 mm "Cons" and "Non" touched
Sys.getenv("PANEL_W", "39.5"))
PH <- as.numeric(Sys.getenv("PANEL_H", "21.3"))
TOP <- as.numeric(Sys.getenv("TOP_MM", "1.8"))   # the "1.0" tick label overhangs the panel top
BOT <- as.numeric(Sys.getenv("BOT_MM", "1.0"))
XL <- as.numeric(strsplit(Sys.getenv("XLIM", "-2,2"), ",")[[1]])

# LEG_RIGHT=1 (user, 2026-10-29): the three keys stack in one column beside the panel instead
# of two rows under it. It buys height - the two bottom rows are about 6 mm - and spends width.
LEG_RIGHT <- Sys.getenv("LEG_RIGHT", "1") == "1"
LEG_IN <- Sys.getenv("LEG_IN") == "1"
LEG_XY <- as.numeric(strsplit(Sys.getenv("LEG_IN_XY", "0.02,0.99"), ",")[[1]])
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 7; KEY_PT <- 6; LAB_PT <- 5.2; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; MEDIAN <- "#00FF00"
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
set.seed(7)

# THREE curves, TWO brackets. The comparator is the 3 stem-loop-free fragments of the element's
# own 3'UTR closest to it in GC, with the residual GC gap subtracted at the within-UTR slope, so
# the middle curve is the set the first bracket tests. Other is the remainder of the library -
# it holds fragments of those same UTRs that were not among the 3 chosen, so the legend must not
# call it "other genes".
#
# Two alternatives were built and weighed, and the reason this one was kept is coverage without
# a moved baseline:
#
#   comparator                          elements  Ddn 1012   main p   conservation p
#   same UTR, GC +/-0.02                  37/43     out      0.0074      0.0262
#   same UTR, 3 nearest + correction      42/43     IN       0.0137      0.0348   <- this
#   whole library, GC +/-0.02             43/43     IN       0.0670      0.5933
#
# The fixed window dropped 6 of 43 elements for want of a partner inside it, Ddn 1012 among them
# - CNGGN phastCons 0.9996, validated by an individual reporter in 6F. Going to the whole library
# measures all 43 but against a different baseline: the stem-loop-free fragments of
# element-carrying UTRs run +0.189 against +0.097 for the GC-matched library (paired Wilcoxon
# p 0.041). Taking the 3 nearest inside the UTR keeps the baseline and recovers the coverage.
# the two numbers on this panel, fragment-level rank-sums on the groups as drawn
# PRIMARY_P / P_OTHER used to be HARDCODED (0.00161 / 0.02196). They are the rank-sums this panel
# DRAWS, so they have to come from the data it is drawing: a hardcoded p survives a change of data
# and prints the old star over the new curve. Found 2026-10-30 when the overlapping-CNGGN fix moved
# the groups and the panel still printed the old values. Set below, once d exists.
# HARDCODE_P=1 restores the two constants.
HARDCODE_P <- Sys.getenv("HARDCODE_P") == "1"
d <- fread(file.path(HERE, "data", "mpra_motif_panel_2026-10-28.csv"))
# SPLIT_CONS=1 draws the element fragments as two curves, conserved and not. It is kept as a
# variant because the question is worth asking and the answer is worth recording: the two curves
# very nearly coincide (rank-sum p 0.54), while the SAME fragments split cleanly once each is
# measured against its own UTR (conserved n 90 median -0.257 p 0.0002; unconserved n 57 median
# +0.040 p 0.92). Conservation separates the paired difference, not the raw activity, because
# raw activity is dominated by UTR-to-UTR variation that the pairing removes. Drawn as four
# curves the panel would look like it contradicts the conservation panel beside it.
SPLIT <- Sys.getenv("SPLIT_CONS") == "1"
RAW <- if (SPLIT) c("Loop+cons", "Loop+non", "Matched", "Other") else
       c("Loop+", "Matched", "Other")
# the element is always named in full (user): never "loop" on its own
# The two element groups differ by one thing, so they are named by that one thing: superscript
# plus and minus on the same phrase (user, 2026-10-29). It also halves the width of the longest
# key, which is what sets the legend's column width and therefore how far left "Other" can sit.
# Rendered through ggtext, so the legend text element is element_markdown below.
# KEY_WRAP (default on when the key is beside the panel): the two element names break after
# "CNGG(N)" and take two lines each. One line is 21 mm, which is what a right-hand key costs the
# panel in width; wrapped it is 11 mm, and the column is then set by "stem-loop" instead.
KEY_WRAP <- Sys.getenv("KEY_WRAP", if (LEG_RIGHT || LEG_IN) "1" else "0") == "1"   # inside the panel it wraps too (user 2026-11-03)
BRK <- if (KEY_WRAP) "<br>" else " "
KEY <- if (SPLIT) c(paste0("Conserved CNGG(N)", BRK, "stem-loop<sup>+</sup>"),
                    paste0("Unconserved CNGG(N)", BRK, "stem-loop<sup>+</sup>"),
                    paste0("CNGG(N)", BRK, "stem-loop<sup>−</sup>"), "Other") else
       c(paste0("CNGG(N)", BRK, "stem-loop<sup>+</sup>"),
         paste0("CNGG(N)", BRK, "stem-loop<sup>−</sup>"), "Other")
COL <- setNames(if (SPLIT) c("#7B2CBF", "#B38BDC", "#E69F00", "#C8C8C8") else
                c("#7B2CBF", "#E69F00", "#C8C8C8"), KEY)
d <- d[group %in% RAW]
PRIMARY_P <- if (HARDCODE_P) 0.00161 else
  wilcox.test(d[group %in% c("Loop+", "Loop+cons"), log2FC], d[group == "Matched", log2FC])$p.value
P_OTHER <- if (HARDCODE_P) 0.02196 else
  wilcox.test(d[group %in% c("Loop+", "Loop+cons"), log2FC], d[group == "Other", log2FC])$p.value
d[, g2 := factor(KEY[match(group, RAW)], levels = KEY)]
cat(sprintf("fragments per group: %s\n",
            paste(sprintf("%s %d", gsub("<[^>]*>", "", sub("<br>", " ", KEY)),
                          sapply(RAW, function(k) sum(d$group == k))),
                  collapse = ", ")))
cat(sprintf("beyond the x axis (kept in the curves and in the tests): %d\n",
            d[log2FC < XL[1] | log2FC > XL[2], .N]))

stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else
  if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
st <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)

# ---- the four fragments taken forward to individual WT/mutant reporters ----
# Dropped from the panel (user, 2026-10-28). They are still computed and printed, because the
# fact itself is worth a sentence in the text: all four carry a conserved CNGG(N) stem-loop,
# which the prediction assigned independently of the assay and afterwards. Their position in the
# lower tail is NOT independent - they were chosen off this ranking - which is why marking them
# on the curve was never strong evidence and only cost the panel its width.
VAL <- c("Ddn_18", "Acap3_8", "Git1_16", "Ddn_21")
val <- d[oligo %in% VAL]
val[, y := ecdf(d[group %in% c("Loop+", "Loop+cons", "Loop+non"), log2FC])(log2FC)]
cat(sprintf("individually validated (not drawn): %s
",
            paste(sprintf("%s %.2f (CDF %.2f, %s)", val$oligo, val$log2FC, val$y, val$group),
                  collapse = ", ")))

# ---- inset: the curve's own distribution ----
# The house rule, set by Figure 4B: "inset: violin + box + median, no axis titles (same variable
# as the CDF x axis)". The inset summarises the curve beside it and nothing else - same quantity,
# same unit, same three groups, same fills - so a reader can carry the key straight across.
# The previous inset broke that on both counts: it plotted the paired within-gene difference
# (a different quantity) per loop (a different unit, n 37 against the curve's 149/293/487), so
# the two halves of one panel could not be read against each other. That analysis is a real
# result and keeps its own panel (mpra_motif_delta.R); it is not a summary of this curve.
# No y title: the variable is already named on the CDF x axis under it, as in 4B.
# No x text: at 4.5 pt the three names do not fit, and the fills are the key's own colours.
IY <- as.numeric(strsplit(Sys.getenv("INSET_Y", "-2.90,4.10"), ",")[[1]])
STAR_LIFT <- as.numeric(Sys.getenv("STAR_LIFT", "0.26"))
ins <- copy(d)
P_vsM <- wilcox.test(d[group %in% c("Loop+", "Loop+cons"), log2FC],
                     d[group == "Matched", log2FC])$p.value
cat(sprintf("inset: %s
",
            paste(ins[, sprintf("%s n %d median %+.3f", RAW[match(g2[1], KEY)], .N,
                                median(log2FC)), by = g2]$V1, collapse = "; ")))
cat(sprintf("drawn: vs comparator %.4g, vs remainder of the library %.4g
", PRIMARY_P, P_OTHER))
cat("FOR THE LEGEND: 43 elements, 42 measured. The one left out is Ap2s1 99, whose 3' UTR has no
")
cat("  stem-loop-free fragment to compare against at all.
")
cat(sprintf("beyond the inset y range: %d
", ins[log2FC < IY[1] | log2FC > IY[2], .N]))

# THREE curves, TWO brackets. The comparator is the stem-loop-free fragments of the element's own
# 3'UTR within 0.02 GC, so the middle curve is the set the first bracket tests, and Other is the
# remainder of the library - which includes fragments of those same UTRs that fell outside the
# window, so the legend must not call it "other genes".
#
# The alternative was to draw comparators from the whole library at matched GC, which measures
# all 43 elements instead of 37. It was built and weighed: the stem-loop-free fragments of
# element-carrying UTRs run +0.189 against +0.097 for the GC-matched library (paired Wilcoxon
# p 0.041), so that baseline is a lower one and the effect reads -0.13, p 0.067, against -0.32,
# p 0.0074 here. The element's own UTR was kept as the comparator, and the six elements with no
# partner in it are named in the legend rather than left out quietly. MATCH=library in
# mpra_panel_data.py reproduces the other version.
BR <- as.numeric(strsplit(Sys.getenv("BRACKET_Y", "4.40,6.00"), ",")[[1]])
TK <- as.numeric(Sys.getenv("BRACKET_TICK", "0.14"))
br <- data.table(x = c(1, 1), xend = c(2, 3), y = BR)
inset <- ggplot(ins, aes(g2, log2FC)) +
  # a white plate first, so the three CDF curves do not run through the boxes; plot.background
  # is blank because annotation_custom would otherwise paint over the curve's own panel border
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
           fill = "white", colour = NA) +
  geom_hline(yintercept = 0, linewidth = lw(0.4), colour = "grey70", linetype = "22") +
  # The violin is drawn whole: the y range below covers the data it is trimmed to (-2.76 to
  # +3.97), so no tail is cut. That costs box height, which is why the inset is given more of
  # the panel than a boxes-only version would need.
  geom_violin(aes(fill = g2, colour = g2), alpha = 0.35, width = 0.80, trim = TRUE,
              linewidth = lw(0.25)) +
  geom_boxplot(aes(fill = g2), width = 0.34, outlier.shape = NA, colour = "black",
               linewidth = lw(LINE_PT), median.colour = MEDIAN,
               median.linewidth = lw(LINE_PT * 1.4)) +
  geom_segment(data = br, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE,
               linewidth = lw(0.4)) +
  # a plain rule, no end ticks (user, 2026-10-29)
  # the star glyph carries its own ascent, so vjust alone leaves it sitting on the rule: it is
  # lifted by STAR_LIFT and the y range is opened above the top bracket to take both
  annotate("text", x = c(1.5, 2), y = BR + STAR_LIFT, label = c(st(PRIMARY_P), st(P_OTHER)),
           vjust = 0, family = STAR_FONT,
           size = pt(as.numeric(Sys.getenv("STAR_PT", "5")))) +
  scale_fill_manual(values = COL, guide = "none") +
  scale_colour_manual(values = COL, guide = "none") +
  scale_y_continuous(breaks = c(-2, 0, 2)) +
  # clip off: the brackets and stars sit ABOVE the panel, where nothing can cut them
  coord_cartesian(xlim = c(0.4, 3.6), ylim = IY, expand = FALSE, clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = KEY_PT, base_family = FONT) +
  theme(axis.text.y = element_text(size = 5, colour = "black"),
        axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.y = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(0.5, "mm"),
        panel.background = element_blank(), plot.background = element_blank(),
        plot.margin = margin(0, 0, 0, 0))

IBOX <- as.numeric(strsplit(# the inset is pushed right so its rotated y title clears the gene labels: both want
# the same wedge, and the labels are the ones that cannot move up
# moved right and made taller: the free wedge under the curves deepens as x grows,
# and the rotated title can only run the HEIGHT of the inset
# lifted off the CDF x axis (ymin 0.14) and made smaller
# no x title any more, so the box loses the height it took
# widened: at 1.20 x-units the grob was 8.4 mm for a y title, its labels and the
# panel, which left the violin about 4 mm. The top stays under the curves, which
# pass CDF 0.65 at x = 0.38.
# two boxes need the width; the top stays under the curves, which pass CDF 0.57 at
# x = 0.20
# the y title has to clear the curves on its left: they pass CDF 0.55 at x = 0.16
Sys.getenv("INSET_BOX", "0.45,2.00,0.07,0.62"), ",")[[1]])

p <- ggplot(d, aes(log2FC, colour = g2)) +
  # Zero is no change: the value is (RNA/DNA under RG7834) / (RNA/DNA under DMSO) for that same
  # fragment, so the DNA term takes out plasmid abundance and the ratio is the drug effect on
  # that one reporter. The whole library sits a little above it - median +0.096, and an empty
  # backbone with no 3'UTR fragment +0.103 by RT-qPCR - which says the drug raises reporter
  # activity globally by about 7%. That shift is a constant on every fragment, so it cancels in
  # the comparisons the brackets make, which is why the tests are between groups and not
  # against this line.
  geom_vline(xintercept = 0, linewidth = lw(0.4), colour = "grey70", linetype = "22") +
  annotation_custom(ggplotGrob(inset), xmin = IBOX[1], xmax = IBOX[2],
                    ymin = IBOX[3], ymax = IBOX[4]) +
  stat_ecdf(linewidth = lw(0.75), pad = FALSE) +
  scale_colour_manual(values = COL, name = NULL,
                      # byrow = FALSE stacks the two long names in one column and puts "Other" beside
                      # them, which is 36 mm instead of the 48 mm a row-wise fill needs
                      guide = if (LEG_IN || LEG_RIGHT)
                                guide_legend(ncol = 1, override.aes = list(linewidth = lw(0.75)))
                              else
                                guide_legend(nrow = as.numeric(Sys.getenv("LEG_NROW", "2")),
                                             byrow = FALSE,
                                             override.aes = list(linewidth = lw(0.75)))) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = XL, ylim = c(0, 1), expand = FALSE, clip = "on") +
  # XLAB_SHORT=1 drops "activity" - the only way to take the panel below 34 mm, since the title
  # is what binds the width once the key is stacked (panel size rule: shorten the label before
  # growing the figure).
  labs(x = if (Sys.getenv("XLAB_SHORT") == "1") expression("Reporter Log"[2]*"FC")
           else expression("Reporter activity Log"[2]*"FC"), y = "CDF") +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(panel.widths = unit(PW, "mm"), panel.heights = unit(PH, "mm"),
        axis.text = element_text(size = SMALL_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(0.8, "mm"),
        # the key is outside the panel (user). Two rows, because one row of these three names
        # is about 66 mm against a 50 mm file, and left-aligned to the whole plot rather than to
        # the plotting area.
        # LEG_IN=1 (user 2026-11-03): the key moves INSIDE the plotting area, into the empty top-left
        # of the CDF, so the file loses the whole legend column. LEG_IN_XY is its corner in npc.
        legend.position = if (LEG_IN) "inside" else if (LEG_RIGHT) "right" else "bottom",
        legend.position.inside = LEG_XY,
        legend.justification.inside = c(0, 1),
        legend.direction = if (LEG_IN) "vertical" else if (LEG_RIGHT) "vertical" else "horizontal",
        legend.justification.right = "top",
        legend.justification.bottom = "left", legend.location = "plot",
        legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_BOX_SP", "0.8")), "mm"),
        legend.key.spacing.x = unit(as.numeric(Sys.getenv("LEG_SP_X", "1.1")), "mm"),
        legend.text = element_markdown(size = KEY_PT, colour = "black", lineheight = 1.0,
                                       margin = margin(l = as.numeric(Sys.getenv("LEG_TEXT_L", "0.4")),
                                                       unit = "mm")),
        legend.key.width = unit(as.numeric(Sys.getenv("LEG_KEY_W", "2.4")), "mm"),
        legend.key.height = unit(if (KEY_WRAP) 4.4 else 2.1, "mm"),
        # the colour line sits on the FIRST line of a wrapped key (user, 2026-10-29), not
        # centred between the two: centred, it reads as belonging to neither line
        legend.key.justification = if (KEY_WRAP) "top" else "center",
        legend.text.position = "right",
        legend.key.spacing.y = unit(as.numeric(Sys.getenv("LEG_SP_Y", "0.9")), "mm"),
        legend.background = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(TOP, 1.5, BOT, 1, "mm"))

nm <- sprintf("Fig6_MPRA_motif_CDF%s_%gx%gmm", if (SPLIT) "_consplit" else "", W, H)
# archive 2026-11-04: recursive, so the folder can rebuild itself from scratch - without it
# dir.create cannot make <panel>/_rebuild/png when _rebuild does not exist yet and ggsave aborts.
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUTB, e), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUTB, "png", paste0(nm, ".png")), p, width = W, height = H, units = "mm",
       dpi = 600, bg = "white")
ggsave(file.path(OUTB, "svg", paste0(nm, ".svg")), p, width = W, height = H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTB, "svg", paste0(nm, ".svg")),
               file.path(OUTB, "pdf", paste0(nm, ".pdf")))
cat("wrote", nm, "\n")
