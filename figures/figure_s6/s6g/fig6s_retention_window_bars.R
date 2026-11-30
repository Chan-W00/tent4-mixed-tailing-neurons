# Retention of mouse 3' UTR CNGG(N) stem-loops in the human ortholog, as grouped BARS (2026-11-03, user).
# Same quantity as the line version (fig6s_retention_window.R): one retention PERCENTAGE per group per search
# window, with its 95 % gene-cluster bootstrap interval. A box plot is not available here - there is no
# per-gene distribution behind a bar, only a proportion and its interval - so the bar is the only alternative
# mark that keeps the panel honest.
# Reads stats/retention_window_sensitivity<RSUF>.csv, the Chan-Woo rule. Stars: MixT-down vs the matched control,
# the same BH-corrected mixed-effects logistic test the line version prints.
# Usage: RSUF=_91fix_agq10 PANEL_W=.. PANEL_H=.. Rscript fig6s_retention_window_bars.R
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))); setwd(HERE)
# archive 2026-11-03: a re-run writes to <panel>/_rebuild, never back into the panel folder, and reads
# the panel's own stats/. OUT_BASE / STATS_DIR override them.
OUTB <- Sys.getenv("OUT_BASE", file.path("..", "_rebuild")); ST <- Sys.getenv("STATS_DIR", file.path("..", "stats"))
# archive 2026-11-03: the working copy defaults to RSUF="_91fix_agq10"; this archive names the SAME
# tables "_humA_agq10" (see code/RUN.txt). Same data, different suffix - verified byte-identical.
RSUF <- Sys.getenv("RSUF", "_humA_agq10")
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5; STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
PW <- as.numeric(Sys.getenv("PANEL_W", 25)); PH <- as.numeric(Sys.getenv("PANEL_H", 15.7))
SPT <- as.numeric(Sys.getenv("STAR_PT", 6))    # star glyph size, pt
LPT <- as.numeric(Sys.getenv("LEG_PT", 7))     # legend text size, pt
LKEY <- as.numeric(Sys.getenv("LEG_KEY", 2.4)) # legend key square, mm
DW <- as.numeric(Sys.getenv("DODGE_W", 0.86))  # dodge width: space the group occupies
BW <- as.numeric(Sys.getenv("BAR_W", 0.62))    # bar width inside the dodge; DW - BW is the gap between bars

MB <- "Matched control"; AX <- "Axon-translated"; MT <- "MixT-down"
LAB <- c("MixT-down" = MT, "Expression/GC/length-matched" = MB, "Axon-translated" = AX, "Others" = "Others")
COL <- c("#7B2CBF", "#E69F00", "#4A9BB8", "#C8C8C8"); names(COL) <- c(MT, MB, AX, "Others")
GRP <- c(MT, MB, AX, "Others")

d <- fread(file.path(ST, sprintf("retention_window_sensitivity%s.csv", RSUF)))[definition == "B"]
d[, group := LAB[group]]
d[, group := factor(group, GRP)]
# PATCH 2026-11-04: window 0 is the alignment criterion, drawn last. With a non-window category
# present the axis title "Search window (+-nt)" no longer describes the axis, so the ticks carry
# the +- themselves and XLAB defaults to empty.
# PATCH 2026-11-05b - on the readable-locus denominator the x axis is the POSITIONAL TOLERANCE:
# how far from the alignment-projected base a human CNGG(N) hairpin may sit and still count as the
# same element. The readability cut cannot be the axis any more - it now defines the denominator, so
# raising it selects for conservation and lifts every group at once (at 90 % the groups converge and
# axon falls to n = 4). The tolerance is the only free parameter left, and reading identity in
# register is what makes showing it non-circular: under the old fused test a shifted partner was
# punished by the very number that decided homology.
WLAB <- function(w) sprintf("%d", w)
d[, window := factor(WLAB(window), WLAB(sort(unique(window))))]
stars <- function(q) ifelse(q < 1e-4, "****", ifelse(q < 1e-3, "***", ifelse(q < 1e-2, "**", ifelse(q < 0.05, "*", "ns"))))

# one star per window, MixT-down vs the matched control, placed over the tallest bar of that window
# The q in this table is ONE test per window: MixT-down versus the expression/GC/length-matched control,
# mixed-effects logistic regression kept ~ group + (1 | gene) WITHOUT the phastCons covariate
# (loop_retention_glmm.R, model "unadjusted"), BH-corrected over the three controls of that window.
# It is stored on every group's row, so it must be read from the MixT-down row and drawn as a bracket
# spanning the MixT-down and matched bars only - a star floating over all four bars would read as a
# test of the window.
# ALL3=1 (user 2026-11-03): one bracket per control, MixT-down versus each of the three, stacked over the
# window. The three q values come from loop_retention_glmm_w<W><RSUF>.csv, the Chan-Woo rule, model
# "unadjusted" (kept ~ group + (1 | gene), no phastCons covariate), BH-corrected over the three controls
# of that window - the same three tests whose first row the sensitivity table carries.
# Default (ALL3 unset) draws only MixT-down vs the matched control, as the line version does.
K <- length(GRP)
off <- function(i) (i - (K + 1) / 2) * DW / K
BRS <- as.numeric(Sys.getenv("BR_STEP", 5))   # vertical step between stacked brackets, in % units
ALL3 <- Sys.getenv("ALL3") == "1"
WIN <- sort(as.integer(levels(d$window)))
if (ALL3) {
  G <- rbindlist(lapply(WIN, function(w) fread(file.path(ST, sprintf("loop_retention_glmm_w%d%s.csv", w, RSUF)))[
    definition == "B" & model == "unadjusted", .(vs, q, window = w)]))
  G[, group2 := LAB[vs]]
  G <- G[group2 %in% c(MB, AX, "Others")]
  G[, group2 := factor(group2, c(MB, AX, "Others"))]
  st <- G[order(window, group2)][, .(window = factor(window, WIN), group2, q)]
  st[, i2 := match(group2, GRP)]
  st[, rank := seq_len(.N), by = window]
} else {
  st <- d[group == MT, .(window, q)][, i2 := 2L][, rank := 1L]
}
st[, lab := stars(q)]
# the house star is U+2731 in Segoe UI Symbol, not an ASCII asterisk - substitute it, as the line version does
st[, txt := ifelse(lab == "ns", "ns", gsub("*", STAR, lab, fixed = TRUE))]
st <- merge(st, d[, .(top = max(hi)), by = window], by = "window")
st[, `:=`(x1 = as.numeric(window) + off(1), x2 = as.numeric(window) + off(i2),
          y = top + 3 + (rank - 1) * BRS)]

p <- ggplot(d, aes(window, pct, fill = group)) +
  geom_col(position = position_dodge(width = DW), width = BW, colour = "black", linewidth = lw(LINE_PT)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = DW), width = BW * 0.38,
                linewidth = lw(LINE_PT)) +
  geom_segment(data = st, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE,
               linewidth = lw(LINE_PT)) +
  geom_text(data = st, aes((x1 + x2) / 2, y + 1.5, label = txt), inherit.aes = FALSE,
            family = ifelse(st$lab == "ns", FONT, STAR_FONT),
            size = ifelse(st$lab == "ns", pt(FONT_PT), pt(SPT)), vjust = 0) +
  scale_fill_manual(values = COL, name = NULL) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = Sys.getenv("XLAB", ""), y = "Retained in\nhuman (%)") +
  theme_classic(base_family = FONT, base_size = FONT_PT) +
  theme(text = element_text(colour = "black", size = FONT_PT),
        axis.text = element_text(colour = "black", size = FONT_PT),
        axis.title = element_text(colour = "black", size = FONT_PT),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT)),
        axis.ticks.length = unit(1, "mm"),
        legend.text = element_text(colour = "black", size = LPT),
        legend.position = "top", legend.justification = Sys.getenv("LEG_JUST", "left"), legend.direction = "horizontal",
        legend.location = Sys.getenv("LEG_LOC", "plot"),   # LEG_LOC=panel: align the legend to the PLOTTING area, i.e. where the x tick labels start
        legend.key.size = unit(LKEY, "mm"), legend.key.spacing.x = unit(1.0, "mm"),
        legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_GAP", 1.2)), "mm"),
        legend.margin = margin(0, 0, 0, as.numeric(Sys.getenv("LEG_DX", 0)), unit = "mm"),   # LEG_DX: negative pulls the legend left
        plot.margin = margin(0.5, 1.5, 0.3, 0.3, "mm")) +
  guides(fill = guide_legend(nrow = as.numeric(Sys.getenv("LEG_NROW", 2)), byrow = TRUE))

library(patchwork)
fig <- wrap_plots(p) + plot_layout(widths = unit(PW, "mm"), heights = unit(PH, "mm"))
ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 300, units = "mm", res = 600)
g <- patchwork::patchworkGrob(fig)
W <- ceiling(10 * grid::convertWidth(sum(g$widths), "mm", valueOnly = TRUE)) / 10
H <- ceiling(10 * grid::convertHeight(sum(g$heights), "mm", valueOnly = TRUE)) / 10
grDevices::dev.off()
# FIG_W / FIG_H: render on a generous canvas instead of the patchwork-computed size, so a legend wider
# than the plotting area is not clipped; trim afterwards with fit_width.py + crop_height.py.
if (nzchar(Sys.getenv("FIG_W"))) W <- as.numeric(Sys.getenv("FIG_W"))
if (nzchar(Sys.getenv("FIG_H"))) H <- as.numeric(Sys.getenv("FIG_H"))
name <- sprintf("Fig6S_retention_window_BARS%s_%gx%gmm", RSUF, W, H)
# archive 2026-11-04: recursive, so the folder can rebuild itself from scratch - without it
# dir.create cannot make <panel>/_rebuild/png when _rebuild does not exist yet and ggsave aborts.
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUTB, e), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUTB, "png", paste0(name, ".png")), fig, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTB, "svg", paste0(name, ".svg")), fig, width = W, height = H, units = "mm", device = svglite::svglite)
rsvg::rsvg_pdf(file.path(OUTB, "svg", paste0(name, ".svg")), file.path(OUTB, "pdf", paste0(name, ".pdf")))
cat(sprintf("wrote %s\n", name))
print(d[, .(window, group, pct = round(pct, 1), lo = round(lo, 1), hi = round(hi, 1))])
