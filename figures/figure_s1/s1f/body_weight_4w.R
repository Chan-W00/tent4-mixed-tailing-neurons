# 4-week body weight tracing (Figure S1): WT and the three knockout lines, weeks 1-4.
# Input (read only): 4w_body_weigth.prism - a zip archive.
#   data/tables/<uid>/data.csv with 4 rows (weeks) x 4 groups x 29 replicate columns, the unused
#   ones empty: WT n = 29, Tent4a cKO n = 12, Tent4b cKO n = 9, Tent4a/b dCKO n = 20.
#   The stars come from the Prism analysis in the same file - a mixed-effects model (REML, matching
#   stacked, no sphericity assumption) with Dunnett's multiple comparisons of each line against WT
#   within each week - so the panel says exactly what the analysis said. The adjusted p values are
#   parsed out of the result sheet rather than recomputed.
#   dCKO vs each single cKO (added 2026-10-01, user): every line carries the same Nestin-Cre and
#   the controls are Cre-negative floxed littermates, so this is the Cre-matched comparison. Prism's
#   analysis only compared against WT, so these are computed here: Welch's t test at each week,
#   Holm-corrected over the 8 tests (2 single cKOs x 4 weeks) - see statistics policy. SINGLE=0
#   draws the panel without them.
# Style: the Figure S1 panels - Arial 7 pt, legend and stars 5.5 pt, 0.5 pt lines, genotype colours
#   WT #E0E0E0, Tent4a cKO #B11225, Tent4b cKO #196FB3, Tent4a/b dCKO #7B2CBF, markers outlined
#   in black.
# Output: png (600 dpi), svg, pdf (from the SVG) + body_weight_4w_stats.csv.
# Usage: Rscript body_weight_4w.R [width_mm] [height_mm]    env: LEG_PT, STAR_PT, DOT, Y_TITLE
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
PRISM <- file.path(HERE, "4w_body_weigth.prism")
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 45)[!is.na(c(args[1], 45))][1]; FIG_H <- c(args[2], 35)[!is.na(c(args[2], 35))][1]
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
LEG_PT <- as.numeric(Sys.getenv("LEG_PT", "5.5"))
STAR_PT <- as.numeric(Sys.getenv("STAR_PT", "5.5"))
DOT <- as.numeric(Sys.getenv("DOT", "0.6"))
Y_TITLE <- Sys.getenv("Y_TITLE", "Body weight (g)")
OUTER_MM <- as.numeric(Sys.getenv("OUTER_MM", "0.6"))
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
GROUPS <- c("WT", "Tent4a cKO", "Tent4b cKO", "Tent4a/b dCKO")
FILL <- setNames(c("#E0E0E0", "#B11225", "#196FB3", "#7B2CBF"), GROUPS)
# The rings are drawn as lines, so WT uses a darker grey than its fill colour: #E0E0E0 as a 0.35 pt
# ring is barely visible on white (user).
RING <- FILL; RING[["WT"]] <- "#BDBDBD"
LEG_LAB <- c("WT", expression(italic("Tent4a")~"cKO"), expression(italic("Tent4b")~"cKO"),
             expression(italic("Tent4a/b")~"dCKO"))
MEAN <- "#00FF00"   # the green mean line of the other dot plots (user)
RING_PT <- as.numeric(Sys.getenv("RING_PT", "0.35"))   # ring line width
lw <- function(x) x / (.pt * 0.75)
star_lab <- function(s) gsub("*", STAR, s, fixed = TRUE)

tmp <- file.path(tempdir(), "bw"); unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
unzip(PRISM, exdir = tmp)
csvs <- list.files(file.path(tmp, "data", "tables"), "data.csv$", recursive = TRUE, full.names = TRUE)

# ---- the measurements: 4 weeks x 4 groups x 29 replicate slots ----
raw <- NULL
for (f in csvs) {
  x <- suppressWarnings(fread(f, header = FALSE, na.strings = c("", "NA")))
  if (ncol(x) > 100 && is.numeric(x[[2]])) raw <- x
}
stopifnot(!is.null(raw))
REP <- (ncol(raw) - 1) / length(GROUPS)
v <- as.matrix(raw[, -1, with = FALSE])
d <- rbindlist(lapply(seq_along(GROUPS), function(g) {
  b <- v[, (g - 1) * REP + seq_len(REP), drop = FALSE]
  data.table(group = GROUPS[g], week = rep(raw[[1]], ncol(b)), value = as.vector(b))
}))[!is.na(value)]
d[, group := factor(group, GROUPS)]
summ <- d[, .(n = .N, mean = mean(value), sem = sd(value) / sqrt(.N)), by = .(group, week)]
setorder(summ, group, week)
cat(sprintf("n per group: %s\n", paste(sprintf("%s %d", GROUPS,
    d[week == min(week), .N, by = group][match(GROUPS, group), N]), collapse = ", ")))

# ---- Dunnett's adjusted p values, as Prism reported them ----
res <- NULL
for (f in csvs) {
  x <- readLines(f, warn = FALSE)
  if (any(grepl("Dunnett's multiple comparisons test", x))) res <- x
}
stopifnot(!is.null(res))
cmp <- data.table()
wk <- NA_integer_
for (ln in res) {
  h <- sub("^\\s+", "", ln)
  if (grepl("^[0-9]+,", h) && !grepl("vs\\.", h)) wk <- as.integer(sub(",.*$", "", h))
  if (grepl("^WT vs\\.", h)) {
    p <- strsplit(h, ",")[[1]]
    cmp <- rbind(cmp, data.table(week = wk, group = trimws(sub("^WT vs\\. ", "", p[1])),
                                 summary = p[5], p_adj = p[6]))
  }
}
cmp <- unique(cmp, by = c("week", "group"))
cmp[, group := factor(group, GROUPS)]
for (i in seq_len(nrow(cmp))) cat(sprintf("week %d  WT vs %-14s %-4s p = %s\n",
  cmp$week[i], as.character(cmp$group[i]), cmp$summary[i], cmp$p_adj[i]))
cmp[, from := "WT"]

# ---- dCKO vs each single cKO: Welch per week, Holm over the 8 ----
SINGLE <- Sys.getenv("SINGLE", "1") != "0"
psum <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
sg <- rbindlist(lapply(sort(unique(d$week)), function(w) rbindlist(lapply(c("Tent4a cKO", "Tent4b cKO"), function(g) {
  a <- d[week == w & group == g, value]; k <- d[week == w & group == "Tent4a/b dCKO", value]
  tt <- t.test(k, a, var.equal = FALSE)
  data.table(week = w, from = g, group = "Tent4a/b dCKO", n_single = length(a), n_dcko = length(k),
             single_mean = mean(a), dcko_mean = mean(k),
             t = unname(tt$statistic), df = unname(tt$parameter), p_welch = tt$p.value)
}))))
sg[, p_holm := p.adjust(p_welch, "holm")]
sg[, summary := vapply(p_holm, psum, "")]
for (i in seq_len(nrow(sg))) cat(sprintf("week %d  %-10s vs dCKO  %-4s Welch p = %.3g, Holm %.3g\n",
  sg$week[i], sg$from[i], sg$summary[i], sg$p_welch[i], sg$p_holm[i]))
fwrite(sg, file.path(HERE, "body_weight_4w_dcko_vs_single_stats.csv"))

# ---- panel: the four lines stand side by side within each week, one dot per mouse, as in the
# user's own version. Stars sit above their own column, in black - the position says which line it
# is, so the lettering never carries colour (user).
DODGE <- as.numeric(Sys.getenv("DODGE", "0.20"))
CROP_DOT <- as.numeric(Sys.getenv("CROP_DOT", "0.6"))
HALF <- as.numeric(Sys.getenv("HALF", "0.052"))
off <- setNames((seq_along(GROUPS) - (length(GROUPS) + 1) / 2) * DODGE, GROUPS)

swarm <- function(v, ytop, half, dot_mm, panel_mm = 20) {
  br <- seq(0, ytop, by = ytop * dot_mm / panel_mm)
  idx <- findInterval(v, br, rightmost.closed = TRUE)
  k <- max(table(idx)); step <- if (k > 1) half / ((k - 1) / 2) else 0
  place <- function(n, flip) { p <- seq_len(n) - (n + 1) / 2; p[order(abs(p), if (flip) p else -p)] }
  o <- numeric(length(v))
  for (b in unique(idx)) { i <- which(idx == b); i <- i[order(v[i])]
    o[i] <- place(length(i), b %% 2 == 0) * step }
  o
}
Y_MAX <- as.numeric(Sys.getenv("Y_MAX", "25"))
d[, xpos := week + off[as.character(group)]]
d[, xpos := xpos + swarm(value, Y_MAX, HALF, CROP_DOT * 1.4), by = .(group, week)]
summ[, xpos := week + off[as.character(group)]]

# Each significant comparison gets a bracket from one column to the other (WT -> line, and since
# 2026-10-01 single cKO -> dCKO), with the stars above it in black (user). Brackets are stacked
# within the week shortest first, and two brackets share a level when they do not overlap
# (WT -> Tent4a and Tent4b -> dCKO sit side by side), so the stack stays as low as it can.
st <- rbind(cmp[summary != "ns", .(week, from, group = as.character(group), summary)],
            if (SINGLE) sg[summary != "ns", .(week, from, group, summary)])
st[, `:=`(x = week + off[from], xend = week + off[group])]
st <- merge(st, d[, .(top = max(value)), by = week], by = "week")
BR_STEP <- as.numeric(Sys.getenv("BR_STEP", "2.1"))
GAP_X <- DODGE * 0.25                       # brackets closer than this count as overlapping
# what a bracket occupies is its line OR its stars, whichever is wider: "****" at 5.5 pt is ~2.5x
# a one-column bracket, and two neighbouring star groups at one level read as one long row
# (first draft). The star width is measured with the real font; x units per mm from the panel
# width, roughly the figure minus the y-axis block.
star_w_mm <- function(s) systemfonts::shape_string(gsub("*", STAR, s, fixed = TRUE), family = STAR_FONT,
                                                   size = STAR_PT, res = 600)$metrics$width / 600 * 25.4
x_per_mm <- 4 / (FIG_W - 9)
st[, half := pmax((xend - x) / 2, vapply(summary, star_w_mm, 0) * x_per_mm / 2)]
st[, `:=`(lo = (x + xend) / 2 - half, hi = (x + xend) / 2 + half)]
st[, span := xend - x]
setorder(st, week, span, x)
st[, level := {
  lv <- integer(.N); used <- list()
  for (i in seq_len(.N)) {
    l <- 1L
    repeat {
      clash <- any(vapply(used, function(u) u[1] == l && !(lo[i] >= u[3] + GAP_X || hi[i] <= u[2] - GAP_X), TRUE))
      if (!clash) break
      l <- l + 1L
    }
    lv[i] <- l; used[[length(used) + 1]] <- c(l, lo[i], hi[i])
  }
  lv
}, by = week]
st[, ybar := top + 0.8 + BR_STEP * (level - 1)]
# the axis has to clear the tallest bracket and its stars
Y_MAX <- max(Y_MAX, max(st$ybar) + 1.8)

p <- ggplot(d, aes(xpos, value)) +
  # Hollow rings in the genotype colour, not filled dots: at final print size a 0.5 mm filled dot
  # is too small to read as a colour, and the pale WT fill disappears altogether (user).
  geom_point(aes(colour = group), shape = 1, size = CROP_DOT, stroke = lw(RING_PT)) +
  geom_errorbar(data = summ, aes(xpos, ymin = mean - sem, ymax = mean + sem), inherit.aes = FALSE,
                width = DODGE * 0.7, linewidth = lw(LINE_PT), colour = "black") +
  geom_errorbar(data = summ, aes(xpos, ymin = mean, ymax = mean), inherit.aes = FALSE,
                width = DODGE * 0.9, linewidth = lw(LINE_PT * 2), colour = MEAN) +
  geom_segment(data = st, aes(x = x, xend = xend, y = ybar, yend = ybar), inherit.aes = FALSE,
               linewidth = lw(LINE_PT), colour = "black") +
  geom_text(data = st, aes((x + xend) / 2, ybar, label = star_lab(summary)), inherit.aes = FALSE,
            family = STAR_FONT, size = STAR_PT / .pt, colour = "black", vjust = -0.15) +
  annotate("segment", x = 0.5, xend = 4.5, y = 0, yend = 0, linewidth = lw(LINE_PT)) +
  scale_colour_manual(values = RING, name = NULL, labels = LEG_LAB,
                      guide = guide_legend(ncol = 1,
                                           override.aes = list(size = 1.1, shape = 1,
                                                               stroke = lw(RING_PT)))) +
  scale_x_continuous(breaks = 1:4, limits = c(0.5, 4.5), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 25, 5), limits = c(0, Y_MAX), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Age (Week)", y = Y_TITLE) +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(margin = margin(r = 0.5, unit = "mm")),
        axis.title.x = element_text(margin = margin(t = 0.5, unit = "mm")),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.line.x = element_blank(),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        # LEGEND=right puts it beside the panel; inside (default) uses the empty top left corner,
        # which the growth curve leaves free (user)
        legend.position = if (identical(Sys.getenv("LEGEND", "inside"), "right")) "right" else "inside",
        legend.position.inside = c(as.numeric(Sys.getenv("LEG_X", "0.035")), 1.02), legend.justification = c(0, 1),
        legend.direction = "vertical",
        legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0, "mm"),
        legend.key.width = unit(LEG_PT / 6 * 2.2 * 0.75, "mm"),
        legend.key.height = unit(LEG_PT / 6 * 2.2 * 0.75, "mm"),
        legend.key.spacing.y = unit(0.7, "mm"), legend.box.spacing = unit(0.8, "mm"),
        legend.text = element_text(size = LEG_PT, colour = "black", vjust = 0.5,
                                   margin = margin(l = 0.5, unit = "mm")),
        plot.margin = margin(OUTER_MM, 1.0, 0.8, 0.5, "mm"))

name <- sprintf("FigS1_BodyWeight_4week_%gx%gmm", FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(HERE, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(HERE, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
       dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(HERE, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(HERE, "svg", paste0(name, ".svg")), file.path(HERE, "pdf", paste0(name, ".pdf")))
fwrite(merge(summ, cmp[, !"from"], by = c("week", "group"), all.x = TRUE)[order(group, week)],
       file.path(HERE, "body_weight_4w_stats.csv"))
