# Neuron morphology from the Prism files: branch points and total neurite length, in vivo
# (biocytin, WT vs dCKO) and in vitro (supernova, WT vs dFLOX), 20 x 28 mm each (user, 2026-09-22;
# 30 and 25 were tried and dropped).
# Inputs (read only, each a Prism zip): vivo_/vitro_branch_point.prism, vivo_/vitro_neurite_length.prism
#   the data sheet is data/tables/<uid>/data.csv with two columns (one neuron per row); the second
#   column is the mutant group, whose name differs between the two experiments.
# Same tone as the Sholl panel (sholl_vivo.R): Arial 7 pt, 0.5 pt lines, WT #E0E0E0 markers with a
# black outline, dCKO #7B2CBF; every neuron is a dot, with the mean and SEM drawn over them.
# Shown per group: every neuron as a dot, mean +- SEM with black bars and the mean line in green
# #00FF00 (user). Statistics: Welch two-sample t test as in the Prism
# sheet (TEST=mw switches the stars to Mann-Whitney); stars U+2731 (**** p < 1e-4). Both p values
# are written to the csv.
# Output: png (600 dpi), svg, pdf (PDF from the SVG) + vivo_morphology_stats.csv.
# Usage: Rscript vivo_morphology.R [width_mm] [height_mm]
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
DATA <- normalizePath(file.path(HERE, "..", "data"))   # archive path edit 2026-10-23: the four .prism inputs are in ../data
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 20)[!is.na(c(args[1], 20))][1]; FIG_H <- c(args[2], 28)[!is.na(c(args[2], 28))][1]
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
FILL_BY_ROLE <- c("#E0E0E0", "#7B2CBF")          # control, mutant (as the Sholl panel)
LINE_BY_ROLE <- c("#9E9E9E", "#7B2CBF")          # dot outline: control grey, mutant purple
MEDIAN <- "#00FF00"                              # the green median line of the Figure 4 panels (user)
BAR <- "black"                                   # error bars black in both groups (user)
# DOT_STYLE: how the dCKO dots are filled - solid (default), alpha (see-through) or hollow (user)
DOT_STYLE <- Sys.getenv("DOT_STYLE", "alpha")   # alpha (default) | solid | hollow | flat
DOT_ALPHA <- as.numeric(Sys.getenv("DOT_ALPHA", "0.55"))
FLAT <- DOT_STYLE == "flat"   # flat: plain filled circles (shape 16), no outline
# default: both fills with alpha so overlapping neurons show through; outlines stay opaque (user)
SUFFIX <- switch(DOT_STYLE, hollow = "_hollow", flat = "_flat", solid = "_solid", "")
# y title of the two length panels. "Length (mm)" is the default: the longer wordings reach up to
# where the panel letter goes and cover it (user). LEN_TITLE=total -> "Total length (mm)",
# LEN_TITLE=neurite -> the full two-line "Total neurite length (mm)" of the Prism sheet.
LEN_W <- as.numeric(Sys.getenv("LEN_W", "20"))   # width of the two length panels
LEN_TITLE <- Sys.getenv("LEN_TITLE", "")
LEN_Y <- switch(LEN_TITLE, neurite = "Total neurite
length (mm)", total = "Total length (mm)", "Length (mm)")
if (nzchar(LEN_TITLE)) SUFFIX <- paste0(SUFFIX, "_", LEN_TITLE)

pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)

# deterministic beeswarm: points are binned by value and spread sideways inside each bin, so they
# overlap as little as possible (no random jitter)
# rows are one dot high (dot_mm over the drawn y range); points sharing a row are pushed sideways.
# The step is set per group so that both groups end up the same width (user), whatever their n.
# A row is filled from the middle outwards (0, +1, -1, +2, -2, ...). Laying the points out in
# increasing value order instead put the small values on the left and the large ones on the right
# in every single row, and the rows stacked up into a cloud leaning to the upper right (user).
swarm <- function(v, ytop, half = as.numeric(Sys.getenv("HALF", "0.26")),
                  dot_mm = as.numeric(Sys.getenv("DOT_MM", "0.9")), panel_mm = 21) {
  br <- seq(0, ytop, by = ytop * dot_mm / panel_mm)
  idx <- findInterval(v, br, rightmost.closed = TRUE)
  k <- max(table(idx))                       # the busiest row decides the spacing
  step <- if (k > 1) half / ((k - 1) / 2) else 0
  # the slots of a row are symmetric about the centre; the values are dealt into them from the
  # middle outwards, and the side that gets the first of a tied pair alternates row by row, so
  # neither a slope nor a one-sided lean can build up
  place <- function(n, flip) { p <- seq_len(n) - (n + 1) / 2; p[order(abs(p), if (flip) p else -p)] }
  off <- numeric(length(v))
  for (b in unique(idx)) {
    i <- which(idx == b); i <- i[order(v[i])]
    off[i] <- place(length(i), b %% 2 == 0) * step
  }
  off
}

# ---- the two-column data sheet inside a Prism archive ----
read_prism2 <- function(file, groups) {
  tmp <- file.path(tempdir(), sub("[.]prism$", "", basename(file)))
  unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
  unzip(file.path(DATA, file), exdir = tmp)
  csvs <- list.files(file.path(tmp, "data", "tables"), pattern = "data.csv$", recursive = TRUE, full.names = TRUE)
  out <- NULL
  for (f in csvs) {                       # the data table is the one with exactly two numeric columns
    x <- suppressWarnings(fread(f, header = FALSE, na.strings = c("", "NA")))
    if (ncol(x) == 2 && sum(!is.na(suppressWarnings(as.numeric(x[[1]])))) > 5) out <- x
  }
  stopifnot(!is.null(out))
  data.table(group = rep(groups, each = nrow(out)),
             value = c(suppressWarnings(as.numeric(out[[1]])), suppressWarnings(as.numeric(out[[2]]))))[!is.na(value)]
}

GV <- c("WT", "dCKO"); GT <- c("WT", "dFLOX")     # group names as written in each Prism file
PANELS <- list(
  vivo_branch  = list(file = "vivo_branch_point.prism",    y = "Branch points", groups = GV,
                      name = "Vivo_BranchPoints",  w = 20),
  vivo_length  = list(file = "vivo_neurite_length.prism",  y = LEN_Y, groups = GV,
                      name = "Vivo_NeuriteLength", w = LEN_W),
  vitro_branch = list(file = "vitro_branch_point.prism",   y = "Branch points", groups = GT,
                      name = "Vitro_BranchPoints",  w = 20),
  vitro_length = list(file = "vitro_neurite_length.prism", y = LEN_Y, groups = GT,
                      name = "Vitro_NeuriteLength", w = LEN_W))

stats_rows <- list(); plots <- list()
for (k in names(PANELS)) {
  cfg <- PANELS[[k]]
  d <- read_prism2(cfg$file, cfg$groups)
  d[, group := factor(group, cfg$groups)]
  FILL <- setNames(FILL_BY_ROLE, cfg$groups); LINE <- setNames(LINE_BY_ROLE, cfg$groups)
  DOT_FILL <- switch(DOT_STYLE, alpha = scales::alpha(FILL, DOT_ALPHA),
                     hollow = setNames(c(NA, NA), cfg$groups),
                     flat = scales::alpha(FILL, DOT_ALPHA), FILL)
  EDGE <- if (DOT_STYLE == "flat") scales::alpha(FILL, DOT_ALPHA) else LINE
  tt <- t.test(value ~ group, data = d)               # Welch, as in the Prism sheet
  mw <- suppressWarnings(wilcox.test(value ~ group, data = d))
  summ <- d[, .(n = .N, mean = mean(value), sem = sd(value) / sqrt(.N), median = median(value),
                q1 = quantile(value, 0.25), q3 = quantile(value, 0.75)), by = group][order(group)]
  p_show <- if (identical(Sys.getenv("TEST"), "mw")) mw$p.value else tt$p.value
  cat(sprintf("%-13s %s n=%d mean %.2f±%.2f | %s n=%d mean %.2f±%.2f | Welch p = %.3g, MW p = %.3g
",
              k, cfg$groups[1], summ$n[1], summ$mean[1], summ$sem[1],
              cfg$groups[2], summ$n[2], summ$mean[2], summ$sem[2], tt$p.value, mw$p.value))
  stats_rows[[k]] <- data.table(panel = cfg$name, group = summ$group, n = summ$n, mean = summ$mean,
                                sem = summ$sem, median = summ$median, q1 = summ$q1, q3 = summ$q3,
                                welch_p = tt$p.value, mannwhitney_p = mw$p.value)

  top <- max(d$value); bar_y <- top * 1.10
  d[, xpos := as.numeric(group) + swarm(value, top * 1.25), by = group]   # same width per group
  summ[, xpos := as.numeric(group)]
  p <- ggplot(d, aes(xpos, value)) +
    geom_point(aes(fill = group, colour = group), shape = if (FLAT) 16 else 21,
               size = as.numeric(Sys.getenv("DOT", "0.6")), stroke = if (FLAT) 0 else lw(0.35)) +
    # mean +- SEM: bars black in both groups, the mean line green (user)
    geom_errorbar(data = summ, aes(xpos, ymin = mean - sem, ymax = mean + sem), inherit.aes = FALSE,
                  width = 0.28, linewidth = lw(LINE_PT), colour = BAR) +
    geom_errorbar(data = summ, aes(xpos, ymin = mean, ymax = mean), inherit.aes = FALSE,
                  width = 0.44, linewidth = lw(LINE_PT * 2), colour = MEDIAN) +
    annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
    annotate("text", x = 1.5, y = bar_y, label = star_lab(p_show), vjust = -0.3,
             family = STAR_FONT, size = pt(STAR_PT)) +
    scale_fill_manual(values = DOT_FILL, na.value = NA, guide = "none") +
    scale_colour_manual(values = EDGE, na.value = NA, guide = "none") +
    scale_x_continuous(breaks = 1:2, labels = names(FILL), limits = c(0.45, 2.55), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, top * 1.25), expand = c(0, 0)) +
    labs(x = NULL, y = cfg$y) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
          # 45 degrees: "WT" and "dCKO" do not fit side by side in a 10 mm panel
          axis.text.x = element_text(size = FONT_PT, colour = "black", angle = 45, hjust = 1, vjust = 1),
          axis.title.y = element_text(size = FONT_PT, colour = "black", lineheight = 0.95,
                                      margin = margin(r = 0.5, unit = "mm")),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          plot.margin = margin(1.5, 1.5, 0.8, 0.5, "mm"))

  plots[[k]] <- p
}

# ---- one row: every panel must have its y axis and its x axis in the same place (user) ----
# The fixed parts differ between panels (2-digit vs 1-digit tick labels, "dCKO" vs "dFLOX" at 45
# degrees), so each panel is measured on the output device and padded to the common maximum.
fixed_mm <- function(p, w) {
  ragg::agg_png(tempfile(fileext = ".png"), width = w, height = FIG_H, units = "mm", res = 600)
  on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  c(left = sum(grid::convertWidth(g$widths[seq_len(pl$l - 1)], "mm", valueOnly = TRUE)),
    bottom = sum(grid::convertHeight(g$heights[seq(pl$b + 1, length(g$heights))], "mm", valueOnly = TRUE)))
}
W_OF <- function(cfg) if (!is.na(args[1])) FIG_W else cfg$w
geom <- t(sapply(names(plots), function(k) fixed_mm(plots[[k]], W_OF(PANELS[[k]]))))
target <- c(left = max(geom[, "left"]), bottom = max(geom[, "bottom"]))
cat(sprintf("panel left %.2f mm, x axis %.2f mm from the bottom (common)
", target[["left"]], target[["bottom"]]))

for (k in names(plots)) {
  cfg <- PANELS[[k]]; w <- W_OF(cfg)
  p <- plots[[k]] + theme(plot.margin = margin(1.5, 1.5,
                          0.8 + target[["bottom"]] - geom[k, "bottom"],
                          0.5 + target[["left"]] - geom[k, "left"], "mm"))
  name <- sprintf("%s_%s_%gx%gmm%s", cfg$name, paste(cfg$groups, collapse = "_"), w, FIG_H, SUFFIX)
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = w, height = FIG_H, units = "mm",
         dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = w, height = FIG_H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
}
fwrite(rbindlist(stats_rows), file.path(OUT, "vivo_morphology_stats.csv"))
