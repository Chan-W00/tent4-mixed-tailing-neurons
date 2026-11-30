# NeuN counting, WT vs dCKO: one panel, every imaged stack a ring and every mouse a filled dot, in
# the layout of the puncta panel ([[puncta-panel-synbot]]) because the data are nested the same way
# - many fields inside a few animals, and the animal is the experimental unit.
#
# Inputs (read only, the user's counting output in Downloads):
#   NeuN_Hoechst_analysis_ready.csv    101 stacks: group, animal, section, roi, stack, count,
#                                      Hoechst_count, NeuN_positive_fraction
#   NeuN_neuronal_density_LMM_stats.csv  the LMM the panel's p value comes from; nothing is
#                                      recomputed here, and the file's own singular_fit flag is
#                                      carried into the console output because it matters (below).
#
# What the panel can and cannot say:
#   - **n = 2 mice per group.** Four animals in total. With two points per group the animal-level
#     mean has one degree of freedom, so the error bars are not an estimate of anything stable and
#     no animal-level test is worth running.
#   - The supplied LMM is **singular** (`singular_fit = TRUE`): with 4 animals and three nested
#     random effects (animal, section, roi) at least one variance collapsed to zero, so its
#     standard error and p value are optimistic. The panel prints the p as given and says "ns",
#     which is the honest reading either way, but the number should not be quoted as if the model
#     had converged cleanly.
#   - `count` is cells per imaged field, not a density: no area is recorded in the table, so the
#     axis says "per field" rather than per mm^2. METRIC=fraction draws NeuN+/Hoechst instead,
#     which is unit-free and does not depend on field size.
# Style: Arial 7 pt, 0.5 pt lines, WT #E0E0E0, dCKO #7B2CBF, green mean of the animal means.
# Output: png (600 dpi), svg, pdf + neun_density_stats.csv
# Usage: Rscript neun_density.R [width_mm] [height_mm]   env: METRIC (count|fraction), SRC, NS_P
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
HERE_S <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
SRC <- Sys.getenv("SRC", file.path(HERE_S, "..", "data"))   # archive path 2026-10-23
OUT <- Sys.getenv("OUT_DIR", file.path(HERE_S, "..", "_rebuild"))   # outputs: <panel>/_rebuild (archive 2026-10-23); was the script folder
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 20)[!is.na(c(args[1], 20))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"
METRIC <- Sys.getenv("METRIC", "count")
NS_P <- !identical(Sys.getenv("NS_P"), "0")
# the puncta panel's presentation (user, 2026-09-29): a legend above the panel whose key is the
# filled animal dot, so the reader is told what the two symbol sizes mean
LEGEND <- !identical(Sys.getenv("LEGEND"), "0")
# base margins; the alignment can only ADD to these, so they start small enough that the target
# geometry is reachable
MARG_T <- as.numeric(Sys.getenv("MARG_T", "0.5"))
MARG_B <- as.numeric(Sys.getenv("MARG_B", "0.5"))
MARG_L <- as.numeric(Sys.getenv("MARG_L", "0.5"))
# the panel is meant to sit in the behaviour row, so it takes the same measured geometry
ALIGN <- c(left = suppressWarnings(as.numeric(Sys.getenv("ALIGN_LEFT", NA))),
           bottom = suppressWarnings(as.numeric(Sys.getenv("ALIGN_BOTTOM", NA))),
           top = suppressWarnings(as.numeric(Sys.getenv("ALIGN_TOP", NA))))
GROUPS <- c("WT", "dCKO")
FILL <- c(WT = "#E0E0E0", dCKO = "#7B2CBF")
LINE <- c(WT = "#9E9E9E", dCKO = "#7B2CBF")
MEAN <- "#00FF00"
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (is.na(p)) "" else if (p < 1e-4) "****" else if (p < 1e-3) "***" else
  if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) {
  s <- stars(p)
  if (s == "ns" && NS_P) sprintf("p = %s", formatC(p, format = "g", digits = 2))
  else gsub("*", STAR, s, fixed = TRUE)
}

raw <- fread(file.path(SRC, "NeuN_Hoechst_analysis_ready.csv"))
raw[, group := factor(group, GROUPS)]
raw[, value := if (METRIC == "fraction") NeuN_positive_fraction else count]
stopifnot(nrow(raw) > 0, !anyNA(raw$value))
lmm <- fread(file.path(SRC, "NeuN_neuronal_density_LMM_stats.csv"))

mouse <- raw[, .(value = mean(value), n_fields = .N), by = .(group, animal)]
setorder(mouse, group, animal)
summ <- mouse[, .(n_mice = .N, mean = mean(value), sem = sd(value) / sqrt(.N)), by = group]
cat(sprintf("%d fields in %d animals | %s\n", nrow(raw), nrow(mouse),
            paste(sprintf("%s n=%d mean %.3f", summ$group, summ$n_mice, summ$mean), collapse = " | ")))
print(mouse, row.names = FALSE)
p_show <- lmm$p_value[1]
cat(sprintf("LMM as supplied: estimate %.3f +- %.3f, chisq %.3f, p = %.4g%s\n",
            lmm$estimate_dCKO_vs_WT[1], lmm$standard_error[1], lmm$likelihood_ratio_chisq[1],
            p_show, if (isTRUE(as.logical(lmm$singular_fit[1]))) "   <- SINGULAR FIT" else ""))
if (min(summ$n_mice) < 3)
  cat(sprintf("note: only %d animals per group - the animal-level error bar has %d d.f.\n",
              min(summ$n_mice), min(summ$n_mice) - 1))
fwrite(mouse, file.path(OUT, "neun_density_stats.csv"))

# deterministic sideways spread, the puncta panel's scheme: fields fan out around the mouse dot
raw[, x := as.numeric(group)]
raw[, x := x + (rank(paste(animal, section, roi, stack), ties.method = "first") -
                (.N + 1) / 2) * (0.34 / max(.N - 1, 1)), by = group]
mouse[, x := as.numeric(group) + (seq_len(.N) - (.N + 1) / 2) * 0.16, by = group]

lim <- range(c(raw$value, 0))
top <- lim[2] * 1.28
bar_y <- lim[2] * 1.08
build <- function(pad = c(left = 0, bottom = 0, top = 0)) ggplot() +
  geom_point(data = raw, aes(x, value, colour = group), shape = 1, size = 0.35,
             stroke = lw(0.2)) +
  geom_point(data = mouse, aes(x, value, fill = group), shape = 21, colour = "black",
             size = 0.9, stroke = lw(0.4), show.legend = LEGEND) +
  geom_errorbar(data = summ, aes(x = as.numeric(group), ymin = mean - sem, ymax = mean + sem),
                width = 0.28, linewidth = lw(LINE_PT), colour = "black") +
  geom_errorbar(data = summ, aes(x = as.numeric(group), ymin = mean, ymax = mean),
                width = 0.44, linewidth = lw(LINE_PT * 2), colour = MEAN) +
  annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
  annotate("text", x = 1.5, y = bar_y, label = star_lab(p_show), vjust = -0.3,
           size = pt(STAR_PT), colour = "black",
           family = if (grepl(STAR, star_lab(p_show), fixed = TRUE)) STAR_FONT else FONT) +
  scale_colour_manual(values = LINE, guide = "none") +
  scale_fill_manual(values = FILL, name = NULL,
                    guide = if (LEGEND) guide_legend(override.aes = list(size = 1.1)) else "none") +
  scale_x_continuous(breaks = 1:2, labels = GROUPS, limits = c(0.45, 2.55), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, top), breaks = scales::breaks_pretty(3), expand = c(0, 0)) +
  labs(x = NULL, y = Sys.getenv("Y_TITLE",
         if (METRIC == "fraction") "NeuN+ fraction" else "NeuN+ per field")) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text.x = element_text(size = FONT_PT, colour = "black", angle = 45,
                                   hjust = 1, vjust = 1),
        axis.text.y = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(size = FONT_PT, colour = "black",
                                    margin = margin(r = 0.5, unit = "mm")),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        legend.position = if (LEGEND) "top" else "none",
        legend.justification = "center", legend.direction = "horizontal",
        legend.text = element_text(size = FONT_PT, colour = "black",
                                   margin = margin(l = 0.4, unit = "mm")),
        legend.background = element_blank(), legend.margin = margin(0, 0, 0.5, 0, "mm"),
        legend.key.width = unit(2.2, "mm"), legend.key.height = unit(2.4, "mm"),
        legend.key.spacing.x = unit(1.2, "mm"), legend.box.spacing = unit(0.8, "mm"),
        plot.margin = margin(MARG_T + pad[["top"]], 1.5, MARG_B + pad[["bottom"]],
                             MARG_L + pad[["left"]], "mm"))

measure <- function(pp) {
  ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = FIG_H, units = "mm", res = 600)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(pp))
  ly <- g$layout[g$layout$name == "panel", ]
  fx <- function(u) { u <- u[grid::unitType(u) != "null"]
                      if (!length(u)) 0 else sum(grid::convertUnit(u, "mm", valueOnly = TRUE)) }
  c(left = fx(g$widths[seq_len(ly$l - 1)]), bottom = fx(g$heights[-seq_len(ly$b)]),
    top = fx(g$heights[seq_len(ly$t - 1)]))
}
geo <- measure(build())
cat(sprintf("measured: left %.2f, bottom %.2f, top %.2f mm
", geo[["left"]], geo[["bottom"]], geo[["top"]]))
target <- geo
for (k in names(ALIGN)) if (!is.na(ALIGN[[k]])) target[[k]] <- ALIGN[[k]]
pad <- pmax(target - geo, 0)
if (any(target - geo < -0.01))
  warning("the panel does not fit the requested geometry: ",
          paste(sprintf("%s %.2f", names(geo), target - geo), collapse = ", "))
p <- build(pad)
cat(sprintf("panel left %.2f mm, x axis %.2f mm from the bottom, %.2f mm above
",
            target[["left"]], target[["bottom"]], target[["top"]]))
# GEOM_ONLY: the row driver's measuring pass wants the geometry, not the files
if (nzchar(Sys.getenv("GEOM_ONLY"))) quit(save = "no")

name <- sprintf("NeuN_%s_WT_dCKO_%gx%gmm", if (METRIC == "fraction") "fraction" else "density",
                FIG_W, FIG_H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H,
       units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H,
       units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
cat(sprintf("wrote %s\n", name))
