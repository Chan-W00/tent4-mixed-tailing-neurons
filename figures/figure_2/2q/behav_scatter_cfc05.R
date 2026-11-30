# ===== Behaviour_controls_claude copy (2026-11-09) =====================================================
# Copy of Desktop/Prism_claude/behav_scatter.R that draws the CFC test panel (Figure 2, CFC freezing) from
# the 0.5 s-bout re-score instead of the 1 s values in cfc_freezing.prism. User ruling 2026-11-09: every CFC
# panel uses the 0.5 s bout (a collaborator re-scored the whole session at 0.5 s; the 1 s values were the
# original panel). Source: ../data/behaviour_tidy.csv, assay cfc_test, written by parse_behaviour_pptx.R from his deck.
# The Prism sheet is still read, only to prove the two tables list the same mice in the same order
# (equal n, within-group r >= 0.95, every mouse 0.5 s >= 1 s) before the 0.5 s values replace it.
# Changes from the Desktop original are the lines marked [cfc05] plus HERE -> OUT for the outputs.
# Usage: PANELS_ONLY=cfc Rscript behav_scatter_cfc05.R
# =======================================================================================================
# Behaviour of Tent4a/b dCKO mice, WT vs dCKO, five tests, 20 x 28 mm each - the same panel as the
# morphology and mEPSC scatters, so they can share a figure row.
# Inputs (read only, each a Prism zip):
#   cfc_freezing.prism, epm_open_arm.prism, open_field_center_time.prism,
#   open_field_distance.prism, ymaze_spontaneous_alternation.prism
# Each file holds the same three tables: the data sheet (2 numeric columns, one mouse per row),
# the analysis's own copy of the data (3 columns: the two groups AS ANALYSED plus the confidence
# interval), and the result sheet (text).
#
# Which copy is drawn: the data sheet, i.e. every mouse that was run. This matters only for
# epm_open_arm.prism, where the stored analysis had dropped one WT mouse (83.315) and so reports
# n = 9, t(17) = 7.829; every mouse was meant to be included there (user, 2026-09-25 - CFC is the
# one test with 9 WT mice, and that is in its data sheet too), so the t test is recomputed on all
# 10 and the panel says 4.9e-7 -> 9.5e-5, still ****. PRISM_N=1 reproduces Prism's exclusion
# instead. Whenever the drawn n differs from the n Prism stored, the script says so.
#
# Statistics: unpaired t test with Welch's correction (user, 2026-09-25). The Prism sheets ran
# Student's t, but two of the five have unequal variances by the F test Prism itself prints -
# CFC freezing p = 0.019 (SD ratio 2.4) and open-field distance p = 0.012 (2.5) - so Welch is the
# right variant, and where the variances are equal it gives all but the same p (Y-maze 0.0114 ->
# 0.0115). The only star that changes is CFC, **** -> ***. STUDENT=1 reproduces the Prism value,
# which the csv carries in every case alongside Welch and Mann-Whitney.
# TEST=mw switches the stars to Mann-Whitney. Worth knowing when reading these panels: the EPM WT
# values are not normal (Shapiro p = 0.003, the 83.3 mouse the Prism analysis had dropped) and the
# open-field centre times are right-skewed in both groups (0.037 / 0.010). Neither changes a
# conclusion - EPM is significant under every test, centre time under none.
# Style: Arial 7 pt, 0.5 pt lines, WT #E0E0E0, dCKO #7B2CBF (genotype colours), every dot a mouse,
# mean +- SEM with black bars and the mean line in green #00FF00, stars U+2731 (ns printed as "ns").
# Output: png (600 dpi), svg, pdf (PDF from the SVG) + behav_stats.csv.
# Usage: Rscript behav_scatter.R [width_mm] [height_mm]
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
PRISM_DIR <- Sys.getenv("PRISM_DIR", "DATA_ROOT/external/prism")   # [cfc05] the .prism files
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, ".."))                             # [cfc05] png/ svg/ pdf/ stats/
TIDY <- Sys.getenv("TIDY_CSV", file.path(HERE, "..", "data", "behaviour_tidy.csv"))  # [cfc05] 0.5 s values
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 20)[!is.na(c(args[1], 20))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
GROUPS <- c("WT", "dCKO")
FILL <- c(WT = "#E0E0E0", dCKO = "#7B2CBF")      # genotype colours (fixed)
LINE <- c(WT = "#9E9E9E", dCKO = "#7B2CBF")      # dot outline: WT grey, dCKO purple
MEAN <- "#00FF00"                                # the green mean line (user)
BAR <- "black"
DOT_STYLE <- Sys.getenv("DOT_STYLE", "alpha")    # alpha (default) | solid | hollow | flat
DOT_ALPHA <- as.numeric(Sys.getenv("DOT_ALPHA", "0.55"))
FLAT <- DOT_STYLE == "flat"
SUFFIX <- switch(DOT_STYLE, hollow = "_hollow", flat = "_flat", solid = "_solid", "")
# PRISM_N=1 draws the values Prism analysed instead of every mouse in the data sheet (epm only)
PRISM_N <- nzchar(Sys.getenv("PRISM_N")); if (PRISM_N) SUFFIX <- paste0(SUFFIX, "_prismN")
STUDENT <- nzchar(Sys.getenv("STUDENT")); if (STUDENT) SUFFIX <- paste0(SUFFIX, "_student")

pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)

# deterministic beeswarm, identical to morphology_scatter.R / mepsc_scatter.R
swarm <- function(v, ytop, half = as.numeric(Sys.getenv("HALF", "0.26")),
                  dot_mm = as.numeric(Sys.getenv("DOT_MM", "0.9")), panel_mm = 21) {
  br <- seq(0, ytop, by = ytop * dot_mm / panel_mm)
  idx <- findInterval(v, br, rightmost.closed = TRUE)
  k <- max(table(idx))
  step <- if (k > 1) half / ((k - 1) / 2) else 0
  place <- function(n, flip) { p <- seq_len(n) - (n + 1) / 2; p[order(abs(p), if (flip) p else -p)] }
  off <- numeric(length(v))
  for (b in unique(idx)) {
    i <- which(idx == b); i <- i[order(v[i])]
    off[i] <- place(length(i), b %% 2 == 0) * step
  }
  off
}

# ---- read a Prism archive: the data sheet, the analysed copy and the stated result ----
read_prism <- function(file) {
  tmp <- file.path(tempdir(), sub("[.]prism$", "", basename(file)))
  unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
  unzip(file.path(PRISM_DIR, file), exdir = tmp)   # [cfc05]
  sheet <- NULL; analysed <- NULL; res <- NULL
  for (f in list.files(file.path(tmp, "data", "tables"), "data.csv$", recursive = TRUE, full.names = TRUE)) {
    x <- suppressWarnings(fread(f, header = FALSE, na.strings = c("", "NA")))
    if (is.character(x[[1]])) { if (any(x[[1]] == "P value", na.rm = TRUE)) res <- x }
    else if (ncol(x) == 2) sheet <- x
    else if (ncol(x) == 3) analysed <- x       # groups as analysed + the confidence interval
  }
  stopifnot(!is.null(sheet))
  pick <- function(x) list(a = x[[1]][!is.na(x[[1]])], b = x[[2]][!is.na(x[[2]])])
  # what the result sheet says the analysis used
  say <- function(k) { i <- grep(k, res[[1]], fixed = TRUE); if (length(i)) as.numeric(res[[2]][i[1]]) else NA_real_ }
  n_a <- say("Sample size, column A"); n_b <- say("Sample size, column B")
  p_txt <- res[[2]][which(res[[1]] == "P value")[1]]
  p_prism <- suppressWarnings(as.numeric(sub("^<", "", p_txt)))
  cand <- list(sheet = pick(sheet)); if (!is.null(analysed)) cand$analysed <- pick(analysed)
  use <- if (PRISM_N && !is.null(analysed)) "analysed" else "sheet"
  dropped <- setdiff(cand$sheet$a, if (!is.null(analysed)) cand$analysed$a else cand$sheet$a)
  # a file without an analysis sheet (nest_building.prism) returns nothing for these; keep them
  # length 1 or the whole row silently drops out of behav_stats.csv when rbindlist runs
  one <- function(x, empty = NA_real_) if (length(x) == 1) x else empty
  list(a = cand[[use]]$a, b = cand[[use]]$b, use = use, dropped = dropped,
       n_a = one(n_a), n_b = one(n_b), p_prism = one(p_prism),
       p_lt = one(grepl("^<", p_txt), FALSE))
}

# A rotated y title is NOT confined to the panel: it is centred on the panel and may run into the
# margins above and below, so what limits it is the device height. Centred at top_margin +
# panel/2, the tallest title that still fits is top_margin + FIG_H - x_axis_block, i.e.
# 1.5 + H - 8.66. At H = 28 that is 20.84 mm: "Open arm time (%)" (20.81) cleared it by 0.03 mm
# while "Distance moved (m)" (22.93) was cut at the top - which is why only one panel clipped.
# At H = 30 the limit is 22.84 and both fit, so the panels are 30 mm tall and keep the full
# wording. Y_EPM / Y_DIST override the titles if a shorter one is ever needed.
PANELS <- list(
  cfc      = list(file = "cfc_freezing.prism",                  y = "Freezing (%)",
                  name = "CFC_Freezing"),
  epm      = list(file = "epm_open_arm.prism",                  y = Sys.getenv("Y_EPM", "Open arm time (%)"),
                  name = "EPM_OpenArm"),
  of_time  = list(file = "open_field_center_time.prism",        y = "Center time (s)",
                  name = "OF_CenterTime"),
  # open_field_distance.prism holds EthoVision cm / 1000 (units of 10 m), not m: 13.5381 in the
  # sheet is 13,538 cm = 135.4 m over the 30-min session (the EthoVision export, the EthoVision export directory,
  # sums to 13,538.1 cm for that mouse, and all 20 mice match the sheet to 5 decimals). A mean of
  # 6.48 m would be 0.36 cm/s; 64.8 m is 3.6 cm/s. scale = 10 turns the sheet into m (user,
  # 2026-09-29, protocol confirmed 30 min). Scaling leaves every p value unchanged.
  of_dist  = list(file = "open_field_distance.prism",           y = Sys.getenv("Y_DIST", "Distance (m)"),
                  name = "OF_Distance", scale = 10),
  ymaze    = list(file = "ymaze_spontaneous_alternation.prism", y = "Alternation (%)",
                  name = "Ymaze_Alternation"),
  # Nest building is a 0-5 ordinal score, not a measurement: 17 of 20 WT mice sit on the 5 ceiling
  # and 15 of 20 dCKO on the 0 floor, and normality is rejected outright (Shapiro 9.5e-8 / 7.1e-7).
  # A t test on that is not defensible, so this panel carries Mann-Whitney whatever TEST says.
  nest     = list(file = "nest_building.prism", y = "Nest score",
                  name = "Nest_Building", test = "mw", y_breaks = 0:5,
                  half = 0.17, dot_mm = 0.7))
# PANELS_ONLY draws a subset (comma separated), so one panel can be re-rendered on its own
ONLY <- strsplit(Sys.getenv("PANELS_ONLY", ""), "[,[:space:]]+")[[1]]
ONLY <- ONLY[nzchar(ONLY)]
if (length(ONLY)) PANELS <- PANELS[intersect(ONLY, names(PANELS))]

stats_rows <- list(); plots <- list()
for (k in names(PANELS)) {
  cfg <- PANELS[[k]]
  got <- read_prism(cfg$file)
  if (k == "cfc") {                                    # [cfc05] swap in the 0.5 s-bout values
    o <- fread(TIDY)[assay == "cfc_test"]
    a05 <- o[group == "WT"][order(mouse), value]; b05 <- o[group == "dCKO"][order(mouse), value]
    # order guard: within-group r (a pooled r would pass a within-group shuffle) and a shorter
    # bout can only add freezing, so every mouse must score at least its 1 s value
    stopifnot(length(a05) == length(got$a), length(b05) == length(got$b))
    r <- c(WT = cor(got$a, a05), dCKO = cor(got$b, b05))
    stopifnot(all(r >= 0.95), all(c(a05, b05) >= c(got$a, got$b)))
    message(sprintf("cfc: 1 s Prism sheet -> 0.5 s re-score, same mice (within-group r WT %.3f, dCKO %.3f; every mouse 0.5 s >= 1 s)", r[1], r[2]))
    got$a <- a05; got$b <- b05; got$p_prism <- NA_real_   # Prism's stored p belongs to the 1 s values
  }
  d <- data.table(group = factor(rep(GROUPS, c(length(got$a), length(got$b))), GROUPS),
                  value = c(got$a, got$b) * (if (!is.null(cfg$scale)) cfg$scale else 1))
  DOT_FILL <- switch(DOT_STYLE, alpha = scales::alpha(FILL, DOT_ALPHA),
                     hollow = setNames(c(NA, NA), GROUPS),
                     flat = scales::alpha(FILL, DOT_ALPHA), FILL)
  EDGE <- if (FLAT) scales::alpha(FILL, DOT_ALPHA) else LINE
  tt <- t.test(value ~ group, data = d, var.equal = STUDENT)   # Welch unless STUDENT=1
  st <- t.test(value ~ group, data = d, var.equal = TRUE)      # what the Prism sheets ran
  fv <- var.test(value ~ group, data = d)                      # the variance check Prism prints
  mw <- suppressWarnings(wilcox.test(value ~ group, data = d))
  summ <- d[, .(n = .N, mean = mean(value), sem = sd(value) / sqrt(.N), median = median(value),
                q1 = quantile(value, 0.25), q3 = quantile(value, 0.75)), by = group][order(group)]
  use_test <- if (!is.null(cfg$test)) cfg$test else Sys.getenv("TEST")
  p_show <- if (identical(use_test, "mw")) mw$p.value else tt$p.value
  # the panel must state a test run on the mice it draws; where that is not the analysis Prism
  # stored, say which mice Prism had left out rather than letting the two quietly disagree
  same_n <- summ$n[1] == got$n_a && summ$n[2] == got$n_b
  # the check is against Student, the test the Prism sheets ran, whatever variant is drawn
  # nest_building.prism carries no analysis sheet, so there is no stored p to check against
  has_prism <- length(got$p_prism) == 1 && !is.na(got$p_prism)
  ok <- !has_prism ||
    (if (got$p_lt) st$p.value < got$p_prism else abs(st$p.value - got$p_prism) < 5e-4)
  if (!ok && same_n)
    warning(sprintf("%s: recomputed Student p = %.4g but Prism stored %s%.4g on the same n",
                    k, st$p.value, ifelse(got$p_lt, "<", ""), got$p_prism))
  cat(sprintf("%-8s [%s] WT n=%2d %.2f±%.2f | dCKO n=%2d %.2f±%.2f | t(%.2f) = %.3f, %s p = %.4g | Student %.4g | MW %.3g | F test of variances p = %.3f%s\n",
              k, got$use, summ$n[1], summ$mean[1], summ$sem[1], summ$n[2], summ$mean[2], summ$sem[2],
              tt$parameter, abs(tt$statistic), if (STUDENT) "Student" else "Welch",
              tt$p.value, st$p.value, mw$p.value, fv$p.value,
              if (same_n || !has_prism) "" else sprintf("  <- Prism ran n = %g/%g (p %s%.4g), leaving out WT %s",
                                          got$n_a, got$n_b, ifelse(got$p_lt, "<", ""), got$p_prism,
                                          paste(got$dropped, collapse = ", "))))
  stats_rows[[k]] <- data.table(panel = cfg$name, source = got$use, group = summ$group, n = summ$n,
                                mean = summ$mean, sem = summ$sem, median = summ$median,
                                q1 = summ$q1, q3 = summ$q3, t = abs(tt$statistic), df = tt$parameter,
                                # what the panel's stars stand for: Mann-Whitney where the panel
                                # asks for it (nest building), else Welch / Student. Until
                                # 2026-09-29 this said welch and gave the t-test p for every row,
                                # nest included, although its panel showed Mann-Whitney
                                test_drawn = if (identical(use_test, "mw")) "mannwhitney" else if (STUDENT) "student" else "welch",
                                drawn_p = p_show,
                                welch_p = if (STUDENT) NA_real_ else tt$p.value,
                                student_p = st$p.value, prism_p = got$p_prism,
                                variance_F_p = fv$p.value,
                                shapiro_wt = shapiro.test(d[group == GROUPS[1], value])$p.value,
                                shapiro_ko = shapiro.test(d[group == GROUPS[2], value])$p.value,
                                mannwhitney_p = mw$p.value,
                                prism_n_a = got$n_a, prism_n_b = got$n_b,
                                left_out_by_prism = paste(got$dropped, collapse = ", "))

  top <- max(d$value); bar_y <- top * 1.10
  # a panel may tighten its own swarm; the settled panels must keep their geometry, so this is
  # per panel and not a global env (17 tied dots in one nest-score row are far wider than usual)
  d[, xpos := as.numeric(group) + swarm(value, top * 1.25,
        half = if (!is.null(cfg$half)) cfg$half else as.numeric(Sys.getenv("HALF", "0.26")),
        dot_mm = if (!is.null(cfg$dot_mm)) cfg$dot_mm else as.numeric(Sys.getenv("DOT_MM", "0.9"))),
     by = group]
  summ[, xpos := as.numeric(group)]
  p <- ggplot(d, aes(xpos, value)) +
    geom_point(aes(fill = group, colour = group), shape = if (FLAT) 16 else 21,
               size = as.numeric(Sys.getenv("DOT", "0.6")), stroke = if (FLAT) 0 else lw(0.35)) +
    geom_errorbar(data = summ, aes(xpos, ymin = mean - sem, ymax = mean + sem), inherit.aes = FALSE,
                  width = 0.28, linewidth = lw(LINE_PT), colour = BAR) +
    geom_errorbar(data = summ, aes(xpos, ymin = mean, ymax = mean), inherit.aes = FALSE,
                  width = 0.44, linewidth = lw(LINE_PT * 2), colour = MEAN) +
    annotate("segment", x = 1, xend = 2, y = bar_y, yend = bar_y, linewidth = lw(LINE_PT)) +
    annotate("text", x = 1.5, y = bar_y, label = star_lab(p_show), vjust = -0.3,
             family = if (stars(p_show) == "ns") FONT else STAR_FONT,
             size = pt(STAR_PT), colour = "black") +
    scale_fill_manual(values = DOT_FILL, na.value = NA, guide = "none") +
    scale_colour_manual(values = EDGE, na.value = NA, guide = "none") +
    scale_x_continuous(breaks = 1:2, labels = GROUPS, limits = c(0.45, 2.55), expand = c(0, 0)) +
    # a bounded score gets its own axis: 0-5 with integer ticks, not the data-driven range that
    # would run the axis past the top of the scale
    (if (!is.null(cfg$y_breaks))
       # 15 of 20 dCKO mice score 0, so that row sits ON the axis and the dots are cut in half;
       # a little room below 0 shows them whole
       scale_y_continuous(limits = c(-top * 0.04, top * 1.25), breaks = cfg$y_breaks,
                          expand = c(0, 0))
     else scale_y_continuous(limits = c(0, top * 1.25), expand = c(0, 0))) +
    labs(x = NULL, y = cfg$y) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
          axis.text.x = element_text(size = FONT_PT, colour = "black", angle = 45, hjust = 1, vjust = 1),
          axis.title.y = element_text(size = FONT_PT, colour = "black", lineheight = 0.95,
                                      margin = margin(r = 0.5, unit = "mm")),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          plot.margin = margin(1.5, 1.5, 0.8, 0.5, "mm"))
  plots[[k]] <- p
}

# ---- one row: every panel gets its y axis and x axis in the same place (user) ----
fixed_mm <- function(p, w) {
  ragg::agg_png(tempfile(fileext = ".png"), width = w, height = FIG_H, units = "mm", res = 600)
  on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  c(left = sum(grid::convertWidth(g$widths[seq_len(pl$l - 1)], "mm", valueOnly = TRUE)),
    bottom = sum(grid::convertHeight(g$heights[seq(pl$b + 1, length(g$heights))], "mm", valueOnly = TRUE)),
    top = sum(grid::convertHeight(g$heights[seq_len(pl$t - 1)], "mm", valueOnly = TRUE)))
}
geom <- t(sapply(names(plots), function(k) fixed_mm(plots[[k]], FIG_W)))
# ALIGN_LEFT / ALIGN_BOTTOM / ALIGN_TOP let a driver hold these panels to a row shared with another script
# (row_align_row2.R does it with the MEA panels); GEOM_ONLY=1 prints the numbers and stops.
ext_mm <- function(v, d) { x <- suppressWarnings(as.numeric(Sys.getenv(v, ""))); if (is.na(x)) d else max(d, x) }
target <- c(left = ext_mm("ALIGN_LEFT", max(geom[, "left"])),
            bottom = ext_mm("ALIGN_BOTTOM", max(geom[, "bottom"])),
            top = ext_mm("ALIGN_TOP", max(geom[, "top"])))
cat(sprintf("panel left %.2f mm, x axis %.2f mm from the bottom, %.2f mm above (common)\n",
            target[["left"]], target[["bottom"]], target[["top"]]))
if (nzchar(Sys.getenv("GEOM_ONLY"))) quit(save = "no")

for (k in names(plots)) {
  cfg <- PANELS[[k]]
  p <- plots[[k]] + theme(plot.margin = margin(1.5 + target[["top"]] - geom[k, "top"], 1.5,
                          0.8 + target[["bottom"]] - geom[k, "bottom"],
                          0.5 + target[["left"]] - geom[k, "left"], "mm"))
  name <- sprintf("%s_0.5sBout_WT_dCKO_%gx%gmm%s", cfg$name, FIG_W, FIG_H, SUFFIX)   # [cfc05]
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
         dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
}
dir.create(file.path(OUT, "stats"), showWarnings = FALSE)
fwrite(rbindlist(stats_rows), file.path(OUT, "stats", "cfc_test_0.5s_behav_stats.csv"))   # [cfc05]
