# MEA of cultures treated with RG7834 (a TENT4A/B inhibitor) or DMSO, three network metrics,
# 30 x 30 mm each, drawn as grouped box plots to match the user's own version (2026-09-25).
# Inputs (read only, each a Prism zip): mea_inh_bf.prism, mea_inh_si.prism, mea_inh_wmfr.prism
#   Each is a GROUPED table (not XY): data/tables/<uid>/data.csv column 1 is the row title
#   (0, 4, 6 - days after treatment, drawn evenly spaced), then 14 y columns = two data sets of 7 replicate wells,
#   DMSO first then RG7834 (the order is in data/sheets/<uid>/sheet.json -> table.dataSets, and
#   replicatesCount = 7). Every well is 1.000 on day 0: the values are baseline-normalised, which
#   is why the day 0 box collapses to a line.
# Statistics: these files carry no analysis. Default TEST=mw - a Mann-Whitney test at each time
# point after baseline with a Sidak correction over those two comparisons, which is what the
# user's own figure shows. TEST=welch uses Welch's t instead. Note the rank test's floor: with
# 7 wells per group the smallest possible two-sided p is 2/choose(14,7) = 5.83e-4, so after the
# two-comparison correction it cannot go below 1.17e-3 - a perfectly separated comparison prints
# ** and never more. The two-way RM ANOVA (treatment x time) is written to the csv as well.
# Style: Arial 7 pt, 0.5 pt lines, black text and black box outlines, DMSO #E0E0E0,
# RG7834 #7B2CBF, the median line in green #00FF00 (a box plot shows the median, and green is
# the central line of every other panel), stars U+2731 over a bracket. LEGEND=1 adds a legend above the panel.
# Output: png (600 dpi), svg, pdf (PDF from the SVG) + mea_inh_stats.csv.
# Usage: Rscript mea_inh.R [width_mm] [height_mm]
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 30)[!is.na(c(args[1], 30))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
LEG_PT <- as.numeric(Sys.getenv("LEG_PT", "5.5"))   # legend text, smaller than the axes (user)
LEG_KEY <- as.numeric(Sys.getenv("LEG_KEY", "1.7")) # legend swatch, mm
# Inside the panel, two lines (user, 2026-09-26). Outside it would have to be one line: the row
# alignment reserves 3.54 mm above the panel for a one-line legend and a two-line one needs 5.97,
# which would take 2.43 mm of plot area off all eight panels of the row. LEG_OUT=1 puts it above.
LEG_OUT <- nzchar(Sys.getenv("LEG_OUT")) && Sys.getenv("LEG_OUT") != "0"
# Which panels carry a legend; the first one unless LEG_PANEL names others (comma separated).
# The active-electrode panel is a QC panel that stands on its own rather than beside the box
# plots, so it carries its own legend (user, 2026-09-29).
LEG_PANEL <- Sys.getenv("LEG_PANEL", "")
LEG_X <- as.numeric(Sys.getenv("LEG_X", "0.05"))    # inside legend, panel fraction from the left
LEG_Y <- as.numeric(Sys.getenv("LEG_Y", "0.99"))    # ... and from the bottom
LEG_GAP <- as.numeric(Sys.getenv("LEG_GAP", "0.7")) # gap between the two legend rows, mm
# gap between the legend box and the plot; the QC panel puts its legend above the panel, where a
# tight gap reads as one block (user, 2026-09-29)
LEG_PAD <- as.numeric(Sys.getenv("LEG_PAD", "0.8"))
# AE_PCT draws the QC panel as a percentage of the AE_MAX electrodes on a well, not as a count
AE_PCT <- nzchar(Sys.getenv("AE_PCT")) && Sys.getenv("AE_PCT") != "0"
AE_MAX <- as.numeric(Sys.getenv("AE_MAX", "16"))
# Rows in the legend. One line fits the 3.54 mm band the row alignment reserves above the panel;
# two lines need about 4.6 mm, so outside they make the band grow and every panel in the row
# loses that height. Inside the panel two lines cost nothing.
LEG_ROWS <- as.numeric(Sys.getenv("LEG_ROWS", if (nzchar(Sys.getenv("LEG_OUT")) && Sys.getenv("LEG_OUT") != "0") "1" else "2"))
STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
GROUPS <- c("DMSO", "RG7834")
FILL <- c(DMSO = "#E0E0E0", RG7834 = "#7B2CBF")   # as the user drew them
DOT_SIZE <- as.numeric(Sys.getenv("DOT_SIZE", "0.7"))   # geom = "dot" marker
MEDIAN <- "#00FF00"                               # the box's median line, in the green the
                                                  # other panels use for their central line (user)
# The x axis title is just "dpt", days post-treatment (user, 2026-09-25). "Days after treatment"
# is 22.93 mm at 7 pt and set the panel's width floor - it overran a 28 mm panel. Spell
# "days post-treatment (dpt)" out in the figure legend: dpt also reads as days
# post-transfection or post-transduction, which a culture experiment could be taken for.
# X_UNIT puts the unit on the ticks instead: last | all | none (default).
X_TITLE <- Sys.getenv("X_TITLE", "dpt")
X_UNIT <- Sys.getenv("X_UNIT", "none")
TEST <- Sys.getenv("TEST", "welch")               # welch (default) | mw
# The three panels are one row, so the legend is drawn on the first of them only; the other two
# keep the same empty band above the panel, so all three plot areas stay the same size (user).
LEGEND <- nzchar(Sys.getenv("LEGEND"))
SHOW_NS <- nzchar(Sys.getenv("SHOW_NS"))          # the user's own figure leaves ns unmarked
# The time points sit 1 apart. Box 0.30 with the two boxes 0.44 apart leaves 0.14 between
# them and 0.26 between days, so the pair reads as one day without the outlines touching - at the
# earlier 0.38/0.42 the gap was 0.04 and the two boxes ran into each other (user).
WIDTH <- as.numeric(Sys.getenv("BOX_W", "0.30"))
DODGE <- as.numeric(Sys.getenv("DODGE", "0.44"))
SUFFIX <- paste0(if (TEST != "welch") paste0("_", TEST) else "", if (LEGEND) "_legend" else "")

pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
stars <- function(p) vapply(p, function(q)
  if (q < 1e-4) "****" else if (q < 1e-3) "***" else if (q < 0.01) "**" else if (q < 0.05) "*" else "ns",
  character(1))
star_lab <- function(p) gsub("*", STAR, stars(p), fixed = TRUE)
x_labels <- function(days) {
  lab <- as.character(days)
  if (X_UNIT == "all") lab <- paste(lab, "dpt")
  else if (X_UNIT == "last") lab[length(lab)] <- paste(lab[length(lab)], "dpt")
  lab
}

read_mea <- function(file) {
  # ADJ mode (2026-10-15): baseline-adjusted LMM values in long format (time, well, group, value) from the
  # MEA packages (Desktop/MEA_*_package_claude/final_0-2-4-6dpt); the groups may differ in size (8 v 7)
  if (grepl("_long[.]csv$", file)) {
    x <- fread(if (file.exists(file)) file else file.path(HERE, file))
    return(x[, .(time = as.numeric(time), well = as.character(well), group = as.character(group),
                 value = as.numeric(value))])
  }
  # a plain CSV in the same layout is accepted too: the Z14 active-electrode numbers have no Prism
  # file, only the DIV17 auxiliary summary they were reconstructed from (see the csv's header)
  if (grepl("[.]csv$", file)) {
    raw <- suppressWarnings(fread(file.path(HERE, file), header = FALSE, na.strings = c("", "NA")))
    raw <- raw[rowSums(!is.na(raw)) > 0]
    tt <- as.numeric(raw[[1]]); m <- as.matrix(raw[, -1, with = FALSE])
    m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]
    reps <- ncol(m) / 2
    return(rbind(
      data.table(time = rep(tt, reps), well = rep(seq_len(reps), each = length(tt)),
                 group = GROUPS[1], value = as.vector(m[, seq_len(reps)])),
      data.table(time = rep(tt, reps), well = rep(reps + seq_len(reps), each = length(tt)),
                 group = GROUPS[2], value = as.vector(m[, reps + seq_len(reps)]))))
  }
  tmp <- file.path(tempdir(), sub("[.]prism$", "", basename(file)))
  unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
  unzip(file.path(HERE, file), exdir = tmp)
  sh <- list.files(file.path(tmp, "data", "sheets"), "sheet.json$", recursive = TRUE, full.names = TRUE)[1]
  txt <- paste(readLines(sh, warn = FALSE), collapse = " ")
  reps <- as.integer(sub('.*"replicatesCount"[^0-9]*([0-9]+).*', "\\1", txt))
  csv <- list.files(file.path(tmp, "data", "tables"), "data.csv$", recursive = TRUE, full.names = TRUE)[1]
  raw <- suppressWarnings(fread(csv, header = FALSE, na.strings = c("", "NA")))
  raw <- raw[rowSums(!is.na(raw)) > 0]
  tt <- as.numeric(raw[[1]]); m <- as.matrix(raw[, -1, with = FALSE])
  # mea_ative_electrode.prism carries an extra, empty y_single data set, so drop any column that
  # holds no numbers before splitting the rest into the DMSO block and the RG7834 block
  m <- m[, colSums(!is.na(m)) > 0, drop = FALSE]
  stopifnot(ncol(m) == 2 * reps)
  # Which block is which is NOT fixed: the data sets are written in the order sheet.json lists
  # them, and that order differs between files (in the Z14 set, bf has DMSO first while wmfr and
  # si have RG7834 first). Taking the blocks positionally would silently swap two of the three
  # panels, so the titles are read from the file and the blocks are named by them.
  ids <- regmatches(txt, gregexpr('[0-9A-F]{8}-[0-9A-F]{4}-[0-9A-F]{4}-[0-9A-F]{4}-[0-9A-F]{12}', txt))[[1]]
  title_of <- function(uid) {
    f <- file.path(tmp, "data", "sets", paste0(uid, ".json"))
    if (!file.exists(f)) return(NA_character_)
    j <- paste(readLines(f, warn = FALSE), collapse = " ")
    # the title is  "string" : "DMSO" ; the COLON is what tells it apart from "valueType":
    # "string", which appears earlier in the same file
    m <- regmatches(j, regexpr('"string"[[:space:]]*:[[:space:]]*"[^"]*"', j))
    if (!length(m)) return(NA_character_)
    sub('.*"([^"]*)"$', "\\1", m)
  }
  titles <- na.omit(vapply(unique(ids), title_of, ""))
  titles <- titles[nzchar(titles)]
  if (!is.null(TITLE_MAP) && all(titles %in% names(TITLE_MAP))) titles <- unname(TITLE_MAP[titles])
  if (length(titles) != 2 || !setequal(titles, GROUPS)) {
    warning(basename(file), ": data set titles are ", paste(titles, collapse = " / "),
            " but the panel expects ", paste(GROUPS, collapse = " / "),
            " - the blocks were taken in file order")
    titles <- GROUPS
  }
  rbind(data.table(time = rep(tt, reps), well = rep(seq_len(reps), each = length(tt)),
                   group = titles[1], value = as.vector(m[, seq_len(reps)])),
        data.table(time = rep(tt, reps), well = rep(reps + seq_len(reps), each = length(tt)),
                   group = titles[2], value = as.vector(m[, reps + seq_len(reps)])))
}

# y scales as the user drew them: the two rate metrics 0-11 with ticks every 5, the synchrony
# index on its own narrow range
# SET picks which experiment is drawn. The Z14 knockdown files were made from the inhibitor
# template and still carry "DMSO" / "RG7834" as their data set titles; whether those are the real
# group names there is not established, so they are drawn as stored and the names are printed.
SET <- Sys.getenv("SET", "inh")
# The Z14 knockdown files were made from the inhibitor template and still carry "DMSO" / "RG7834"
# as their data set titles. The groups are shCtrl and shZcchc14 (user, 2026-09-29); the control
# block is the one the template called DMSO. Renaming happens here, on the way in, so everything
# downstream - legend, statistics table, file names - uses the real names.
TITLE_MAP <- if (SET == "z14") c(DMSO = "shRNA-ctrl", RG7834 = "shZcchc14") else NULL
PREFIX <- if (SET == "z14") "mea_z14_kd_" else "mea_inh_"
TAG <- if (SET == "z14") "MEA_Z14KD" else "MEA_INH"
PANELS <- list(
  bf   = list(file = "mea_inh_bf.prism",   y = "BF (b.n.)",   name = "MEA_INH_BF",
              lim = c(0, 11.5),    breaks = seq(0, 10, 5)),
  # NBF replaces BF in the paper (user, 2026-10-15): BF tracks NBF (log r 0.81-0.99 across wells). No Prism
  # file - mea_inh_nbf.csv is built from the 260307 workbook (biological-well means, b.n. to DIV11, 7 vs 7).
  # Paper panels: LEGEND=1 PANELS_ONLY=nbf,wmfr,si BAR_F=0.7935715377310092 (the BF set's bracket height,
  # so WMFR/SI stay pixel-identical) ALIGN_LEFT=8.9000 ALIGN_BOTTOM=8.6600 ALIGN_TOP=1.5000
  nbf  = list(file = "mea_inh_nbf.csv",    y = "NBF (b.n.)",  name = "MEA_INH_NBF",
              lim = c(0, 11.5),    breaks = seq(0, 10, 5)),
  wmfr = list(file = "mea_inh_wmfr.prism", y = "WMFR (b.n.)", name = "MEA_INH_WMFR",
              lim = c(0, 11.5),    breaks = seq(0, 10, 5)),
  si   = list(file = "mea_inh_si.prism",   y = "SI (b.n.)",   name = "MEA_INH_SI",
              lim = c(0.855, 1.13), breaks = c(0.9, 1.0, 1.1)),
  # A recording-quality check, not a measurement of the cultures: every well has all 16 electrodes
  # active at every time point, in both treatments. The counts are raw, not baseline-normalised,
  # and they carry no variance at all - so the boxes collapse to a line at 16 and there is nothing
  # to test. The script prints no star where a comparison has no variance.
  # The y title is set by how tall the panel is: a rotated title may run into the margins above and
  # below but not off the device, so the most it can be is top_margin + FIG_H - x_axis_block. At
  # 20 mm tall that is 13.6 mm and "Active electrodes" (20.1 mm) is cut, so the title shortens.
  ae   = list(file = Sys.getenv("AE_FILE", "mea_ative_electrode.prism"),
              y = Sys.getenv("Y_AE", if (AE_PCT) "Active
electrodes (%)"
                                     else if (FIG_H >= 26) "Active electrodes" else "Electrodes"),
              name = "MEA_INH_ActiveElectrodes",
              pct = if (AE_PCT) AE_MAX else NULL,
              lim = if (AE_PCT) c(0, 125) else c(0, 20),
              breaks = if (AE_PCT) c(0, 50, 100) else c(0, 8, 16),
              geom = Sys.getenv("AE_GEOM", "bar"), show_ns = TRUE,
              bar_w = as.numeric(Sys.getenv("AE_BAR_W", "0.56")),
              dodge = as.numeric(Sys.getenv("AE_DODGE", "0.70")), x_exp = 0.04,
              bar_f = 0.85, baseline = FALSE, leg_out = TRUE))

if (SET == "z14") {
  GROUPS <- c("shRNA-ctrl", "shZcchc14")
  # the knockdown colour is open (user, 2026-09-29): purple already means the dCKO genotype and,
  # in the inhibitor panels, RG7834. KD_COL overrides it.
  FILL <- setNames(c(unname(FILL)[1], Sys.getenv("KD_COL", unname(FILL)[2])), GROUPS)
  PANELS <- PANELS[c("nbf", "bf", "wmfr", "si", "ae")]
  PANELS$nbf$file  <- "mea_z14_kd_nbf.csv"     # built from the 20260621 biological-n7 table (2026-10-15)
  PANELS$ae$file <- Sys.getenv("AE_FILE", "mea_z14_kd_active_electrode.csv")
  PANELS$bf$file   <- "mea_z14_kd_bf.prism"
  PANELS$wmfr$file <- "mea_z14_kd_wfmr.prism"     # the file is spelt wfmr, the metric is WMFR
  PANELS$si$file   <- "mea_z14_kd_si.prism"
  for (k in names(PANELS)) PANELS[[k]]$name <- sub("^MEA_INH", TAG, PANELS[[k]]$name)
}
# ADJ_DIR (2026-10-15, user: the main MEA figure = baseline-adjusted LMM values at 2/4/6 dpt, WMFR / NBF / SI,
# y title = the parameter only): each panel reads <ADJ_DIR>/<key>_long.csv and takes its per-day p values
# (LMM contrast, Kenward-Roger, Sidak over the days) from <key>_p.csv instead of running Welch here.
ADJ_DIR <- Sys.getenv("ADJ_DIR", "")
if (nzchar(ADJ_DIR)) {
  PANELS <- PANELS[c("wmfr", "nbf", "si")]
  for (k in names(PANELS)) {
    PANELS[[k]]$file  <- file.path(ADJ_DIR, paste0(k, "_long.csv"))
    PANELS[[k]]$pfile <- file.path(ADJ_DIR, paste0(k, "_p.csv"))
    PANELS[[k]]$y     <- c(wmfr = "WMFR", nbf = "NBF", si = "SI")[[k]]
    PANELS[[k]]$name  <- paste0(TAG, "_ADJ_", toupper(k))
    PANELS[[k]]$ref   <- 1          # dashed line at 1 = the average baseline level
  }
  PANELS$si$lim <- c(0.8, 1.2)      # adj SI reaches 1.13 (DMSO A8)
  PANELS$si$breaks <- c(0.9, 1.0, 1.1)
  # per-panel axis override, e.g. ADJ_LIM_WMFR="0,17.5" ADJ_BREAKS_WMFR="0,5,10,15" (the Z14 set on the DIV9
  # baseline reaches WMFR 13.9, above the 0-11.5 axis of the other panels)
  for (k in names(PANELS)) {
    lv <- Sys.getenv(paste0("ADJ_LIM_", toupper(k)), ""); bv <- Sys.getenv(paste0("ADJ_BREAKS_", toupper(k)), "")
    if (nzchar(lv)) PANELS[[k]]$lim <- as.numeric(strsplit(lv, ",")[[1]])
    if (nzchar(bv)) PANELS[[k]]$breaks <- as.numeric(strsplit(bv, ",")[[1]])
  }
}
# "Zcchc14" is a gene name, so it is set in italic while the "sh" prefix is not
LEG_LABS <- if (SET == "z14") {
  c(`shRNA-ctrl` = expression("shRNA-ctrl"), shZcchc14 = expression("sh" * italic("Zcchc14")))
} else setNames(GROUPS, GROUPS)
# PANELS_ONLY draws a subset. The active-electrode panel is a QC panel that does not belong to the
# box plots' figure row (user, 2026-09-29): keeping it in the row made every panel 2 mm shorter,
# because its legend sits above the panel and the row pads everyone to the tallest top.
ONLY <- strsplit(Sys.getenv("PANELS_ONLY", ""), "[,[:space:]]+")[[1]]
ONLY <- ONLY[nzchar(ONLY)]
if (length(ONLY)) PANELS <- PANELS[intersect(ONLY, names(PANELS))]
LEG_PANEL <- strsplit(LEG_PANEL, "[,[:space:]]+")[[1]]
LEG_PANEL <- LEG_PANEL[nzchar(LEG_PANEL)]
if (!length(LEG_PANEL)) LEG_PANEL <- names(PANELS)[1]
if ("ae" %in% names(PANELS)) LEG_PANEL <- union(LEG_PANEL, "ae")
stopifnot(all(LEG_PANEL %in% names(PANELS)))
stats_rows <- list(); plots <- list(); prep <- list()
for (k in names(PANELS)) {
  cfg <- PANELS[[k]]
  d <- read_mea(cfg$file)
  # a panel may report its counts as a percentage of the electrodes on a well (AE_PCT=1): the
  # values, the axis and the title all change together so they cannot drift apart
  if (!is.null(cfg$pct)) d[, value := value * 100 / cfg$pct]
  d[, `:=`(group = factor(group, GROUPS), well = factor(well))]
  s <- d[, .(n = .N, mean = mean(value), sem = sd(value) / sqrt(.N), median = median(value),
             q1 = quantile(value, 0.25), q3 = quantile(value, 0.75),
             lo = min(value), hi = max(value)), by = .(time, group)][order(time, group)]

  # Two-way repeated-measures ANOVA, treatment between wells and day within well, run on the days
  # after baseline only: every well is exactly 1.000 on day 0 by construction, so that row carries
  # no variance and would only inflate the day effect. The interaction is the panel's actual claim
  # - the drug bends the trajectory - and goes in the figure legend.
  t0 <- min(d$time)
  dd <- d[time != t0]; dd[, tf := factor(time)]
  if (var(dd$value) == 0) {
    p_grp <- p_time <- p_int <- NA_real_
  } else {
    fit <- summary(aov(value ~ group * tf + Error(well / tf), data = dd))
    p_grp <- fit[["Error: well"]][[1]][["Pr(>F)"]][1]
    p_time <- fit[["Error: well:tf"]][[1]][["Pr(>F)"]][1]
    p_int <- fit[["Error: well:tf"]][[1]][["Pr(>F)"]][2]
  }
  # a comparison with no variance at all (the active-electrode counts) has no test: p stays NA and
  # the panel draws neither a star nor a bracket
  safe <- function(f, a, b) if (var(c(a, b)) == 0) NA_real_ else suppressWarnings(f(a, b)$p.value)
  # Day 0 is the baseline the rate metrics are normalised to, so it carries no comparison there.
  # The QC counts are raw, not normalised, so day 0 is an ordinary time point for them and gets a
  # bracket like the others (cfg$baseline = FALSE).
  BASE <- is.null(cfg$baseline) || isTRUE(cfg$baseline)
  per <- d[if (BASE) time != t0 else rep(TRUE, .N), .(
    welch = safe(t.test, value[group == GROUPS[1]], value[group == GROUPS[2]]),
    mw = safe(wilcox.test, value[group == GROUPS[1]], value[group == GROUPS[2]])),
    by = time]
  per[, raw := if (TEST == "welch") welch else mw]
  per[, p := 1 - (1 - raw)^.N]                 # Sidak over the comparisons that are drawn
  if (!is.null(cfg$pfile)) {                   # ADJ: the model's per-day contrasts, already Sidak-corrected
    pf <- fread(cfg$pfile)
    per <- data.table(time = pf$time, welch = NA_real_, mw = NA_real_, raw = pf$p, p = pf$p)
    p_grp <- p_time <- p_int <- NA_real_
  }
  # A comparison whose values are all identical (the active-electrode counts) has no test to run,
  # but it is not silence either: the two groups are the same to the last digit, so the bracket
  # says ns and the legend states that no test was performed because the values did not vary.
  per[is.na(p), p := 1]
  cat(sprintf("%-5s RM ANOVA: treatment p = %.3g, time p = %.3g, interaction p = %.3g\n",
              k, p_grp, p_time, p_int))
  for (i in seq_len(nrow(per)))
    cat(sprintf("      day %g: %s %.3f±%.3f vs %s %.3f±%.3f | MW %.3g, Welch %.3g -> %s + Sidak = %.3g %s\n",
                per$time[i], GROUPS[1], s[time == per$time[i] & group == GROUPS[1], mean],
                s[time == per$time[i] & group == GROUPS[1], sem],
                GROUPS[2], s[time == per$time[i] & group == GROUPS[2], mean],
                s[time == per$time[i] & group == GROUPS[2], sem],
                per$mw[i], per$welch[i], TEST, per$p[i], stars(per$p[i])))
  stats_rows[[k]] <- data.table(panel = cfg$name, s,
                                anova_treatment_p = p_grp, anova_time_p = p_time,
                                anova_interaction_p = p_int,
                                mannwhitney_p = per$mw[match(s$time, per$time)],
                                welch_p = per$welch[match(s$time, per$time)],
                                test_used = TEST, sidak_p = per$p[match(s$time, per$time)])

  # the three recordings are spaced evenly, not by the day they fall on (user): the x position is
  # the rank of the time point and the tick keeps the day as its label
  days <- sort(unique(s$time))
  s[, xpos := match(time, days)]
  br <- merge(s[, .(y = max(hi), xpos = xpos[1]), by = time], per, by = "time")
  # ns is left unmarked in the measurement panels (user), but on the QC panel "no change" IS the
  # result, so that panel asks for it with show_ns
  if (!(SHOW_NS || isTRUE(cfg$show_ns))) br <- br[stars(p) != "ns"]
  prep[[k]] <- list(cfg = cfg, s = s, br = br, days = days, d = d)
}

# Every bracket sits at one height, the same fraction of the panel in every panel, so the
# statistics line up across the row on the page (user). The fraction is set by whichever panel has
# the tallest whisker, and every panel then uses it. Panels that draw no bracket at all - the
# active-electrode check, whose counts have no variance - are left out of that maximum, or their
# boxes, which run to the top of their own axis, would push everyone else's stars off the panel.
withbr <- Filter(function(z) nrow(z$br) > 0 && is.null(z$cfg$bar_f), prep)
# The bracket height is taken from the tallest whisker in THIS set, so two sets drawn separately
# land at different heights. BAR_F pins it, which is what to use when two sets have to look like
# one row (the inhibitor set sits at 0.794).
# withbr is empty when the only panel drawn sets its own bar_f (the QC panel does), and max() of
# nothing is -Inf with a warning; the value is unused then, so fall back quietly
BAR_F <- if (!length(withbr)) NA_real_ else
  max(vapply(withbr, function(z)
    (max(z$s$hi) - z$cfg$lim[1]) / diff(z$cfg$lim), numeric(1))) +
    as.numeric(Sys.getenv("BAR_GAP", "0.055"))
BAR_F <- as.numeric(Sys.getenv("BAR_F", BAR_F))
cat(sprintf("stat brackets at %.1f%% of the panel height in every panel\n", BAR_F * 100))

for (k in names(prep)) {
  cfg <- prep[[k]]$cfg; s <- prep[[k]]$s; br <- prep[[k]]$br; days <- prep[[k]]$days
  span <- diff(cfg$lim)
  BOX <- is.null(cfg$geom) || cfg$geom == "box"
  DOT <- !is.null(cfg$geom) && cfg$geom == "dot"
  BOX <- BOX && !DOT
  # the QC panel is drawn in the tone of the Figure S1 qPCR panels (user): their bar width 0.30
  # with the two bars 0.40 apart, which is a tighter pair than the box panels' 0.44
  X_EXP_HERE <- as.numeric(Sys.getenv("X_EXP",
                  if (is.null(cfg$x_exp)) "0.12" else as.character(cfg$x_exp)))
  W_HERE <- if (is.null(cfg$bar_w)) WIDTH else cfg$bar_w
  D_HERE <- if (is.null(cfg$dodge)) DODGE else cfg$dodge
  # a panel on a scale of its own - the QC counts, which fill their axis - sets its own bracket
  # height with bar_f instead of taking the row's common one
  f_here <- if (is.null(cfg$bar_f)) BAR_F else cfg$bar_f
  # The box panels park their legend in the panel's empty top-left corner. The QC panel has no
  # empty corner - its bars fill the axis and its three brackets run right across the top - so it
  # puts the legend above the panel instead (user, 2026-09-29).
  LEG_OUT_HERE <- if (is.null(cfg$leg_out)) LEG_OUT else cfg$leg_out
  LEG_ROWS_HERE <- if (LEG_OUT_HERE) as.numeric(Sys.getenv("LEG_ROWS_OUT", "1")) else LEG_ROWS   # LEG_ROWS_OUT=2: two-line legend above the panel (long sh labels at 21.8 mm)
  br[, `:=`(ybar = cfg$lim[1] + span * f_here, ystar = cfg$lim[1] + span * f_here)]
  # position_dodge(width = d) puts the two elements' centres at +-d/4, not +-d/2 - the bracket
  # used to be drawn at d/2 and so was twice as wide as the pair it marks. BR_SPAN picks what it
  # spans now: "centre" joins the two element centres, "edge" runs from the outer edge of one to
  # the outer edge of the other, which is wider and carries a group of four stars better.
  off <- switch(Sys.getenv("BR_SPAN", "centre"),
                edge = (D_HERE + W_HERE) / 4,
                D_HERE / 4)
  # A QC panel is drawn as bars, not boxes (user): the point is that every well sat at the full 16
  # electrodes in both treatments and never moved, and a box plot of constant data is a bare line
  # that reads as missing data rather than as a flat result.
  p <- ggplot(s, aes(xpos, group = interaction(time, group), fill = group)) +
    (if (!is.null(cfg$ref)) geom_hline(yintercept = cfg$ref, linetype = "22", colour = "#B3B3B3",
                                       linewidth = lw(0.35)) else NULL) +
    (if (BOX) geom_boxplot(aes(lower = q1, upper = q3, middle = median, ymin = lo, ymax = hi),
                 stat = "identity", width = WIDTH, position = position_dodge(width = DODGE),
                 linewidth = lw(LINE_PT), colour = "black",
                 # the legend key is a plain outlined swatch; the default draws a whole little box
                 # plot with whiskers, which is busy at 7 pt
                 key_glyph = "polygon",
                 # geom_boxplot draws its median at fatten x the outline - 1.0 pt by default, which
                 # is wider than the green line laid over it and left a black fringe above and
                 # below (user spotted it). fatten = 1 makes it 0.5 pt, fully covered.
                 fatten = 1)
     else if (DOT) geom_blank()
     else geom_col(aes(y = mean), width = W_HERE, position = position_dodge(width = D_HERE),
                   linewidth = lw(LINE_PT), colour = "black", key_glyph = "polygon")) +
    # geom = "dot": one dot per well. Every well here sits at the same value, so a swarm would be
    # a single row; the dots are spread sideways by well so all seven are visible instead of one
    # on top of six.
    (if (DOT) {
       dd <- copy(prep[[k]]$d)
       dd[, xpos := match(time, days)]
       dd[, rank := rank(well, ties.method = "first"), by = .(time, group)]
       n_w <- dd[, .N, by = .(time, group)][, max(N)]
       # the seven dots must stay inside their own half of the pair: the two group centres are
       # only D_HERE/2 apart, so a spread of W_HERE (the bar width) merged them into one row
       spread <- as.numeric(Sys.getenv("DOT_SPREAD", D_HERE / 2 * 0.6))
       dd[, x := xpos + (as.numeric(factor(group, GROUPS)) - 1.5) * D_HERE / 2 +
            (rank - (n_w + 1) / 2) * (spread / max(n_w - 1, 1))]
       list(geom_point(data = dd, aes(x, value, fill = group), inherit.aes = FALSE,
                       shape = 21, colour = "black", size = DOT_SIZE, stroke = lw(LINE_PT) * 0.7,
                       key_glyph = "polygon"))
     } else NULL) +
    # the box keeps the median a box plot is meant to show; it is redrawn in the green the other
    # panels use for their central line (user). Full box width, so it covers the black one
    # underneath - geom_boxplot cannot colour its middle line apart from the outline.
    (if (BOX) geom_errorbar(aes(ymin = median, ymax = median), width = WIDTH,
                  position = position_dodge(width = DODGE),
                  linewidth = lw(LINE_PT * 1.6), colour = MEDIAN)
     else geom_blank()) +
    geom_segment(data = br, aes(x = xpos - off, xend = xpos + off, y = ybar, yend = ybar),
                 inherit.aes = FALSE, linewidth = lw(LINE_PT), colour = "black") +
    geom_text(data = br, aes(xpos, ystar, label = star_lab(p)), inherit.aes = FALSE,
              vjust = -0.25, colour = "black", size = pt(STAR_PT),
              family = ifelse(stars(br$p) == "ns", FONT, STAR_FONT)) +
    scale_fill_manual(values = FILL, name = NULL, labels = LEG_LABS,
                      guide = guide_legend(nrow = LEG_ROWS_HERE, byrow = TRUE)) +
    scale_x_continuous(breaks = seq_along(days), labels = x_labels(days),
                       expand = expansion(mult = 0.15)) +
    scale_y_continuous(limits = cfg$lim, breaks = cfg$breaks, expand = c(0, 0)) +
    # CLIP_OFF=1: let the stat labels run above the panel into the gap under the legend. At 20 mm
    # tall the QC panel's bracket sits 1.2 mm under the top of the axis and a 6 pt "ns" needs 2.6,
    # so with clipping on its top half was cut off (2026-09-30).
    (if (nzchar(Sys.getenv("CLIP_OFF")) && Sys.getenv("CLIP_OFF") != "0")
       coord_cartesian(clip = "off") else NULL) +
    # NULL, not "": an empty string still reserves the title's height in the gtable
    labs(x = if (nzchar(X_TITLE)) X_TITLE else NULL, y = cfg$y) +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(text = element_text(colour = "black"),
          axis.text = element_text(size = FONT_PT, colour = "black"),
          axis.title = element_text(size = FONT_PT, colour = "black", lineheight = 0.95),
          axis.title.y = element_text(margin = margin(r = 0.5, unit = "mm")),
          axis.title.x = element_text(margin = margin(t = 0.5, unit = "mm")),
          axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          legend.position = if (!(LEGEND && k %in% LEG_PANEL)) "none"
                            else if (LEG_OUT_HERE) "top" else "inside",
          # inside: two lines in the panel's empty top-left corner, so the legend costs no height
          # at all and the three plot areas are the same size without a reserved band (user).
          # outside (LEG_OUT=1): the top guide box sits in the panel's own gtable cell, so
          # "center" centres the legend on the x axis rather than on the figure.
          legend.position.inside = c(LEG_X, LEG_Y), legend.justification.inside = c(0, 1),
          legend.justification = "center",
          # LEG_LOC=plot centres the top legend on the whole figure instead of the panel - at 21.8 mm
          # the one-line "DMSO / RG7834" legend is wider than the panel and ran off the right edge
          legend.location = Sys.getenv("LEG_LOC", "panel"),
          legend.key.spacing.x = if (nzchar(Sys.getenv("LEG_SPACE_X"))) unit(as.numeric(Sys.getenv("LEG_SPACE_X")), "mm"),
          legend.direction = if (LEG_ROWS_HERE > 1) "vertical" else "horizontal",
          legend.text = element_text(size = LEG_PT, colour = "black",
                                     margin = margin(l = 0.4, unit = "mm")),
          legend.key.size = unit(LEG_KEY, "mm"), legend.margin = margin(0, 0, 0, 0),
          legend.key.spacing.y = unit(LEG_GAP, "mm"),
          legend.box.spacing = unit(LEG_PAD, "mm"), legend.background = element_blank(),
          plot.margin = margin(1, 1.5, 0.8, 0.5, "mm"))
  plots[[k]] <- p
}

# ---- one row: every panel gets its y axis and x axis in the same place (user) ----
fixed_mm <- function(p, w) {
  ragg::agg_png(tempfile(fileext = ".png"), width = w, height = FIG_H, units = "mm", res = 600)
  on.exit(dev.off())
  g <- suppressWarnings(ggplotGrob(p)); pl <- g$layout[g$layout$name == "panel", ]
  c(left = sum(grid::convertWidth(g$widths[seq_len(pl$l - 1)], "mm", valueOnly = TRUE)),
    bottom = sum(grid::convertHeight(g$heights[seq(pl$b + 1, length(g$heights))], "mm", valueOnly = TRUE)),
    # everything above the panel - on the panel that carries the legend this includes it, and the
    # other panels are padded to match so the three plot areas are identical
    top = sum(grid::convertHeight(g$heights[seq_len(pl$t - 1)], "mm", valueOnly = TRUE)))
}
geom <- t(sapply(names(plots), function(k) fixed_mm(plots[[k]], FIG_W)))
# ALIGN_LEFT / ALIGN_BOTTOM / ALIGN_TOP let a driver hold these panels to a row shared with another script
# (row_align_row2.R does it with the behaviour panels); GEOM_ONLY=1 prints the numbers and stops.
ext_mm <- function(v, d) { x <- suppressWarnings(as.numeric(Sys.getenv(v, ""))); if (is.na(x)) d else max(d, x) }
target <- c(left = ext_mm("ALIGN_LEFT", max(geom[, "left"])),
            bottom = ext_mm("ALIGN_BOTTOM", max(geom[, "bottom"])),
            top = ext_mm("ALIGN_TOP", max(geom[, "top"])))
cat(sprintf("panel left %.2f mm, x axis %.2f mm from the bottom, %.2f mm above (common)\n",
            target[["left"]], target[["bottom"]], target[["top"]]))
if (nzchar(Sys.getenv("GEOM_ONLY"))) quit(save = "no")

for (k in names(plots)) {
  cfg <- PANELS[[k]]
  p <- plots[[k]] + theme(plot.margin = margin(1 + target[["top"]] - geom[k, "top"], 1.5,
                          0.8 + target[["bottom"]] - geom[k, "bottom"],
                          0.5 + target[["left"]] - geom[k, "left"], "mm"))
  name <- sprintf("%s_%s_%s_%gx%gmm%s", cfg$name, GROUPS[1], GROUPS[2], FIG_W, FIG_H, SUFFIX)
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(HERE, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(HERE, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm",
         dpi = 600, bg = "white", device = ragg::agg_png)
  ggsave(file.path(HERE, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(HERE, "svg", paste0(name, ".svg")), file.path(HERE, "pdf", paste0(name, ".pdf")))
}
fwrite(rbindlist(stats_rows), file.path(HERE, "mea_inh_stats.csv"))
