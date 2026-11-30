# Figure 1K statistics as printed in the legend/manuscript (user decision 2026-10-21, changelog):
# two-sided Welch t test per spine class (Total, Necked, Stubby), Holm correction over the 3 classes.
# Reads the same Prism grouped table as spine_scatter.R (../data/vitro_spine.prism; 3 classes x
# WT / dFLOX x 28 segments). Writes ../stats/spine_welch_holm.csv.
# spine_scatter.R itself still computes Student t + Holm-Sidak (the Prism sheet's test) to place the
# stars; the stars are identical under both tests (***, **, **).
suppressPackageStartupMessages(library(data.table))
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
PRISM <- file.path(HERE, "..", "data", "vitro_spine.prism")
GROUPS <- c("WT", "dFLOX")
tmp <- file.path(tempdir(), "spine_wh"); unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE)
unzip(PRISM, exdir = tmp)
raw <- NULL
for (f in list.files(file.path(tmp, "data", "tables"), "data.csv$", recursive = TRUE, full.names = TRUE)) {
  x <- suppressWarnings(fread(f, header = FALSE, na.strings = c("", "NA")))
  if (ncol(x) > 10 && is.character(x[[1]])) raw <- x
}
stopifnot(!is.null(raw))
CLASS <- raw[[1]]; vals <- as.matrix(raw[, -1, with = FALSE]); REP <- ncol(vals) / 2
d <- rbindlist(lapply(seq_along(CLASS), function(i) rbind(
  data.table(class = CLASS[i], group = GROUPS[1], value = vals[i, seq_len(REP)]),
  data.table(class = CLASS[i], group = GROUPS[2], value = vals[i, REP + seq_len(REP)]))))[!is.na(value)]
res <- d[, {
  s <- split(value, factor(group, GROUPS)); r <- t.test(s[[1]], s[[2]])   # Welch (var.equal = FALSE), two-sided
  .(n_WT = length(s[[1]]), n_dFLOX = length(s[[2]]),
    mean_WT = mean(s[[1]]), sem_WT = sd(s[[1]]) / sqrt(length(s[[1]])),
    mean_dFLOX = mean(s[[2]]), sem_dFLOX = sd(s[[2]]) / sqrt(length(s[[2]])),
    diff_WT_minus_dFLOX = mean(s[[1]]) - mean(s[[2]]), ci95_low = r$conf.int[1], ci95_high = r$conf.int[2],
    ratio_dFLOX_over_WT = mean(s[[2]]) / mean(s[[1]]),
    welch_t = unname(r$statistic), welch_df = unname(r$parameter), p_raw = r$p.value)
}, by = class]
res[, p_holm := p.adjust(p_raw, "holm")]
res[, stars := fifelse(p_holm < 1e-4, "****", fifelse(p_holm < 1e-3, "***", fifelse(p_holm < 0.01, "**", fifelse(p_holm < 0.05, "*", "ns"))))]
res[, test := "two-sided Welch t test per class, Holm over 3 classes"]
print(res)
fwrite(res, file.path(OUT, "spine_welch_holm.csv"))
