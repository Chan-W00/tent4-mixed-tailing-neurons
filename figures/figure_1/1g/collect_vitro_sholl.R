# Build vitro_sholl_supernova.csv from the two Sholl workbooks.
# Source (read only): the user's two Google Sheets, one workbook per genotype, one sheet per neuron
#   WT     (Google Sheets export, not public)
#   dFLOX  (Google Sheets export, not public)
# downloaded as xlsx with  .../export?format=xlsx  and kept next to this script as
# vitro_sholl_WT.xlsx / vitro_sholl_dFLOX.xlsx (48 sheets each: WT_1..WT_48, FL_1..FL_48).
# Each sheet is 360 rows because the Sholl plugin appends an angular block underneath the profile,
# so the profile is the leading run of rows in which Radius strictly increases.
# Output: vitro_sholl_supernova.csv - a Prism-style table, one row per shell on a common grid,
# one column per neuron, 0 where a neuron's arbor no longer reaches.
# The workbooks were re-measured at 10 um on 2026-09-29 (they used to be 20 um up to 800 um); the
# grid is taken from the files themselves - the common step and the largest radius any neuron
# reaches - so the script does not have to be edited again if the spacing changes.
# Usage: Rscript collect_vitro_sholl.R [out.csv]      env: STEP, MAX (to force a grid)
suppressPackageStartupMessages({ library(readxl); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
DATA <- normalizePath(file.path(HERE, "..", "data"))   # archive path edit 2026-10-23: inputs and output in ../data
BOOKS <- list(WT = "vitro_sholl_WT.xlsx", FL = "vitro_sholl_dFLOX.xlsx")
args <- commandArgs(trailingOnly = TRUE)
OUT <- if (length(args) >= 1 && nzchar(args[1])) args[1] else file.path(HERE, "..", "_rebuild", "vitro_sholl_supernova.csv")   # archive 2026-10-23: output to _rebuild

profile <- function(file, sheet) {
  d <- suppressMessages(read_excel(file, sheet = sheet))
  r <- d[["Radius"]]
  keep <- c(TRUE, diff(r) > 0)            # the angular block breaks the increasing run
  keep[is.na(keep)] <- FALSE
  n <- which(!keep)[1] - 1
  if (is.na(n)) n <- length(r)
  data.table(radius = r[seq_len(n)], inters = d[["Inters."]][seq_len(n)])
}

cols <- list(); profs <- list()
for (g in names(BOOKS)) {
  f <- file.path(DATA, BOOKS[[g]])
  stopifnot(file.exists(f))
  sheets <- excel_sheets(f)
  cat(sprintf("%s: %d sheets\n", BOOKS[[g]], length(sheets)))
  for (s in sheets) profs[[s]] <- profile(f, s)
}
# the grid, read off the data: the step every neuron shares and the largest radius reached
steps <- unique(unlist(lapply(profs, function(p) diff(p$radius))))
STEP <- as.numeric(Sys.getenv("STEP", min(steps)))
MAX  <- as.numeric(Sys.getenv("MAX", max(vapply(profs, function(p) max(p$radius), 0))))
if (length(steps) > 1) warning("uneven shell spacing in the workbooks: ",
                               paste(sort(steps), collapse = ", "))
GRID <- seq(STEP, MAX, by = STEP)
cat(sprintf("grid: %g-%g um every %g um (%d shells)
", STEP, MAX, STEP, length(GRID)))
for (s in names(profs)) {
  v <- profs[[s]]$inters[match(GRID, profs[[s]]$radius)]
  v[is.na(v)] <- 0                        # beyond the arbor: no intersections, not missing
  cols[[s]] <- v
}
out <- data.table(Radius = GRID)
for (nm in names(cols)) out[[nm]] <- cols[[nm]]
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
fwrite(out, OUT)
cat(sprintf("wrote %d shells x %d neurons\n", nrow(out), ncol(out) - 1))
