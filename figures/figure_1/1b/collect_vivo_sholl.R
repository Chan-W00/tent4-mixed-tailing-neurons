# Build vivo_sholl_supernova.csv from the two Sholl workbooks (2026-09-24 re-trace).
# Source (read only): the user's two Google Sheets, one workbook per genotype, one sheet per neuron
#   WT    (Google Sheets export, not public)
#   dCKO  (Google Sheets export, not public)
# downloaded as xlsx with  .../export?format=xlsx  and kept in ../raw/sholl_sheets/ as
# vivo_sholl_WT.xlsx / vivo_sholl_dCKO.xlsx (13 and 17 sheets: WT_1..WT_13, dCKO_1..dCKO_17).
# These replace the numbers in vivo_sholl.prism: same 30 neurons, but every one of them was
# re-traced, so no column of the new table matches the old file.
# Unlike the in vitro workbooks these sheets carry the profile alone with no angular block
# underneath, but the leading-increasing-run rule is kept so both collectors read the same way.
# Note: in vivo_sholl_WT.xlsx the "Inters. (Polyn. Fit)" column is missing while its header is not,
# so every column after "Length" is shifted one to the left in that workbook. Radius and Inters. -
# the only two columns used here - sit before the shift and are correct in both workbooks.
# Output: vivo_sholl_supernova.csv - a Prism-style table, one row per shell on a common 10 um grid
# (10-600 um), one column per neuron, 0 where a neuron's arbor no longer reaches.
# Usage: Rscript collect_vivo_sholl.R
suppressPackageStartupMessages({ library(readxl); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
DATA <- normalizePath(file.path(HERE, "..", "data"))   # archive path edit 2026-10-23: inputs and output in ../data
BOOKS <- list(WT = "vivo_sholl_WT.xlsx", dCKO = "vivo_sholl_dCKO.xlsx")
GRID <- seq(10, 600, by = 10)

profile <- function(file, sheet) {
  d <- suppressMessages(read_excel(file, sheet = sheet))
  r <- d[["Radius"]]
  keep <- c(TRUE, diff(r) > 0)            # an angular block, if any, breaks the increasing run
  keep[is.na(keep)] <- FALSE
  n <- which(!keep)[1] - 1
  if (is.na(n)) n <- length(r)
  data.table(radius = r[seq_len(n)], inters = d[["Inters."]][seq_len(n)])
}

cols <- list()
for (g in names(BOOKS)) {
  f <- file.path(DATA, BOOKS[[g]])
  stopifnot(file.exists(f))
  sheets <- excel_sheets(f)
  cat(sprintf("%s: %d sheets\n", BOOKS[[g]], length(sheets)))
  for (s in sheets) {
    p <- profile(f, s)
    stopifnot(all(p$radius %in% GRID))    # the grid must cover every shell that was measured
    v <- p$inters[match(GRID, p$radius)]
    v[is.na(v)] <- 0                      # beyond the arbor: no intersections, not missing
    cols[[s]] <- v
  }
}
out <- data.table(Radius = GRID)
for (nm in names(cols)) out[[nm]] <- cols[[nm]]
fwrite(out, file.path(OUT, "vivo_sholl_supernova.csv"))
cat(sprintf("wrote %d shells x %d neurons\n", nrow(out), ncol(out) - 1))
