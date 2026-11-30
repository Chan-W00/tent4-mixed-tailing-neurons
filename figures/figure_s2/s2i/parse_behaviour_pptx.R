# Reads the tables of a collaborator's 2026-11-08 behaviour-control deck (data/behaviour_controls_2026-11-08.pptx,
# byte copy of "behaviour_controls.pptx", md5 2402ab1fd8640f9d5352254f5f5c8ac3) and writes data/behaviour_tidy.csv:
# assay, group, mouse, time_s, value. Nothing is typed by hand; each slide is recognised by its title.
#   ymaze_entries   "Spontaneous alternation – arm entry"   Ctrl/KO 1-10 (same mouse order as the alternation Prism sheet)
#   ymaze_distance  "Spontaneous alternation – Movement"    m (unit confirmed by the collaborator, 2026-11-09)
#   cfc_test        "CFC-Day1"                               test-day freezing %, 0.5 s bout (WT1-9, KO1-10)
#   cfc_baseline    "CFC-Baseline (before shock)"            pre-shock freezing %, 0.5 s bout
#   cfc_curve       "CFC-Learning curve (0.5 bout)"          training freezing %, 30 s bins, WT 9 / KO 10 columns
# Usage: Rscript parse_behaviour_pptx.R
suppressPackageStartupMessages({ library(data.table); library(xml2) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
PPTX <- file.path(HERE, "..", "data", "behaviour_controls_2026-11-08.pptx")
stopifnot(unname(tools::md5sum(PPTX)) == "2402ab1fd8640f9d5352254f5f5c8ac3")
tmp <- file.path(tempdir(), "behaviour_pptx"); unlink(tmp, recursive = TRUE); unzip(PPTX, exdir = tmp)
ns <- c(a = "http://schemas.openxmlformats.org/drawingml/2006/main")
slides <- list.files(file.path(tmp, "ppt", "slides"), "^slide[0-9]+[.]xml$", full.names = TRUE)
read_slide <- function(f) {
  x <- read_xml(f)
  tbl <- xml_find_all(x, ".//a:tbl", ns); stopifnot(length(tbl) == 1)
  rows <- lapply(xml_find_all(tbl, ".//a:tr", ns), function(tr)
    vapply(xml_find_all(tr, "./a:tc", ns), function(tc)
      paste(xml_text(xml_find_all(tc, ".//a:t", ns)), collapse = ""), ""))
  # the title is the text outside the table that names the assay
  txt <- xml_text(xml_find_all(x, ".//p:sp//a:t", c(ns, p = "http://schemas.openxmlformats.org/presentationml/2006/main")))
  list(title = paste(txt, collapse = " "), rows = rows)
}
S <- lapply(slides, read_slide); titles <- vapply(S, `[[`, "", "title")
get <- function(pat) { i <- grep(pat, titles, fixed = TRUE); stopifnot(length(i) == 1); S[[i]]$rows }
num <- function(v) as.numeric(v)
out <- list()
# Ctrl / KO columns, mouse number in column 1
two_col <- function(rows, assay) {
  h <- rows[[1]]; stopifnot(identical(h[2:3], c("Ctrl", "KO")))
  r <- rows[-1]; m <- num(vapply(r, `[`, "", 1))
  rbind(data.table(assay, group = "WT",   mouse = m, time_s = NA_real_, value = num(vapply(r, `[`, "", 2))),
        data.table(assay, group = "dCKO", mouse = m, time_s = NA_real_, value = num(vapply(r, `[`, "", 3))))
}
out$entries  <- two_col(get("arm entry"), "ymaze_entries")
out$distance <- two_col(get("Movement"), "ymaze_distance")
# label / value pairs: WT<n>_Day1 v  |  KO<n>_Day1 v
pairs <- function(rows, assay) {
  cells <- unlist(rows); i <- grep("^(WT|KO)[0-9]+_Day1$", cells)
  data.table(assay, group = ifelse(startsWith(cells[i], "WT"), "WT", "dCKO"),
             mouse = num(regmatches(cells[i], regexpr("[0-9]+", cells[i]))), time_s = NA_real_, value = num(cells[i + 1]))
}
out$test     <- pairs(get("CFC-Day1"), "cfc_test")
out$baseline <- pairs(get("CFC-Baseline"), "cfc_baseline")
# learning curve: header row names WT and KO above their column blocks; a blank column separates them
cr <- get("Learning curve"); h <- cr[[1]]; wt0 <- which(h == "WT"); ko0 <- which(h == "KO")
body <- cr[-1]; body <- body[nzchar(vapply(body, `[`, "", 1)) & grepl("^[0-9]+$", vapply(body, `[`, "", 1))]
cols <- function(from, to) seq(from, to)[vapply(seq(from, to), function(j) all(nzchar(vapply(body, `[`, "", j))), TRUE)]
wt_c <- cols(wt0, ko0 - 1); ko_c <- cols(ko0, length(h))
stopifnot(length(wt_c) == 9, length(ko_c) == 10)
out$curve <- rbindlist(lapply(body, function(r) rbind(
  data.table(assay = "cfc_curve", group = "WT",   mouse = seq_along(wt_c), time_s = num(r[1]), value = num(r[wt_c])),
  data.table(assay = "cfc_curve", group = "dCKO", mouse = seq_along(ko_c), time_s = num(r[1]), value = num(r[ko_c])))))
d <- rbindlist(out); stopifnot(!anyNA(d$value), !anyNA(d$mouse))
print(d[, .(n = .N, mean = round(mean(value), 2)), by = .(assay, group)])
fwrite(d, file.path(HERE, "..", "data", "behaviour_tidy.csv"))
