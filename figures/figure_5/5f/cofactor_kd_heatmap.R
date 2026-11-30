# Cofactor knockdown screen: do the Tent4a/b dCKO-down anchor genes move when a candidate cofactor
# is knocked down?  One row per shRNA, one column per anchor gene, in the layout of
# brain_anchor_heatmap.R ([[anchor-genes]]).  The leading single-column block is the knocked-down
# gene itself, so the knock-down efficiency is read off the same heatmap as its consequences.
#
# Sources (read only):
#   P  Documents/Backup files/Desktop/AAV KD.prism
#         "Cofactor KD Screening - RNA level" - the one table that carries gene names for all five
#         knockdowns.  Its shZcchc14 column and its two "INH Screening" sheets are superseded
#         (user, 2026-09-29) and are not read.
#   B  Documents/Backup files/Desktop/Cofactor KD screening project.xlsx
#         per-KD detail sheets ("Elavl1" = an earlier shElavl1 round, "Cpeb1", "RG7834") + "Sheet2"
#   C  shared/Cofactor_qPCR.xlsx     detail sheets for the later shElavl1 and shFmr1
#   A  Downloads/Cofactor_qPCR_heatmap_input.xlsx   a compiled copy of C (not read; see below)
#   R  Desktop/z2_kd_mpn_rs/z2_kd_mpn_tri_rs_GRCm39.csv, Desktop/z14_kd_mpn_rs/z14_kd_mpn_tri_rs_GRCm39.csv
#         shZcchc2 / shZcchc14 bulk RNA-seq of primary neurons (DESeq2, 3 vs 3; added 2026-10-01).
#         These two rows are RNA-SEQ: Log2FC is DESeq2's, the stars are on padj (as the dCKO row of
#         the brain heatmap), and the rows carry a dark border (#616161) - no gap (user: tell the
#         methods apart by the border only). They measure every anchor gene, Acap3 and Shank3 too.
#   S  cofactor_sheet_2026-10-01_v2.csv - the user's Google Sheet "Cofactor_dCKO-down_screening"
#         (CFX exports with P values, saved verbatim; v2 = the user's corrected version of the same
#         day, v1 kept beside it as the record). S IS THE SOURCE OF TRUTH for every cell it holds.
#
# 2026-10-01 update from S (user: "I gave you the statistics too"; "Cpeb1 has no duplicate"):
#   * shSamd4a / shSamd4b come entirely from S: expression, p values, the hairpins' own knock-down
#     (Samd4a 0.462, Samd4b 0.242) and Tsc1. In v1 S held shSamd4a Clstn1 and Thra twice; the user
#     deleted the second runs (1.071, 1.249) in v2, so the cells are now 0.823 and 1.084 - which
#     also means these two cells no longer match the old Prism table.
#   * shCpeb1: every cell S holds comes from S - the knock-down in neurons (0.061, p 1e-6, replacing
#     the N2A 48-hpt stand-in 0.298; CPEB1_N2A=1 brings that back), Clstn1, Kctd13, Thra (1.646,
#     p 5e-4, replacing the detail sheet's 1.482) and Tbp. The detail sheet of B only fills the
#     shCpeb1 genes S does not have (Ddn, Git1, Kifc2, Ncdn, Ppp1r9b, Psd) - so that row mixes two
#     sources, and B's Thra was a different run from S's.
#   * if S ever holds one gene twice with different values the script stops rather than choose.
#
# Which source wins, and why:
#   * shElavl1 and shFmr1 come from the DETAIL sheets of C - the only round that measured all 18
#     anchor genes, with p values.  Never from the Compiled sheet of A: its own "Source check" tab
#     records that Compiled has Git1/shFmr1 as 0.6049 (p 0.133) where the detail sheet says 0.95506
#     (p 0.412).
#   * shCpeb1 comes from the "Cpeb1" detail sheet of B, which has p values and matches the Prism
#     table to the last digit (cofactor_prism_check.R).
#   * shSamd4a and shSamd4b: until 2026-10-01 they existed only as expression + error bars in the
#     Prism table (no p values, no KD efficiency). They now come from S - see above.
#   * The "Elavl1" sheet of B (shElavl1_M1) is an EARLIER, different round: Ddn is 2.71 there and
#     4.49 in C.  The Prism screening table was compiled from that round, so its shElavl1 column
#     is M1 - which is why shElavl1 is taken from C instead, and why the Samd4 rows and the
#     shElavl1 row are NOT from the same round.  ROWS=...,shElavl1_M1 draws the M1 round too.
#   * Acap3 and Shank3 are anchor genes that no cofactor experiment measured at all.
#   * AAV KD.prism also holds a one-way ANOVA across the five knockdown columns.  It compares the
#     knockdowns with each other, not with the control, and it includes the superseded shZcchc14
#     column, so it is not drawn here.
# Style: Arial 7 pt, 0.5 pt lines, all text black; gene names italic, "KD target" upright
# ([[gene-names-italic]]); stars shrink to fit their cell; png (600 dpi) + svg + pdf.
# Usage: Rscript cofactor_kd_heatmap.R [width_mm] [height_mm]
#   env: ROWS (comma list), PAL (viridis|rdbu|house|pb|puor|tealmag), LIM (auto|sym|a,b), CELL_H, SELF (0 drops the
#        KD-efficiency column), CPEB1_N2A (1 uses the old N2A shCpeb1 efficiency), OUT
suppressPackageStartupMessages({ library(readxl); library(data.table); library(ggplot2) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(HERE, "read_prism_cofactor.R"))
source(file.path(HERE, "read_cpeb1_efficiency.R"))
OUT <- Sys.getenv("OUT", HERE)
FB <- "DATA_ROOT/inputs/Documents/Backup files/Desktop/Cofactor KD screening project.xlsx"
FC <- "DATA_ROOT/inputs/shared/Cofactor_qPCR.xlsx"
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- if (length(args) >= 1 && !is.na(args[1])) args[1] else 95
FIG_H <- if (length(args) >= 2 && !is.na(args[2])) args[2] else 32
FONT <- "Arial"; FONT_PT <- 7; LEGEND_PT <- 6; GENE_PT <- 7; STAR_PT <- 6; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"
CELL_H <- as.numeric(Sys.getenv("CELL_H", "3.6"))
PAL <- Sys.getenv("PAL", "viridis")
LIM <- Sys.getenv("LIM", "sym")
SELF_ON <- !identical(Sys.getenv("SELF"), "0")
# the shCpeb1 KD-efficiency cell comes from the neuron measurement in S; CPEB1_N2A=1 uses the old
# N2A 48-hpt stand-in instead
CPEB1_N2A <- identical(Sys.getenv("CPEB1_N2A"), "1")
FS <- file.path(HERE, "cofactor_sheet_2026-10-15_v5.csv")   # v4 + shSamd4a/b, shElavl1 and shFmr1 Shank3 (user, 2026-10-15; controls "shRNA-ctrl (SD)" / "(EL)" / "(FM)" = the Samd4 / Elavl1 / Fmr1 batch controls, not SD); v4 = v3 + Pcsk1n/Pol2a/Ranbp1 (10-14); v3 = v2 + Tbp/Tent4a/Tent4b (10-12). All the same cDNA, run on separate plates (user)
TOP_MM <- as.numeric(Sys.getenv("TOP_MM", "4.2"))
SELF_COL <- "KD target"
# The tile border must not be readable as a fill: pink round a pale red tile is invisible once the
# palette runs blue-to-red (user, 2026-09-30), so a diverging palette gets a grey border instead.
TILE_COL <- Sys.getenv("TILE_COL", "")
TILE_LW <- 1
NA_COL   <- "#D9D9D9"                        # not measured
# The five diverging candidates, identical to rtqpcr_heatmap.R and brain_anchor_heatmap.R so the
# panels of this figure can be matched; "house" is the one chosen (user, 2026-09-30).  Each is a
# (down, up) pair and the ramp to white between them is built the same way, so they differ only in
# hue.  The neutral colour has to sit exactly on Log2FC 0, which `pal_values` enforces even when
# the limits are not symmetric.
DIV_PAIRS <- list(rdbu    = c("#2166AC", "#B2182B"),
                  house   = c("#196FB3", "#B11225"),   # Tent4b cKO / Tent4a cKO [[genotype-colours]]
                  pb      = c("#7B2CBF", "#196FB3"),
                  puor    = c("#542788", "#E66101"),
                  viridiv = c("#440154", "#FDE725"),   # the two ends of viridis, neutral middle
                  virblue = c("#31688E", "#FDE725"),   # viridis blue -> yellow, softer
                  tealmag = c("#01665E", "#C51B7D"))
if (PAL == "div") PAL <- "rdbu"                 # the name this panel was first drawn under
DIVERGING <- PAL %in% names(DIV_PAIRS)
if (!nzchar(TILE_COL)) TILE_COL <- if (DIVERGING) "#BDBDBD" else "#E0A8B8"
PALETTE <- if (DIVERGING) {
  ends <- DIV_PAIRS[[PAL]]
  c(grDevices::colorRampPalette(c(ends[1], "#FFFFFF"))(4),
    grDevices::colorRampPalette(c("#FFFFFF", ends[2]))(4)[-1])
} else {
  c("#440154", "#482878", "#3E4989", "#31688E", "#26828E",
    "#1F9E89", "#35B779", "#6CCE59", "#B4DE2C", "#FDE725")
}
# Gap between the colour bar and the two things attached to it: the "Log2FC" title above it and
# the numeric labels beside it.  1 mm each had them almost touching the bar (user, 2026-09-30).
LEG_TITLE_GAP <- as.numeric(Sys.getenv("LEG_TITLE_GAP", "2.0"))   # title -> bar
LEG_LAB_GAP   <- as.numeric(Sys.getenv("LEG_LAB_GAP",   "1.8"))   # bar -> numbers
# The colour scale is ALWAYS symmetric about zero (user, 2026-09-30, standing rule): equal moves
# up and down must get equal colour, whatever palette is in use.  This is enforced here rather than
# left to a switch, so a hand-set LIM="a,b" cannot quietly break it either.
sym_lim <- function(lim) {
  lim <- range(lim)
  if (abs(lim[1] + lim[2]) > 1e-9)
    cat(sprintf("limits %.2f .. %.2f are not symmetric; widened to +-%.2f
",
                lim[1], lim[2], max(abs(lim))))
  c(-1, 1) * max(abs(lim))
}
pal_values <- function(lim) {
  if (!DIVERGING) return(NULL)
  n <- (length(PALETTE) - 1) / 2
  scales::rescale(c(lim[1] * (n:1) / n, 0, lim[2] * (1:n) / n), from = lim)
}
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
# a measured cell with p >= 0.05 says "ns", as the RT-qPCR and brain heatmaps do; only a cell with
# no test at all stays blank (user, 2026-10-01)
stars <- function(p) ifelse(is.na(p), "", ifelse(p < 1e-4, "****", ifelse(p < 1e-3, "***",
                     ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))))
NS_PT <- as.numeric(Sys.getenv("NS_PT", "5"))

# ---- the anchor gene set, exactly as the Figure 3 heatmap blocks it -------------------------
FIRST   <- c("Tent4a", "Tent4b")
TARGETS <- c("Acap3", "Clstn1", "Ddn", "Git1", "Kctd13", "Kifc2", "Ncdn", "Pcsk1n",
             "Ppp1r9b", "Psd", "Shank3", "Thra")
TARGETS <- setdiff(TARGETS, "Acap3")   # Acap3 removed from every RT-qPCR / RNA-seq heatmap and box panel (user, 2026-10-13)
LAST    <- c("Polr2a", "Ranbp1", "Tbp", "Tsc1")
CATEGORY <- c(targets = "dCKO-down", last = "Neg. Ctrl")
GAP <- 0.35; CAT_PT <- 1
HOUSE <- c("18S rRNA", "18s rRNA", "Actb", "Gapdh", "Psd95")   # reference / not anchor genes

# ---- read the detail sheets ------------------------------------------------------------------
# NB: the row-label column must not be built with cbind(key = ...) or data.table(key = ...) -
# data.table reads `key` as its own argument to setkeyv and errors out.
detail <- function(file, sheet, kd_group, name) {
  x <- as.data.table(suppressMessages(read_excel(file, sheet)))
  setnames(x, 1:4, c("Gene", "Group", "Control", "Expression"))
  x <- x[!Gene %in% HOUSE & Group %in% kd_group]
  x <- x[, .(Gene, Expression = suppressWarnings(as.numeric(Expression)),
             err_up = suppressWarnings(as.numeric(`Exp. Upper Error Bar`)) -
                      suppressWarnings(as.numeric(Expression)),
             err_dn = suppressWarnings(as.numeric(Expression)) -
                      suppressWarnings(as.numeric(`Exp. Lower Error Bar`)),
             p = suppressWarnings(as.numeric(`P-Value`)))]
  x[, key := name][!is.na(Expression), .(key, Gene, Expression, err_up, err_dn, p)]
}
prism <- read_cofactor_prism()

# R: DESeq2 tables, one per knockdown; Expression = 2^log2FoldChange so every row is on one scale,
# p = padj (no error bars - the heatmap does not draw them)
RNASEQ <- c(shZcchc2  = "DATA_ROOT/inputs/Desktop/z2_kd_mpn_rs/z2_kd_mpn_tri_rs_GRCm39.csv",
            shZcchc14 = "DATA_ROOT/inputs/Desktop/z14_kd_mpn_rs/z14_kd_mpn_tri_rs_GRCm39.csv")
read_rnaseq <- function(file, name) {
  x <- fread(file, select = c("Gene", "log2FoldChange", "padj"))
  stopifnot(!anyDuplicated(x$Gene))
  x[, k := name]; setnames(x, "k", "key")
  x[!is.na(log2FoldChange), .(key, Gene, Expression = 2^log2FoldChange, err_up = NA_real_,
                              err_dn = NA_real_, p = padj)]
}

# S: stacked CFX blocks, each with its own header row; Biological Group carries the hairpin
# ("shSamd4a_M1", "9_shCpeb1_M2"). Exact repeats of a block are dropped; a gene measured twice with
# DIFFERENT values is an error the user has to resolve in the sheet, not something to choose here.
read_sheet <- function(file) {
  x <- fread(file, colClasses = "character")[, -1]
  setnames(x, c("Gene", "Group", "Control", "Expression", "lo", "hi", "p"))
  x <- x[Gene != "Target" & Control != "C" & !Gene %in% HOUSE]
  x[, `:=`(Expression = as.numeric(Expression), lo = as.numeric(lo), hi = as.numeric(hi),
           p = suppressWarnings(as.numeric(p)))]
  x <- x[!is.na(Expression)]
  x[Gene == "Pol2a", Gene := "Polr2a"]   # the 2026-10-14 CFX export names Polr2a "Pol2a"
  x[, key := sub("_M[12]$", "", sub("^9_", "", Group))]
  x <- unique(x, by = c("key", "Gene", "Expression"))
  dup <- x[, .N, by = .(key, Gene)][N > 1]
  if (nrow(dup)) stop("the sheet holds these genes twice with different values: ",
                      paste(dup$key, dup$Gene, collapse = "; "))
  x[, .(key, Gene, Expression, err_up = hi - Expression, err_dn = Expression - lo, p)]
}
sheet <- read_sheet(FS)
if (CPEB1_N2A) sheet <- sheet[!(key == "shCpeb1" & Gene == "Cpeb1")]
cpeb1_detail <- detail(FB, "Cpeb1", "shCpeb1_M2", "shCpeb1")
raw <- rbindlist(list(
  detail(FC, "shElavl1", "shElavl1",    "shElavl1"),
  detail(FC, "shFmr1",   "shFmr1",      "shFmr1"),
  detail(FB, "Elavl1",   "shElavl1_M1", "shElavl1_M1"),
  # the sheet wins wherever it has a cell; B's detail sheet only fills the shCpeb1 genes it lacks
  sheet,
  cpeb1_detail[!Gene %in% sheet[key == "shCpeb1", Gene]],
  # the old N2A 48-hpt stand-in for the shCpeb1 efficiency, only on request
  if (CPEB1_N2A) read_cpeb1_efficiency(),
  rbindlist(lapply(names(RNASEQ), function(k) read_rnaseq(RNASEQ[[k]], k)))), fill = TRUE)
stopifnot(!anyDuplicated(raw[, .(key, Gene)]))
RNASEQ_ROWS <- names(RNASEQ)

# ---- the knocked-down gene itself: its own column, not one of the anchor genes ---------------
SELF <- c(shElavl1 = "Elavl1", shElavl1_M1 = "Elavl1", shFmr1 = "Fmr1",
          shCpeb1 = "Cpeb1", shSamd4a = "Samd4a", shSamd4b = "Samd4b",
          shZcchc2 = "Zcchc2", shZcchc14 = "Zcchc14")
is_self <- mapply(function(k, g) identical(unname(SELF[k]), g), raw$key, raw$Gene)
self <- copy(raw[is_self])[, Gene := SELF_COL]
raw <- rbind(raw[!is_self], self)

# alphabetical, Zcchc2 before Zcchc14 (natural order; user 2026-10-01)
ROWS <- strsplit(Sys.getenv("ROWS", "shCpeb1,shElavl1,shFmr1,shSamd4a,shSamd4b,shZcchc2,shZcchc14"), ",")[[1]]
ROW_LAB <- lapply(ROWS, function(k) {
  g <- sub("^sh", "", sub("_M1$", "", k))
  if (grepl("_M1$", k)) bquote("sh" * italic(.(g)) ~ "(M1)") else bquote("sh" * italic(.(g)))
})
stopifnot(all(ROWS %in% raw$key))

genes <- c(if (SELF_ON) SELF_COL, FIRST, TARGETS, LAST)
d <- raw[key %in% ROWS & Gene %in% genes]
d[, log2FC := log2(Expression)]

cat("\ncoverage (X = measured, . = not measured)\n")
cat(sprintf("%-14s %s\n", "", paste(ifelse(genes == SELF_COL, "KD", substr(genes, 1, 2)),
                                    collapse = " ")))
for (k in ROWS)
  cat(sprintf("%-14s %s\n", k,
              paste(ifelse(genes %in% d[key == k, Gene], " X", " ."), collapse = " ")))
cat(sprintf("\nnever measured in any cofactor experiment: %s\n",
            paste(setdiff(c(FIRST, TARGETS, LAST), unique(raw$Gene)), collapse = ", ")))
cat("knock-down efficiency of the hairpin itself:\n")
eff <- self[key %in% ROWS]
if (nrow(eff)) print(eff[, .(key, gene = SELF[key], Expression = round(Expression, 3), p)],
                     row.names = FALSE)
cat(sprintf("no KD efficiency measured: %s\n",
            paste(setdiff(ROWS, eff$key), collapse = ", ")))
no_p <- d[, .(np = all(is.na(p))), by = key][np == TRUE, key]
if (length(no_p)) cat(sprintf("no statistics available (drawn without stars): %s\n",
                              paste(no_p, collapse = ", ")))

# ---- draw --------------------------------------------------------------------------------
n_rows <- length(ROWS); n_cols <- length(genes)
blk <- c(if (SELF_ON) 0, rep(1, length(FIRST)), rep(2, length(TARGETS)), rep(3, length(LAST)))
gx <- setNames(seq_along(genes) + GAP * (blk - min(blk)), genes)
long <- CJ(Gene = genes, key = ROWS, sorted = FALSE)
long <- merge(long, d[, .(Gene, key, log2FC, p)], by = c("Gene", "key"), all.x = TRUE)
# RNA-seq rows sit at the bottom, below a gap of ROW_GAP cells (brain_anchor_heatmap.R)
# gap + border + key, exactly as the brain heatmap (user, 2026-10-01: "like this one")
ROW_GAP <- as.numeric(Sys.getenv("ROW_GAP", "0.35"))
BORDER_LW <- 1.5   # x LINE_PT, tile and key borders, as brain_anchor_heatmap.R TILE_LW / RNA_LW
stopifnot(all(match(intersect(ROWS, RNASEQ_ROWS), ROWS) > length(setdiff(ROWS, RNASEQ_ROWS))))
row_y <- setNames(n_rows + 1 - seq_along(ROWS) + ifelse(ROWS %in% RNASEQ_ROWS, 0,
                  if (any(ROWS %in% RNASEQ_ROWS)) ROW_GAP else 0), ROWS)
y_top <- max(row_y)
long[, `:=`(x = gx[Gene], y = row_y[key])]
# plain Arial asterisks and "ns", 6 pt, exactly as the Figure 3 RT-qPCR anchor heatmap draws them
long[, sig := ifelse(is.na(log2FC), "", stars(p))]

# The KD-target column runs far below the anchor genes - shFmr1 knocks Fmr1 down to 0.109, which
# is Log2FC -3.20 against -2.17 .. +2.17 for every anchor gene - so letting it set the scale would
# flatten the whole block it is there to explain.  The limits come from the anchor genes only and
# the KD-target cells are squished to the end of the bar, which still reads as "strongly down".
anchor <- long[Gene != SELF_COL]
lim <- sym_lim({
  if (grepl(",", LIM)) as.numeric(strsplit(LIM, ",")[[1]])
  else if (LIM == "all") range(long$log2FC, na.rm = TRUE)
  else range(anchor$log2FC, na.rm = TRUE)
})
# stars white only where the tile is dark: the bottom of viridis, or EITHER end of a diverging bar
long[, star_col := {
  f <- (pmin(pmax(log2FC, lim[1]), lim[2]) - lim[1]) / diff(lim)
  if (DIVERGING) ifelse(f < 0.14 | f > 0.86, "white", "black")
  else ifelse(f < 0.35, "white", "black")
}]
# one grey60 border on every cell, measured or not, as the RT-qPCR anchor heatmap
# Border colour marks the METHOD (user, 2026-10-01: "tell them apart by the border and write a key"):
# the brain heatmap's pair - light grey RT-qPCR, dark grey RNA-seq, no hue so no fill can clash.
# grey60 (the old single border) is too close to #616161 to be told apart, hence #BDBDBD.
TILE_COL <- "#BDBDBD"; RNA_COL <- "#616161"
long[, border := ifelse(key %in% RNASEQ_ROWS, RNA_COL, TILE_COL)]
off <- long[!is.na(log2FC) & (log2FC < lim[1] - 1e-9 | log2FC > lim[2] + 1e-9)]
cat(sprintf("\nLog2FC %.2f .. %.2f (%s palette)\n", lim[1], lim[2], PAL))
if (nrow(off)) cat(sprintf("squished to the end of the bar: %s\n",
                           paste(sprintf("%s/%s %.2f", off$key, off$Gene, off$log2FC),
                                 collapse = ", ")))

# SAME GEOMETRY AND TEXT AS THE FIGURE 3 RT-qPCR ANCHOR HEATMAP (user, 2026-10-01: "all identical;
# only the height grows with the rows"). That panel's cells are 3.69 mm squares (rtqpcr_heatmap.R
# fits them to 95 mm); they are FIXED here at that size rather than refitted, so a tile, a star and
# a gap are the same size in both panels. The extra "KD target" column and its gap therefore make
# this panel that much wider than 95 mm; SELF=0 drops the column.
CELL <- as.numeric(Sys.getenv("CELL_MM", "3.69"))
x_lab <- lapply(genes, function(g) if (g == SELF_COL) bquote(plain(.(g))) else bquote(italic(.(g))))
cat_y <- y_top + 0.5 + 1.0 / CELL                   # bar 1 mm above the top row, as the RT-qPCR panel
x_range <- c(min(gx) - 0.5, max(gx) + 0.5)

# border key under the row labels (the space is empty: the gene names hang from the panel), right
# edge where the row labels end, as brain_anchor_heatmap.R
KEY_MM <- 2.2; KEY_PT <- 6; KEY_Y <- -0.9; KEY_DY <- 1.0
text_w_mm <- function(z, ps) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 50, height = 50, units = "mm", res = 600)
  on.exit(dev.off()); par(family = FONT, ps = ps)
  vapply(z, function(a) strwidth(a, units = "inches") * 25.4, 0)
}
KEY_ON <- any(ROWS %in% RNASEQ_ROWS)
build <- function(cell) {
  kx <- (KEY_MM + 0.8 + max(text_w_mm(c("RT-qPCR", "RNA-seq"), KEY_PT)) + 1.6) / cell
  kw <- KEY_MM / cell
  key <- data.frame(lab = c("RT-qPCR", "RNA-seq"), col = c(TILE_COL, RNA_COL),
                    x0 = x_range[1] - kx, x1 = x_range[1] - kx + kw,
                    yc = 0.5 + KEY_Y - c(0, KEY_DY))
  inset <- 0.3 / cell
  cats <- data.frame(x0 = c(gx[TARGETS[1]], gx[LAST[1]]) - 0.5 + inset,
                     x1 = c(gx[TARGETS[length(TARGETS)]], gx[LAST[length(LAST)]]) + 0.5 - inset,
                     lab = unname(CATEGORY[c("targets", "last")]))
  ggplot(long, aes(x, y)) +
    (if (KEY_ON) list(
      geom_rect(data = key, aes(xmin = x0, xmax = x1, ymin = yc - kw / 2, ymax = yc + kw / 2,
                                colour = col), fill = "white", linewidth = lw(LINE_PT * BORDER_LW), inherit.aes = FALSE),
      geom_text(data = key, aes(x = x1 + 0.8 / cell, y = yc, label = lab), inherit.aes = FALSE,
                hjust = 0, vjust = 0.5, family = FONT, size = pt(KEY_PT), colour = "black"))) +
    geom_tile(aes(fill = log2FC, colour = border), width = 1, height = 1, linewidth = lw(LINE_PT * BORDER_LW)) +
    # Arial asterisks sit high in the line: nudged down so they look centred in the cell
    geom_text(aes(label = sig, colour = star_col, y = y - ifelse(grepl("*", sig, fixed = TRUE), 0.08, 0)),
              family = FONT, size = pt(STAR_PT), vjust = 0.5) +
    geom_segment(data = cats, aes(x = x0, xend = x1, y = cat_y, yend = cat_y), inherit.aes = FALSE,
                 linewidth = lw(CAT_PT), lineend = "butt", colour = "black") +
    geom_text(data = cats, aes(x = (x0 + x1) / 2, y = cat_y + 0.7 / cell, label = lab),
              inherit.aes = FALSE, vjust = 0, family = FONT, size = pt(FONT_PT), colour = "black") +
    scale_colour_identity() +
    scale_fill_gradientn(colours = PALETTE, values = pal_values(lim), na.value = "white",
                         name = expression("Log"[2]*"FC"),
                         limits = lim, oob = scales::squish, breaks = scales::breaks_pretty(n = 3)) +
    guides(fill = guide_colourbar(theme = theme(
             legend.key.width = unit(1.6, "mm"), legend.key.height = unit((y_top) * cell, "mm"),
             legend.ticks.length = unit(0.4, "mm"),
             legend.frame = element_rect(colour = "black", linewidth = lw(LINE_PT))))) +
    scale_x_continuous(breaks = gx, labels = x_lab, expand = c(0, 0)) +
    # ROWS[1] is drawn at the TOP, i.e. at y = n_rows, so breaks ascend while the labels are
    # reversed - pairing n_rows:1 with rev(ROW_LAB) silently flips every row label
    scale_y_continuous(breaks = row_y, labels = ROW_LAB, expand = c(0, 0)) +
    coord_cartesian(xlim = x_range, ylim = c(0.5, y_top + 0.5), clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_void(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text.x = element_text(size = GENE_PT, colour = "black", angle = 90,
                                     hjust = 1, vjust = 0.5, margin = margin(t = 0.8, unit = "mm")),
          axis.text.y = element_text(size = FONT_PT, colour = "black", hjust = 1,
                                     margin = margin(r = 0.8, unit = "mm")),
          axis.ticks = element_line(colour = "black", linewidth = lw(LINE_PT)),
          axis.ticks.length = unit(0.8, "mm"),
          panel.widths = unit(diff(x_range) * cell, "mm"),
          panel.heights = unit(y_top * cell, "mm"),
          legend.position = "right",
          legend.title = element_text(size = LEGEND_PT, colour = "black",
                                      margin = margin(b = LEG_TITLE_GAP, unit = "mm")),
          legend.text = element_text(size = LEGEND_PT, colour = "black",
                                     margin = margin(l = LEG_LAB_GAP, unit = "mm")),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "mm"),
          # top margin holds the category lines and the colour-bar title, as the RT-qPCR panel
          plot.margin = margin(5, 1, 1, 1, "mm"))
}

measure <- function(p) {
  ragg::agg_png(tempfile(fileext = ".png"), width = 300, height = 150, units = "mm", res = 72)
  on.exit(dev.off()); g <- suppressWarnings(ggplotGrob(p))
  c(w = sum(grid::convertWidth(g$widths, "mm", valueOnly = TRUE)),
    h = sum(grid::convertHeight(g$heights, "mm", valueOnly = TRUE)))
}
# the cell is fixed, so the figure takes whatever size the content needs: the width is set by the
# columns (one more than the RT-qPCR panel), the height grows with the rows
p <- build(CELL)
m <- measure(p)
FIG_W <- round(m[["w"]], 1); FIG_H <- round(m[["h"]], 1)
cat(sprintf("cell %.2f mm (RT-qPCR anchor heatmap), figure %.1f x %.1f mm, stars and ns 6 pt Arial\n",
            CELL, FIG_W, FIG_H))

name <- sprintf("Cofactor_KD_anchor_heatmap_%gx%gmm%s", FIG_W, FIG_H,
                if (DIVERGING) paste0("_", PAL) else "")
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
# CANVAS_W (user, 2026-10-13): keep the panel at its old width (98.6) after Acap3 left; spare width empty on the right
CANVAS_W <- suppressWarnings(as.numeric(Sys.getenv("CANVAS_W", NA)))
if (!is.na(CANVAS_W)) {
  source(file.path(HERE, "save_padded.R"))
  name <- sprintf("Cofactor_KD_anchor_heatmap_%gx%gmm%s", CANVAS_W, FIG_H, if (DIVERGING) paste0("_", PAL) else "")
  save_padded(p, file.path(OUT, "png", paste0(name, ".png")), file.path(OUT, "svg", paste0(name, ".svg")),
              file.path(OUT, "pdf", paste0(name, ".pdf")), FIG_W, CANVAS_W, FIG_H, FONT)
  cat("wrote", name, "\n")
} else {
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H,
       units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H,
       units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
}
fwrite(d[order(match(key, ROWS), match(Gene, genes))], file.path(OUT, "cofactor_kd_heatmap_values.csv"))
cat(sprintf("wrote %s\n", name))
