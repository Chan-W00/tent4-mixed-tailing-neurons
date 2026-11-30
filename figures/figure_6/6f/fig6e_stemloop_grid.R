# GRID VERSION (user, 2026-10-29): one bordered cell per GENE, not per structure. Ddn carries two
# elements, so its cell is twice as wide, holds both and takes ONE label - which is what tells the
# reader that those two hairpins are two sites in the same 3' UTR rather than two genes of a name.
# Everything else (set, colours, shapes, pair rungs, auxiliary labels) is fig6e_stemloop_quad.R.
# Figure 6E, the FOUR stem-loops carried by the Fig 6F reporters (user, 2026-10-29): Ddn-18, Ddn-21,
# Git1-16 and Acap3-8. Same style as fig6e_stemloop_pair.R, which drew two of them - the user's own
# reference layout (code/stemloop_radiate.py), each base a circle filled by its phastCons, the CNGG(N)
# under a pale lime band, one shared colour bar.
#
# WHERE THE STRUCTURES COME FROM. win35 + struct35 (EternaFold) and pc_1..35 of the master table,
# results/02_master/sites.parquet on the lab server, pulled 2026-10-29 by (gene, chrom, g_start):
#   Ddn-18   Ddn-201   chr15 - 98702126  tx 3242-3276  CAGGU  loop 5  stem 4
#   Ddn-21   Ddn-201   chr15 - 98701997  tx 3371-3405  CAGGC  loop 5  stem 2
#   Git1-16  Git1-201  chr11 + 77398308  tx 3207-3241  CUGGC  loop 6  stem 7
#   Acap3-8  Acap3-202 chr4  + 155990864 tx 3521-3555  CUGGC  loop 4  stem 8
# Transcript names read from gencode.vM35.basic on the server, not copied from any figure.
# The layout script reproduces the existing Ddn18w35_rad_xy.csv byte for byte from win35 + struct35,
# which is what licenses regenerating the other three the same way.
# The shaded band is always the five CNGG(N) bases, whichever length EternaFold gives the hairpin loop.
#
# Usage: Rscript fig6e_stemloop_quad.R [w h]  ->  png|svg|pdf/Fig6E_stemloop_quad_<w>x<h>mm
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(systemfonts) })
setwd(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
W <- c(args[1], 85)[!is.na(c(args[1], 85))][1]; H <- c(args[2], 53)[!is.na(c(args[2], 53))][1]   # 8.5 x 5.3 cm, FIXED (user, 2026-10-29)
env <- function(k, d) as.numeric(Sys.getenv(k, d))
FONT <- "Arial"; FONT_PT <- 7; MM_PT <- 0.3528; lw <- function(x) x / (.pt * 0.75)
CMAX <- "#A57FBC"; EDGE <- "#3C3C3C"; STEP_D <- 1.3; NUM_D <- 1.12
txt_w <- function(s, size = FONT_PT, italic = FALSE) string_width(s, family = FONT, size = size, res = 72, italic = italic) / 72 * 25.4
rot2 <- function(x, y, a) list(x * cos(a) - y * sin(a), x * sin(a) + y * cos(a))

# ANG1 LEFT TO THE SEARCH. Turning this one anticlockwise does tidy its own cell - at +25 it
# stands upright and the locus note clears the hairpin - but it is NOT free: Ddn 3242 is the
# structure that binds the whole grid, because the global scale is the smallest that lets every
# structure fit its cell. Measured at 85 x 53, NCOL=5: ANG1 -8 (the search) gives a 0.69 mm base
# pitch, 0 gives 0.68, +10 gives 0.62 and +25 gives 0.57 - a 17 % shrink of every glyph in all
# fifteen panels to tidy one. Set ANG1 by hand only with that price in view (tried 2026-10-31).
S1 <- list(id = "Ddn18w35",  gene = "Ddn",   tx = "201", win = "(3242-3276)", cg0 = 15, mutate = TRUE, ang = env("ANG1", NA))
S2 <- list(id = "Ddn21w35",  gene = "Ddn",   tx = "201", win = "(3371-3405)", cg0 = 15, mutate = TRUE, ang = env("ANG2", NA))
S3 <- list(id = "Git1w35",   gene = "Git1",  tx = "201", win = "(3207-3241)", cg0 = 15, mutate = TRUE, ang = env("ANG3", NA))
S4 <- list(id = "Acap3w35",  gene = "Acap3", tx = "202", win = "(3521-3555)", cg0 = 15, mutate = TRUE, ang = env("ANG4", NA))
# THE REST OF THE PANEL, chosen on a stated rule (user, 2026-10-29).
# RULE: the four reporter elements always, then one conserved CNGG(N) stem-loop per gene, genes
# ranked by MixT+ LOSS - the drop in mixed-tailed reads from WT to dCKO (wt_percent - dcko_percent of
# Figure_4_vM35/code/drs/drs_universe_relwin.csv), which is the paper's primary TENT4 readout.
# Within a gene the site is the one with the highest 35-nt window phastCons among its sites whose
# five CNGG(N) bases average > 0.5.
#
# WHY NOT CONSERVATION. 16 of the 32 candidate genes tie at CNGG(N) phastCons 1.000, so it cannot
# rank them; and the bases are COLOURED by conservation, so selecting on it would make the panel
# restate its own selection. Kifc2 settles it: it has the largest MixT+ loss of any target (29.3 %)
# and the strongest MPRA element effect (-1.60), yet the lowest window conservation in the pool
# (0.422) - a conservation ranking would have dropped the strongest case.
#
# TWO GENES ARE IN BY NAME, not by rank: Kctd13 has no DRS value at all (DRS is cortex only and it
# did not reach coverage) and Ppp1r9b ranks 17th; both are named in the human panel of this figure,
# so leaving them out would show the element for two of the three disease genes and not the third.
#
# MixT+ loss (%): Kifc2 29.3, Ddn 23.3, Ncdn 13.3, Psd 9.6, Git1 8.2, Timp2 8.2, Thra 7.7,
#   Slc25a22 7.3, Tomm34 7.1, Agap2 5.8, Hapln4 5.5, Shank3 5.5, Ppp1r9b 3.7, Acap3 4.3, Kctd13 -.
# THE SET (user, 2026-10-29). One rule: every CNGG(N) stem-loop that (i) sits in a gene whose MixT+
# tailing falls in the DRS (MixT-down conditions 2-5: WT >= 300 eligible reads, >= 5 MixT+ reads in each
# WT replicate, WT MixT+ >= 3 %, MixT+ Log2FC <= -1) and (ii) lowers reporter output in the MPRA
# (matched delta < 0). Condition 1 of MixT-down - membership of Figure 4's universe - is NOT applied
# here: it requires a usable ActD half-life, which this panel does not use, and it would drop Kctd13
# for a reason unrelated to TENT4. 21 genes carry 33 such loops, 31 of them measured, 19 negative.
# Drawn in order of the MPRA effect, strongest first. The four cloned reporters keep their mutation
# badges; Acap3 480 is the second motif of the Acap3-8 fragment and was not itself mutated.
S5  <- list(id = "Kifc2w35",       gene = "Kifc2",    tx = "201", win = "(2510-2544)", cg0 = 15, mutate = FALSE, ang = env("ANG5", NA))
S6  <- list(id = "Slc25a22w35",    gene = "Slc25a22", tx = "201", win = "(1737-1771)", cg0 = 15, mutate = FALSE, ang = env("ANG6", NA))
S7  <- list(id = "Acap3o480w35",   gene = "Acap3",    tx = "202", win = "(3540-3574)", cg0 = 15, mutate = FALSE, ang = env("ANG7", NA))
S8  <- list(id = "Bok185w35",      gene = "Bok",      tx = "201", win = "(1036-1070)", cg0 = 15, mutate = FALSE, ang = env("ANG8", NA))
S9  <- list(id = "Scd1o1904w35",   gene = "Scd1",     tx = "201", win = "(3257-3291)", cg0 = 15, mutate = FALSE, ang = env("ANG9", NA))
S10 <- list(id = "Fbxl16o1433w35", gene = "Fbxl16",   tx = "201", win = "(3174-3208)", cg0 = 15, mutate = FALSE, ang = env("ANG10", NA))
S11 <- list(id = "Kctd13w35",      gene = "Kctd13",   tx = "201", win = "(1219-1253)", cg0 = 15, mutate = FALSE, ang = env("ANG11", NA))
S12 <- list(id = "Agap2w35",       gene = "Agap2",    tx = "201", win = "(4811-4845)", cg0 = 15, mutate = FALSE, ang = env("ANG12", NA))
S13 <- list(id = "Bok332w35",      gene = "Bok",      tx = "201", win = "(1183-1217)", cg0 = 15, mutate = FALSE, ang = env("ANG13", NA))
S14 <- list(id = "Ppp1r9bw35",     gene = "Ppp1r9b",  tx = "201", win = "(3535-3569)", cg0 = 15, mutate = FALSE, ang = env("ANG14", NA))
S15 <- list(id = "Ncdnw35",        gene = "Ncdn",     tx = "201", win = "(2950-2984)", cg0 = 15, mutate = FALSE, ang = env("ANG15", NA))
S16 <- list(id = "Psdw35",         gene = "Psd",      tx = "202", win = "(3401-3435)", cg0 = 15, mutate = FALSE, ang = env("ANG16", NA))
S17 <- list(id = "Thraw35",        gene = "Thra",     tx = "201", win = "(2062-2096)", cg0 = 15, mutate = FALSE, ang = env("ANG17", NA))
S18 <- list(id = "Shank3o1537w35", gene = "Shank3",   tx = "203", win = "(6949-6983)", cg0 = 15, mutate = FALSE, ang = env("ANG18", NA))
S19 <- list(id = "Timp2w35",       gene = "Timp2",    tx = "201", win = "(1478-1512)", cg0 = 15, mutate = FALSE, ang = env("ANG19", NA))

# S20 (adopted 2026-10-31): Agap2 3' UTR offset 412, a loop that exists only once the CNGGN
# scan is overlapping. It meets the same three conditions as the rest - Agap2 passes MixT-down
# 2-5, the MPRA matched delta is -0.210, and its five CNGG(N) bases are fully conserved
# (phastCons 1.00; the 35-nt window mean is 0.865).
S20 <- list(id = "Agap2o412w35",  gene = "Agap2",    tx = "201", win = "(4673-4707)", cg0 = 15, mutate = FALSE, ang = env("ANG20", NA))
# S1-S4 are the cloned reporters (Ddn-18 1012, Ddn-21 1141, Git1-16 888, Acap3-8 461).
# THE SET IS THE THIRD CONDITION TOO (user, 2026-10-29): of the 19 loops that are MixT+ down and MPRA
# negative, the 15 whose five CNGG(N) bases are conserved (phastCons > 0.7, the house cut since
# 2026-10-31; at 0.5 the same 15, nothing sits between the two). The four
# dropped are Acap3 480 (-1.137), Bok 185 (-0.786), Scd1 1904 (-0.590) and Bok 332 (-0.387) - the
# legend has to say that, or a panel with no pale structure in it reads as "always conserved".
# Drawn in ALPHABETICAL order by gene. ALL19=1 puts the four unconserved ones back (in MPRA order).
STR <- if (Sys.getenv("ONLY4", "0") == "1") list(S1, S2, S3, S4) else
       if (Sys.getenv("AGAP2_BOTH", "0") == "1")
         list(S4, S12, S20, S1, S2, S10, S3, S11, S5, S15, S14, S16, S18, S6, S17, S19) else
       if (Sys.getenv("ALL19", "0") == "1")
         list(S5, S6, S7, S4, S1, S8, S2, S9, S10, S11, S12, S13, S14, S15, S16, S17, S18, S3, S19) else
         # alphabetical by gene (user, 2026-10-29), the two Ddn windows in coordinate order
         list(S4, S12, S1, S2, S10, S3, S11, S5, S15, S14, S16, S18, S6, S17, S19)
# ONE LOOP PER GENE (user, 2026-10-31). Every loop passing the three conditions used to be
# drawn, which put Agap2 in twice once the overlapping scan found offset 412. The set is now:
# the loops cloned into the Figure 6F reporters always - Acap3 461, Ddn 1012, Ddn 1141,
# Git1 888 - and then ONE loop per remaining gene, the one with the largest decrease in the
# MPRA (most negative matched delta). Ddn therefore keeps two, because both of its loops are
# cloned reporters; Agap2 keeps 550 (-0.784) and drops 412 (-0.210). Fifteen structures in
# fourteen genes, which packs 5/5/5 in alphabetical order with no reordering.
# S20 (Agap2 412) stays defined above; AGAP2_BOTH=1 puts it back.
# NSTR=n keeps the first n of the list - used to measure how many structures still carry a readable
# base letter at a fixed panel size; it never reorders, so the four reporters are always kept first.
NSTR <- as.integer(Sys.getenv("NSTR", "0")); if (NSTR > 0) STR <- STR[seq_len(min(NSTR, length(STR)))]
# Colour bar on the right, as in the two-structure panel; the structures share what is left of the width.
PAD <- env("PAD", 0.8); GAP <- env("GAP", 1.2); GAPY <- env("GAPY", 1.2)
PIN <- env("PIN", if (Sys.getenv("BORDER", "0") == "1") 0.5 else 0)   # inset from the drawn border to the drawing
BAR_W <- 1.5; BAR_H <- env("BAR_H", 32); TICK <- 0.5
# The right-hand column carries two keys now (user, 2026-10-29): the phastCons bar on top and the
# four base shapes under it, both hung off the same left edge BX so they read as one column.
KEY_H  <- env("KEY_H", 16)                       # height the shape key needs
KEY_GAP <- env("KEY_GAP", 3.8)                   # bar bottom to the key box (user: keep them apart)
# RPAD: 0.3 (the two-structure panel's value) put the rotated bar title on the right edge here
BX <- W - txt_w("1.00") - 0.6 - 0.5 - 3.0 - BAR_W - env("RPAD", 1.0)
# the "1.00" tick is centred on the bar's top edge, so half of it sits above the bar: hold that back
# or the panel clips it (the first draft printed 1.00 flush against the canvas edge)
TOPT <- FONT_PT * MM_PT * 0.6
# The key box used to float wherever KEY_H guessed; now its height is computed from the rows it
# actually has, its BOTTOM is pinned at PAD and the bar's TOP at H - PAD, so the legend column
# carries the same margin above and below (user, 2026-10-29).
KEY_DY  <- env("KEY_DY", 3.3); KEY_PAD <- env("KEY_PAD", 1.0)
KEY_H   <- 4 * KEY_DY + 2 * KEY_PAD - 1.2
# The two keys are ONE block (user, 2026-10-29): the bar keeps its own height and the gap between
# them stays as set - what is centred on y is the stack, not each piece stretched to the margins.
STACK <- TOPT + BAR_H + KEY_GAP + KEY_H
BY      <- (H - STACK) / 2 + KEY_H + KEY_GAP                     # bottom edge of the colour bar
KEY_Y0  <- (H - STACK) / 2                                       # bottom edge of the key box
stopifnot(BY + BAR_H + TOPT <= H - 0.2, KEY_Y0 >= 0.2)
# ONE_LINE=1 drops the window coordinates from the label and halves the space the labels take;
# with eleven structures the two-line labels were using 16 of the 55.6 mm.
ONE_LINE <- Sys.getenv("ONE_LINE", "1") == "1"
# TEXT INSIDE THE STRUCTURES. At 8.5 x 5.56 cm sixteen structures put the base letters at 1.4 pt,
# which is not a size anything prints at. NT_SHOW chooses what carries a letter:
#   all   - every base (the two- and four-structure panels)
#   motif - only the five CNGG(N) bases and the mutant badges; the rest are plain coloured circles
#   none  - no letters at all
# NUM_SHOW=0 drops the 10/20/30 position badges, which also frees the clearance they were padded for.
NT_SHOW  <- Sys.getenv("NT_SHOW", "none")   # sixteen structures in a fixed 8.5 x 5.56 cm leave
                                            # 1.3 pt for a base letter, so the letters go
NUM_SHOW <- Sys.getenv("NUM_SHOW", "0") == "1"
LAB_PT   <- env("LAB_PT", 6)
END_PT  <- env("END_PT", 5)      # 5' / 3' are the only text inside a structure once the bases are bare
END_CLR <- env("END_CLR", 0.55)  # house clearance: the leader stops this far short of its label
# ER = how far a 5'/3' label reaches beyond its terminal base, in mm. It does not scale with the
# structure (the labels are set at an absolute size), so it is taken out of every slot BEFORE the
# structures are scaled into what is left - fit the bases alone and the labels run off the panel
# edge (Kifc2, Acap3) or into the gene label below (Bok, Timp2).
# A blanket margin on all four sides is the blunt version and costs most of the circle (0.58 ->
# 0.29 mm at five columns), because the two ends leave along one or two directions, never four.
# Instead the footprint is measured: foot() returns the mm box the structure ACTUALLY occupies at a
# given scale, end labels included, and the scale is solved against it. Nothing is reserved blind.
# NO LEADERS (user, 2026-10-29): the label simply sits beside its terminal base. With a line it
# read as clutter and the lines crossed each other; without one the offset has to stay small, or the
# label stops looking attached to that end.
ED  <- env("END_D", 0.30) * END_PT * MM_PT          # how far the label centre sits past the base
EHW <- txt_w("5′", END_PT) / 2 + env("END_PAD", 0.15)   # half the label box, mm
EHH <- END_PT * MM_PT * 0.5 + env("END_PAD", 0.15)
SEP <- env("END_SEP", 52) * pi / 180
rot <- function(u, a) c(u[1] * cos(a) - u[2] * sin(a), u[1] * sin(a) + u[2] * cos(a))
# the two end directions, already fanned apart - the same function the drawing uses, so the box that
# is measured here is the box that gets drawn
endvec <- function(px, py) {
  n <- length(px)
  u1 <- c(px[1] - px[2], py[1] - py[2]); u2 <- c(px[n] - px[n - 1], py[n] - py[n - 1])
  u1 <- u1 / sqrt(sum(u1^2)); u2 <- u2 / sqrt(sum(u2^2))
  a1 <- atan2(u1[2], u1[1]); a2 <- atan2(u2[2], u2[1]); dd <- atan2(sin(a2 - a1), cos(a2 - a1))
  if (abs(dd) < SEP) { h <- (SEP - abs(dd)) / 2 * sign(if (dd == 0) 1 else dd)
                       u1 <- rot(u1, -h); u2 <- rot(u2, h) }
  list(u1 = u1, u2 = u2) }
# width, height and the offset of the footprint's lower-left corner from the base bounding box
# ax/ay = every point that must be inside (bases, number badges); bx_/by_ = the BASES in order,
# which is what the 5'/3' ends are taken from. Mixing the two silently picks a number badge as the
# 5' base, so they stay separate arguments.
foot <- function(ax, ay, bx_, by_, sc, D, MPAD) {
  r <- MPAD * D / 2; n <- length(bx_)
  bx <- range(ax) + c(-r, r); by <- range(ay) + c(-r, r)
  u <- endvec(bx_, by_); k <- (D * sc) / 2 + ED
  cx <- c((bx_[1] - bx[1]) * sc + k * u$u1[1], (bx_[n] - bx[1]) * sc + k * u$u2[1])
  cy <- c((by_[1] - by[1]) * sc + k * u$u1[2], (by_[n] - by[1]) * sc + k * u$u2[2])
  x0 <- min(0, min(cx - EHW)); x1 <- max(diff(bx) * sc, max(cx + EHW))
  y0 <- min(0, min(cy - EHH)); y1 <- max(diff(by) * sc, max(cy + EHH))
  c(x1 - x0, y1 - y0, x0, y0) }
# largest scale whose footprint still fits the cell (monotone in sc, so bisection is exact enough)
fit_sc <- function(ax, ay, bx_, by_, D, MPAD, bw, bh) {
  ok <- function(sc) { f <- foot(ax, ay, bx_, by_, sc, D, MPAD); f[1] <= bw && f[2] <= bh }
  lo <- 0; hi <- 1; while (ok(hi) && hi < 1e4) hi <- hi * 2
  for (it in 1:40) { mid <- (lo + hi) / 2; if (ok(mid)) lo <- mid else hi <- mid }
  lo }
# TX_SHOW=0 drops the transcript suffix from the label (Kifc2-201 -> Kifc2); the transcript ids then
# belong in the legend, never nowhere.
TX_SHOW  <- Sys.getenv("TX_SHOW", "1") == "1"
LAB_H <- env("LAB_H", if (ONE_LINE) 2.9 else 4.9)                                  # the two label lines under each structure
# ---- panels: one per gene, a gene with two elements takes two column units ----
GENES <- unique(sapply(STR, `[[`, "gene"))
PAN <- lapply(GENES, function(g) which(sapply(STR, `[[`, "gene") == g))
UNITS <- sapply(PAN, length)
NC <- env("NCOL", 5)                                   # column UNITS per row, not panels per row
stopifnot(all(UNITS <= NC))
# BALANCE=1 (user, 2026-10-31): fill every row exactly. The pack is greedy and a panel is never
# split, so a gene with two elements can leave a row one unit short and push the last structure
# onto a row of its own - 16 units at NCOL=4 pack as 3/4/4/4/1, five rows for what is a 4 x 4.
# Putting the multi-unit panels first makes the greedy pack land square whenever the total units
# divide by NC. It only reorders panels; the alphabetical order survives inside each width class.
ORD <- if (Sys.getenv("BALANCE", "0") == "1") order(-UNITS, seq_along(UNITS)) else seq_along(UNITS)
PAN <- PAN[ORD]; UNITS <- UNITS[ORD]; GENES <- GENES[ORD]
# greedy row packing in units; a panel is never split across two rows
row <- integer(length(PAN)); used <- 0; r <- 1
for (i in seq_along(PAN)) { if (used + UNITS[i] > NC) { r <- r + 1; used <- 0 }
                            row[i] <- r; used <- used + UNITS[i] }
if (Sys.getenv("BALANCE", "0") == "1" && sum(UNITS) %% NC == 0)
  stopifnot(all(tapply(UNITS, row, sum) == NC))        # UNITS per row, not panels per row
NR <- max(row)
AVAIL <- BX - env("BAR_GAP", 1.2) - 2 * PAD
BOXW <- (AVAIL - (NC - 1) * GAP) / NC                  # one column unit
BOXH <- (H - 2 * PAD - (NR - 1) * GAPY) / NR
# panel rectangle (the drawn border) and, inside it, one sub-cell per element
PBOX <- vector("list", length(PAN)); box <- vector("list", length(STR))
for (r in seq_len(NR)) {
  idx <- which(row == r); wid <- sum(UNITS[idx]) * BOXW + (sum(UNITS[idx]) - 1) * GAP
  off <- (AVAIL - wid) / 2                             # short rows sit centred
  x <- PAD + off
  for (i in idx) {
    pw <- UNITS[i] * BOXW + (UNITS[i] - 1) * GAP
    y0 <- PAD + (NR - r) * (BOXH + GAPY)
    PBOX[[i]] <- c(x, pw, y0, BOXH)
    for (j in seq_along(PAN[[i]]))
      box[[PAN[[i]][j]]] <- c(x + (j - 1) * (BOXW + GAP) + PIN, BOXW - 2 * PIN,
                              y0 + LAB_H + PIN, BOXH - LAB_H - 2 * PIN)
    x <- x + pw + GAP } }

prep <- function(s) {
  d <- fread(sprintf("../data/stemloop/%s_rad_xy.csv", s$id))[fread(sprintf("../data/stemloop/%s_phastcons.csv", s$id)), on = "i"]
  d[, nt := chartr("T", "U", nt)]
  # start upright: the helix closing the CNGGN hairpin points up; the search below only tilts within +-RANGE deg of that,
  # so both loops point up and read the same way
  ip <- d[pair > i][order(-i)]
  m1 <- ip[1, .(x = (x + d$x[pair + 1]) / 2, y = (y + d$y[pair + 1]) / 2)]
  m4 <- ip[min(4, .N), .(x = (x + d$x[pair + 1]) / 2, y = (y + d$y[pair + 1]) / 2)]
  th <- pi / 2 - atan2(m1$y - m4$y, m1$x - m4$x)
  d[, c("x", "y") := rot2(x, y, th)]
  step <- mean(sqrt(diff(d$x)^2 + diff(d$y)^2)); D <- step / STEP_D
  num <- d[(i + 1) %% 10 == 0, .(i, x, y)]
  num[, c("nx", "ny") := {
    a <- seq(0, 2 * pi, length.out = 37)[-37]; cx <- x + NUM_D * D * cos(a); cy <- y + NUM_D * D * sin(a)
    clr <- sapply(seq_along(a), function(k) min(sqrt((d$x[d$i != .BY$i] - cx[k])^2 + (d$y[d$i != .BY$i] - cy[k])^2)))
    k <- which.max(clr); list(cx[k], cy[k]) }, by = i]
  bk <- box[[match(s$id, sapply(STR, `[[`, "id"))]]; bw <- bk[2]; bh <- bk[4]
  MPAD <- if (s$mutate) env("MUT_PAD", 3.4) else 1
  if (!NUM_SHOW) num <- num[0]
  # the end labels rotate with the structure, so the angle search has to score the FOOTPRINT, not
  # the bases: an angle that points both ends at the cell wall is worse than a tighter-looking one
# How well the two strand ends part company at this angle, 0 (useless) to ~1 (ideal).
# u1 and u2 are the directions in which the 5' and the 3' end leave their neighbour, which is the
# direction each label is placed in. Two terms: how far apart those directions are, and whether
# both point away from the hairpin, which sits above. Nothing here depends on the cell, so it can
# be compared across angles.
end_score <- function(X, Y) {
  n <- length(X)
  u1 <- c(X[1] - X[2], Y[1] - Y[2]); u2 <- c(X[n] - X[n - 1], Y[n] - Y[n - 1])
  u1 <- u1 / sqrt(sum(u1^2)); u2 <- u2 / sqrt(sum(u2^2))
  sep  <- acos(max(-1, min(1, sum(u1 * u2)))) / pi          # 0 = the ends leave together, 1 = opposite
  away <- (-u1[2] - u2[2]) / 2                              # +1 = both leave downward, away from the loop
  0.70 * sep + 0.30 * max(0, away)
}
  fit <- rbindlist(lapply(-env("RANGE", 45):env("RANGE", 45), function(g) {
    p1 <- rot2(c(d$x, num$nx), c(d$y, num$ny), g * pi / 180)
    q  <- rot2(d$x, d$y, g * pi / 180)
    data.table(g, s = fit_sc(p1[[1]], p1[[2]], q[[1]], q[[2]], D, MPAD, bw, bh),
                  e = end_score(q[[1]], q[[2]])) }))
  # END_W (user, 2026-10-31): the search used to score the FIT only, so it was free to settle on an
  # angle where the 5' and 3' ends leave the hairpin in almost the same direction - their two
  # labels then land on top of each other and you cannot tell which strand each belongs to
  # (Kctd13 and Ncdn were the worst). The angle now also scores how the two ends part company.
  # The fit still leads: e is weighted END_W against a scale normalised to its own best, so a
  # readable angle is chosen only among angles that are nearly as large. END_W=0 restores the
  # old behaviour exactly.
  fit[, score := s / max(s) + env("END_W", 0.25) * e]
  g <- if (!is.na(s$ang)) s$ang else fit[which.max(score), g]
  a <- g * pi / 180
  d[, c("x", "y") := rot2(x, y, a)]; num[, c("x", "y") := rot2(x, y, a)]; num[, c("nx", "ny") := rot2(nx, ny, a)]
  g0 <- g; sm <- fit[g == g0, s]
  cat(s$gene, "angle", g0, " best", fit[which.max(s), g], " scale", round(sm, 4), " max", round(max(fit$s), 4), "\n")
  # ---- the reporter mutation, the same four substitutions in all four constructs ----
  # Read off the co-author's figure of these same constructs and then checked against our own
  # windows: C -> A on the first base of the CNGG(N), G -> U on both Gs, and C -> A on the base
  # immediately 3' of the EternaFold hairpin loop, which closes it. That last position is NOT a
  # fixed offset from the motif - the folded loop is 4 nt in Acap3, 5 in Ddn and 6 in Git1 - so it
  # is taken from the structure (the innermost pair's 3' partner), not counted from the C. The WT
  # base at all four positions is asserted, so a wrong structure cannot pass silently.
  mut <- NULL
  if (s$mutate) {
    ip2 <- d[pair > i]; bclose <- ip2[which.min(pair - i), pair]
    mi <- c(s$cg0, s$cg0 + 2, s$cg0 + 3, bclose)
    mut <- data.table(i = mi, to = c("A", "U", "U", "A"), x = d$x[mi + 1], y = d$y[mi + 1])
    stopifnot(d$nt[mi + 1] == c("C", "G", "G", "C"))
    occ <- rbind(d[, .(x, y)], num[, .(x = nx, y = ny)])
    MD <- env("MUT_D", 2.0)
    for (r in seq_len(nrow(mut))) {
      aa <- seq(0, 2 * pi, length.out = 97)[-97]
      cx <- mut$x[r] + MD * D * cos(aa); cy <- mut$y[r] + MD * D * sin(aa)
      clr <- sapply(seq_along(aa), function(q) min(sqrt((occ$x - cx[q])^2 + (occ$y - cy[q])^2)))
      q <- which.max(clr); mut[r, c("mx", "my") := .(cx[q], cy[q])]
      occ <- rbind(occ, data.table(x = cx[q], y = cy[q]))
    }
    cat("   mutate", paste(sprintf("%d%s>%s", mut$i + 1, d$nt[mut$i + 1], mut$to), collapse = " "), "\n")
  }
  list(d = d, num = num, mut = mut, D = D, smax = sm, MPAD = MPAD)
}
P <- lapply(STR, prep)
SC <- min(sapply(P, `[[`, "smax")) * env("SHRINK", 0.92)
layers <- list(); labs <- list(); FOOT <- vector("list", length(P))
for (k in seq_along(P)) {
  d <- P[[k]]$d; num <- P[[k]]$num; D <- P[[k]]$D
  r <- P[[k]]$MPAD * D / 2
  xb <- range(c(d$x, num$nx)) + c(-r, r); yb <- range(c(d$y, num$ny)) + c(-r, r)
  # centre the FOOTPRINT in the cell, not the bases: f[3]/f[4] say how far the end labels stick out
  # below/left of the base box, so shifting by them puts the whole drawn thing inside its own cell.
  f <- foot(c(d$x, num$nx), c(d$y, num$ny), d$x, d$y, SC, D, P[[k]]$MPAD)
  X0 <- box[[k]][1] + (box[[k]][2] - f[1]) / 2 - f[3] + env(paste0("DX", k), 0)
  Y0 <- box[[k]][3] + (box[[k]][4] - f[2]) / 2 - f[4] + env(paste0("DY", k), 0)
  FOOT[[k]] <- c(box[[k]][1] + (box[[k]][2] - f[1]) / 2, box[[k]][3] + (box[[k]][4] - f[2]) / 2, f[1], f[2])
  d[, `:=`(X = X0 + (x - xb[1]) * SC, Y = Y0 + (y - yb[1]) * SC, s = k)]
  num[, `:=`(NX = X0 + (nx - xb[1]) * SC, NY = Y0 + (ny - yb[1]) * SC, lab = i + 1, s = k)]
  mut <- P[[k]]$mut
  if (!is.null(mut)) mut[, `:=`(BX0 = X0 + (x - xb[1]) * SC, BY0 = Y0 + (y - yb[1]) * SC,
                                MX = X0 + (mx - xb[1]) * SC, MY = Y0 + (my - yb[1]) * SC, s = k)]
  P[[k]]$d <- d; P[[k]]$num <- num; P[[k]]$mut <- mut
}
for (k in seq_along(P)) {
  d <- P[[k]]$d; setorder(d, i); n <- nrow(d)
  ix <- pmin(pmax(seq_len(n) + 1L, 1L), n); iy <- pmin(pmax(seq_len(n) - 1L, 1L), n)
  d[, rot_deg := atan2(Y[ix] - Y[iy], X[ix] - X[iy]) * 180 / pi]
  P[[k]]$d <- d
}
Dm <- P[[1]]$D * SC
NT_PT <- env("NT_K", 0.78) * Dm / MM_PT; NUM_PT <- env("NUM_K", 0.68) * Dm / MM_PT
cat(sprintf("circle %.2f mm, letters %.2f pt, numbers %.2f pt\n", Dm, NT_PT, NUM_PT))
circ <- function(dt, cxn, cyn, r) { a <- seq(0, 2 * pi, length.out = 49)
  dt[, .(cx = .SD[[1]] + r * cos(a), cy = .SD[[2]] + r * sin(a)), by = .(s, i), .SDcols = c(cxn, cyn)] }
# SHAPE=1 (user, 2026-10-29): the four bases as four outlines instead of four letters. At 0.6 mm a
# letter is 1.3 pt and prints as a smudge; a shape still reads. A = triangle, G = square, C = circle,
# U = diamond - purine/pyrimidine does not map onto round/angular here, the pairs are chosen to stay
# apart at print size (pentagon and circle do not). Every shape is drawn at the radius that gives it
# the SAME AREA as the circle, so no base looks heavier than another, and all keep the same outline.
SHAPE <- Sys.getenv("SHAPE", "1") == "1"
# A square and a square-on-its-corner are the same shape to the eye at 0.66 mm (user, 2026-10-29),
# so U becomes a pentagon: triangle / square / circle / pentagon, four different silhouettes.
NSIDE <- c(A = 3, G = 4, C = 48, U = 5)
NROT  <- c(A = 90, G = 45, C = 0,  U = 90)   # point up on the triangle and the pentagon
# Equal AREA makes the triangle look far bigger than the circle (user, 2026-10-29): its circumradius
# is 1.56 R and the three points reach out past everything else. Equal WIDTH is the other extreme and
# makes it look small. SHP_MIX blends the two radii, 0 = width-matched, 1 = area-matched.
AREA_R <- function(n) if (n >= 24) 1 else sqrt(2 * pi / (n * sin(2 * pi / n)))
# half-width of a regular n-gon of circumradius 1 drawn point-up, i.e. what fills the circle's width
# 2026-10-31: this used to hard-code "+ pi/2", i.e. it assumed every glyph is drawn point-up.
# Only A and U are (NROT 90); G is drawn at 45 and C at 0. So the SQUARE was never actually
# width-matched - it came out 24 % narrower AND 26 % lighter than the circle, the only glyph
# short on both. It now uses the shape's own rotation.
WIDE_R <- function(b) { n <- NSIDE[[b]]
  if (n >= 24) 1 else 1 / max(abs(cos(seq(0, 2 * pi, length.out = n + 1)[-(n + 1)] +
                                      NROT[[b]] * pi / 180))) }
SHP_MIX <- env("SHP_MIX", 0.3)
# ROT_K (user, 2026-10-31): every glyph of a base used to be drawn at the same fixed angle, which
# reads as a printed pattern rather than a chain. Each glyph is now turned to follow the local
# backbone direction - the tangent through its two neighbours - so the symbols lean with the
# strand. It is deterministic, not jitter, and it does not change which shape a base is: the
# number of sides still identifies it. ROT_K=0 restores the fixed angles; 1 is full follow.
ROT_K <- env("ROT_K", 1)
SHP_R <- function(b) SHP_MIX * AREA_R(NSIDE[[b]]) + (1 - SHP_MIX) * WIDE_R(b)
shp <- function(dt, cxn, cyn, r) {
  rbindlist(lapply(names(NSIDE), function(b) {
    n <- NSIDE[[b]]; a <- seq(0, 2 * pi, length.out = n + 1) + NROT[[b]] * pi / 180
    # SHP_A defaults to 1.15 (2026-10-31): an equilateral triangle matched on width carries only
    # 67 % of the circle's ink and reads as the lightest base. 1.15 brings it to 0.89, level with
    # the pentagon, at the cost of reaching 27 % further than the circle at its points.
    rr <- r * SHP_R(b) * env(paste0("SHP_", b), if (b == "A") 1.15 else 1)
    d <- dt[nt == b]
    if (!nrow(d)) return(NULL)
    if (!'rot_deg' %in% names(d)) d <- copy(d)[, rot_deg := 0]   # the shape key never turns
    d[, { th <- a + ROT_K * rot_deg * pi / 180
          .(cx = .SD[[1]] + rr * cos(th), cy = .SD[[2]] + rr * sin(th)) },
      by = .(s, i), .SDcols = c(cxn, cyn)]
  }))
}
# shape key: one row per base, the glyph at BX and its letter to the right, rows running down from
# just under the colour bar. Same x as the bar, so the two keys share a left edge.
KEYB <- c("A", "G", "C", "U")
# the key hangs off the same left edge as the colour bar (user, 2026-10-29): the BOX starts at BX,
# so the glyph centre sits one pad plus one radius inside it
KROW <- data.table(nt = KEYB, kx = BX + KEY_PAD + env("KEY_R", 0.62),
                   ky = KEY_Y0 + KEY_H - KEY_PAD - KEY_DY / 2 + 0.6 - (seq_along(KEYB) - 1) * KEY_DY)
ckey <- (if (SHAPE) shp else circ)(KROW[, .(s = 1L, i = .I, nt, kx, ky)], "kx", "ky", env("KEY_R", 0.62))
# the key is a box, so it reads as a key and not as four more bases that fell off a structure
KBOX <- c(x0 = BX,
          x1 = max(KROW$kx) + env("KEY_R", 0.62) + 0.9 + txt_w("A", FONT_PT) + KEY_PAD,
          y0 = KEY_Y0, y1 = KEY_Y0 + KEY_H)
D_ <- rbindlist(lapply(P, `[[`, "d")); N_ <- rbindlist(lapply(P, `[[`, "num"))
# GLYPH_K: the drawn glyph as a fraction of the circle pitch. At 1.0 paired glyphs are 0.09 mm
# apart and the base-pair rung has nowhere to show; 0.84 opens the ladder without changing geometry.
GLYPH_K <- env("GLYPH_K", 1.00)
cn <- (if (SHAPE) shp else circ)(D_, "X", "Y", Dm * GLYPH_K / 2)[D_[, .(s, i, pc)], on = c("s", "i")]
cnum <- circ(N_, "NX", "NY", Dm * GLYPH_K / 2)
bb <- D_[, .(x0 = X[-.N], y0 = Y[-.N], x1 = X[-1], y1 = Y[-1]), by = s]
# BASE PAIRS (user, 2026-10-29): a grey rung between the two partners of every pair, drawn UNDER
# the shapes so it reads as the ladder of the helix and never cuts across a base. Each pair is taken
# once (pair > i), and the rung stops at the two glyphs' edges rather than running centre to centre.
PR <- D_[pair > i][, .(s, i, pair, X, Y)]
PR <- PR[D_[, .(s, pair = i, X2 = X, Y2 = Y)], on = .(s, pair), nomatch = 0]
PR[, L := sqrt((X2 - X)^2 + (Y2 - Y)^2)][, `:=`(px = (X2 - X) / L, py = (Y2 - Y) / L)]
bb[, L := sqrt((x1 - x0)^2 + (y1 - y0)^2)][, `:=`(ux = (x1 - x0) / L, uy = (y1 - y0) / L)]
D_[, mot := FALSE]
for (k in seq_along(STR)) D_[s == k & i %in% (STR[[k]]$cg0 + 0:4), mot := TRUE]
shade <- rbindlist(lapply(seq_along(P), function(k) P[[k]]$d[i %in% (STR[[k]]$cg0 + 0:4)][order(i)]))
# One label per ELEMENT again (user, 2026-10-29): Ddn's two hairpins each carry the name under
# their own sub-cell. The panel grid is unchanged - Ddn still owns a double cell, so the two names
# land on the same column pitch as every other gene.
PIDX <- integer(length(STR))
for (i in seq_along(PAN)) PIDX[PAN[[i]]] <- i
LAB <- rbindlist(lapply(seq_along(STR), function(k) data.table(
  s = k, x = env(paste0("L", k, "X"), box[[k]][1] + box[[k]][2] / 2),
  y = env(paste0("L", k, "Y"), PBOX[[PIDX[k]]][3] + env("LAB_Y", 0.9)),
  l1 = sprintf("italic('%s')", STR[[k]]$gene),
  w  = txt_w(STR[[k]]$gene, LAB_PT, TRUE),
  l2 = "")))
# Nineteen labels across a fixed 8.5 cm collide long before the structures do, and a collision here
# reads as one run-on word ("Kifc2-201Slc25a22-201"). Measure it rather than look at it: any two
# labels whose boxes overlap by more than LAB_TOL mm stop the script.
LAB[, `:=`(x0 = x - w / 2, x1 = x + w / 2)]
LAB[, row := round(y, 2)]
cat("label rows:", paste(LAB[, .N, by = row][, sprintf("%.1f n%d", row, N)], collapse = " "), "
")
lab_ov <- LAB[LAB, on = .(row), allow.cartesian = TRUE][s < i.s][, ov := pmin(x1, i.x1) - pmax(x0, i.x0)][ov > -env("LAB_TOL", 0.3)]
if (nrow(lab_ov)) stop(sprintf("gene labels collide (%s). Use TX_SHOW=0, a smaller LAB_PT or fewer columns.",
  paste(lab_ov[, sprintf("%s/%s by %.2f mm", s, i.s, ov)], collapse = ", ")))
# 5' / 3' ends (user 2026-10-21): just beyond the first / last base, continuing the backbone direction
# With the base letters off (19 structures), 5' and 3' are the only text inside a structure, so they
# are set at an ABSOLUTE size (END_PT) instead of scaling with the circle, and each is tied to its
# terminal base by a leader. The leader starts at the circle edge and stops END_CLR mm short of the
# label, the house clearance (0.4-0.7 mm) - it must never touch the text and never float a mm away.
END_PT  <- env("END_PT", 5)
END_CLR <- env("END_CLR", 0.55)
# The two ends leave the outermost pair side by side, so their labels print on top of each other
# ("53'" in the first draft). Fan them apart about the mean direction until they are END_SEP degrees
# apart - the leaders then diverge and each label sits over its own strand. Rotation only; the
# anchor base and the leader's start are untouched, so the leader still points at the right base.
ends <- D_[, { n <- .N; u1 <- c(X[1] - X[2], Y[1] - Y[2]); u2 <- c(X[n] - X[n - 1], Y[n] - Y[n - 1])
  u1 <- u1 / sqrt(sum(u1^2)); u2 <- u2 / sqrt(sum(u2^2))
  a1 <- atan2(u1[2], u1[1]); a2 <- atan2(u2[2], u2[1]); d <- atan2(sin(a2 - a1), cos(a2 - a1))
  if (abs(d) < SEP) { h <- (SEP - abs(d)) / 2 * sign(if (d == 0) 1 else d)
                      u1 <- rot(u1, -h); u2 <- rot(u2, h) }
  k <- Dm / 2 + env("END_D", 0.30) * END_PT * MM_PT
  .(x = c(X[1] + k * u1[1], X[n] + k * u2[1]), y = c(Y[1] + k * u1[2], Y[n] + k * u2[2]),
    bx = c(X[1], X[n]), by = c(Y[1], Y[n]), ux = c(u1[1], u2[1]), uy = c(u1[2], u2[2]),
    lab = c("5′", "3′")) }, by = s]
# half the label box along the leader, so the gap is measured from the glyph, not from its anchor
ends[, hw := (txt_w(lab, END_PT) / 2 + END_CLR)]
ends[, `:=`(lx0 = bx + ux * Dm / 2, ly0 = by + uy * Dm / 2,
            lx1 = x - ux * hw,      ly1 = y - uy * hw)]
# a leader shorter than this is not a line, it is a smudge: push the label out until it clears
ends[sqrt((lx1 - lx0)^2 + (ly1 - ly0)^2) < env("END_MIN", 0.45),
     `:=`(x = x + ux * 0.5, y = y + uy * 0.5, lx1 = lx1 + ux * 0.5, ly1 = ly1 + uy * 0.5)]
# ---- hand placement (user: "인터렉티브 열어") ----------------------------------------------
# END_SPEC is a csv of id,lab,x,y in mm written by label_drag_ends.py. A row in it REPLACES the
# searched position for that end, and only for that end; everything without a row keeps the search.
# The spec is applied after the search so a stale row can be spotted: the clash report still runs.
ENDSPEC <- Sys.getenv("END_SPEC", "../data/fig6e_end_spec.csv")
# NO 5'/3' ON TOP OF A BASE (user, 2026-10-29). The label box is tested against every drawn glyph of
# every structure - bases, number badges, mutant badges - and slid outwards along its own leader
# until it is clear. Sliding, never shrinking: the leader grows, the label keeps its size.
GLY <- rbind(D_[, .(gx = X, gy = Y)], N_[, .(gx = NX, gy = NY)],
             if (nrow(M_ <- rbindlist(lapply(P, `[[`, "mut")))) M_[, .(gx = MX, gy = MY)] else NULL)
clash <- function(cx, cy, done) {
  if (any(abs(GLY$gx - cx) < EHW + Dm / 2 & abs(GLY$gy - cy) < EHH + Dm / 2)) return(TRUE)
  # ... and never on another 5'/3'. The two ends of one structure leave side by side, so without
  # this they print on top of each other however far apart their directions are fanned.
  if (nrow(done) && any(abs(done$x - cx) < 2 * EHW + env("END_GAP", 0.5) &
                        abs(done$y - cy) < 2 * EHH + env("END_GAP", 0.5) * 0.6)) return(TRUE)
  if (cx + EHW > KBOX[["x0"]] - 0.4 && cx - EHW < KBOX[["x1"]] + 0.4 &&
      cy + EHH > KBOX[["y0"]] - 0.4 && cy - EHH < KBOX[["y1"]] + 0.4) return(TRUE)
  # ... and never inside a gene label, which is what pushing a label downwards runs into first
  # LAB_CLR is a real gap, not a touch test: Acap3's 3' printed flush against its own gene label
  LH <- LAB_PT * MM_PT * 0.55 + env("LAB_CLR", 1.3); LW <- env("LAB_CLR", 1.3)
  any(cx + EHW > LAB$x0 - LW & cx - EHW < LAB$x1 + LW & cy + EHH > LAB$y - LH & cy - EHH < LAB$y + LH) }
placed <- ends[0, .(x, y)]
# Pushing straight out along one direction gets stuck when that direction runs into the gene label
# or the key box (Timp2's 3' left the panel that way). Search the ring around the terminal base
# instead: widening radii, all angles, and among the clear positions take the one closest to the
# direction the strand actually leaves in, so the label still reads as belonging to that end.
# THE LEADER MUST NOT CROSS ANOTHER BASE (user, 2026-10-31). The search above only ever tested
# where the LABEL lands; the line joining it to its base was free to run straight over the middle
# of the structure, which is worse than a label sitting plainly beside its own base. A candidate
# is rejected when the segment from the anchor base to the text passes within LEAD_CLR of any
# other glyph. The anchor itself is excluded, and only the drawn part of the line is tested - it
# starts at the edge of its base and stops hw short of the text.
LEAD_CLR <- env("LEAD_CLR", 0.30)
leader_clear <- function(bx, by, cx, cy, hw) {
  L <- sqrt((cx - bx)^2 + (cy - by)^2)
  if (L < 1e-9) return(TRUE)
  ux <- (cx - bx) / L; uy <- (cy - by) / L
  t0 <- Dm / 2; t1 <- L - hw
  if (t1 - t0 < 1e-6) return(TRUE)
  ts <- seq(t0, t1, length.out = 14)
  px <- bx + ux * ts; py <- by + uy * ts
  keep <- (GLY$gx - bx)^2 + (GLY$gy - by)^2 > (Dm * 0.25)^2      # drop the anchor base itself
  ox <- GLY$gx[keep]; oy <- GLY$gy[keep]
  rr <- (Dm / 2 + LEAD_CLR)^2
  for (k in seq_along(px)) if (any((ox - px[k])^2 + (oy - py[k])^2 < rr)) return(FALSE)
  TRUE
}
inpanel <- function(cx, cy) cx - EHW > 0.2 && cx + EHW < W - 0.2 && cy - EHH > 0.2 && cy + EHH < H - 0.2
for (r in seq_len(nrow(ends))) {
  bx <- ends$bx[r]; by <- ends$by[r]; a0 <- atan2(ends$uy[r], ends$ux[r])
  r0 <- Dm / 2 + ED; got <- FALSE
  for (rad in seq(r0, r0 + 6, by = 0.15)) {
    aa <- a0 + c(0, outer(c(1, -1), seq(5, 180, by = 5))) * pi / 180
    # downwards is where the gene label lives, so a candidate that goes down pays for it and only
    # wins when nothing sideways or upwards is free (Acap3's 3' sat on its own label this way)
    cand <- data.table(a = aa)[, `:=`(cx = bx + rad * cos(a), cy = by + rad * sin(a))]
    hwr <- ends$hw[r]
    cand[, ok := mapply(function(u, v) !clash(u, v, placed) && inpanel(u, v) &&
                        leader_clear(bx, by, u, v, hwr), cx, cy)]
    cand <- cand[ok == TRUE]
    if (nrow(cand)) {
      cand[, cost := abs(atan2(sin(a - a0), cos(a - a0))) + env("DOWN_COST", 0.6) * pmax(0, -sin(a))]
      b <- cand[which.min(cost)]
      ends[r, `:=`(x = b$cx, y = b$cy)]; got <- TRUE }
    if (got) break }
  if (!got) stop(sprintf("no free spot for %s of s%d", ends$lab[r], ends$s[r]))
  placed <- rbind(placed, ends[r, .(x, y)])
  d0 <- sqrt((ends$x[r] - bx)^2 + (ends$y[r] - by)^2)
  if (d0 > r0 + 0.2) cat(sprintf("   %s of s%d moved to %.1f mm from its base
", ends$lab[r], ends$s[r], d0))
}
ends[, `:=`(id = sapply(s, function(k) STR[[k]]$id), hand = FALSE)]
if (file.exists(ENDSPEC)) {
  sp <- fread(ENDSPEC)
  # A HAND PLACEMENT IS AN OFFSET, NOT A COORDINATE (user, 2026-10-29). Stored as absolute mm it
  # dies the moment the panel is resized, and the search silently takes the label back - which is
  # what happened to Acap3 at 60.3 -> 53 mm. dx/dy are measured from the label's OWN anchor base in
  # units of the glyph pitch, so the placement rides the structure through any size or layout change.
  stopifnot(all(c("id", "lab", "dx", "dy") %in% names(sp)))
  hit <- ends[sp, on = .(id, lab), nomatch = 0]
  if (nrow(hit)) {
    ends[sp, on = .(id, lab), `:=`(x = bx + i.dx * Dm, y = by + i.dy * Dm, hand = TRUE)]
    cat(sprintf("   hand-placed from %s: %s
", basename(ENDSPEC),
                paste(hit[, paste0(id, " ", lab)], collapse = ", "))) }
  stale <- sp[!ends, on = .(id, lab)]
  if (nrow(stale)) cat(sprintf("   NOTE %d spec rows match nothing: %s
", nrow(stale),
                               paste(stale[, paste0(id, " ", lab)], collapse = ", ")))
}
# RECOMPUTE THE LEADER FROM WHERE THE LABEL ACTUALLY IS (2026-10-31). ux/uy and the leader ends
# were worked out from the FIRST guess at the label position, before the clash search and before
# any hand placement. Neither of those touched them, so a label that had been pushed aside kept a
# leader pointing in the old direction, stopping short of the text and starting off its own base -
# which is why Ncdn's 5' and Slc25a22's 5' looked unattached to anything. Direction and both ends
# are taken from the base and the final label position now, so the line always joins the two.
ends[, L_ := pmax(1e-9, sqrt((x - bx)^2 + (y - by)^2))]
ends[, `:=`(ux = (x - bx) / L_, uy = (y - by) / L_)]
ends[, `:=`(lx0 = bx + ux * Dm / 2, ly0 = by + uy * Dm / 2,
            lx1 = x - ux * hw,      ly1 = y - uy * hw)]
ends[, L_ := NULL]

# BACKDROP=1 draws the panel with the ends left off and writes their searched positions, which is
# what the drag page loads: the page must never re-measure the panel, or a millimetre of
# disagreement moves every label.
if (nzchar(Sys.getenv("BACKDROP"))) {
  fwrite(ends[, .(id, lab, x, y, bx, by)], Sys.getenv("BACKDROP"))
  fwrite(data.table(W = W, H = H), sub("[.]csv$", "_panel.csv", Sys.getenv("BACKDROP")))
  ends <- ends[0] }
# The end labels are the last thing placed, so they are the last thing checked: every 5'/3' box must
# sit inside the panel and clear of every gene label. Measured, not looked at - the first draft of
# this panel shipped with Kifc2's 3' off the left edge and Timp2's 5' inside its own gene label.
ends[, `:=`(ex0 = x - EHW, ex1 = x + EHW, ey0 = y - EHH, ey1 = y + EHH)]
off <- ends[hand == FALSE & (ex0 < 0.2 | ex1 > W - 0.2 | ey0 < 0.2 | ey1 > H - 0.2)]
if (nrow(off)) stop(sprintf("5'/3' label outside the panel: %s",
  paste(off[, sprintf("s%d %s at (%.1f, %.1f)", s, lab, x, y)], collapse = ", ")))
cross <- CJ(e = seq_len(nrow(ends)), l = seq_len(nrow(LAB)))[
  , .(ov_x = pmin(ends$ex1[e], LAB$x1[l]) - pmax(ends$ex0[e], LAB$x0[l]),
      ov_y = pmin(ends$ey1[e], LAB$y[l] + LAB_PT * MM_PT * 0.55) -
             pmax(ends$ey0[e], LAB$y[l] - LAB_PT * MM_PT * 0.55), e, l)][ov_x > 0 & ov_y > 0]
cross <- cross[!ends$hand[e]]
if (nrow(cross)) stop(sprintf("5'/3' label overlaps a gene label: %s",
  paste(cross[, sprintf("%s(s%d) x %s", ends$lab[e], ends$s[e], LAB$l1[l])], collapse = ", ")))
# the substitution is drawn as the SHAPE of the base it becomes (user, 2026-10-29), in the mutant
# green - a lettered badge was a 1.45 pt letter, i.e. nothing. shp() keys on a column called nt.
# THE TRANSCRIPT AND LOCUS SIT IN THE CELL (user, 2026-10-29), not under the gene name: every cell
# has a large empty quadrant opposite the hairpin, and that is where the two lines go. The spot is
# searched, not guessed - a grid over the cell, keep the points whose text box holds no ink, and
# take the one whose box centre is farthest from the nearest drawn thing.
NOTE_PT <- env("NOTE_PT", 3.6)
INK <- rbind(D_[, .(ix = X, iy = Y)], N_[, .(ix = NX, iy = NY)],
             if (nrow(M_)) M_[, .(ix = MX, iy = MY)] else NULL,
             ends[, .(ix = x, iy = y)],
             LAB[, .(ix = rep(x, 3) + rep(c(-1, 0, 1), each = .N) * w / 2, iy = rep(y, 3))])
# placed sequentially, each note added to the ink, so two notes in neighbouring cells cannot drift
# into each other across the gutter
NOTE <- rbindlist(lapply(seq_along(STR), function(k) {
  # the transcript id is dropped (user, 2026-10-29) - it goes in the legend; the window splits over
  # two lines so the note is a compact block beside the hairpin rather than a wide strip
  ww <- gsub("[()]", "", STR[[k]]$win)
  t1 <- paste0(sub("-.*$", "", ww), "–"); t2 <- sub("^.*-", "", ww)
  bk <- box[[k]]
  mg <- env("NOTE_MG", 0.5)
  ink <- INK[ix > bk[1] - 3 & ix < bk[1] + bk[2] + 3 & iy > bk[3] - 3 & iy < bk[3] + bk[4] + 3]
  # ask for a generous gap first and give ground only if the cell has nowhere that clean
  # Ask for a real gap and, if the cell has nowhere that clean, SHRINK THE TEXT rather than let it
  # touch a 3' label (Kctd13 printed "3'(1219-1253)" when the pad was allowed to fall to nothing).
  cand2 <- NULL; pt <- NOTE_PT
  for (shrink in c(1, 0.9, 0.8, 0.72)) {
    pt <- NOTE_PT * shrink
    hw <- max(txt_w(t1, pt), txt_w(t2, pt)) / 2 + 0.25; hh <- pt * MM_PT * 1.15
    gx <- seq(bk[1] + hw + mg, bk[1] + bk[2] - hw - mg, length.out = 17)
    gy <- seq(bk[3] + hh + mg, bk[3] + bk[4] - hh - mg, length.out = 17)
    cand <- CJ(x = gx, y = gy)
    for (pad in c(1.0, 0.8, 0.6, 0.45, 0.35)) {
      cand[, free := mapply(function(cx, cy)
            !any(abs(ink$ix - cx) < hw + pad * Dm & abs(ink$iy - cy) < hh + pad * Dm), x, y)]
      if (any(cand$free)) { cand2 <- cand[free == TRUE]; break } }
    if (!is.null(cand2)) break }
  if (is.null(cand2)) stop(sprintf("no room for the locus note of %s", STR[[k]]$gene))
  cand <- cand2
  # Farthest-from-ink put the note in the emptiest corner, which is often nearer the NEIGHBOUR's
  # structure than its own (user: you cannot tell whose it is). Hug the owner instead: among the
  # spots that are clear, take the one closest to this structure's own centre.
  # anchor on the CNGG(N) loop, not the structure centroid: the note is read against the hairpin
  # it names, and at the far end of a 35-nt stem it stops looking connected to anything (user)
  own <- D_[s == k & i %in% (STR[[k]]$cg0 + 0:4), .(cx = mean(X), cy = mean(Y))]
  cand[, d := sqrt((x - own$cx)^2 + (y - own$cy)^2)]
  b <- cand[which.min(d)]
  if (pt < NOTE_PT) cat(sprintf("   %s note set at %.1f pt to keep its clearance
", STR[[k]]$gene, pt))
  # the gene labels and the notes already placed are ink too
  INK <<- rbind(INK, data.table(ix = b$x + seq(-hw, hw, length.out = 5), iy = b$y - hh * 0.6),
                     data.table(ix = b$x + seq(-hw, hw, length.out = 5), iy = b$y + hh * 0.6))
  data.table(s = k, x = b$x, y = b$y, t1 = t1, t2 = t2, pt = pt) }))
cmut <- if (nrow(M_)) { Mn <- copy(M_)[, nt := to]
                        (if (SHAPE) shp else circ)(Mn, "MX", "MY", Dm * GLYPH_K / 2) } else M_
# the leader runs edge to edge, from the WT base to its replacement, never between centres
if (nrow(M_)) M_[, L := sqrt((MX - BX0)^2 + (MY - BY0)^2)][, `:=`(ux = (MX - BX0) / L, uy = (MY - BY0) / L)]
# The mutant badge was a green that reads as the same ink as the pale-lime CNGG(N) band
# (user, 2026-10-29). Orange sits away from both the band and the purple conservation scale.
MUTC <- Sys.getenv("MUT_COL", "#E8590C")
bar <- data.table(v = seq(0, 1, length.out = 201))[, `:=`(y0 = BY + BAR_H * (v - 0.0025), y1 = BY + BAR_H * (v + 0.0025))]
ticks <- data.table(v = c(0, 0.25, 0.5, 0.75, 1), lab = c("0", "0.25", "0.50", "0.75", "1.00"))
TLX <- BX + BAR_W + TICK + 0.4; TTX <- TLX + txt_w("1.00") + 1.6

PB <- rbindlist(lapply(PBOX, function(b) data.table(x0 = b[1], x1 = b[1] + b[2], y0 = b[3], y1 = b[3] + b[4])))
p <- ggplot() +
  (if (Sys.getenv("BORDER", "0") == "1")
     geom_rect(data = PB, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = NA,
               colour = Sys.getenv("PANEL_COL", "#B0B0B0"), linewidth = lw(env("PANEL_LW", 0.4)))
   else geom_blank()) +
  geom_path(data = shade, aes(X, Y, group = s), colour = Sys.getenv("SHADE_COL", "#E5EFB8"), lineend = "round", linejoin = "round",
            linewidth = lw(env("SHADE_K", 2.15) * Dm / MM_PT)) +
  geom_segment(data = bb, aes(x = x0 + ux * Dm * GLYPH_K / 2, y = y0 + uy * Dm * GLYPH_K / 2,
                              xend = x1 - ux * Dm * GLYPH_K / 2, yend = y1 - uy * Dm * GLYPH_K / 2),
               colour = EDGE, linewidth = lw(0.25)) +
  geom_segment(data = PR, aes(x = X + px * Dm * env("PAIR_IN", 0.30), y = Y + py * Dm * env("PAIR_IN", 0.30),
                              xend = X2 - px * Dm * env("PAIR_IN", 0.30), yend = Y2 - py * Dm * env("PAIR_IN", 0.30)),
               colour = Sys.getenv("PAIR_COL", "#9A9A9A"), linewidth = lw(env("PAIR_LW", 0.45))) +
  geom_polygon(data = cn, aes(cx, cy, group = interaction(s, i), fill = pc), colour = EDGE, linewidth = lw(0.2)) +
  geom_text(data = if (NT_SHOW == "all") D_ else if (NT_SHOW == "motif") D_[mot == TRUE] else D_[0],
            aes(X, Y, label = nt), family = FONT, fontface = "bold", size = NT_PT * MM_PT,
            colour = "#1A1A1A") +
  # THE LEADER WAS NEVER DRAWN (found 2026-10-31). lx0/ly0 -> lx1/ly1 have been computed since the
  # panel was written, and the comment above them describes the house clearance the leader keeps,
  # but no layer ever put a line on the page: the 5' and 3' labels floated, and whenever the clash
  # search pushed one aside there was nothing left saying which base it belonged to (Ncdn and
  # Slc25a22 were the two that made it obvious). It starts at the edge of its own base and stops
  # END_CLR mm short of the text. Drawn under the label, and only when it is long enough to read as
  # a line rather than a smudge. END_LEAD=0 turns it off.
  (if (env("END_LEAD", 1) > 0 && nrow(ends))
     geom_segment(data = ends[sqrt((lx1 - lx0)^2 + (ly1 - ly0)^2) >= env("END_MIN", 0.45)],
                  aes(x = lx0, y = ly0, xend = lx1, yend = ly1),
                  linewidth = lw(0.35), colour = "grey35")
   else geom_blank()) +
  geom_text(data = ends, aes(x, y, label = lab), family = FONT, size = END_PT * MM_PT, colour = "black") +
  geom_polygon(data = cnum, aes(cx, cy, group = interaction(s, i)), fill = "white", colour = EDGE, linewidth = lw(0.2)) +
  geom_text(data = N_, aes(NX, NY, label = lab), family = FONT, fontface = "bold", size = NUM_PT * MM_PT, colour = "#1A1A1A") +
  geom_segment(data = M_, aes(x = BX0 + ux * Dm * 0.56, y = BY0 + uy * Dm * 0.56,
                              xend = MX - ux * Dm * 0.56, yend = MY - uy * Dm * 0.56),
               colour = EDGE, linewidth = lw(0.3), linetype = "12") +
  geom_polygon(data = cmut, aes(cx, cy, group = interaction(s, i)), fill = MUTC, colour = EDGE,
               linewidth = lw(0.2)) +
  geom_text(data = NOTE, aes(x, y + pt * MM_PT * 0.62, label = t1, size = pt * MM_PT), family = FONT,
            colour = Sys.getenv("LABCOL", "black"), show.legend = FALSE) +
  geom_text(data = NOTE, aes(x, y - pt * MM_PT * 0.62, label = t2, size = pt * MM_PT), family = FONT,
            colour = Sys.getenv("LABCOL", "black"), show.legend = FALSE) +
  scale_size_identity() +
  geom_text(data = LAB, aes(x, y, label = l1), parse = TRUE, family = FONT, size = LAB_PT * MM_PT, vjust = 0, colour = Sys.getenv("LABCOL", "black")) +
  (if (ONE_LINE) geom_blank() else
     geom_text(data = LAB, aes(x, y - env("L2_DY", 0.35), label = l2), family = FONT,
               size = env("L2_PT", 4.4) * MM_PT, vjust = 1, colour = Sys.getenv("LABCOL", "black"))) +
  geom_rect(data = bar, aes(xmin = BX, xmax = BX + BAR_W, ymin = y0, ymax = y1, fill = v), colour = NA) +
  annotate("rect", xmin = BX, xmax = BX + BAR_W, ymin = BY, ymax = BY + BAR_H, fill = NA, colour = "black", linewidth = lw(0.4)) +
  geom_segment(data = ticks, aes(x = BX + BAR_W, xend = BX + BAR_W + TICK, y = BY + v * BAR_H, yend = BY + v * BAR_H),
               colour = "black", linewidth = lw(0.4)) +
  geom_text(data = ticks, aes(TLX, BY + v * BAR_H, label = lab), hjust = 0, family = FONT, size = FONT_PT * MM_PT) +
  annotate("rect", xmin = KBOX[["x0"]], xmax = KBOX[["x1"]], ymin = KBOX[["y0"]], ymax = KBOX[["y1"]],
           fill = NA, colour = "black", linewidth = lw(0.4)) +
  geom_polygon(data = ckey, aes(cx, cy, group = i), fill = "white", colour = EDGE, linewidth = lw(0.4)) +
  geom_text(data = KROW, aes(kx + env("KEY_R", 0.62) + 0.9, ky, label = nt), hjust = 0, family = FONT,
            size = FONT_PT * MM_PT) +
  annotate("text", x = TTX, y = BY + BAR_H / 2, label = Sys.getenv("CBAR_LAB", "phastCons"), angle = -90, family = FONT,
           size = FONT_PT * MM_PT, vjust = 0) +
  scale_fill_gradient(low = "white", high = CMAX, limits = c(0, 1), guide = "none") +
  coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
nm <- sprintf("Fig6E_stemloops%s_%gx%gmm", Sys.getenv("TAG", if (Sys.getenv("BORDER", "0") == "1") "_grid" else "_vA2"), W, H); SVG <- tempfile(fileext = ".svg")
ggsave(file.path("..", "png", paste0(nm, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(SVG, p, width = W, height = H, units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(SVG, file.path("..", "pdf", paste0(nm, ".pdf"))); file.copy(SVG, file.path("..", "svg", paste0(nm, ".svg")), overwrite = TRUE)
cat("wrote", nm, "\n")
