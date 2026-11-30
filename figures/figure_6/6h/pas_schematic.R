# 3'-end gene-model strips for the DRS isoform figure (2026-10-10). One strip per gene, the width of a gene block of
# DRS_isoform_hit_*_fig4style (46 mm): TWO rows, the PAS1 isoform on top and the PAS2 isoform below (user: "draw each
# PAS separately"), matching the PAS1 / PAS2 columns of the data panels. 5' -> 3' left to right (Timp2, minus strand,
# flipped). CDS = dark-grey tall box, 3'UTR = white thin box, intron = line; a row ENDS at its PAS and the 3'UTR
# length (stop codon -> PAS) is written right after it. All text 7 pt, as every label of the isoform figure
# (user, 2026-10-10: "match the text sizes, make it nicer").
# Coordinates: Ensembl GRCm39 release 116 transcripts matched to each PAS (dcko_hits_utr.csv: Timp2 111 / 2,639,
# Mef2c 3,712 / 4,447, Agap3 691 / 436 nt - re-derived and checked below).
#   Timp2 ENSMUST00000017610 (chr11 -): last exon 118191887-118194722, stop 118194525-27, PAS1 118194414, PAS2 118191886
#   Mef2c ENSMUST00000486584 (chr13 +): last exon 83810426-83815555, stop 83810748-50, PAS1 83814462, PAS2 83815197
#     (the annotated exon runs 358 nt past PAS2; drawn to PAS2, the site the DRS reads use)
#   Agap3 (chr5 +): NOT tandem-UTR APA - the isoforms share exons up to 24684629-24684787, then
#     PAS1 isoform ENSMUST00000536101: 24685483-24685571, last exon 24687264-24688179 (stop 24687487-89), PAS1 24688180
#     PAS2 isoform ENSMUST00000024123: 10 more exons, last exon 24706395-24707048 (stop 24706599-601), PAS2 24707037
#     drawn with INTRONS COMPRESSED to INTRON_MM each (exons to scale) - genome to scale its 100-nt exons were a barcode.
# ANNOT=vM35 (user 2026-10-21, "everything must be vM35"): gene models from GENCODE vM35 = Ensembl 112
# (Mus_musculus.GRCm39.112.gtf.gz). Timp2 (ENSMUST00000017610), Mef2c (canonical ENSMUST00000163888; its last exon
# now ends AT PAS2) and the Agap3 PAS2 isoform (ENSMUST00000024123, last exon to 24707045) give the same drawing and
# lengths. ENSMUST00000536101 (Agap3 PAS1) does not exist in vM35; the vM35 PAS1 isoform is ENSMUST00000199856 (TSL5,
# basic): shared exon 24684629-24684787, then the last exon 24687264-24688182 directly (no 89-nt exon), stop
# 24687324-26 -> 3' UTR 854 nt (e116: 691). Default ANNOT=e116 reproduces the old files.
# Output pas_schematic/{png,svg,pdf}/PAS_schematic_<gene>_<w>x<h>mm (ANNOT=vM35: "_vM35" added).
suppressPackageStartupMessages({ library(ggplot2) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- file.path(HERE, "pas_schematic")
FONT <- "Arial"; TXT_PT <- 7; LINE_PT <- 0.5
W <- 46; H <- 12                                    # mm
CDS_COL <- "#616161"; CDS_H <- 1.7; UTR_H <- 0.95   # box heights, mm
# every stroke 0.5 pt, as the bar / box outlines and axes of the panels below (user, 2026-10-10: line widths
# and box sizes were not uniform); CDS and UTR boxes both outlined in black
BOX_LW <- LINE_PT
ROW_Y <- c(8.6, 5.0)                                # PAS1 row, PAS2 row (mm from the bottom)
BAR_GAP <- 1.5; BAR_Y <- ROW_Y[2] - CDS_H / 2 - BAR_GAP   # scale bar: 1.5 mm under the PAS2 row
INTRON_MM <- 0.9                                    # Agap3: every intron drawn this long
STUB_MM <- 1.6                                      # Timp2 / Mef2c: intron stub before the last exon
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
fmt <- function(n) if (n >= 1000) sprintf("%.1f kb", n / 1000) else paste(n, "nt")
tw <- function(s) systemfonts::string_width(s, family = FONT, size = TXT_PT, res = 72) * 25.4 / 72   # text width, mm
GAP_MM <- 0.8                                       # text-to-drawing gap
# WT PAS usage in brackets after the row name (user, 2026-10-20: "show which PAS is the major one in WT"), from
# apa_wt_usage.csv (apa_vM35.py reads; WT reads at the PAS / WT reads at PAS1 + PAS2, rounded to sum 100). The label
# column widens and the drawings shrink by the same amount - one scale for all three genes, as before.
USAGE_F <- file.path(Sys.getenv("IN_DIR", file.path(HERE, "..", "data")), "apa_wt_usage.csv")   # archive 2026-10-23: was next to the script
USAGE <- if (Sys.getenv("SCH_USAGE", "1") == "1" && file.exists(USAGE_F)) read.csv(USAGE_F) else NULL
row_labels <- function(gene) if (is.null(USAGE)) c("PAS1", "PAS2") else
  vapply(c("PAS1", "PAS2"), function(k) sprintf("%s (%d%%)", k, USAGE$pct_round[USAGE$gene == gene & USAGE$isoform == k]), "")
# SCH_LEFT mm of white before the PAS labels (user, 2026-10-20: "a little space left of PAS1/2"); the drawings shrink by it
LEFT_PAD <- as.numeric(Sys.getenv("SCH_LEFT", "0.8"))
LAB_W <- LEFT_PAD + max(tw(if (is.null(USAGE)) c("PAS1", "PAS2") else unlist(lapply(unique(USAGE$gene), row_labels)))) + GAP_MM + 0.1  # left: row names
ANNOT <- Sys.getenv("ANNOT", "e116")
LEN_W <- max(tw(c("111 nt", "2.6 kb", "3.7 kb", "4.4 kb", if (ANNOT == "vM35") "854 nt" else "691 nt", "436 nt"))) + GAP_MM + 0.1   # right: lengths

# a row = ordered exon blocks; each block = consecutive segments (type, length nt) with no intron between them
blk <- function(...) { a <- list(...); data.frame(type = names(a), nt = unlist(a)) }
genes <- list(
  Timp2 = list(rows = list(list(blk(cds = 198, utr = 111)), list(blk(cds = 198, utr = 2639))), stub = TRUE, bar = 1000),
  Mef2c = list(rows = list(list(blk(cds = 325, utr = 3712)), list(blk(cds = 325, utr = 4447))), stub = TRUE, bar = 1000),
  Agap3 = list(rows = list(
    list(blk(cds = 24684787 - 24684629 + 1), blk(cds = 24685571 - 24685483 + 1),
         blk(cds = 24687489 - 24687264 + 1, utr = 691)),
    c(list(blk(cds = 24684787 - 24684629 + 1)),
      lapply(list(c(24688339, 24688431), c(24692787, 24692891), c(24697956, 24698124), c(24701731, 24701901),
                  c(24703068, 24703205), c(24704656, 24704810), c(24704913, 24705003), c(24705121, 24705343),
                  c(24706008, 24706263)), function(e) blk(cds = e[2] - e[1] + 1)),
      list(blk(cds = 24706601 - 24706395 + 1, utr = 436)))), stub = FALSE, bar = 1000))
# the drawn pieces must equal the coordinates: CDS part of the last exons and the UTR lengths
stopifnot(118194722 - 118194525 + 1 == 198, 83810750 - 83810426 + 1 == 325,
          118194524 - 118194414 + 1 == 111, 118194524 - 118191886 + 1 == 2639,
          83814462 - 83810751 + 1 == 3712, 83815197 - 83810751 + 1 == 4447,
          24688180 - 24687490 + 1 == 691, 24707037 - 24706602 + 1 == 436)

if (ANNOT == "vM35") {   # Agap3 PAS1 isoform = ENSMUST00000199856 (vM35): shared exon, then the last exon (CDS 63 nt incl. stop)
  genes$Agap3$rows[[1]] <- list(blk(cds = 24684787 - 24684629 + 1), blk(cds = 24687326 - 24687264 + 1, utr = 854))
  stopifnot(24688180 - 24687327 + 1 == 854)
}

gene_scale <- function(g) {
  exon_nt <- sapply(g$rows, function(r) sum(sapply(r, function(b) sum(b$nt))))
  n_intr <- sapply(g$rows, function(r) length(r) - 1)
  avail <- W - LAB_W - LEN_W - (if (g$stub) STUB_MM else 0)
  min((avail - n_intr * INTRON_MM) / exon_nt)
}
layout_rows <- function(g, s) {
  # one mm-per-nt scale for the gene, set by its longest row
  exon_nt <- sapply(g$rows, function(r) sum(sapply(r, function(b) sum(b$nt))))
  n_intr <- sapply(g$rows, function(r) length(r) - 1)
  avail <- W - LAB_W - LEN_W - (if (g$stub) STUB_MM else 0)
  out <- list(); ends <- numeric(0)
  for (i in seq_along(g$rows)) {
    x <- LAB_W + (if (g$stub) STUB_MM else 0)
    if (g$stub) out[[length(out) + 1]] <- data.frame(type = "line", x0 = LAB_W, x1 = x, row = i)
    for (j in seq_along(g$rows[[i]])) {
      b <- g$rows[[i]][[j]]
      if (j > 1) { out[[length(out) + 1]] <- data.frame(type = "line", x0 = x, x1 = x + INTRON_MM, row = i); x <- x + INTRON_MM }
      for (k in seq_len(nrow(b))) {
        out[[length(out) + 1]] <- data.frame(type = b$type[k], x0 = x, x1 = x + b$nt[k] * s, row = i); x <- x + b$nt[k] * s
      }
    }
    ends[i] <- x
  }
  list(f = do.call(rbind, out), ends = ends, s = s)
}

draw <- function(g, utr) {
  L <- layout_rows(g, S_ALL); f <- L$f
  f$y <- ROW_Y[f$row]
  lines <- f[f$type == "line", ]; cds <- f[f$type == "cds", ]; u <- f[f$type == "utr", ]
  # loop marks: x = the row's UTR start (the stop codon) + offset, kept to the rows that contain it
  lp <- NULL
  if (SHOW_LOOPS && !is.null(g$name) && length(LOOPS[[g$name]])) {
    lp <- do.call(rbind, lapply(seq_len(nrow(u)), function(i) {
      all_o <- sort(LOOPS[[g$name]]); k <- which(all_o <= utr[u$row[i]])
      if (!length(k)) return(NULL)
      data.frame(x = u$x0[i] + all_o[k] * L$s, y = u$y[i],
                 col = ifelse(all_o[k] <= utr[1], LOOP_SHARED, LOOP_ADDED))
    }))
  }
  bar_mm <- g$bar * L$s
  bar_lab <- if (g$bar >= 1000) paste(g$bar / 1000, "kb") else paste(g$bar, "nt")
  ggplot() +
    geom_segment(data = lines, aes(x = x0, xend = x1, y = y, yend = y), linewidth = lw(LINE_PT)) +
    geom_rect(data = u, aes(xmin = x0, xmax = x1, ymin = y - UTR_H / 2, ymax = y + UTR_H / 2),
              fill = "white", colour = "black", linewidth = lw(BOX_LW)) +
    geom_rect(data = cds, aes(xmin = x0, xmax = x1, ymin = y - CDS_H / 2, ymax = y + CDS_H / 2),
              fill = CDS_COL, colour = "black", linewidth = lw(BOX_LW)) +
    # the mark spans exactly the 3' UTR box height, as the position map and Figure 6I draw it
    (if (!is.null(lp)) geom_segment(data = lp, aes(x = x, xend = x, y = y - LOOP_H / 2, yend = y + LOOP_H / 2,
                                                   colour = col), linewidth = lw(LOOP_PT), lineend = "butt") else NULL) +
    (if (!is.null(lp)) scale_colour_identity() else NULL) +
    # row names left-aligned at the strip's left edge (user, 2026-10-20)
    annotate("text", x = LEFT_PAD, y = ROW_Y, label = if (is.null(g$name)) c("PAS1", "PAS2") else row_labels(g$name), hjust = 0, vjust = 0.5,
             size = pt(TXT_PT), family = FONT) +
    annotate("text", x = L$ends + GAP_MM, y = ROW_Y, label = vapply(utr, fmt, ""), hjust = 0, vjust = 0.5,
             size = pt(TXT_PT), family = FONT) +
    # scale bar tucked under the PAS2 row (BAR_GAP below its boxes) and ending where the longest row ends, (user, 2026-10-10:
    # the bar sat nearer the plots than the schematic)
    annotate("segment", x = max(L$ends) - bar_mm, xend = max(L$ends), y = BAR_Y, yend = BAR_Y, linewidth = lw(LINE_PT)) +
    # label LEFT of the bar, under the 3'UTR body: to its right it collided with the PAS2 length label above
    annotate("text", x = max(L$ends) - bar_mm - GAP_MM, y = BAR_Y, label = bar_lab, hjust = 1, vjust = 0.5,
             size = pt(TXT_PT), family = FONT) +
    coord_cartesian(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
    theme_void()
}

# CNGG(N) stem-loops on the drawn isoforms (user, 2026-11-10): the point of the strip is now that the
# motif is PAS-SPECIFIC, so each PAS row carries the loops its own 3' UTR contains. Mouse Chan-Woo-rule
# loops, offset in nt from the stop codon, the positions Figure 6I draws (loops_all_mouse.csv ->
# pos = g_start + 17 - stop on +, stop - (g_end - 17) on -). A loop is drawn on a row when its offset
# is inside that row's 3' UTR, which for a tandem-UTR gene makes PAS2 carry everything PAS1 has:
#   Timp2  417          -> PAS1 (111 nt) none, PAS2 (2,639 nt) one
#   Mef2c  316, 4,260   -> PAS1 (3,712 nt) one, PAS2 (4,447 nt) two
# SCH_LOOPS=0 turns the marks off and restores the 2026-10-10 strip exactly.
LOOPS <- list(Timp2 = c(417), Mef2c = c(316, 4260), Agap3 = numeric(0))
SHOW_LOOPS <- Sys.getenv("SCH_LOOPS", "1") == "1"
# The mark has to clear a 0.95 mm UTR box, so it is drawn to the CDS height instead of the box height
# and reads as a tick through the isoform rather than a dot inside it (user, 2026-11-10: the motif was
# hard to see). Letters identify the loops WITHIN a gene, in order along the 3' UTR - alpha, beta - and
# a loop the two isoforms share carries the same letter on both rows, which is the point of the strip.
# They are NOT the Figure 6I letters, which meant "the same loop in mouse and human".
# Colour by what the loop DOES for the comparison, not by its order (user, 2026-11-10):
#   full purple  = the loop only the PAS2 isoform carries - the one difference between the two
#   pale purple  = a loop both isoforms carry, drawn but deliberately quiet
# Both are Figure 6 family colours (#7B2CBF is the stem-loop purple, #C9A0E8 is the pale purple the
# ortholog panels use for the secondary class), so the strip reads as one family with the rest.
# SCH_LOOP_PT widens the tick: 3 pt is ~5x the real 35-nt window at this scale, a deliberate
# legibility choice (user, 2026-11-10), not a width to be read off the axis.
LOOP_ADDED <- Sys.getenv("SCH_LOOP_ADDED", "#7B2CBF")
# the SAME purple at 35 % opacity (user, 2026-11-10), not a different hue: a shared loop is the
# same kind of element, only not the one the comparison turns on, and any other hue reads as a
# different category of mark
LOOP_SHARED <- Sys.getenv("SCH_LOOP_SHARED", "#7B2CBF59")
LOOP_PT <- as.numeric(Sys.getenv("SCH_LOOP_PT", "2")); LOOP_H <- CDS_H

UTR <- list(Timp2 = c(111, 2639), Mef2c = c(3712, 4447), Agap3 = c(691, 436))
if (ANNOT == "vM35") UTR$Agap3 <- c(854, 436)
for (gname in names(genes)) genes[[gname]]$name <- gname   # draw() needs the gene for its usage labels
S_ALL <- min(sapply(genes, gene_scale))          # mm per nt, shared by the three strips (set by Mef2c)
# isoform_hit_fig4style.R sources this file with PAS_SCHEMATIC_NO_SAVE set and calls draw() itself
if (!exists("PAS_SCHEMATIC_NO_SAVE")) {
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUT, e), recursive = TRUE, showWarnings = FALSE)
for (gname in names(genes)) {
  p <- draw(genes[[gname]], UTR[[gname]])
  name <- sprintf("PAS_schematic_%s%s_%gx%gmm", gname, if (ANNOT == "vM35") "_vM35" else "", W, H)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white")
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = W, height = H, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
  cat("wrote", name, "\n")
}
}
