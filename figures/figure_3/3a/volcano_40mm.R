# --- archive copy: every input is read from this archive's own raw/ folder ---
ARCHIVE_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), ".."))
if (!dir.exists(file.path(ARCHIVE_ROOT, "raw"))) ARCHIVE_ROOT <- normalizePath(file.path(ARCHIVE_ROOT, ".."))
RAW <- file.path(ARCHIVE_ROOT, "raw")
# outputs go to code/rebuilt/ so a re-run never overwrites the archived panels
# archive 2026-10-23: default output is now this panel's own _rebuild/ (OUTDIR overrides)
REBUILT <- Sys.getenv("OUTDIR", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILT, recursive = TRUE, showWarnings = FALSE)
# Figure 3 volcano plots (Cortex, Hippocampus), 40 x 40 mm
# Style (figure_style_guide.md): Arial 7 pt, 0.5 pt lines; Down #7B2CBF, Up #8FC1D2, NS #E0E0E0.
# Reads the existing DESeq2 result CSVs (read only); DESeq2 is not re-run.
# Filtering and cut-offs follow TENT4_8-week_*_RNA-seq_GRCm39.R (section 15):
# non-coding genes removed, padj < 0.05 and |log2FC| > 0.5, x range -2.5..2.5.
#
# Usage: Rscript volcano_40mm.R [out_dir] [dot_alpha] [size_mm]
#   defaults: this folder, 0.8, 40. Output: out_dir/png (600 dpi), svg, pdf.
suppressPackageStartupMessages(library(ggplot2))

IN_DIR <- file.path(RAW, "deseq2")
# archive 2026-10-23: the two DESeq2 tables live in the source layer (IN_DIR overrides)
IN_DIR <- Sys.getenv("IN_DIR", "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq")
OUT    <- c(commandArgs(trailingOnly = TRUE)[1], REBUILT)[1]
if (is.na(OUT)) OUT <- REBUILT
POINT_ALPHA <- as.numeric(c(commandArgs(trailingOnly = TRUE)[2], 0.8)[1])   # dot alpha (default 0.8)
if (is.na(POINT_ALPHA)) POINT_ALPHA <- 0.8

FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
SIZE_MM <- as.numeric(c(commandArgs(trailingOnly = TRUE)[3], 40)[1])   # panel side in mm (default 40)
if (is.na(SIZE_MM)) SIZE_MM <- 40
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
DOWN_COL <- "#7B2CBF"; UP_COL <- "#8FC1D2"; NS_COL <- "#E0E0E0"
P_CUT <- 0.05; FC_CUT <- 0.5; XLIM <- c(-2.5, 2.5)
N_LAB_DOWN <- 6; N_LAB_UP <- 2          # labelled genes: most significant by padj
POINT_SIZE <- 1.0                        # was 0.6
TOP_PAD    <- 0.12                       # y headroom above the highest point (fraction of range)
TITLES <- list(Cortex = "Cortex", Hippocampus = "Hippocampus")

load_res <- function(tissue) {
  d <- read.csv(file.path(IN_DIR, sprintf("TENT4_8-week_%s_RNA-seq_GRCm39.csv", tissue)))
  d <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
  d <- d[!grepl("^[A-Z]{2}[0-9]{6}$", d$Gene) & !grepl("^Gm[0-9]+", d$Gene) & !grepl("-Rik$", d$Gene), ]
  # padj == 0: 0.1 x smallest non-zero padj (EnhancedVolcano's rule, as in the original plot).
  # Values below the normal double range (< 2.2e-308, e.g. Ddn 2.3e-318 after the 2026-10-19 re-quantification)
  # are underflow, not a real difference from 0, and are treated as 0 so both tissues follow the same rule.
  d$padj[d$padj < .Machine$double.xmin] <- 0
  d$padj[d$padj == 0] <- 0.1 * min(d$padj[d$padj > 0])
  d$y <- -log10(d$padj)
  d$class <- ifelse(d$padj < P_CUT & d$log2FoldChange >  FC_CUT, "Up",
             ifelse(d$padj < P_CUT & d$log2FoldChange < -FC_CUT, "Down", "NS"))
  d
}

# ---- gene labels (shared layout code: label_layout.R) ----
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))),
                 "label_layout.R"))

# Hand-set label directions (from the dot: r, l, u, d, ur, ul, dr, dl) and distance in mm
# from the dot edge; checked on every run (see label_layout.R). A new table can be proposed
# with suggest_label_spec().
LABEL_SPECS <- list(
  `40` = list(
    Cortex = data.frame(
      Gene = c("Arc", "Ddn", "Pcsk1n", "Psd", "Kifc2", "Egr1", "Penk", "Nnat"),
      dir  = c("d",   "d",   "r",      "l",   "r",     "l",    "l",    "ur"),
      gap  = c(1,     1,     1,        1,     1,       0.5,    1,      1)),
    Hippocampus = data.frame(
      Gene = c("Ddn", "Psd", "Ncdn", "Git1", "Ppp1r9b", "Kifc2", "Hbb-bs", "Ccn3"),
      dir  = c("d",   "r",   "ur",   "l",    "r",       "dl",    "l",      "l"),
      gap  = c(1,     1,     1,      1,      1,         1,       1,        1))),
  `35` = list(     # label centre offsets from the dot (mm), 35 mm panels
    Cortex = data.frame(
      Gene = c("Arc", "Ddn", "Pcsk1n", "Psd", "Kifc2", "Egr1", "Penk", "Nnat"),
      dx   = c(3.72, 3.76, 4.37, -3.32, 3.67, 5.3, 1.68, 3.71),
      dy   = c(0.63, 1.54, 2.75, 1.92, 2.0, -1.2, 4.77, 1.12)),
    Hippocampus = data.frame(
      Gene = c("Ddn", "Psd", "Ncdn", "Git1", "Ppp1r9b", "Kifc2", "Hbb-bs", "Ccn3"),
      dx   = c(0.93, 3.94, 8.54, -3.53, 8.16, 2.61, -2.99, -3.86),
      dy   = c(-2.37, 0.78, 3.96, -0.56, 2.29, -2.72, 2.61, -1.04)))
)
LABEL_SPEC <- LABEL_SPECS[[as.character(SIZE_MM)]]

plot_volcano <- function(d, tissue) {
  out_x <- sum(d$log2FoldChange < XLIM[1] | d$log2FoldChange > XLIM[2])
  d <- d[d$log2FoldChange >= XLIM[1] & d$log2FoldChange <= XLIM[2], ]
  d$class <- factor(d$class, c("NS", "Up", "Down"))
  d <- d[order(d$class), ]                          # NS drawn first, significant on top
  lab <- rbind(head(d[d$class == "Down", ][order(d$padj[d$class == "Down"]), ], N_LAB_DOWN),
               head(d[d$class == "Up", ][order(d$padj[d$class == "Up"]), ], N_LAB_UP))
  ymax <- max(d$y)
  ytop <- ymax * (1 + TOP_PAD)
  brk  <- pretty(c(0, ymax), n = 3)
  brk  <- brk[brk <= ytop]

  p <- ggplot(d, aes(log2FoldChange, y)) +
    geom_vline(xintercept = c(-FC_CUT, FC_CUT), linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
    geom_hline(yintercept = -log10(P_CUT), linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
    geom_point(aes(colour = class), size = POINT_SIZE, stroke = 0, alpha = POINT_ALPHA) +
    scale_colour_manual(values = c(NS = NS_COL, Up = UP_COL, Down = DOWN_COL), guide = "none") +
    scale_x_continuous(limits = XLIM, breaks = -2:2, expand = c(0.02, 0)) +
    scale_y_continuous(limits = c(0, ytop), breaks = brk, expand = c(0, 0)) +
    labs(title = TITLES[[tissue]], x = expression("Log"[2]*"FC (dCKO/WT)"), y = expression(-"Log"[10]~italic(p)[adj])) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = FONT_PT, base_family = FONT) +
    theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
          axis.title = element_text(size = FONT_PT, colour = "black"),
          axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
          axis.ticks.length = unit(1, "mm"),
          plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5,
                                    margin = margin(0, 0, 1.5, 0, "mm")),
          plot.margin = margin(3, 2, 2, 2, "mm"))   # top, right, bottom, left

  xr <- XLIM + c(-1, 1) * 0.02 * diff(XLIM); yr <- c(0, ytop)
  dd <- data.frame(x = d$log2FoldChange, y = d$y)
  ll <- data.frame(Gene = lab$Gene, x = lab$log2FoldChange, y = lab$y,
                   outward = ifelse(lab$class == "Down", -1, 1))
  panel <- panel_size_mm(p)
  spec <- LABEL_SPEC[[tissue]]
  if (is.null(spec)) { message("== ", tissue); spec <- suggest_label_positions(dd, ll, xr, yr, panel, pad_lab = 0.6, near_exempt = 0.5) }
  labs_df <- place_labels_manual(dd, ll, spec, xr, yr, panel)
  p <- p +
    geom_segment(data = labs_df, aes(x = x0, y = y0, xend = x1, yend = y1),
                 inherit.aes = FALSE, linewidth = lw(LINE_PT) * 0.6, colour = "grey30") +
    geom_text(data = labs_df, aes(x, y, label = Gene), inherit.aes = FALSE,
              family = FONT, fontface = "italic", size = pt(FONT_PT))

  name <- sprintf("TENT4_8-week_%s_volcano_%gmm", tissue, SIZE_MM)
  for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = SIZE_MM, height = SIZE_MM,
         units = "mm", dpi = 600)
  ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = SIZE_MM, height = SIZE_MM,
         units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT))
  # PDF converted from the SVG, so PNG / SVG / PDF share one layout (cairo_pdf measures text
  # differently and would move the panel and the labels)
  rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
  cat(sprintf("%-12s up %d  down %d  NS %d  outside x range (not drawn) %d  labels: %s\n", tissue,
              sum(d$class == "Up"), sum(d$class == "Down"), sum(d$class == "NS"), out_x,
              paste(lab$Gene, collapse = ", ")))
}

for (t in c("Cortex", "Hippocampus")) plot_volcano(load_res(t), t)
