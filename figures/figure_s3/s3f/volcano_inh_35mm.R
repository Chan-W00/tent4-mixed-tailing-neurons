# Volcano plot of the RG7834 inhibitor RNA-seq in mouse primary neurons, 3 dpt, in the style of
# the Figure 3 tissue volcanoes (volcano_40mm.R): Arial 7 pt, 0.5 pt lines, Down #7B2CBF,
# Up #8FC1D2, NS #E0E0E0, dots 1.0 with alpha 0.8, top-N gene labels joined to their dot.
# Input (read only): Desktop/inh_3dpt_mpn_rs/inh_pn_tri_RS_GRCm39.csv - the DESeq2 result table
#   that folder's own inh_rs_analysis.R wrote (RG7834 vs DMSO, 3 vs 3). DESeq2 is not re-run.
# Cut-offs as in the tissue volcanoes: padj < 0.05 and |log2FC| > 0.5, names that look like
#   non-coding models dropped (Gm*, *-Rik, two-letter accessions), padj == 0 floored at a tenth of
#   the smallest non-zero padj.
# The x range is NOT the tissue plots' +-2.5: this comparison only spans -1.44 .. 0.95, so +-2.5
#   would leave most of the panel empty. +-1.5 holds every gene.
# LABELS=top (default) labels the most significant genes, LABELS=anchor labels the anchor genes of
#   the Figure 3 RT-qPCR heatmap instead ([[anchor-genes]]), which is the biologically chosen set.
# Usage: Rscript volcano_inh_35mm.R [out_dir] [dot_alpha] [size_mm]     env: LABELS, N_DOWN, N_UP
suppressPackageStartupMessages(library(ggplot2))

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive v17 2026-10-23: input dir = this panel's data/ (was ../raw, which does not exist here),
# default output dir = this panel's _rebuild/ (was code/rebuilt); overridable by RAW / REBUILD
RAW <- Sys.getenv("RAW", normalizePath(file.path(HERE, "..", "data"), mustWork = FALSE))
STATS <- normalizePath(file.path(HERE, "..", "stats"))
REBUILD <- Sys.getenv("REBUILD", normalizePath(file.path(HERE, "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILD, recursive = TRUE, showWarnings = FALSE)
CSV <- file.path(RAW, "inh_pn_tri_RS_GRCm39.csv")
args <- commandArgs(trailingOnly = TRUE)
OUT <- if (length(args) >= 1 && nzchar(args[1])) args[1] else REBUILD
POINT_ALPHA <- if (length(args) >= 2 && nzchar(args[2])) as.numeric(args[2]) else 0.8
SIZE_MM <- if (length(args) >= 3 && nzchar(args[3])) as.numeric(args[3]) else 35   # the Figure 3 volcano size

FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
pt <- function(x) x / .pt
lw <- function(x) x / (.pt * 0.75)
# PAL=house recolours Down/Up with the pair every other Figure 3 panel uses (user, 2026-09-30):
# blue #196FB3 down, red #B11225 up.  See [[heatmap-diverging-palette]].
PAL <- Sys.getenv("PAL", "original")
DOWN_COL <- if (PAL == "house") "#196FB3" else "#7B2CBF"
UP_COL   <- if (PAL == "house") "#B11225" else "#8FC1D2"
NS_COL   <- "#E0E0E0"
P_CUT <- 0.05; FC_CUT <- 0.5
XLIM <- c(-1.5, 1.5); XBRK <- c(-1, 0, 1)
# The down-regulated cloud is so dense that individual dots stop being readable. Two ways out,
# both switched with STYLE (user):
#   fade  - the Down dots drop to DOWN_ALPHA while the labelled genes keep the normal alpha and
#           are redrawn on top, so the anchor genes stand out of the crowd
#   small - every dot shrinks to SMALL_SIZE, which opens the cloud without changing any colour
#   plain - as before
STYLE <- Sys.getenv("STYLE", "plain")
POINT_SIZE <- as.numeric(Sys.getenv("POINT_SIZE",
                if (STYLE == "small") "0.45" else "1.0"))
DOWN_ALPHA <- as.numeric(Sys.getenv("DOWN_ALPHA",
                if (STYLE == "fade") "0.25" else as.character(POINT_ALPHA)))
TOP_PAD <- 0.12
TITLE <- Sys.getenv("TITLE", "Primary neuron")
# The inhibitor is written out in full (user): "Log2FC (RG7834/DMSO)" is 28.2 mm at 7 pt and,
# centred on a panel whose left edge sits 10.4 mm in, it runs 0.8 mm past the right edge of a
# 35 mm figure. Rather than shorten it or stack it (plotmath's atop leaves a huge gap, and Arial
# has no subscript-two glyph so a Unicode subscript would silently swap the font), the FIGURE is
# 2 mm wider than the panel format and the extra 2 mm goes into the right margin. The panel itself
# stays exactly the size and position of the Figure 3 volcanoes - 22.64 x 19.90 mm, left edge
# 10.36 mm - so the panels still line up in a row; only empty margin is added.
XLAB <- expression("Log"[2]*"FC (RG7834/DMSO)")
PAD_W <- as.numeric(Sys.getenv("PAD_W", "2"))   # extra figure width, all of it right margin
FIG_W <- SIZE_MM + PAD_W
N_LAB_DOWN <- as.numeric(Sys.getenv("N_DOWN", "6"))
N_LAB_UP <- as.numeric(Sys.getenv("N_UP", "2"))
ANCHORS <- c("Clstn1", "Ddn", "Git1", "Kctd13", "Kifc2", "Ncdn", "Pcsk1n", "Ppp1r9b",
             "Psd", "Thra", "Acap3", "Shank3")
# genes the user wants labelled alongside the anchor set although they are not anchor genes
EXTRA <- strsplit(Sys.getenv("EXTRA", "Timp2"), "[,[:space:]]+")[[1]]
EXTRA <- EXTRA[nzchar(EXTRA)]
LABELS <- Sys.getenv("LABELS", "top")

d <- read.csv(CSV)
d <- d[!is.na(d$padj) & !is.na(d$log2FoldChange), ]
d <- d[!grepl("^[A-Z]{2}[0-9]{6}$", d$Gene) & !grepl("^Gm[0-9]+", d$Gene) & !grepl("-Rik$", d$Gene), ]
d$padj[d$padj == 0] <- 0.1 * min(d$padj[d$padj > 0])
d$y <- -log10(d$padj)
d$class <- ifelse(d$padj < P_CUT & d$log2FoldChange >  FC_CUT, "Up",
           ifelse(d$padj < P_CUT & d$log2FoldChange < -FC_CUT, "Down", "NS"))

source(file.path(HERE, "label_layout.R"))

out_x <- sum(d$log2FoldChange < XLIM[1] | d$log2FoldChange > XLIM[2])
d <- d[d$log2FoldChange >= XLIM[1] & d$log2FoldChange <= XLIM[2], ]
d$class <- factor(d$class, c("NS", "Up", "Down"))
d <- d[order(d$class), ]
if (LABELS == "list") {
  # an explicit hand-picked set (user): with the dots this tightly packed, five labels can each
  # sit beside their own dot, which nine could not
  want <- strsplit(Sys.getenv("GENES", "Timp2,Thra,Psd,Kifc2,Kctd13,Ddn"), "[,[:space:]]+")[[1]]
  lab <- d[match(want[want %in% d$Gene], d$Gene), ]
} else if (LABELS == "anchor") {
  lab <- d[d$Gene %in% c(ANCHORS, EXTRA) & d$class != "NS", ]
  lab <- lab[order(lab$padj), ]
} else {
  lab <- rbind(head(d[d$class == "Down", ][order(d$padj[d$class == "Down"]), ], N_LAB_DOWN),
               head(d[d$class == "Up", ][order(d$padj[d$class == "Up"]), ], N_LAB_UP))
}
ymax <- max(d$y); ytop <- ymax * (1 + TOP_PAD)
brk <- pretty(c(0, ymax), n = 3); brk <- brk[brk <= ytop]

p <- ggplot(d, aes(log2FoldChange, y)) +
  geom_vline(xintercept = c(-FC_CUT, FC_CUT), linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
  geom_hline(yintercept = -log10(P_CUT), linetype = "22", linewidth = lw(LINE_PT), colour = "grey40") +
  geom_point(data = d[d$class != "Down", ], aes(colour = class),
             size = POINT_SIZE, stroke = 0, alpha = POINT_ALPHA) +
  geom_point(data = d[d$class == "Down", ], aes(colour = class),
             size = POINT_SIZE, stroke = 0, alpha = DOWN_ALPHA) +
  scale_colour_manual(values = c(NS = NS_COL, Up = UP_COL, Down = DOWN_COL), guide = "none") +
  scale_x_continuous(limits = XLIM, breaks = XBRK, expand = c(0.02, 0)) +
  scale_y_continuous(limits = c(0, ytop), breaks = brk, expand = c(0, 0)) +
  labs(title = TITLE, x = XLAB, y = expression(-"Log"[10]~italic(p)[adj])) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text  = element_text(size = FONT_PT, colour = "black"),
        axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line  = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"),
        plot.title = element_text(size = FONT_PT, colour = "black", hjust = 0.5,
                                  margin = margin(0, 0, 1.5, 0, "mm")),
        plot.margin = margin(3, 2 + PAD_W, 2, 2, "mm"))

xr <- XLIM + c(-1, 1) * 0.02 * diff(XLIM); yr <- c(0, ytop)
# A label may sit over the faded Down cloud and over NS points but not over an anchor or an Up
# point (user); label_layout marks the coverable ones "soft" so the checker only reports the real
# violations and counts the rest.
dd <- data.frame(x = d$log2FoldChange, y = d$y,
                 soft = !(d$Gene %in% lab$Gene) & d$class != "Up")
ll <- data.frame(Gene = lab$Gene, x = lab$log2FoldChange, y = lab$y,
                 outward = ifelse(lab$class == "Down", -1, 1))
panel <- panel_size_mm(p, width = FIG_W, height = SIZE_MM)
# The label solver must work on exactly this panel, not on its own rebuild of the plot: a 0.8 mm
# difference is enough to push a label off the edge only in the drawing. PANEL_DUMP writes the
# measured geometry and stops.
if (nzchar(Sys.getenv("PANEL_DUMP"))) {
  write.csv(data.frame(w = panel[[1]], h = panel[[2]], x0 = xr[1], x1 = xr[2], y0 = yr[1], y1 = yr[2]),
            Sys.getenv("PANEL_DUMP"), row.names = FALSE)
  quit(save = "no")
}
# BACKDROP draws the plot WITHOUT any label or leader line and reports the geometry needed to
# place labels by hand: the panel's size and its offset inside the figure, and every labelled dot
# in panel mm. It feeds the drag page; the backdrop is the real plot, so what is positioned on it
# is positioned on the final panel.
if (nzchar(Sys.getenv("BACKDROP"))) {
  pb <- p + geom_point(data = lab, aes(log2FoldChange, y, fill = class), inherit.aes = FALSE,
                       shape = 21, colour = "black", size = POINT_SIZE * 1.05,
                       stroke = lw(LINE_PT) * 0.55, alpha = 1) +
    scale_fill_manual(values = c(NS = NS_COL, Up = UP_COL, Down = DOWN_COL), guide = "none")
  ggsave(Sys.getenv("BACKDROP"), pb, width = FIG_W, height = SIZE_MM, units = "mm", dpi = 600)
  off <- local({
    ragg::agg_png(tempfile(fileext = ".png"), width = FIG_W, height = SIZE_MM, units = "mm", res = 72)
    on.exit(dev.off())
    g <- suppressWarnings(ggplotGrob(p)); ly <- g$layout[g$layout$name == "panel", ]
    fx <- function(u) { u <- u[grid::unitType(u) != "null"]
                        if (!length(u)) 0 else sum(grid::convertUnit(u, "mm", valueOnly = TRUE)) }
    c(left = fx(g$widths[seq_len(ly$l - 1)]), top = fx(g$heights[seq_len(ly$t - 1)]))
  })
  sz <- text_size_mm(lab$Gene)
  write.csv(data.frame(Gene = lab$Gene,
                       x = (lab$log2FoldChange - xr[1]) / diff(xr) * panel[[1]],
                       y = (lab$y - yr[1]) / diff(yr) * panel[[2]],
                       w = sz[, "w"], h = sz[, "h"],
                       panel_w = panel[[1]], panel_h = panel[[2]],
                       off_left = off[["left"]], off_top = off[["top"]],
                       fig_w = FIG_W, fig_h = SIZE_MM),
            Sys.getenv("BACKDROP_GEO"), row.names = FALSE)
  # the dots a label may not cover: the labelled ones and every Up point (user)
  hard <- d[d$Gene %in% lab$Gene | d$class == "Up", ]
  write.csv(data.frame(x = (hard$log2FoldChange - xr[1]) / diff(xr) * panel[[1]],
                       y = (hard$y - yr[1]) / diff(yr) * panel[[2]]),
            sub("_geo_", "_dots_", Sys.getenv("BACKDROP_GEO")), row.names = FALSE)
  quit(save = "no")
}
SPEC_FILE <- file.path(HERE, sprintf("volcano_inh_label_spec_%s_%gmm.csv", LABELS, SIZE_MM))
if (file.exists(SPEC_FILE)) {
  spec <- read.csv(SPEC_FILE)
} else {
  # no hand-checked table yet: let the solver propose one and keep it, then check it by eye
  spec <- suggest_label_positions(dd, ll, xr, yr, panel, pad_lab = 0.6, near_exempt = 0.5)
  write.csv(spec, SPEC_FILE, row.names = FALSE)
  cat("wrote a proposed label table to", basename(SPEC_FILE), "- check it and edit if needed\n")
}
labs_df <- place_labels_manual(dd, ll, spec, xr, yr, panel)
# The labelled genes are redrawn on top at full strength AND given a black outline, which is the
# only thing that makes them findable once the Down cloud is faded (user). shape 21 takes the
# class colour as its fill and black as its outline.
p <- p +
  geom_point(data = lab, aes(log2FoldChange, y, fill = class), inherit.aes = FALSE,
             shape = 21, colour = "black", size = POINT_SIZE * 1.05,
             stroke = lw(LINE_PT) * 0.55, alpha = 1) +
  scale_fill_manual(values = c(NS = NS_COL, Up = UP_COL, Down = DOWN_COL), guide = "none") +
  geom_segment(data = labs_df, aes(x = x0, y = y0, xend = x1, yend = y1),
               inherit.aes = FALSE, linewidth = lw(LINE_PT) * 0.6, colour = "grey30") +
  geom_text(data = labs_df, aes(x, y, label = Gene), inherit.aes = FALSE,
            family = FONT, fontface = "italic", size = pt(FONT_PT))

name <- sprintf("RG7834_3dpt_primary_neuron_volcano_%s_%gx%gmm%s%s", LABELS, FIG_W, SIZE_MM,
                if (STYLE == "plain") "" else paste0("_", STYLE),
                if (PAL == "house") "_house" else "")
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUT, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = SIZE_MM,
       units = "mm", dpi = 600)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = SIZE_MM,
       units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT))
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
cat(sprintf("up %d  down %d  NS %d  outside x range %d\nlabels: %s\n",
            sum(d$class == "Up"), sum(d$class == "Down"), sum(d$class == "NS"), out_x,
            paste(lab$Gene, collapse = ", ")))
