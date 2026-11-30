# Compact multi-gene spike heatmap grid for the Figure 4 space beside the GO dot plot (user, 2026-10-11: six genes,
# ADOPTED (user, 2026-10-11): 6 genes, 82.5 x 55 mm, plasma, colour top 15 % (bar label ">=15"); run with no options.
# 3 per row, 82.5 x 45 mm). Every gene is gene_heatmap_panel.R's own header / profile / heatmap (evaluated up to its
# plots; data, colour scale CAP 31, 25-read row bins, 20 % window line and 500-read scale bars unchanged). What changes
# to make 6 genes fit 45 mm, nothing left out:
#   - x tick labels on the bottom row only (ticks kept on every panel), one centred x title
#   - y titles on the first column only, on two lines ("Mean\n(%)", "Read\nbins") - one line is longer than the panels
#   - profile y axis: two breaks (0 and one round value) instead of three, which collided at this height
#   - tighter facet spacing and margins; colour bar 12 mm
# Usage: GENES=... NCOL=3 Rscript gene_heatmap_compact.R [width_mm] [height_mm]
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(patchwork) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUTDIR <- Sys.getenv("OUTDIR", file.path(dirname(HERE), "_rebuild"))   # archive: outputs to <panel>/_rebuild (were written to HERE)
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
W <- if (length(args) >= 1 && !is.na(args[1])) args[1] else 82.5
H <- if (length(args) >= 2 && !is.na(args[2])) args[2] else 55
GENES <- strsplit(Sys.getenv("GENES", "Ddn,Kifc2,Ncdn,Git1,Thra,Psd"), ",")[[1]]
NCOL <- as.integer(Sys.getenv("NCOL", "3")); NROW <- ceiling(length(GENES) / NCOL)
HDR <- Sys.getenv("HDR", "full")                   # full = "<gene> poly(A) tail", gene = gene only
REL_H <- as.numeric(strsplit(Sys.getenv("REL_H", "2.4,5.4,8"), ",")[[1]])   # header : profile : heatmap
SPACE_X <- as.numeric(Sys.getenv("SPACE_X", "2.7"))  # mm between the WT and dCKO facets
GAP <- as.numeric(Sys.getenv("GAP", "1.2"))         # mm right of each gene block
PGAP <- as.numeric(Sys.getenv("PGAP", "0.6"))       # mm between profile and heatmap (user: 1.2 then "closer")
ROWGAP <- as.numeric(Sys.getenv("ROWGAP", "2.5"))     # extra mm above every gene row after the first (user: rows further apart)
FONT <- "Arial"

src <- readLines(file.path(HERE, "gene_heatmap_panel.R")); src <- src[seq_len(grep("^name <- sprintf", src) - 1)]
PALETTE <- Sys.getenv("PALETTE", "plasma")
LIGHT <- list(purples = c("#FFFFFF", "#D9C2F0", "#7B2CBF", "#2E0854"),   # white -> house MixT-down purple -> dark
              greys   = c("#FFFFFF", "#969696", "#000000"),
              reds    = c("#FFFFFF", "#FCBBA1", "#EF3B2C", "#67000D"))
VIR <- c("plasma", "magma", "inferno", "viridis", "cividis", "rocket", "mako")
stopifnot(PALETTE %in% c(VIR, names(LIGHT)))
CBAR_LAB <- Sys.getenv("CBAR_LAB", "Reads with spike (%)")   # 2026-10-22 legend audit: "Reads with non-A (%)" (spike never defined)
CAP_SET <- as.numeric(Sys.getenv("CAP_SET", "15"))   # colour-scale top (%); values above it take the top colour, bar label ">= cap"
Sys.setenv(CAP = CAP_SET, SHARE_Y = "1", REL_WIN = "0.20", PAL = if (PALETTE %in% VIR) PALETTE else "plasma")
ENV <- lapply(GENES, function(g) {
  Sys.setenv(GENE = g)
  e <- new.env(); e$commandArgs <- function(...) if (isTRUE(list(...)$trailingOnly)) c(as.character(W), as.character(H)) else
    c(paste0("--file=", file.path(HERE, "gene_heatmap_panel.R")))
  eval(parse(text = src), envir = e); e })
names(ENV) <- GENES
E1 <- ENV[[1]]; lw <- E1$lw; pt <- E1$pt

# light palettes: the colour scale is replaced and the white 20 % window line in the heatmap turns dark grey
cap_lab <- function(x) ifelse(x >= CAP_SET & CAP_SET < 31, paste0("≥", x), as.character(x))
for (e in ENV) {
  e$mid <- suppressMessages(e$mid + (if (PALETTE %in% names(LIGHT))
    scale_fill_gradientn(colours = LIGHT[[PALETTE]], limits = c(0, e$CAP), breaks = scales::breaks_pretty(3),
                         labels = cap_lab, na.value = "#D9D9D9", name = CBAR_LAB) else
    scale_fill_viridis_c(option = PALETTE, limits = c(0, e$CAP), breaks = scales::breaks_pretty(3),
                         labels = cap_lab, na.value = "#D9D9D9", name = CBAR_LAB)))
  if (PALETTE %in% names(LIGHT)) for (i in seq_along(e$mid$layers)) if (inherits(e$mid$layers[[i]]$geom, "GeomVline")) e$mid$layers[[i]]$aes_params$colour <- "grey35"
}
SB_X <- 1.08   # 500-read scale bars ~0.9 mm off the heatmap, as gene_heatmap_row.R
for (e in ENV) for (i in seq_along(e$mid$layers)) {
  d <- e$mid$layers[[i]]$data
  if (is.data.frame(d) && all(c("y0", "y1", "x") %in% names(d))) e$mid$layers[[i]]$data$x <- SB_X * e$XLIM
}

tight <- theme(panel.spacing.x = unit(SPACE_X, "mm"), plot.margin = margin(0.2, GAP, 0.2, 0.3, "mm"),
               axis.title.y = element_text(lineheight = 0.85, margin = margin(r = 0.6, unit = "mm")))
two_breaks <- function(e) {                       # 0 and the largest round value under the profile maximum
  top <- max(e$pr$pct, na.rm = TRUE); b <- scales::breaks_pretty(2)(c(0, top)); b <- max(b[b <= top * 1.05])
  scale_y_continuous(breaks = c(0, b), limits = c(0, NA), expand = expansion(mult = c(0, 0.1)), sec.axis = dup_axis(name = NULL))
}
hdr_plot <- function(e, top = 0) ggplot() +
  annotate("text", x = 0.5, y = 0.16, vjust = 0, family = FONT, size = pt(e$FONT_PT), colour = "black",
           label = list(if (HDR == "gene") bquote(italic(.(e$GENE))) else bquote(italic(.(e$GENE)) ~ "poly(A) tail"))) +
  annotate("segment", x = 0, xend = 1, y = 0.02, yend = 0.02, linewidth = lw(e$LINE_PT), colour = "black") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  coord_cartesian(clip = "off") + theme_void(base_size = e$FONT_PT, base_family = FONT) +
  theme(plot.margin = margin(top, GAP, 0, 0.3, "mm"))

cells <- list()
for (r in seq_len(NROW)) {
  ks <- (r - 1) * NCOL + seq_len(NCOL)
  bottom <- r == NROW
  first <- function(k) (k - 1) %% NCOL == 0
  pick <- function(k, f) if (k <= length(ENV)) f(ENV[[k]], k) else plot_spacer()
  cells <- c(cells,
    lapply(ks, function(k) pick(k, function(e, k) hdr_plot(e, if (r > 1) ROWGAP else 0))),
    lapply(ks, function(k) pick(k, function(e, k) suppressMessages(e$top + two_breaks(e)) + tight +
      labs(y = if (first(k)) "Mean\n(%)" else NULL))),
    lapply(ks, function(k) pick(k, function(e, k) e$mid + tight +
      labs(x = NULL, y = if (first(k)) "Read\nbins" else NULL) + theme(plot.margin = margin(PGAP, GAP, 0.2, 0.3, "mm")) +
      (if (!bottom) theme(axis.text.x = element_blank()) else NULL) +
      guides(fill = guide_colourbar(theme = theme(
        legend.key.width = unit(1.6, "mm"), legend.key.height = unit(12, "mm"), legend.ticks.length = unit(0.4, "mm"),
        legend.frame = element_rect(colour = "black", linewidth = lw(e$LINE_PT))))))))
}
p <- wrap_plots(cells, ncol = NCOL, byrow = TRUE) +
  plot_layout(heights = rep(REL_H, NROW), guides = "collect") +
  plot_annotation(caption = E1$x_lab,
                  theme = theme(plot.margin = margin(0.3, 0.3, 0.2, 0.5, "mm"),
                                plot.caption = element_text(family = FONT, size = 7, colour = "black", hjust = 0.5,
                                                            margin = margin(t = 0.4, unit = "mm")))) &
  theme(legend.position = "right", legend.box.spacing = unit(1, "mm"))

name <- sprintf("DRS_heatmap_compact_%dx%d_%s%s_%gx%gmm", NROW, NCOL, paste(GENES, collapse = "_"),
                paste0(if (PALETTE == "plasma") "" else paste0("_", PALETTE), if (CAP_SET == 31) "" else paste0("_cap", CAP_SET), if (CBAR_LAB == "Reads with spike (%)") "" else "_nonA"), W, H)
for (ext in c("png", "svg", "pdf")) dir.create(file.path(OUTDIR, ext), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUTDIR, "png", paste0(name, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTDIR, "svg", paste0(name, ".svg")), p, width = W, height = H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTDIR, "svg", paste0(name, ".svg")), file.path(OUTDIR, "pdf", paste0(name, ".pdf")))
cat(sprintf("wrote %s\n", name))
