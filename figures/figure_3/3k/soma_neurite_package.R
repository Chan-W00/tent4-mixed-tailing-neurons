# Soma vs neurite RT-qPCR of the four anchor genes as ONE panel (user, 2026-11-11: "draw these in one panel, as a
# package"). Same numbers as soma_neurite_bar.R (the four 27 x 30 mm panels): each fraction normalised to its own DMSO
# (CFX export, Gapdh reference); bars = expression, error bars = the exported endpoints, stars = the exported P of
# RG7834 vs DMSO within the fraction. Nothing recomputed.
# Layout: one shared y axis; genes left to right (Ddn, Kifc2, Ncdn, Clstn1), each with a Soma and a Neurite pair of
# DMSO / RG7834 bars; fraction under each pair, gene name (italic) under a rule; one legend on top with square keys.
# Input (read only): QPCR_JSON, default "Desktop/Soma vs neurite RT-qPCR_AI 인계/01_plot_data.json".
# Output: png (600 dpi), svg, pdf + soma_neurite_package_stats.csv.   Usage: Rscript soma_neurite_package.R [w] [h]
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(jsonlite) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
SRC <- Sys.getenv("QPCR_JSON", "DATA_ROOT/external/soma_neurite_rtqpcr/01_plot_data.json")
OUT <- Sys.getenv("OUTDIR", HERE)
args <- suppressWarnings(as.numeric(commandArgs(trailingOnly = TRUE)))
FIG_W <- c(args[1], 52)[!is.na(c(args[1], 52))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- as.numeric(Sys.getenv("STAR_PT", "5")); NS_PT <- 6   # stars 5 pt let the panel go down to 52 mm (6 pt collides below 60)
FILL <- c(DMSO = "#E0E0E0", RG7834 = "#7B2CBF")
GENES <- strsplit(Sys.getenv("GENES", "Ddn,Kifc2,Ncdn,Clstn1"), ",")[[1]]
FRAC <- c("Soma", "Neurite")
BW <- as.numeric(Sys.getenv("BAR_W", "0.36")); DODGE <- BW / 2 + as.numeric(Sys.getenv("BAR_SEP", "0.07"))   # visible gap between the DMSO and RG7834 bar (user, 2026-11-11)
PAIR_GAP <- as.numeric(Sys.getenv("PAIR_GAP", "1.15"))    # Soma -> Neurite centre distance
GENE_GAP <- as.numeric(Sys.getenv("GENE_GAP", "0.15"))   # extra space between genes; closer (user, 2026-11-11)
lw <- function(x) x / (.pt * 0.75); pt <- function(x) x / .pt
stars <- function(p) vapply(p, function(q) if (is.na(q)) "" else if (q < 1e-4) "****" else if (q < 1e-3) "***" else
  if (q < 0.01) "**" else if (q < 0.05) "*" else "ns", "")

d <- as.data.table(fromJSON(SRC))[gene %in% GENES]
d[, `:=`(fraction = sub("_.*", "", group), treatment = sub(".*_", "", group))]
stopifnot(nrow(d) == 4 * length(GENES), all(d[treatment == "DMSO", expression] == 1))
d[, `:=`(gi = match(gene, GENES), fi = match(fraction, FRAC))]
d[, xc := (gi - 1) * (2 * PAIR_GAP + GENE_GAP) + (fi - 1) * PAIR_GAP]   # pair centre
d[, x := xc + fifelse(treatment == "DMSO", -DODGE, DODGE)]
d[, treatment := factor(treatment, names(FILL))]
st <- d[treatment == "RG7834", .(gene, fraction, xc, p = p_value, lab = stars(p_value))]
fwrite(d[order(gi, fi, treatment), .(gene, fraction, treatment, expression, lower_bound, upper_bound, p_value)][
  , star := stars(p_value)], file.path(OUT, "soma_neurite_package_stats.csv"))

TOP <- max(d$upper_bound)
YMAX <- as.numeric(Sys.getenv("Y_MAX", "1.6"))
BAR_Y <- TOP + 0.08                                       # every bracket at one height
st[, y := BAR_Y]
pairs <- unique(d[, .(gene, fraction, xc, gi)])
genes <- d[, .(xm = mean(xc), x0 = min(x) - BW / 2 - 0.02, x1 = max(x) + BW / 2 + 0.02), by = .(gene, gi)]
# fraction label (user, 2026-11-11: an abbreviation or a symbol): FRAC_LAB=abbr -> "S" / "N"; FRAC_LAB=icon -> a cell
# body (filled circle with two short processes) under Soma and a branched process under Neurite; FRAC_LAB=full -> words
FRAC_LAB <- Sys.getenv("FRAC_LAB", "abbr")
pairs[, lab := switch(FRAC_LAB, abbr = substr(fraction, 1, 1), full = fraction, "")]
KEY_MM <- 1.6
key_sq <- function(data, params, size) grid::rectGrob(width = grid::unit(KEY_MM, "mm"), height = grid::unit(KEY_MM, "mm"),
  gp = grid::gpar(fill = data$fill, col = "black", lwd = LINE_PT / 0.75))
# PAD_T / PAD_B (mm) land the panel on its row neighbour, the Tagln QC (user, 2026-11-11: same row): panel top and x axis
# at the same height in both files. LAB_SCALE keeps the S/N, rule and gene labels at the same mm distance below the axis
# when the panel gets shorter (they are placed in data units).
PAD_T <- as.numeric(Sys.getenv("PAD_T", "0.97")); PAD_B <- as.numeric(Sys.getenv("PAD_B", "1.10"))
LAB_SCALE <- as.numeric(Sys.getenv("LAB_SCALE", "1.133"))
FR_Y <- -0.13 * YMAX * LAB_SCALE; RULE_Y <- -0.26 * YMAX * LAB_SCALE; GN_Y <- -0.30 * YMAX * LAB_SCALE
icon_layers <- function(pr, y0) {
  so <- pr[fraction == "Soma"]; ne <- pr[fraction == "Neurite"]; h <- 0.045 * YMAX
  list(
    annotate("segment", x = so$xc - 0.20, xend = so$xc + 0.20, y = y0, yend = y0, linewidth = lw(0.5)),
    annotate("point", x = so$xc, y = y0, shape = 21, size = 1.6, stroke = lw(0.5), fill = "grey70", colour = "black"),
    annotate("segment", x = ne$xc - 0.22, xend = ne$xc + 0.22, y = y0, yend = y0, linewidth = lw(0.5)),
    annotate("segment", x = ne$xc + 0.00, xend = ne$xc + 0.12, y = y0, yend = y0 + h, linewidth = lw(0.5)),
    annotate("segment", x = ne$xc - 0.12, xend = ne$xc - 0.03, y = y0, yend = y0 - h, linewidth = lw(0.5)))
}
p <- ggplot(d, aes(x, expression)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = lw(0.35), colour = "grey55") +
  geom_col(aes(fill = treatment), width = BW, colour = "black", linewidth = lw(LINE_PT), key_glyph = key_sq) +
  geom_errorbar(aes(ymin = lower_bound, ymax = upper_bound), width = BW * 0.45, linewidth = lw(LINE_PT)) +
  geom_segment(data = st, aes(x = xc - DODGE, xend = xc + DODGE, y = y, yend = y), inherit.aes = FALSE,
               linewidth = lw(LINE_PT)) +
  # stars placed by their glyph centre at a fixed offset above the line (a bottom-anchored vjust lets Segoe UI Symbol
  # drop "***" onto the line - same fix as the Figure 6 reporter panel)
  geom_text(data = st[lab != "ns"], aes(xc, y + 0.15, label = gsub("*", STAR, lab, fixed = TRUE)), inherit.aes = FALSE,
            vjust = 0.5, family = STAR_FONT, size = pt(STAR_PT)) +
  geom_text(data = st[lab == "ns"], aes(xc, y, label = lab), inherit.aes = FALSE, vjust = -0.3,
            family = FONT, size = pt(NS_PT)) +
  annotate("text", x = pairs$xc, y = FR_Y, label = pairs$lab, family = FONT, size = pt(FONT_PT), vjust = 0.5) +
  (if (FRAC_LAB == "icon") icon_layers(pairs, FR_Y) else NULL) +
  annotate("segment", x = genes$x0, xend = genes$x1, y = RULE_Y, yend = RULE_Y, linewidth = lw(LINE_PT)) +
  annotate("text", x = genes$xm, y = GN_Y, label = genes$gene, family = FONT, fontface = "italic",
           size = pt(FONT_PT), vjust = 1) +
  scale_fill_manual(values = FILL, name = NULL) +
  scale_x_continuous(breaks = NULL, expand = c(0, 0), limits = range(d$x) + c(-0.35, 0.35)) +
  scale_y_continuous(breaks = c(0, 0.5, 1, 1.5), labels = c("0", "", "1", ""), expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, YMAX), clip = "off") +
  labs(x = NULL, y = Sys.getenv("Y_TITLE", "RNA level (a.u.)")) +   # house term for every RT-qPCR panel (user, 2026-11-11: a.u. as in the SNU papers)
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"), axis.ticks.x = element_blank(),
        legend.position = "top", legend.justification = "center", legend.direction = "horizontal",
        legend.box.spacing = unit(0.5, "mm"), legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = FONT_PT, margin = margin(l = 0.6, r = 1.5, unit = "mm")),
        legend.key.width = unit(KEY_MM, "mm"), legend.key.height = unit(KEY_MM, "mm"),
        plot.margin = margin(0.5 + PAD_T, 1, 9 + PAD_B, 0.5, "mm"))
name <- sprintf("SomaNeurite_package_%s_%gx%gmm%s", paste(GENES, collapse = "-"), FIG_W, FIG_H, if (FRAC_LAB == "abbr") "" else paste0("_", FRAC_LAB))
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUT, e), showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600,
       bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
