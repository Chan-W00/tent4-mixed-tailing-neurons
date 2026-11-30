# ActD mRNA decay in primary neurons, Cre- vs Cre+ (Desktop/ActD_example.prism, read only), one 30 x 30 mm panel per gene
# Model (user, 2026-10-10): Y = exp(-k t), plateau fixed at 0 and Y0 fixed at 1 (each genotype is normalised to its own
# 0 h mean, so the curve starts at 1 by construction), k >= 0 per genotype; half-life ln2 / k.
# Test: extra sum-of-squares F test, separate k vs one shared k.
# Replicates: Ppp1r9b / Shank3 hold 3 biological x 2 technical columns (adjacent pairs) -> pairs averaged, n = 3 (user).
# Points: mean +- SD of the n = 3 biological replicates. Style as the Sholl line panels: Cre- #E0E0E0 / black,
# Cre+ #7B2CBF; Arial 7 pt (legend and stars 6 pt), 0.5 pt axes, 1 mm ticks, black text.
# Figure S4. Output: ../png and ../pdf FigS4_ActD_<gene>.* (SVG only as a temp step to the PDF); stats CSV here.
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
setwd(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))))
# outputs (stats CSV, png/, pdf/) go to OUTDIR (default: the panel's _rebuild/), never next to the script (archive, 2026-10-23)
OUTDIR <- Sys.getenv("OUTDIR", "../_rebuild")
for (e in c("png", "pdf")) dir.create(file.path(OUTDIR, e), recursive = TRUE, showWarnings = FALSE)

PRISM <- "DATA_ROOT/inputs/Desktop/ActD_example.prism"
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5; FIG <- 30
lw <- function(x) x / (.pt * 0.75)
COL  <- c("Cre-" = "#E0E0E0", "Cre+" = "#7B2CBF")      # fills
LCOL <- c("Cre-" = "black",   "Cre+" = "#7B2CBF")      # outlines, lines, error bars
GENES <- c("Ddn", "Ncdn", "Kifc2", "Ppp1r9b", "Shank3", "Tbp")

# ---- read the Prism XY tables (a .prism is a zip; numbers in data/tables/<uid>/data.csv) ----
tmp <- tempfile("prism"); unzip(PRISM, exdir = tmp)
doc <- jsonlite::fromJSON(file.path(tmp, "document.json"))
long <- rbindlist(lapply(doc$sheets$data, function(uid) {
  sh <- jsonlite::fromJSON(file.path(tmp, "data/sheets", uid, "sheet.json"))
  x <- as.matrix(read.csv(file.path(tmp, "data/tables", sh$table$uid, "data.csv"), header = FALSE))
  k <- sh$table$replicatesCount; stopifnot(ncol(x) == 1 + 2 * k)
  rbind(data.table(gene = sh$title, t = x[, 1], geno = "Cre-", col = rep(seq_len(k), each = nrow(x)), y = as.vector(x[, 2:(k + 1)])),
        data.table(gene = sh$title, t = x[, 1], geno = "Cre+", col = rep(seq_len(k), each = nrow(x)), y = as.vector(x[, (k + 2):(2 * k + 1)])))
}))
stopifnot(setequal(unique(long$gene), GENES))
long[, ncol := max(col), by = gene]
long[, rep := fifelse(ncol == 6, (col + 1) %/% 2, col)]            # 6 columns = 3 biological x 2 technical
bio <- long[, .(y = mean(y)), by = .(gene, geno, rep, t)]
stopifnot(bio[, .N, by = .(gene, geno, t)][, all(N == 3)])
summ <- bio[, .(mean = mean(y), sd = sd(y)), by = .(gene, geno, t)]

# ---- fits and test ----
fit_gene <- function(d) {
  d <- copy(d); d[, cre := as.integer(geno == "Cre+")]
  stopifnot(d[t == 0, abs(mean(y) - 1) < 1e-6, by = geno]$V1)        # normalisation the Y0 = 1 constraint relies on
  full <- nls(y ~ exp(-(k0 * (1 - cre) + k1 * cre) * t), d, algorithm = "port",
              start = list(k0 = 0.05, k1 = 0.05), lower = c(0, 0))
  red  <- nls(y ~ exp(-k * t), d, algorithm = "port", start = list(k = 0.05), lower = 0)
  rss1 <- sum(resid(full)^2); rss0 <- sum(resid(red)^2); df1 <- nrow(d) - 2
  Fv <- ((rss0 - rss1) / 1) / (rss1 / df1); cf <- coef(full)
  data.table(y0_neg = 1, y0_pos = 1, k_neg = cf[["k0"]], k_pos = cf[["k1"]],
             hl_neg = log(2) / cf[["k0"]], hl_pos = log(2) / cf[["k1"]], F = Fv, df1 = 1, df2 = df1,
             p = pf(Fv, 1, df1, lower.tail = FALSE), n_bio = 3, n_points = nrow(d))
}
stats <- bio[, fit_gene(.SD), by = gene]
stats[, stars := fifelse(p < 1e-4, "****", fifelse(p < 1e-3, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "ns"))))]
fwrite(stats, file.path(OUTDIR, "FigS4_ActD_decay_stats.csv"))
print(stats[, .(gene, hl_neg = signif(hl_neg, 3), hl_pos = signif(hl_pos, 3), p = signif(p, 3), stars)])

# ---- panels ----
base_theme <- theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.line = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"), axis.ticks.length = unit(1, "mm"),
        plot.title = element_text(size = FONT_PT, colour = "black", face = "italic", hjust = 0.5,
                                  margin = margin(0, 0, 1, 0, "mm")),
        legend.position = "inside", legend.position.inside = c(0.02, 0.02), legend.justification = c(0, 0),
        legend.background = element_blank(), legend.key = element_blank(), legend.title = element_blank(),
        legend.text = element_text(size = SMALL_PT, colour = "black", margin = margin(l = 0.4, unit = "mm")),
        legend.key.width = unit(2.6, "mm"), legend.key.height = unit(1.9, "mm"), legend.key.spacing.y = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0), plot.margin = margin(1, 1.5, 1, 1, "mm"))
XLIM <- c(-0.6, 15.4); BR_X <- 13.15; BR_TICK <- 0.35   # bracket clear of the 12 h error-bar caps (12 +- 0.35)
LEG_POS <- list(Tbp = c(0.98, 0.98))       # legend top-right where the bottom-left is taken by data; others bottom-left
make_panel <- function(g) {
  s <- summ[gene == g]; st <- stats[gene == g]
  tt <- seq(0, 12, length.out = 200)
  cur <- rbind(data.table(geno = "Cre-", t = tt, y = st$y0_neg * exp(-st$k_neg * tt)),
               data.table(geno = "Cre+", t = tt, y = st$y0_pos * exp(-st$k_pos * tt)))
  ymax <- max(1.25, ceiling(max(s$mean + s$sd) / 0.25) * 0.25)
  end_y <- c(st$y0_neg * exp(-st$k_neg * 12), st$y0_pos * exp(-st$k_pos * 12))
  br <- sort(end_y); if (diff(br) < 0.08 * ymax / 1.5) br <- mean(br) + c(-1, 1) * 0.04 * ymax / 1.5   # visible minimum
  ggplot() +
    geom_line(data = cur, aes(t, y, colour = geno), linewidth = lw(LINE_PT * 1.2), key_glyph = "path") +
    geom_errorbar(data = s, aes(t, ymin = mean - sd, ymax = mean + sd, colour = geno), width = 0.7,
                  linewidth = lw(0.35), show.legend = FALSE) +
    geom_point(data = s, aes(t, mean, fill = geno, colour = geno), shape = 21, size = 1.1, stroke = lw(0.35), show.legend = FALSE) +
    # statistic: a bracket joining the two fitted curves at 12 h, the star (or ns) beside it
    annotate("segment", x = BR_X, xend = BR_X, y = br[1], yend = br[2], linewidth = lw(0.35)) +
    annotate("segment", x = BR_X - BR_TICK, xend = BR_X, y = br, yend = br, linewidth = lw(0.35)) +
    annotate("text", x = BR_X + 0.35, y = mean(br), label = st$stars, hjust = 0, vjust = if (st$stars == "ns") 0.5 else 0.75,
             family = FONT, size = SMALL_PT / .pt) +
    scale_colour_manual(values = LCOL, labels = c(expression(plain("Cre")^"-"), expression(plain("Cre")^"+"))) +
    scale_fill_manual(values = COL) +
    scale_x_continuous(breaks = c(0, 4, 8, 12)) +
    scale_y_continuous(breaks = seq(0, ymax, 0.5), labels = function(b) sub("[.]0$", "", format(b))) +
    coord_cartesian(xlim = XLIM, ylim = c(0, ymax), expand = FALSE, clip = "off") +
    labs(title = g, x = "ActD (h)", y = "RNA level (a.u.)") +   # same y title as the other RT-qPCR panels
    base_theme +
    (if (!is.null(LEG_POS[[g]])) theme(legend.position.inside = LEG_POS[[g]], legend.justification = c(1, 1)) else theme())
}
OUT <- OUTDIR; SVG_DIR <- tempfile("svg"); dir.create(SVG_DIR)
for (e in c("png", "pdf")) dir.create(file.path(OUT, e), showWarnings = FALSE)
for (g in GENES) {
  p <- make_panel(g); nm <- paste0("FigS4_ActD_", g)
  ggsave(file.path(OUT, "png", paste0(nm, ".png")), p, width = FIG, height = FIG, units = "mm", dpi = 600, device = ragg::agg_png)
  ggsave(file.path(SVG_DIR, paste0(nm, ".svg")), p, width = FIG, height = FIG, units = "mm",
         device = svglite::svglite, system_fonts = list(sans = FONT))
  rsvg::rsvg_pdf(file.path(SVG_DIR, paste0(nm, ".svg")), file.path(OUT, "pdf", paste0(nm, ".pdf")))
}
cat("done\n")
