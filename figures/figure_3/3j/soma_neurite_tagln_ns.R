# Mechanical-fractionation QC, Tagln shown as NEURITE / SOMA (user, 2026-11-11: "soma 분의 neurite"). Same data, test
# and layout as soma_neurite_ddct.R (the Marina-lab ddCt version): N/S = 2^-ddCt, ddCt = dCt_neurite - dCt_soma,
# dCt = Ct_Tagln - Ct_Gapdh of the same sample (technical duplicates averaged; 3 biological samples per fraction x
# treatment, unpaired). Error bar = 2^(log2 N/S +- SE of ddCt); star = Welch t on dCt, neurite vs soma; dashed 1 = no
# enrichment. Both treatments shown so fraction quality is visible in each; QC, not an RG7834 effect, so no
# DMSO-vs-RG7834 comparison is drawn.
# Output: png (600 dpi), svg, pdf + soma_neurite_tagln_ns_stats.csv.   Usage: Rscript soma_neurite_tagln_ns.R [w] [h]
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- as.numeric(commandArgs(trailingOnly = TRUE))
FIG_W <- c(args[1], 16)[!is.na(c(args[1], 16))][1]; FIG_H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]   # FINAL 16 x 30 (user, 2026-11-11)
FONT <- "Arial"; FONT_PT <- 7; LINE_PT <- 0.5
STAR_PT <- as.numeric(Sys.getenv("STAR_PT", "5.5")); STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"
FILL <- c(DMSO = "#E0E0E0", RG7834 = "#7B2CBF")
GENE <- "Tagln"
lw <- function(x) x / (.pt * 0.75)
st <- function(p) vapply(p, function(q) if (q < 1e-4) "****" else if (q < 1e-3) "***" else if (q < 0.01) "**" else if (q < 0.05) "*" else "ns", "")

x <- as.data.table(read.table(file.path(HERE, "soma_neurite_ct", "cq_tagln_full.txt"), header = TRUE))
t1 <- x[, .(cq = mean(Cq)), by = .(Sample, BioSet, Target)]
d <- merge(t1[Target == GENE], t1[Target == "Gapdh", .(Sample, ref = cq)], by = "Sample")[, dCt := cq - ref]
d[, `:=`(fraction = sub("_.*", "", BioSet), treatment = factor(sub(".*_", "", BioSet), names(FILL)))]
S <- d[, { s <- dCt[fraction == "Soma"]; n <- dCt[fraction == "Neurite"]
  .(n_soma = length(s), n_neurite = length(n), ddCt = mean(n) - mean(s),
    se = sqrt(var(s) / length(s) + var(n) / length(n)), p_welch = t.test(n, s)$p.value) }, by = treatment]
S[, `:=`(fold_neurite = 2^-ddCt, star = st(p_welch))][order(treatment)]
print(S)
S[, `:=`(ns = 2^-ddCt, lo = 2^(-ddCt - se), hi = 2^(-ddCt + se))]
fwrite(S, file.path(HERE, "soma_neurite_tagln_ns_stats.csv"))

YL <- c(0, 4.2)   # room above the bars for the stars
S[, x := as.integer(treatment)]
p <- ggplot(S, aes(x, ns)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = lw(0.35), colour = "grey40") +
  geom_col(aes(fill = treatment), width = 0.7, colour = "black", linewidth = lw(LINE_PT)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.3, linewidth = lw(LINE_PT)) +
  annotate("text", x = S$x, y = S$hi + 0.1, label = gsub("*", STAR, S$star, fixed = TRUE),
           vjust = 0, family = STAR_FONT, size = STAR_PT / .pt) +
  scale_fill_manual(values = FILL, guide = "none") +
  scale_x_continuous(breaks = 1:2, labels = levels(S$treatment), limits = c(0.4, 2.6), expand = c(0, 0)) +
  scale_y_continuous(breaks = 0:4, expand = c(0, 0)) +
  coord_cartesian(ylim = YL, clip = "off") +
  labs(title = GENE, x = NULL, y = "Neurite/soma") +   # no spaces around the slash (user, 2026-11-11)
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(plot.title = element_text(size = FONT_PT, face = "italic", hjust = 0.5, margin = margin(b = 1, unit = "mm")),
        axis.text = element_text(size = FONT_PT, colour = "black"), axis.title = element_text(size = FONT_PT, colour = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.ticks = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"), plot.margin = margin(1, 1, 0.5, 0.5, "mm"))
name <- sprintf("SomaNeurite_NS_%s_%gx%gmm", GENE, FIG_W, FIG_H)
for (e in c("png", "svg", "pdf")) dir.create(file.path(HERE, e), showWarnings = FALSE)
ggsave(file.path(HERE, "png", paste0(name, ".png")), p, width = FIG_W, height = FIG_H, units = "mm", dpi = 600, bg = "white")
ggsave(file.path(HERE, "svg", paste0(name, ".svg")), p, width = FIG_W, height = FIG_H, units = "mm",
       device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(HERE, "svg", paste0(name, ".svg")), file.path(HERE, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
