# Figure S5: knockdown efficiency of every shRNA of the cofactor screen (user, 2026-10-21: "shRNA efficiency as a bar
# graph"). Each knocked-down gene's own mRNA in shRNA-ctrl (= 1) and in the shRNA, primary cortical neurons.
# Sources (the same cells as the KD-target column of Figure_3_claude/cofactor_kd_heatmap.R):
#   RT-qPCR (CFX export: mean, asymmetric error bar, P)
#     Cpeb1, Samd4a, Samd4b  Figure_3_claude/cofactor_sheet_2026-10-15_v5.csv
#     Elavl1, Fmr1           shared/Cofactor_qPCR.xlsx, detail sheets shElavl1 / shFmr1
#   RNA-seq (DESeq2, 3 vs 3)  Desktop/z2_kd_mpn_rs, z14_kd_mpn_rs: normalised counts / mean of the controls, mean +- SEM;
#                             star from padj
# House style: Arial 7 pt (6 pt legend), 0.5 pt lines, black outlines, shRNA-ctrl #E0E0E0, shRNA #1F8A70 (Fig 5 shRNA
# colour), stars U+2731 (Segoe UI Symbol). Output png/svg/pdf Fig5S_shRNA_KD_efficiency_<W>x<H>mm.
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(readxl) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: inputs read from the _external_inputs mirror (byte-identical to data/), output to OUTDIR (default ../_rebuild)
IN_ROOT <- "DATA_ROOT/inputs"
OUT <- Sys.getenv("OUTDIR", file.path(dirname(HERE), "_rebuild"))
args <- as.numeric(commandArgs(trailingOnly = TRUE)); W <- c(args[1], 60)[!is.na(c(args[1], 60))][1]; H <- c(args[2], 30)[!is.na(c(args[2], 30))][1]
FONT <- "Arial"; FONT_PT <- 7; SMALL_PT <- 6; LINE_PT <- 0.5; STAR <- "✱"; STAR_FONT <- "Segoe UI Symbol"; STAR_PT <- 5.5
lw <- function(x) x / (.pt * 0.75)
FILL <- c(`shRNA-ctrl` = "#E0E0E0", shRNA = "#1F8A70")

sheet <- fread(file.path(IN_ROOT, "Desktop", "Figure_3_claude", "cofactor_sheet_2026-10-15_v5.csv"), header = TRUE)
q_sheet <- function(g, kd) {
  x <- sheet[Target == g]
  k <- x[`Biological Group` == kd]; c0 <- x[`Biological Group` == "shRNA-ctrl"]
  stopifnot(nrow(k) == 1, nrow(c0) == 1)
  data.table(gene = g, method = "RT-qPCR", group = c("shRNA-ctrl", "shRNA"),
             v = as.numeric(c(c0$Expression, k$Expression)),
             lo = as.numeric(c(c0$`Exp. Lower Error Bar`, k$`Exp. Lower Error Bar`)),
             hi = as.numeric(c(c0$`Exp. Upper Error Bar`, k$`Exp. Upper Error Bar`)), p = as.numeric(k$`P-Value`))
}
XL <- file.path(IN_ROOT, "Documents", "shared", "Cofactor_qPCR.xlsx")
q_xlsx <- function(g, sh) {
  d <- as.data.table(read_excel(XL, sheet = sh, col_names = FALSE, .name_repair = "minimal"))
  setnames(d, paste0("c", seq_along(d)))
  x <- d[c1 == g]; stopifnot(nrow(x) == 2)
  data.table(gene = g, method = "RT-qPCR", group = c("shRNA-ctrl", "shRNA"), v = as.numeric(x$c4),
             lo = as.numeric(x$c5), hi = as.numeric(x$c6), p = as.numeric(x$c7[2]))
}
q_seq <- function(g, f, kd) {
  d <- fread(file.path(IN_ROOT, "Desktop", f))[Gene == g]; stopifnot(nrow(d) == 1)
  ctl <- unlist(d[, .(`Ctrl-1`, `Ctrl-2`, `Ctrl-3`)]); k <- unlist(d[, paste0(kd, "-", 1:3), with = FALSE])
  m <- mean(ctl); r <- list(ctl / m, k / m); se <- sapply(r, function(z) sd(z) / sqrt(length(z)))
  data.table(gene = g, method = "RNA-seq", group = c("shRNA-ctrl", "shRNA"), v = sapply(r, mean),
             lo = sapply(r, mean) - se, hi = sapply(r, mean) + se, p = d$padj)
}
d <- rbind(q_sheet("Cpeb1", "shCpeb1_M2"), q_xlsx("Elavl1", "shElavl1"), q_xlsx("Fmr1", "shFmr1"),
           q_sheet("Samd4a", "shSamd4a_M1"), q_sheet("Samd4b", "shSamd4b_M1"),
           q_seq("Zcchc2", "z2_kd_mpn_rs/z2_kd_mpn_tri_rs_GRCm39.csv", "Z2KD"),
           q_seq("Zcchc14", "z14_kd_mpn_rs/z14_kd_mpn_tri_rs_GRCm39.csv", "Z14KD"))
GENES <- unique(d$gene)
d[, `:=`(x = match(gene, GENES) + ifelse(group == "shRNA-ctrl", -0.23, 0.23), group = factor(group, names(FILL)))]
st <- d[group == "shRNA", .(gene, method, p, v)]
st[, lab := fifelse(p < 1e-4, strrep(STAR, 4), fifelse(p < 1e-3, strrep(STAR, 3), fifelse(p < 0.01, strrep(STAR, 2), fifelse(p < 0.05, STAR, "ns"))))]
st[, x := match(gene, GENES)]
print(d[, .(gene, method, group, v = round(v, 3), lo = round(lo, 3), hi = round(hi, 3))]); print(st)
dir.create(file.path(OUT, "stats"), recursive = TRUE, showWarnings = FALSE)
fwrite(cbind(d, p_kd = d$p), file.path(OUT, "stats", "shRNA_KD_efficiency.csv"))
stopifnot(all(st$p < 0.05))                        # every label is stars, so one font
# Fig S1 qPCR tone (Prism_claude/qpcr_ko_validation.R): bar 0.30, centres +-0.20 (a 0.10 gap inside a pair),
# error bar 0.55 x bar, y ticks 0 / 1 labelled + an unlabelled 0.5 minor tick, 5.5 pt legend at 3/4-size keys,
# legend centred on the panel, no reference line at 1
BAR_W <- 0.30; DODGE <- 0.20; LEG_PT <- 5.5; KEY_MM <- LEG_PT / 6 * 2.2 * 0.75
d[, x := match(gene, GENES) + ifelse(group == "shRNA-ctrl", -DODGE, DODGE)]
BR <- max(d$hi) * 1.10                             # one bracket height: tallest error bar + 10 % (as in Fig S1)
GY <- 1.66                                         # method line
GRP <- data.table(method = c("RT-qPCR", "RNA-seq"), x0 = c(1, 6) - DODGE - BAR_W / 2, x1 = c(5, 7) + DODGE + BAR_W / 2)
p <- ggplot(d) +
  geom_col(aes(x, v, fill = group), width = BAR_W, colour = "black", linewidth = lw(LINE_PT)) +
  geom_errorbar(aes(x, ymin = lo, ymax = hi), width = BAR_W * 0.55, linewidth = lw(LINE_PT)) +
  annotate("segment", x = 0.4, xend = length(GENES) + 0.6, y = 0, yend = 0, linewidth = lw(LINE_PT)) +
  geom_segment(data = st, aes(x = x - DODGE, xend = x + DODGE, y = BR, yend = BR), linewidth = lw(LINE_PT)) +
  geom_text(data = st, aes(x, BR, label = lab), vjust = -0.3, size = STAR_PT / .pt, family = STAR_FONT) +
  geom_segment(data = GRP, aes(x = x0, xend = x1, y = GY, yend = GY), linewidth = lw(LINE_PT)) +
  geom_text(data = GRP, aes((x0 + x1) / 2, GY, label = method), vjust = -0.4, size = SMALL_PT / .pt, family = FONT) +
  scale_fill_manual(values = FILL, name = NULL) +
  scale_x_continuous(breaks = seq_along(GENES), labels = GENES, limits = c(0.4, length(GENES) + 0.6), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(0, 1), minor_breaks = 0.5, expand = c(0, 0), guide = guide_axis(minor.ticks = TRUE)) +
  coord_cartesian(ylim = c(0, 1.9), clip = "off") +
  labs(x = NULL, y = "RNA level (a.u.)") +
  guides(fill = guide_legend(nrow = 1, override.aes = list(linewidth = lw(LINE_PT)))) +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.text = element_text(size = FONT_PT, colour = "black"), axis.text.x = element_text(face = "italic", angle = 45, hjust = 1, vjust = 1),
        axis.title = element_text(size = FONT_PT, colour = "black"), axis.title.y = element_text(margin = margin(r = 0.5, unit = "mm")),
        axis.line = element_line(linewidth = lw(LINE_PT)), axis.line.x = element_blank(),
        axis.ticks = element_line(linewidth = lw(LINE_PT)),
        axis.ticks.length = unit(1, "mm"), axis.minor.ticks.length = rel(0.5),
        legend.position = "top", legend.location = "panel", legend.justification = "center",
        legend.title = element_blank(), legend.background = element_blank(),
        legend.text = element_text(size = LEG_PT, colour = "black", margin = margin(l = 0.5, unit = "mm")),
        legend.key.width = unit(KEY_MM, "mm"), legend.key.height = unit(KEY_MM, "mm"),
        legend.key.spacing.x = unit(2, "mm"), legend.margin = margin(0, 0, 0.5, 0, "mm"),
        legend.box.spacing = unit(as.numeric(Sys.getenv("LEG_GAP_MM", "2")), "mm"), plot.margin = margin(0.6, 0.8, 0.4, 0.6, "mm"))
name <- sprintf("Fig5S_shRNA_KD_efficiency_%gx%gmm", W, H)
for (e in c("png", "svg", "pdf")) dir.create(file.path(OUT, e), recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(OUT, "png", paste0(name, ".png")), p, width = W, height = H, units = "mm", dpi = 600, bg = "white", device = ragg::agg_png)
ggsave(file.path(OUT, "svg", paste0(name, ".svg")), p, width = W, height = H, units = "mm", device = svglite::svglite,
       system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUT, "svg", paste0(name, ".svg")), file.path(OUT, "pdf", paste0(name, ".pdf")))
cat("wrote", name, "\n")
