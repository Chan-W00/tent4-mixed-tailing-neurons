# Figure 6E: phastCons of the predicted CNGG(N) stem-loops, on the current lists and Figure 6C's controls (2026-10-19)
#
# Rebuilt from our own pipeline: data/sites_3utr_for_screen.csv = every CNGGN site in each gene's 3'UTR with the loop
# rule flags (kept_A / kept_B) and the mean phastCons of its 35-nt window (mm39.phastCons35way, the 35-species VERTEBRATE multiz
# alignment: verified 2026-11-15 against the UCSC mm39 phastCons35way README, whose species list
# includes chicken, Xenopus, zebrafish and lamprey, so 'placental mammal' is wrong). The per-gene counts of kept sites
# here equal gene_metrics.tsv (Figure 6C) for every gene. The old version read the co-author's workbook
# (261011_motif_prediction.xlsx, OLD start500 lists 101 / 57); it is in superseded/2026-10-19_coauthor_101_57_lists.
#
# Groups = Figure 6C exactly: MixT-down (78 analysable of 81), MixT-down n dCKO-down (50), each with its own 3'UTR GC x
# length matched set (mouse_gc_matched_sets.tsv), Axon-translated (adopted 'Axon (cleaned)'), Others (analysable, not
# MixT-down / dCKO-down / Axon). Only genes with at least one kept motif carrying a phastCons value enter.
# Two versions (user, 2026-10-13: "both"):
#   gene  - one point per gene = mean over its motifs; Mann-Whitney U, BH over the 6 tests
#   motif - one point per motif; motifs of one gene are not independent, so the test is a gene-cluster bootstrap of the
#           difference in motif-weighted means (genes resampled within each group, 10,000 x), two-sided percentile p,
#           BH over the same 6 tests
# Usage: DEF=A|B LEVEL=gene|motif Rscript fig6e_conservation.R
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive 2026-10-23: a re-run from the archive writes its figures to <panel>/_rebuild, never back into
# the panel folder or the input mirror. OUTDIR overrides it.
OUTR <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild"))
for (.e in c("png", "svg", "pdf")) dir.create(file.path(OUTR, .e), recursive = TRUE, showWarnings = FALSE)
SCR <- Sys.getenv("SCR", file.path(HERE, "..", "data"))   # 2026-11-03: was a hardcoded _external_inputs path, a STALE v17-era mirror. The panel folder's own data/ is the input of record; SCR overrides it.
DEF <- Sys.getenv("DEF", "B"); LEVEL <- Sys.getenv("LEVEL", "gene")
FONT <- "Arial"; FONT_PT <- 7; STAR_PT <- 3.8; LINE_PT <- 0.5; POINT_SIZE <- 0.25
STAR <- "\u2731"; STAR_FONT <- "Segoe UI Symbol"
SET_Y0 <- 1.06; SET_GAP <- 0.15
WIDTH_MM <- as.numeric(Sys.getenv("WIDTH_MM", 40)); HEIGHT_MM <- as.numeric(Sys.getenv("HEIGHT_MM", 50))
pt <- function(x) x / .pt; lw <- function(x) x / (.pt * 0.75)
PURPLE <- "#7B2CBF"; MATCHED <- "#BDBDBD"; GREY <- "#E0E0E0"; TEAL <- "#8FC1D2"; MEDIAN <- "#00FF00"
VIOLIN_COL <- c("#7B2CBF" = "#B38BDC", "#BDBDBD" = "#9E9E9E", "#E0E0E0" = "#BDBDBD", "#8FC1D2" = "#8FC1D2")
SHAPE <- Sys.getenv("SHAPE", "violin")   # violin = violin + narrow box (Figure 5 / hESC style); box = old box + points

s <- fread(file.path(SCR, "sites_3utr_for_screen.csv"), select = c("gene", paste0("kept_", DEF), "mean_phastCons"))
s <- s[get(paste0("kept_", DEF)) == TRUE & is.finite(mean_phastCons)]
g04 <- fread(file.path(SCR, "group_membership_04.tsv"))
gv2 <- fread(file.path(SCR, "group_membership.tsv"))
gm <- fread(file.path(SCR, "mouse_gc_matched_sets.tsv"))
MT <- "MixT-down"; MTRNA <- "MixT-down \u2229 dCKO-down"
OTH <- setdiff(gv2[group == "Others (non-dCKO-down)", gene], gv2[group == "Axon (cleaned)", gene])
sets <- list(
  list(key = "MT",      label = "MixT-down",             genes = g04[group == MT, gene],                        fill = PURPLE),
  list(key = "MT_m",    label = "GC/length-matched",             genes = gm[group == paste("Matched to", MT), gene],    fill = MATCHED),
  list(key = "MTRNA",   label = "MixT-down \u2229 dCKO-down", genes = g04[group == MTRNA, gene],                fill = PURPLE),
  list(key = "MTRNA_m", label = "GC/length-matched",             genes = gm[group == paste("Matched to", MTRNA), gene], fill = MATCHED),
  list(key = "Axon",    label = "Axon-translated",     genes = gv2[group == "Axon (cleaned)", gene],          fill = TEAL),
  list(key = "Others",  label = "Others",              genes = OTH,                                           fill = GREY))
# MixT-down n dCKO-down and its matched set left out by default (user, 2026-10-19: not an important group);
# WITH_INTERSECT=1 brings them back.
WITH_INTERSECT <- Sys.getenv("WITH_INTERSECT", "0") == "1"
if (!WITH_INTERSECT) sets <- Filter(function(x) !x$key %in% c("MTRNA", "MTRNA_m"), sets)
KEYS <- sapply(sets, `[[`, "key"); LABELS <- sapply(sets, `[[`, "label")
FILLS <- setNames(sapply(sets, `[[`, "fill"), KEYS)
VCOLS <- setNames(VIOLIN_COL[FILLS], KEYS)
mot <- rbindlist(lapply(sets, function(x) s[gene %in% x$genes, .(grp = x$key, gene, v = mean_phastCons)]))
mot[, grp := factor(grp, KEYS)]
gene <- mot[, .(v = mean(v), n_motif = .N), by = .(grp, gene)]
cat(sprintf("definition %s, level %s\n", DEF, LEVEL))
print(merge(gene[, .(genes = .N, gene_median = round(median(v), 3)), by = grp],
            mot[, .(motifs = .N, motif_mean = round(mean(v), 3)), by = grp], by = "grp"))

PAIRS <- list(c("MT", "MT_m"), c("MTRNA", "MTRNA_m"), c("MT", "Axon"), c("MTRNA", "Axon"),
              c("MT", "Others"), c("MTRNA", "Others"))
if (!WITH_INTERSECT) PAIRS <- Filter(function(p) !"MTRNA" %in% p, PAIRS)
if (LEVEL == "gene") {
  d <- gene
  pw <- rbindlist(lapply(PAIRS, function(p) {
    x <- d[grp == p[1], v]; y <- d[grp == p[2], v]
    data.table(a = p[1], b = p[2], n_a = length(x), n_b = length(y), median_a = median(x), median_b = median(y),
               p = wilcox.test(x, y)$p.value) }))
} else {
  d <- mot
  set.seed(20261019); B <- 10000
  # genes in name order and one seed per control, so fig6ce_cdf.R (same test) gives the same numbers
  by_gene <- lapply(setNames(KEYS, KEYS), function(k) { m <- gene[grp == k][order(gene)]; list(s = m$v * m$n_motif, n = m$n_motif) })
  boot_mean <- function(g) { i <- sample.int(length(g$s), replace = TRUE); sum(g$s[i]) / sum(g$n[i]) }
  pw <- rbindlist(lapply(PAIRS, function(p) {
    A <- by_gene[[p[1]]]; Bg <- by_gene[[p[2]]]
    set.seed(20261019 + match(p[2], c("MT_m", "Axon", "Others", "MTRNA_m")))
    obs <- sum(A$s) / sum(A$n) - sum(Bg$s) / sum(Bg$n)
    bd <- replicate(B, boot_mean(A) - boot_mean(Bg))
    data.table(a = p[1], b = p[2], n_a = sum(A$n), n_b = sum(Bg$n), genes_a = length(A$n), genes_b = length(Bg$n),
               mean_diff = obs, ci_lo = unname(quantile(bd, 0.025)), ci_hi = unname(quantile(bd, 0.975)),
               p = min(1, 2 * min(mean(bd <= 0), mean(bd >= 0)) + 1 / B)) }))
}
pw[, q_BH := p.adjust(p, "BH")]
print(pw, digits = 3)

stars <- function(q) ifelse(q < 1e-4, "****", ifelse(q < 1e-3, "***", ifelse(q < 1e-2, "**",
                     ifelse(q < 0.05, "*", "ns"))))
ymax <- 1
sig <- copy(pw)[, `:=`(i = match(a, KEYS), j = match(b, KEYS))]
sig[, `:=`(lo = pmin(i, j), hi = pmax(i, j))]
setorder(sig, lo, hi)
lvl <- integer(nrow(sig)); taken <- list()
for (r in seq_len(nrow(sig))) {
  k <- 1
  while (k <= length(taken) && any(sapply(taken[[k]], function(iv)
         !(sig$hi[r] < iv[1] || sig$lo[r] > iv[2])))) k <- k + 1
  if (k > length(taken)) taken[[k]] <- list()
  taken[[k]][[length(taken[[k]]) + 1]] <- c(sig$lo[r], sig$hi[r]); lvl[r] <- k
}
sig[, y := ymax * (SET_Y0 + (lvl - 1) * SET_GAP)]
sig[, ns := stars(q_BH) == "ns"]
sig[, label := ifelse(ns, "ns", gsub("*", STAR, stars(q_BH), fixed = TRUE))]
top <- max(sig$y) * 1.06

set.seed(1)
p <- ggplot(d, aes(grp, v)) +
  {if (SHAPE == "violin") list(
     geom_violin(data = d[v <= ymax], aes(fill = grp, colour = grp), alpha = 0.35, width = 0.85, trim = TRUE,
                 scale = "width", linewidth = lw(0.25)),
     geom_boxplot(aes(fill = grp), width = 0.3, outlier.shape = NA, colour = "black", linewidth = lw(LINE_PT),
                  median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)))
   else list(
  geom_jitter(width = 0.22, height = 0, size = POINT_SIZE, colour = "#9E9E9E", stroke = 0, alpha = 0.5),
  geom_boxplot(aes(fill = grp), width = 0.62, outlier.shape = NA, colour = "black",
               linewidth = lw(LINE_PT), median.colour = MEDIAN, median.linewidth = lw(LINE_PT * 2)))} +
  scale_colour_manual(values = VCOLS, guide = "none") +
  geom_segment(data = sig, aes(x = lo, xend = hi, y = y, yend = y), inherit.aes = FALSE,
               linewidth = lw(LINE_PT), colour = "black") +
  geom_text(data = sig[ns == FALSE], aes(x = (lo + hi) / 2, y = y, label = label), inherit.aes = FALSE,
            vjust = -0.35, size = pt(STAR_PT), family = STAR_FONT, colour = "black") +
  geom_text(data = sig[ns == TRUE], aes(x = (lo + hi) / 2, y = y, label = label), inherit.aes = FALSE,
            vjust = -0.3, size = pt(6), family = FONT, colour = "black") +
  scale_fill_manual(values = FILLS, guide = "none") +
  scale_x_discrete(labels = setNames(LABELS, KEYS)) +
  scale_y_continuous(breaks = c(0, 0.5, 1), expand = c(0, 0)) +
  coord_cartesian(ylim = c(-0.03 * top, top), clip = "off") +
  labs(x = NULL, y = if (LEVEL == "gene") "Mean phastCons\n(per gene)" else "Mean phastCons\n(per motif)") +
  theme_classic(base_size = FONT_PT, base_family = FONT) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_text(size = FONT_PT, colour = "black", angle = 45, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = FONT_PT, colour = "black"),
        axis.title.y = element_text(size = FONT_PT, colour = "black", lineheight = 0.9),
        axis.ticks.y = element_line(linewidth = lw(LINE_PT), colour = "black"),
        axis.ticks.length = unit(1, "mm"), axis.line.y = element_blank(),
        plot.margin = margin(1, 1, 1, 1, "mm")) +
  annotate("segment", x = -Inf, xend = -Inf, y = 0, yend = ymax, linewidth = lw(LINE_PT))

name <- sprintf("Fig6E_phastCons_%s_def%s%s_%gx%gmm", LEVEL, DEF, if (SHAPE == "violin") "_violin" else "", WIDTH_MM, HEIGHT_MM)
for (e in c("png", "svg", "pdf")) dir.create(file.path(HERE, "..", e), showWarnings = FALSE)
ggsave(file.path(OUTR, "png", paste0(name, ".png")), p, width = WIDTH_MM, height = HEIGHT_MM,
       units = "mm", dpi = 600, bg = "white")
ggsave(file.path(OUTR, "svg", paste0(name, ".svg")), p, width = WIDTH_MM, height = HEIGHT_MM,
       units = "mm", device = svglite::svglite, system_fonts = list(sans = FONT), bg = "white")
rsvg::rsvg_pdf(file.path(OUTR, "svg", paste0(name, ".svg")),
               file.path(OUTR, "pdf", paste0(name, ".pdf")))
fwrite(pw, file.path(HERE, "..", "stats", sprintf("fig6e_phastCons_%s_def%s.csv", LEVEL, DEF)))
cat("wrote", name, "\n")
