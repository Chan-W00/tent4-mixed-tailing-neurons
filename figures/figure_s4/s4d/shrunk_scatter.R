# Shrunken LFC (DESeq2 type = "normal"), all shared genes, DRS vs RNA-seq, 30 x 30 mm panel
suppressMessages({library(DESeq2); library(data.table); library(ggplot2); library(sva)})
rs_dir <- "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq"
r <- fread(file.path(rs_dir, "TENT4_8-week_Cortex_RNA-seq_GRCm39.txt"), skip = 1)
rsc <- as.matrix(r[, 7:10]); rownames(rsc) <- r$Geneid; colnames(rsc) <- c("WT-1", "WT-2", "dCKO-1", "dCKO-2")
rsc <- suppressMessages(ComBat_seq(rsc, batch = c(1, 2, 2, 1), group = NULL))   # as in the Figure 3 script
d <- fread("DATA_ROOT/inputs/shared/gene_sample_statistics (3).tsv",
           select = c("gene_name", "expression_count", "sample", "tissue"))[tissue == "cortex"]
dm <- dcast(d[, .(n = sum(expression_count)), by = .(gene_name, sample)], gene_name ~ sample, value.var = "n", fill = 0)
drc <- as.matrix(dm[, .(Cortex_WT1, Cortex_WT2, Cortex_dCKO1, Cortex_dCKO2)]); rownames(drc) <- dm$gene_name

shr <- function(m) {
  cd <- data.frame(row.names = colnames(m), condition = factor(c("WT", "WT", "dCKO", "dCKO"), levels = c("WT", "dCKO")))
  dds <- DESeqDataSetFromMatrix(round(m), cd, ~condition)
  dds <- DESeq(dds[rowSums(counts(dds)) >= 10, ], quiet = TRUE)
  res <- results(dds, name = "condition_dCKO_vs_WT")
  s <- lfcShrink(dds, coef = "condition_dCKO_vs_WT", type = "normal", quiet = TRUE)
  data.table(Gene = rownames(s), shr = s$log2FoldChange, lfc = res$log2FoldChange, padj = res$padj)
}
rs <- shr(rsc); dr <- shr(drc)
m <- merge(rs, dr, by = "Gene", suffixes = c("_rs", "_drs"))[is.finite(shr_rs) & is.finite(shr_drs)]
pub <- fread(file.path(rs_dir, "TENT4_8-week_Cortex_RNA-seq_GRCm39.csv"))
chk <- merge(m, pub[, .(Gene, log2FoldChange)], by = "Gene")
cat("check: raw LFC here vs published table, r =", round(cor(chk$lfc_rs, chk$log2FoldChange), 4), "\n")

ct <- cor.test(m$shr_rs, m$shr_drs); rho <- cor(m$shr_rs, m$shr_drs, method = "spearman")
cat(sprintf("n = %d, Pearson r = %.3f (95%% CI %.3f-%.3f), p = %.2g, Spearman rho = %.3f\n",
            nrow(m), ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value, rho))
cat("range RNA-seq:", round(range(m$shr_rs), 2), " DRS:", round(range(m$shr_drs), 2), "\n")
m[, deg := !is.na(padj_rs) & padj_rs < 0.05]
cat("RNA-seq DEG shown:", m[deg == TRUE, .N], "\n")
fwrite(m, "shrunken_lfc_merged.csv")

m <- m[order(deg)]
lim <- c(-2.1, 1.5)
cat("points outside limits:", m[shr_rs < lim[1] | shr_rs > lim[2] | shr_drs < lim[1] | shr_drs > lim[2], .N], "\n")
p <- ggplot(m, aes(shr_rs, shr_drs)) +
  geom_hline(yintercept = 0, linewidth = 0.15, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.15, colour = "grey60") +
  geom_point(aes(colour = deg), size = 0.25, alpha = 0.5, stroke = 0, show.legend = FALSE) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black", linewidth = 0.3) +
  scale_colour_manual(values = c(`FALSE` = "#BDBDBD", `TRUE` = "#7B2CBF")) +
  annotate("text", x = lim[1] + 0.15, y = lim[2] - 0.05, hjust = 0, vjust = 1, size = 5 / .pt, lineheight = 0.9,
           label = sprintf("r = %.2f\nn = %s", ct$estimate, format(nrow(m), big.mark = ","))) +
  coord_cartesian(xlim = lim, ylim = lim, expand = FALSE) +
  scale_x_continuous(breaks = -2:1) + scale_y_continuous(breaks = -2:1) +
  labs(x = "Log2FC (RNA-seq)", y = "Log2FC (DRS)") +
  theme_classic(base_size = 6) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 6),
        axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
        plot.margin = margin(2, 2, 1, 1, "mm"))
ggsave("shrunken_lfc_scatter_30mm.png", p, width = 30, height = 30, units = "mm", dpi = 600, device = ragg::agg_png)
ggsave("shrunken_lfc_scatter_30mm.svg", p, width = 30, height = 30, units = "mm", device = svglite::svglite)
