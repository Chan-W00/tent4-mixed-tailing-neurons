# Archive helper (written 2026-10-23 for the v17 panel archive; read-only on all inputs).
# Rebuilds, with the exact data handling of half_life_change_cdf.R / half_life_wt.R / rna_level.R, the per-gene
# table that Figure 4B-D plot (13,899 genes after QC, group = dCKO-down / Others) and the panel statistics
# (n, medians, two-sided Wilcoxon rank-sum p, Cliff's delta, difference of medians).
# Usage: Rscript archive_export_actd_table.R <out_dir>
#   Inputs (source layer, byte-identical to the copies the panel scripts read):
#   FIgure 4/ActD_mRNA_stability_assay.xlsx; Figure 3/Brain tissue bulk RNA-seq/TENT4_8-week_{Cortex,Hippocampus}_RNA-seq_GRCm39.csv;
#   Figure 3/Cortex_Hippocampus_comparison/co_down_lfc_ranking_results.csv (only to check the computed dCKO-down set).
suppressPackageStartupMessages({ library(readxl); library(data.table) })
SRC <- "DATA_ROOT/source"
OUT <- commandArgs(trailingOnly = TRUE)[1]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ALPHA_PADJ <- 0.05; BASEMEAN_CUT <- 10; HL_RANGE <- c(2.524, 60.240)
read_deseq <- function(tissue) {
  x <- fread(file.path(SRC, "Figure 3", "Brain tissue bulk RNA-seq", sprintf("TENT4_8-week_%s_RNA-seq_GRCm39.csv", tissue)))
  setnames(x, tolower(names(x)))
  x <- x[!is.na(gene) & gene != "", .(gene = trimws(gene), basemean, log2fc = log2foldchange, padj)]
  x[order(is.na(padj), padj)][!duplicated(gene)]
}
m <- merge(read_deseq("Cortex"), read_deseq("Hippocampus"), by = "gene", suffixes = c("_ctx", "_hip"))
m <- m[basemean_ctx >= BASEMEAN_CUT & basemean_hip >= BASEMEAN_CUT]
co_down <- m[!is.na(padj_ctx) & !is.na(padj_hip) & padj_ctx < ALPHA_PADJ & padj_hip < ALPHA_PADJ &
             log2fc_ctx < 0 & log2fc_hip < 0, unique(gene)]
lst <- unique(na.omit(fread(file.path(SRC, "Figure 3", "Cortex_Hippocampus_comparison", "co_down_lfc_ranking_results.csv"))$gene))
cat("computed dCKO-down:", length(co_down), " list file:", length(lst), " identical sets:", setequal(co_down, lst), "\n")
iv0 <- as.data.table(read_excel(file.path(SRC, "FIgure 4", "ActD_mRNA_stability_assay.xlsx")))
iv <- suppressWarnings(iv0[, .(Gene = trimws(as.character(Gene)), BaseMean = as.numeric(BaseMean), HL_FL = as.numeric(HL_FL),
                               HL_KO = as.numeric(HL_KO), HL_L2FC = as.numeric(HL_L2FC), L2FC = as.numeric(L2FC))])
n0 <- nrow(iv)
iv <- iv[!is.na(Gene) & Gene != "" & !is.na(BaseMean) & BaseMean >= BASEMEAN_CUT & !is.na(HL_FL) & !is.na(HL_KO) & !is.na(HL_L2FC) & !is.na(L2FC)]
iv <- iv[HL_FL >= HL_RANGE[1] & HL_FL <= HL_RANGE[2] & HL_KO >= HL_RANGE[1] & HL_KO <= HL_RANGE[2]][!duplicated(Gene)]
iv[, group := ifelse(Gene %in% co_down, "dCKO-down", "Others")]
cat("rows in xlsx:", n0, " after QC:", nrow(iv), "\n"); print(iv[, .N, by = group])
fwrite(iv[order(group, Gene)], file.path(OUT, "fig4ABC_actd_per_gene_13899.csv"))
cliff <- function(a, b) { r <- rank(c(a, b)); n1 <- length(a); n2 <- length(b); 2 * (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2) - 1 }
one <- function(panel, col, what, unit) {
  a <- iv[group == "dCKO-down"][[col]]; b <- iv[group == "Others"][[col]]
  w <- wilcox.test(a, b, exact = FALSE)
  data.table(panel = panel, readout = what, column = col, unit = unit, test = "Wilcoxon rank-sum (Mann-Whitney U), two-sided, normal approximation",
             n_dCKOdown = length(a), n_Others = length(b), median_dCKOdown = median(a), median_Others = median(b),
             mean_dCKOdown = mean(a), mean_Others = mean(b), median_difference = median(a) - median(b),
             cliffs_delta_dCKOdown_vs_Others = cliff(a, b), W = unname(w$statistic), p = w$p.value)
}
st <- rbind(one("4A", "HL_L2FC", "half-life change, Log2FC Cre+/Cre-", "log2"),
            one("4B", "HL_FL", "half-life in Cre- neurons", "h"),
            one("4C", "L2FC", "RNA level change in the same neurons, Log2FC Cre+/Cre-", "log2"))
st[, genes_beyond_CDF_x_axis_minus3_to_2 := c(iv[HL_L2FC < -3 | HL_L2FC > 2, .N], NA, NA)]
fwrite(st, file.path(OUT, "fig4ABC_stats.csv"))
print(st)
