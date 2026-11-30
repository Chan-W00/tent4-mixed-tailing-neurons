# Cortex dCKO vs WT: gene-level log2FC agreement between DRS (RNA004) and Illumina RNA-seq
suppressMessages({library(DESeq2); library(data.table)})
setwd(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))

rs_dir  <- "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq"
drs_tsv <- "DATA_ROOT/inputs/shared/gene_sample_statistics (3).tsv"

## RNA-seq: published DESeq2 table (ComBat_seq + DESeq2) and raw featureCounts
rs  <- fread(file.path(rs_dir, "TENT4_8-week_Cortex_RNA-seq_GRCm39.csv"))[, V1 := NULL]
rsc <- fread(file.path(rs_dir, "TENT4_8-week_Cortex_RNA-seq_GRCm39.txt"), skip = 1)
rsc <- as.matrix(rsc[, 7:10]); rownames(rsc) <- fread(file.path(rs_dir, "TENT4_8-week_Cortex_RNA-seq_GRCm39.txt"), skip = 1)$Geneid
colnames(rsc) <- c("WT-1", "WT-2", "dCKO-1", "dCKO-2")

## DRS: expression_count per gene, cortex only, summed over gene_id sharing a name
d <- fread(drs_tsv, select = c("gene_id", "gene_name", "expression_count", "sample", "tissue"))[tissue == "cortex"]
cat("DRS gene_ids:", uniqueN(d$gene_id), " names:", uniqueN(d$gene_name), "\n")
dm <- dcast(d[, .(n = sum(expression_count)), by = .(gene_name, sample)], gene_name ~ sample, value.var = "n", fill = 0)
drc <- as.matrix(dm[, .(Cortex_WT1, Cortex_WT2, Cortex_dCKO1, Cortex_dCKO2)]); rownames(drc) <- dm$gene_name
cat("DRS library (assigned reads, M):", round(colSums(drc) / 1e6, 2), "\n")

run_deseq <- function(m) {
  cd <- data.frame(row.names = colnames(m), condition = factor(c("WT", "WT", "dCKO", "dCKO"), levels = c("WT", "dCKO")))
  dds <- DESeqDataSetFromMatrix(round(m), cd, ~condition)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds, quiet = TRUE)
  r  <- results(dds, name = "condition_dCKO_vs_WT")
  rn <- lfcShrink(dds, coef = "condition_dCKO_vs_WT", type = "normal", quiet = TRUE)
  data.table(Gene = rownames(r), baseMean = r$baseMean, lfc = r$log2FoldChange, lfc_shr = rn$log2FoldChange,
             pvalue = r$pvalue, padj = r$padj)
}
drs <- run_deseq(drc)
rs2 <- run_deseq(rsc)   # RNA-seq without ComBat, for the shrunken LFC and as a check
fwrite(drs, "drs_cortex_deseq2.csv")

## Merge
m <- merge(rs[, .(Gene, rs_base = baseMean, rs_lfc = log2FoldChange, rs_padj = padj)],
           drs[, .(Gene, drs_base = baseMean, drs_lfc = lfc, drs_shr = lfc_shr, drs_padj = padj)], by = "Gene")
m <- merge(m, rs2[, .(Gene, rs_shr = lfc_shr, rs_lfc_nocombat = lfc)], by = "Gene", all.x = TRUE)
fwrite(m, "drs_rnaseq_merged.csv")

stat <- function(x, y, lab) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  ct <- cor.test(x, y)
  data.table(set = lab, n = length(x), pearson_r = round(ct$estimate, 3), R2 = round(ct$estimate^2, 3),
             spearman = round(cor(x, y, method = "spearman"), 3),
             slope_tls = round({e <- eigen(cov(cbind(x, y)))$vectors[, 1]; e[2] / e[1]}, 2),
             sign_agree = round(mean(sign(x) == sign(y)), 3))
}
out <- rbindlist(list(
  stat(m$rs_lfc, m$drs_lfc, "all shared genes, raw LFC"),
  stat(m[drs_base >= 10]$rs_lfc,  m[drs_base >= 10]$drs_lfc,  "DRS baseMean >= 10"),
  stat(m[drs_base >= 50]$rs_lfc,  m[drs_base >= 50]$drs_lfc,  "DRS baseMean >= 50"),
  stat(m[drs_base >= 200]$rs_lfc, m[drs_base >= 200]$drs_lfc, "DRS baseMean >= 200"),
  stat(m$rs_shr, m$drs_shr, "all shared genes, shrunken LFC (both, no ComBat)"),
  stat(m[rs_padj < 0.05]$rs_lfc, m[rs_padj < 0.05]$drs_lfc, "RNA-seq DEG (padj < 0.05)"),
  stat(m[rs_padj < 0.05 & drs_base >= 10]$rs_lfc, m[rs_padj < 0.05 & drs_base >= 10]$drs_lfc, "RNA-seq DEG & DRS baseMean >= 10"),
  stat(m[rs_padj < 0.05 & drs_padj < 0.05]$rs_lfc, m[rs_padj < 0.05 & drs_padj < 0.05]$drs_lfc, "DEG in both"),
  stat(m$rs_lfc, m$rs_lfc_nocombat, "check: RNA-seq ComBat vs no ComBat")
))
print(out); fwrite(out, "cor_summary.csv")
cat("\nDRS DEG padj<0.05:", m[drs_padj < 0.05, .N], "  RNA-seq DEG:", m[rs_padj < 0.05, .N],
    "  overlap:", m[drs_padj < 0.05 & rs_padj < 0.05, .N], "\n")

## Sample identity: per-sample log CPM deviation from its genotype mean, DRS vs RNA-seq
g <- intersect(rownames(drc), rownames(rsc))
g <- g[rowMeans(drc[g, ]) >= 50 & rowMeans(rsc[g, ]) >= 50]
lc <- function(x) log2(t(t(x) / colSums(x)) * 1e6 + 1)
dev <- function(x) { x <- lc(x); cbind(x[, 1:2] - rowMeans(x[, 1:2]), x[, 3:4] - rowMeans(x[, 3:4])) }
cat("\nReplicate matching (", length(g), "genes): cor of within-genotype deviations, rows DRS, cols RNA-seq\n")
print(round(cor(dev(drc[g, ]), dev(rsc[g, ])), 3))
cat("\nRaw log CPM correlation (rows DRS, cols RNA-seq)\n")
print(round(cor(lc(drc[g, ]), lc(rsc[g, ])), 3))
