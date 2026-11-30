# Figure S4C/D statistics (written 2026-10-23 for the panel archive; read-only re-computation with the exact filters of
# drs_rnaseq_panels.R). Arg 1 = a folder holding x/gene_sample_statistics_3_cortex.tsv (= data/ of figure s4c); also reads
# Figure_4_vM35/code/S4/{shrunken_lfc_merged,drs_cortex_deseq2}.csv and the source-layer cortex RNA-seq table. Writes the S4C/S4D stats CSVs.
suppressPackageStartupMessages(library(data.table))
S <- commandArgs(TRUE)[1]; V <- "DATA_ROOT/inputs/Desktop/Figure_4_vM35/code/S4"
TSV <- file.path(S, "x/gene_sample_statistics_3_cortex.tsv")
# ---- S4C: replicate concordance, exactly as drs_rnaseq_panels.R ----
rq <- fread(TSV, select = c("gene_id", "sample", "tissue", "cpm", "expression_count"))[tissue == "cortex"]
rw <- dcast(rq, gene_id ~ sample, value.var = c("cpm", "expression_count"), fill = 0)
out <- rbindlist(lapply(c("WT", "dCKO"), function(g) {
  a <- paste0("Cortex_", g, "1"); b <- paste0("Cortex_", g, "2")
  ok <- rw[[paste0("expression_count_", a)]] + rw[[paste0("expression_count_", b)]] >= 10
  x <- log10(rw[[paste0("cpm_", a)]][ok] + 1); y <- log10(rw[[paste0("cpm_", b)]][ok] + 1)
  ct <- cor.test(x, y); sp <- cor(x, y, method = "spearman")
  data.table(panel = "S4C", genotype = g, libraries = paste(a, b, sep = " vs "), gene_filter = ">= 10 reads summed over the two libraries (expression_count)",
             value = "log10(CPM + 1)", n_genes = sum(ok), test = "Pearson correlation", r = round(ct$estimate, 4),
             r_ci95_lo = round(ct$conf.int[1], 4), r_ci95_hi = round(ct$conf.int[2], 4), p = if (ct$p.value == 0) "< 1e-300" else format(signif(ct$p.value, 3)),
             spearman_rho = round(sp, 4), legend_prints = sprintf("%s (%s genes); r = %.2f", g, format(sum(ok), big.mark = ","), ct$estimate))
}))
fwrite(out, file.path(S, "FigS4C_replicate_concordance_stats.csv")); print(out)
# ---- S4D: scatter set, exactly as drs_rnaseq_panels.R ----
s <- fread(file.path(V, "shrunken_lfc_merged.csv"))
m <- merge(s, fread(file.path(V, "drs_cortex_deseq2.csv"))[, .(Gene, drs_base = baseMean)], by = "Gene")
m[, grp := fifelse(!is.na(padj_rs) & padj_rs < 0.05 & abs(lfc_rs) > 0.5, fifelse(lfc_rs < 0, "Down", "Up"), "NS")]
el <- fread(TSV, select = c("gene_id", "gene_name", "tissue", "condition", "eligible_start20perc_tail_read_count"))[tissue == "cortex"]
el <- dcast(el[, .(e = sum(eligible_start20perc_tail_read_count)), by = .(gene_id, gene_name, condition)], gene_id + gene_name ~ condition, value.var = "e")
el_all <- el[order(-(WT + dCKO))][!duplicated(gene_name)]; el <- el_all[WT >= 300]
rs_bm <- fread("DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq/TENT4_8-week_Cortex_RNA-seq_GRCm39.csv")[, .(Gene, rs_base = baseMean)]
m <- merge(m, rs_bm, by = "Gene", all.x = TRUE)
ms <- m[Gene %in% el$gene_name & rs_base > 10]
ct <- cor.test(ms$shr_rs, ms$shr_drs); sp <- cor.test(ms$shr_rs, ms$shr_drs, method = "spearman", exact = FALSE)
summ <- data.table(panel = "S4D", item = c("n_genes", "Down (RNA-seq padj < 0.05, Log2FC < -0.5)", "Up (RNA-seq padj < 0.05, Log2FC > 0.5)", "NS (other)",
                                           "Pearson r (shrunken Log2FC DRS vs RNA-seq)", "Pearson r 95% CI low", "Pearson r 95% CI high", "Pearson p", "Spearman rho", "Spearman p"),
                   value = as.character(c(nrow(ms), ms[grp == "Down", .N], ms[grp == "Up", .N], ms[grp == "NS", .N], round(ct$estimate, 4), round(ct$conf.int[1], 4),
                             round(ct$conf.int[2], 4), if (ct$p.value == 0) "< 1e-300" else signif(ct$p.value, 3), round(sp$estimate, 4), signif(sp$p.value, 3))))
pub <- fread("DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq/TENT4_8-week_Cortex_RNA-seq_GRCm39.csv")
chk <- merge(ms, pub[, .(Gene, plfc = log2FoldChange, ppadj = padj)], by = "Gene", all.x = TRUE)
chk[, pgrp := fifelse(!is.na(ppadj) & ppadj < 0.05 & abs(plfc) > 0.5, fifelse(plfc < 0, "Down", "Up"), "NS")]
cat("groups from published cortex table:
"); print(chk[, table(grp, pgrp)])
fwrite(summ, file.path(S, "FigS4D_DRS_vs_RNAseq_stats.csv")); print(summ)
lab <- ms[Gene %in% c("Ddn", "Kifc2", "Ncdn", "Thra", "Git1"), .(Gene, group = grp, shrunken_Log2FC_RNAseq = round(shr_rs, 4), shrunken_Log2FC_DRS = round(shr_drs, 4),
                                                                  Log2FC_RNAseq = round(lfc_rs, 4), padj_RNAseq = signif(padj_rs, 3), padj_DRS = signif(padj_drs, 3))]
fwrite(lab, file.path(S, "FigS4D_ringed_genes.csv")); print(lab)
fwrite(ms[, .(Gene, group = grp, shrunken_Log2FC_RNAseq = shr_rs, shrunken_Log2FC_DRS = shr_drs, Log2FC_RNAseq = lfc_rs, padj_RNAseq = padj_rs,
              Log2FC_DRS = lfc_drs, padj_DRS = padj_drs, RNAseq_baseMean = rs_base, DRS_baseMean = drs_base)][order(Gene)], file.path(S, "FigS4D_plotted_genes.csv"))
