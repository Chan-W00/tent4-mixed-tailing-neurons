# Down-regulated DEG lists for g:Profiler, on the criteria used for the TENT4A/B dCKO GO analysis
# of Figure 3 (Raw data & code script/Figure 3/Tissue_bulk_RNA-seq_GO_analysis): padj < 0.05 and
# log2FoldChange < LFC (default -0.5, the Figure 3 criterion; LFC=-1 for the stricter set), no baseMean filter (that combination reproduces the 243-249 query size of
# the Cortex file from its 274 genes). Genes are written most-down first, one symbol per line.
# Inputs are only read: Desktop/z14_kd_mpn_rs and Desktop/z2_kd_mpn_rs DESeq2 tables.
# Output: <OUTDIR>/<name>_down_padj0.05_lfc-0.5.txt (+ .csv with the numbers); OUTDIR defaults to ../_rebuild/go_input.
# Usage: Rscript export_down_deg.R
suppressPackageStartupMessages(library(data.table))

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUTDIR", file.path(HERE, "..", "_rebuild", "go_input")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: output dir, default ../_rebuild/go_input (was code/go_input)
PADJ <- 0.05; LFC <- as.numeric(Sys.getenv("LFC", "-0.5"))   # LFC=-1 writes the stricter lists

SETS <- list(
  Zcchc14 = "DATA_ROOT/inputs/Desktop/z14_kd_mpn_rs/z14_kd_mpn_tri_rs_GRCm39.csv",
  Zcchc2  = "DATA_ROOT/inputs/Desktop/z2_kd_mpn_rs/z2_kd_mpn_tri_rs_GRCm39.csv")

for (nm in names(SETS)) {
  d <- fread(SETS[[nm]])
  d <- d[!is.na(padj) & !is.na(log2FoldChange) & !is.na(Gene) & Gene != ""]
  down <- d[padj < PADJ & log2FoldChange < LFC][order(log2FoldChange)]
  down <- down[!duplicated(Gene)]
  stem <- sprintf("%s_down_padj%g_lfc%g", nm, PADJ, LFC)
  writeLines(down$Gene, file.path(OUT, paste0(stem, ".txt")))
  fwrite(down[, .(Gene, baseMean, log2FoldChange, padj)], file.path(OUT, paste0(stem, ".csv")))
  cat(sprintf("%-8s %5d genes (of %d tested); log2FC %.2f to %.2f, padj max %.3g\n",
              nm, nrow(down), nrow(d), min(down$log2FoldChange), max(down$log2FoldChange), max(down$padj)))
}
