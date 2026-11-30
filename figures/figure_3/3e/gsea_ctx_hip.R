# --- archive copy: every input is read from this archive's own raw/ folder ---
ARCHIVE_ROOT <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), ".."))
if (!dir.exists(file.path(ARCHIVE_ROOT, "raw"))) ARCHIVE_ROOT <- normalizePath(file.path(ARCHIVE_ROOT, ".."))
RAW <- file.path(ARCHIVE_ROOT, "raw")
# outputs go to code/rebuilt/ so a re-run never overwrites the archived panels
# archive 2026-10-23: default output is now this panel's own _rebuild/ (OUTDIR overrides)
REBUILT <- Sys.getenv("OUTDIR", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILT, recursive = TRUE, showWarnings = FALSE)
# Figure 3: preranked GSEA of Tent4a/b dCKO vs WT, Cortex and Hippocampus run separately with
# identical settings.
# Ranking: DESeq2 Wald statistic (column "stat") of every gene in the result table, the same
# ranking as Figure 3/TENT4_GSEA_input.rnk (= Cortex stat). Genes without a stat are dropped;
# duplicated symbols keep the entry with the largest |stat|.
# Gene sets: MSigDB M5 mouse ontology v2025.1 (GO BP / CC / MF + MP), sizes 15-500 after
# matching to the ranked genes. fgsea multilevel, eps = 0 (exact small p-values), fixed seed.
# Inputs are only read. Outputs (this folder): <tissue>.rnk, GSEA_<tissue>_M5.csv, summary.
suppressPackageStartupMessages({ library(fgsea); library(data.table) })

# archive 2026-10-23: DESeq2 tables from the source layer, GMT from this panel's data/ (IN_DIR / GMT override)
IN_DIR <- Sys.getenv("IN_DIR", "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq")
GMT    <- Sys.getenv("GMT", normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))), "..", "data", "m5.all.v2025.1.Mm.symbols.gmt")))
OUT    <- file.path(REBUILT, "gsea")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23
MIN_SIZE <- 15; MAX_SIZE <- 500; SEED <- 1

pathways <- gmtPathways(GMT)

make_ranks <- function(tissue) {
  d <- fread(file.path(IN_DIR, sprintf("TENT4_8-week_%s_RNA-seq_GRCm39.csv", tissue)))
  d <- d[!is.na(stat) & !is.na(Gene) & Gene != ""]
  d <- d[order(-abs(stat))][!duplicated(Gene)]
  r <- setNames(d$stat, d$Gene)
  r <- sort(r, decreasing = TRUE)
  fwrite(data.table(Gene = names(r), stat = r), file.path(OUT, paste0(tissue, ".rnk")),
         sep = "\t", col.names = FALSE)
  r
}

run_gsea <- function(tissue) {
  r <- make_ranks(tissue)
  set.seed(SEED)
  res <- fgsea(pathways, r, minSize = MIN_SIZE, maxSize = MAX_SIZE, eps = 0, nproc = 1)
  res <- res[order(pval)]
  res[, collection := sub("_.*", "", pathway)]
  res[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ";")]
  fwrite(res, file.path(OUT, sprintf("GSEA_%s_M5.csv", tissue)))
  cat(sprintf("%-12s ranked genes %d, gene sets tested %d, padj < 0.05: %d (NES > 0: %d, NES < 0: %d)\n",
              tissue, length(r), nrow(res), sum(res$padj < 0.05),
              sum(res$padj < 0.05 & res$NES > 0), sum(res$padj < 0.05 & res$NES < 0)))
  res
}

res <- lapply(c(Cortex = "Cortex", Hippocampus = "Hippocampus"), run_gsea)

# agreement between the two tissues
m <- merge(res$Cortex[, .(pathway, collection, NES_ctx = NES, padj_ctx = padj, size_ctx = size)],
           res$Hippocampus[, .(pathway, NES_hip = NES, padj_hip = padj, size_hip = size)], by = "pathway")
m[, mean_NES := (NES_ctx + NES_hip) / 2]
both <- m[padj_ctx < 0.05 & padj_hip < 0.05]
cat(sprintf("\ntested in both: %d; NES correlation (Pearson) %.2f\n", nrow(m), cor(m$NES_ctx, m$NES_hip)))
cat(sprintf("padj < 0.05 in both: %d (same direction %d; both NES < 0: %d, both NES > 0: %d)\n",
            nrow(both), sum(sign(both$NES_ctx) == sign(both$NES_hip)),
            sum(both$NES_ctx < 0 & both$NES_hip < 0), sum(both$NES_ctx > 0 & both$NES_hip > 0)))
fwrite(m[order(mean_NES)], file.path(OUT, "GSEA_M5_Cortex_Hippocampus_merged.csv"))

show <- function(x, n = 12) print(x[seq_len(min(n, nrow(x))),
  .(pathway = substr(pathway, 1, 60), NES_ctx = round(NES_ctx, 2), padj_ctx = signif(padj_ctx, 2),
    NES_hip = round(NES_hip, 2), padj_hip = signif(padj_hip, 2))], row.names = FALSE)
cat("\n== significant in both, NES < 0 (lower in dCKO), strongest first ==\n")
show(both[NES_ctx < 0 & NES_hip < 0][order(mean_NES)])
cat("\n== significant in both, NES > 0 (higher in dCKO) ==\n")
show(both[NES_ctx > 0 & NES_hip > 0][order(-mean_NES)])
cat("\n== collections among the significant-in-both sets ==\n")
print(both[, .N, by = .(collection, direction = ifelse(NES_ctx < 0, "down", "up"))][order(collection, direction)])
