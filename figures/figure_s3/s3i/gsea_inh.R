# Preranked GSEA of the RG7834 inhibitor experiment (mouse primary neurons, 3 dpt, RG7834 vs DMSO),
# run with EXACTLY the settings of gsea_ctx_hip.R so the pharmacological result and the Tent4a/b
# dCKO brain result can be put side by side without any methodological difference to argue about:
#   ranking   DESeq2 Wald statistic ("stat") of every gene in the result table; genes without a
#             stat dropped; duplicated symbols keep the entry with the largest |stat|
#   gene sets MSigDB M5 mouse ontology v2025.1 (GO BP/CC/MF + MP), sizes 15-500 after matching
#   test      fgsea multilevel, eps = 0, fixed seed
# Input (read only): Desktop/inh_3dpt_mpn_rs/inh_pn_tri_RS_GRCm39.csv (DESeq2 output of that
# folder's own inh_rs_analysis.R). DESeq2 is not re-run.
# Outputs (this folder): RG7834.rnk, GSEA_RG7834_M5.csv, GSEA_M5_RG7834_vs_dCKO_merged.csv
suppressPackageStartupMessages({ library(fgsea); library(data.table) })

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
# archive v17 2026-10-23: the old ../../raw and ../../stats do not exist in the panel layer.
#   RAW     DESeq2 table dir       = this panel's data/
#   GMT     MSigDB M5 gmt          = the archived copy in Figure 3/figure 3e/data/ (SHA-256 a5c6919a...95fbb)
#   STATS   dCKO merged GSEA dir   = _external_inputs/Desktop/Figure_3_claude/gsea/ (read only; side output only)
#   REBUILD output dir             = this panel's _rebuild/
RAW <- Sys.getenv("RAW", normalizePath(file.path(HERE, "..", "data"), mustWork = FALSE))
STATS <- Sys.getenv("STATS", normalizePath(file.path(HERE, "..", "..", "..", "..", "_external_inputs",
                                                     "Desktop", "Figure_3_claude", "gsea"), mustWork = FALSE))
REBUILD <- Sys.getenv("REBUILD", normalizePath(file.path(HERE, "..", "_rebuild"), mustWork = FALSE))
dir.create(REBUILD, recursive = TRUE, showWarnings = FALSE)

CSV  <- file.path(RAW, "inh_pn_tri_RS_GRCm39.csv")
GMT  <- Sys.getenv("GMT", normalizePath(file.path(HERE, "..", "..", "..", "Figure 3", "figure 3e", "data",
                                                  "m5.all.v2025.1.Mm.symbols.gmt"), mustWork = FALSE))
OUT  <- REBUILD
MIN_SIZE <- 15; MAX_SIZE <- 500; SEED <- 1

pathways <- gmtPathways(GMT)

d <- fread(CSV)
d <- d[!is.na(stat) & !is.na(Gene) & Gene != ""]
d <- d[order(-abs(stat))][!duplicated(Gene)]
r <- sort(setNames(d$stat, d$Gene), decreasing = TRUE)
fwrite(data.table(Gene = names(r), stat = r), file.path(OUT, "RG7834.rnk"),
       sep = "\t", col.names = FALSE)

set.seed(SEED)
res <- fgsea(pathways, r, minSize = MIN_SIZE, maxSize = MAX_SIZE, eps = 0, nproc = 1)
res <- res[order(pval)]
res[, collection := sub("_.*", "", pathway)]
res[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ";")]
fwrite(res, file.path(OUT, "GSEA_RG7834_M5.csv"))
cat(sprintf("RG7834 3 dpt: ranked genes %d, gene sets tested %d, padj < 0.05: %d (NES > 0: %d, NES < 0: %d)\n",
            length(r), nrow(res), sum(res$padj < 0.05, na.rm = TRUE),
            sum(res$padj < 0.05 & res$NES > 0, na.rm = TRUE),
            sum(res$padj < 0.05 & res$NES < 0, na.rm = TRUE)))

# Does the drug reproduce the genotype? Compare NES with the two dCKO tissues run identically.
mm <- fread(file.path(STATS, "GSEA_M5_Cortex_Hippocampus_merged.csv"))
m <- merge(res[, .(pathway, collection, NES_rg = NES, padj_rg = padj, size_rg = size)],
           mm[, .(pathway, NES_ctx, padj_ctx, NES_hip, padj_hip)], by = "pathway")
m[, mean_NES := (NES_rg + NES_ctx + NES_hip) / 3]
fwrite(m[order(mean_NES)], file.path(OUT, "GSEA_M5_RG7834_vs_dCKO_merged.csv"))
cat(sprintf("\ntested in all three: %d\nNES correlation RG7834 vs Cortex %.2f, vs Hippocampus %.2f (Cortex vs Hippocampus %.2f)\n",
            nrow(m), cor(m$NES_rg, m$NES_ctx, use = "complete.obs"),
            cor(m$NES_rg, m$NES_hip, use = "complete.obs"),
            cor(m$NES_ctx, m$NES_hip, use = "complete.obs")))
all3 <- m[padj_rg < 0.05 & padj_ctx < 0.05 & padj_hip < 0.05]
cat(sprintf("padj < 0.05 in all three: %d (all three NES < 0: %d, all three NES > 0: %d)\n",
            nrow(all3), sum(all3$NES_rg < 0 & all3$NES_ctx < 0 & all3$NES_hip < 0),
            sum(all3$NES_rg > 0 & all3$NES_ctx > 0 & all3$NES_hip > 0)))

show <- function(x, n = 15, cols = NULL) print(x[seq_len(min(n, nrow(x))), ..cols], row.names = FALSE)
cat("\n== RG7834: strongest depletion (NES < 0), padj < 0.05 ==\n")
show(res[padj < 0.05 & NES < 0][order(NES)],
     cols = c("pathway", "NES", "padj", "size"))
cat("\n== RG7834: strongest enrichment (NES > 0), padj < 0.05 ==\n")
show(res[padj < 0.05 & NES > 0][order(-NES)],
     cols = c("pathway", "NES", "padj", "size"))
cat("\n== down in the drug AND in both dCKO tissues, strongest first ==\n")
show(all3[NES_rg < 0 & NES_ctx < 0 & NES_hip < 0][order(mean_NES)], n = 20,
     cols = c("pathway", "NES_rg", "NES_ctx", "NES_hip"))
cat("\n== the three sets shown in Figure 3 ==\n")
show(res[pathway %in% c("GOBP_DENDRITE_DEVELOPMENT", "GOBP_DENDRITIC_SPINE_DEVELOPMENT",
                        "GOCC_POSTSYNAPSE", "GOBP_POSTSYNAPSE_ORGANIZATION")],
     cols = c("pathway", "NES", "pval", "padj", "size"))
