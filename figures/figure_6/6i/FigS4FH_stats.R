# Figure S4F-H statistics table (written 2026-10-23 for the panel archive). Arg 1 = output folder.
# Inputs: Figure_4_vM35/code/S4/apa/{dcko_screen_reads_rel20.parquet, isoform_tail_bg_p.csv, apa_wt_usage.csv,
# isoform_hit_fig4style_stats_rel20.csv} and gene_sample_statistics.parquet (library sizes). p values agree with the script stats CSV.
# Figure S4F-H statistics table, read-only re-computation with the formulas of isoform_hit_fig4style.R (WIN = rel20)
suppressPackageStartupMessages({library(data.table); library(arrow)})
A <- "DATA_ROOT/inputs/Desktop/Figure_4_vM35/code/S4/apa"; OUT <- commandArgs(TRUE)[1]
r <- as.data.table(read_parquet(file.path(A, "dcko_screen_reads_rel20.parquet")))
r[, `:=`(eligible = eligible_rel, mt = mt_rel, g = g_rel)]
LIB <- as.data.table(read_parquet("DATA_ROOT/inputs/shared/gene_sample_statistics.parquet", col_select = c("sample", "expression_count", "cpm")))
SAMPLES <- c("Cortex_WT1", "Cortex_WT2", "Cortex_dCKO1", "Cortex_dCKO2")
LIB <- LIB[sample %in% SAMPLES & cpm > 0, .(lib = median(expression_count / cpm * 1e6)), by = sample]
LW <- LIB[grepl("WT", sample), sum(lib)]; LK <- LIB[grepl("dCKO", sample), sum(lib)]
wilson <- function(k, n) { z <- qnorm(0.975); p <- k / n; d <- 1 + z^2 / n
  c((p + z^2/(2*n) - z*sqrt(p*(1-p)/n + z^2/(4*n^2))) / d, (p + z^2/(2*n) + z*sqrt(p*(1-p)/n + z^2/(4*n^2))) / d) * 100 }
star <- function(p) if (p < 1e-4) "****" else if (p < 1e-3) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
BGP <- fread(file.path(A, "isoform_tail_bg_p.csv")); US <- fread(file.path(A, "apa_wt_usage.csv"))
rows <- list()
for (gn in c("Timp2", "Agap3", "Mef2c")) for (iso in c("PAS1", "PAS2")) {
  x <- r[gene_name == gn & isoform == iso]
  for (f in c("mt", "g")) {
    e <- x[eligible == TRUE]; w <- e[condition == "WT"]; k <- e[condition == "dCKO"]
    kw <- sum(w[[f]]); nw <- nrow(w); kk <- sum(k[[f]]); nk <- nrow(k)
    p <- fisher.test(matrix(c(kw, nw - kw, kk, nk - kk), 2))$p.value; cw <- wilson(kw, nw); ck <- wilson(kk, nk)
    rp <- e[, .(pct = 100 * mean(get(f))), by = .(condition, replicate)]
    rows[[length(rows) + 1]] <- data.table(gene = gn, isoform = iso, readout = if (f == "mt") "MixT+ reads (%)" else "G+ reads (%)",
      n_WT = nw, n_dCKO = nk, value_WT = 100 * kw / nw, value_dCKO = 100 * kk / nk, ci95_lo_WT = max(cw[1], 0), ci95_hi_WT = cw[2],
      ci95_lo_dCKO = max(ck[1], 0), ci95_hi_dCKO = ck[2],
      per_mouse_WT = paste(sprintf("%.2f", rp[condition == "WT"][order(replicate)]$pct), collapse = ";"),
      per_mouse_dCKO = paste(sprintf("%.2f", rp[condition == "dCKO"][order(replicate)]$pct), collapse = ";"),
      unit_of_n = "eligible reads (tail span >= 500 signal samples), 2 mice pooled", ci = "Wilson 95%",
      test = "two-sided Fisher's exact test on pooled reads", effect = sprintf("difference %.2f percentage points", 100 * kk / nk - 100 * kw / nw), p = p, stars = star(p))
  }
  b <- BGP[gene == gn & isoform == iso]
  med <- x[, .(m = median(tail_length)), by = .(condition, replicate)]
  rows[[length(rows) + 1]] <- data.table(gene = gn, isoform = iso, readout = "Tail length (nt)", n_WT = x[condition == "WT", .N], n_dCKO = x[condition == "dCKO", .N],
      value_WT = median(x[condition == "WT"]$tail_length), value_dCKO = median(x[condition == "dCKO"]$tail_length),
      per_mouse_WT = paste(med[condition == "WT"][order(replicate)]$m, collapse = ";"), per_mouse_dCKO = paste(med[condition == "dCKO"][order(replicate)]$m, collapse = ";"),
      unit_of_n = "all valid reads drawn (violin/box); value = pooled median", ci = "",
      test = sprintf("depth-matched background percentile (as Figure 4L): isoform tail Log2FC (mean of mouse medians) vs %d genes with 0.5-2x the isoform's eligible reads; two-sided empirical", b$bg_n),
      effect = sprintf("tail Log2FC %.3f (percentile %.2f)", b$log2FC, b$percentile), p = b$p, stars = star(b$p))
  n <- x[, .N, by = condition]; Nw <- n[condition == "WT"]$N; Nk <- n[condition == "dCKO"]$N; wr <- Nw / LW
  p <- binom.test(Nk, Nk + Nw, LK / (LK + LW))$p.value
  rpm <- merge(x[, .N, by = .(condition, sample)], LIB, by = "sample")[, v := (N / lib) / wr]
  rows[[length(rows) + 1]] <- data.table(gene = gn, isoform = iso, readout = "RNA level (relative to WT)", n_WT = Nw, n_dCKO = Nk,
      value_WT = 1, value_dCKO = (Nk / LK) / wr, ci95_lo_WT = (qchisq(0.025, 2 * Nw) / 2 / LW) / wr, ci95_hi_WT = (qchisq(0.975, 2 * (Nw + 1)) / 2 / LW) / wr,
      ci95_lo_dCKO = (qchisq(0.025, 2 * Nk) / 2 / LK) / wr, ci95_hi_dCKO = (qchisq(0.975, 2 * (Nk + 1)) / 2 / LK) / wr,
      per_mouse_WT = paste(sprintf("%.3f", rpm[condition == "WT"][order(sample)]$v), collapse = ";"),
      per_mouse_dCKO = paste(sprintf("%.3f", rpm[condition == "dCKO"][order(sample)]$v), collapse = ";"),
      unit_of_n = sprintf("reads at the PAS, 2 mice pooled; library sizes WT %.0f, dCKO %.0f", LW, LK), ci = "exact Poisson 95%",
      test = "exact binomial test of dCKO share of reads vs library-size share", effect = sprintf("dCKO/WT %.3f", (Nk / LK) / wr), p = p, stars = star(p))
  rows[[length(rows) + 1]] <- data.table(gene = gn, isoform = iso, readout = "WT PAS usage (%) [schematic label]", n_WT = US[gene == gn & isoform == iso]$n,
      value_WT = US[gene == gn & isoform == iso]$pct, unit_of_n = "WT reads at this PAS / WT reads at PAS1 + PAS2", effect = sprintf("printed as %d%%", US[gene == gn & isoform == iso]$pct_round))
}
st <- rbindlist(rows, fill = TRUE)
num <- c("value_WT", "value_dCKO", "ci95_lo_WT", "ci95_hi_WT", "ci95_lo_dCKO", "ci95_hi_dCKO"); st[, (num) := lapply(.SD, function(v) signif(v, 5)), .SDcols = num]
st[, p := signif(p, 4)]
chk <- fread(file.path(A, "isoform_hit_fig4style_stats_rel20.csv"))
key <- c(mt = "MixT+ reads (%)", g = "G+ reads (%)", tail = "Tail length (nt)", rna = "RNA level (relative to WT)")
chk[, readout2 := key[readout]]; mm <- merge(st, chk[, .(gene, isoform, readout = readout2, p0 = p)], by = c("gene", "isoform", "readout"))
cat("rows matched:", nrow(mm), " max rel diff p:", max(abs(mm$p - mm$p0) / mm$p0), "\n")
for (gn in c("Timp2", "Agap3", "Mef2c")) fwrite(st[gene == gn], file.path(OUT, sprintf("FigS4_APA_%s_stats.csv", gn)))
print(st[, .(gene, isoform, readout, n_WT, n_dCKO, value_WT, value_dCKO, p, stars)])
