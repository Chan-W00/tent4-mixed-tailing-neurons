# Turn a SynBot run into the two tables puncta_scatter.R reads, so the settled Figure 1 panel can
# be redrawn from a new threshold set without touching the panel code.
# Input (read only): <run>/Summary.csv - one row per crop, written by SynBot. Columns used:
#   Image (Output\<mouse>_<slice>_<fov>_<s>.ome_1-3.tif), Red / Green / Colocalized Puncta Count.
#   The mouse and the genotype come from the file name: wt1..wt4 and dcko1..dcko4, 24 crops each.
# Output (written next to Summary.csv):
#   synbot_fold_change_long.csv    - group, animal, metric, fold_vs_WT_crop_mean, count
#   synbot_group_comparison.csv    - metric, LMM_pvalue, Welch_p_animal_means, fold_dCKO_over_WT
# fold is the crop count divided by the mean WT crop count of that metric, the same definition the
# earlier sda_refine tables used, so the panel's y axis keeps its meaning.
# Statistics: the crop-level linear mixed model (fold ~ group + (1 | animal), Satterthwaite df)
# and the Welch t test on the four animal means, both carried so the panel can show either.
# 2026-10-22 copy for the de-duplicated Figure 1M: the 39 cross-genotype pairs listed in the run's
# cross_group_exact_duplicate_audit.csv (identical sha256) are dropped, both members of each pair,
# before anything is computed; the fold is relative to the retained WT crops. The tables are written
# into this folder, so the full-set tables next to Summary.csv are never overwritten.
# Usage: Rscript collect_synbot_puncta.R [run_directory]
suppressPackageStartupMessages({ library(data.table); library(lmerTest) })

args <- commandArgs(trailingOnly = TRUE)
HERE0 <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
RUN <- if (length(args)) args[1] else file.path(HERE0, "..", "data")   # archive path edit 2026-10-23: Summary.csv + duplicate audit in ../data
s <- fread(file.path(RUN, "Summary.csv"), check.names = FALSE)
img <- tolower(basename(gsub("\\\\", "/", s$Image)))
stopifnot(!anyDuplicated(img), all(grepl("^(wt|dcko)[0-9]+_", img)))
ex <- fread(file.path(RUN, "cross_group_exact_duplicate_audit.csv"))
drop <- tolower(sub("[.]ome.*$", "", c(ex$file_a, ex$file_b)))
key <- sub("[.]ome.*$", "", img)
stopifnot(length(drop) == 78, !anyDuplicated(drop), all(drop %in% key))
keep <- !key %in% drop
cat(sprintf("excluded %d crops (39 duplicate pairs)
", sum(!keep)))
s <- s[keep]; img <- img[keep]
s[, `:=`(group = factor(ifelse(grepl("^wt", img), "WT", "dCKO"), c("WT", "dCKO")),
         animal = sub("^((?:wt|dcko)[0-9]+).*", "\\1", img, perl = TRUE))]
cat(sprintf("%d crops | %s\n", nrow(s),
            paste(s[, .N, by = .(group, animal)][order(group, animal)][, sprintf("%s %d", animal, N)],
                  collapse = ", ")))

METRICS <- c(vGluT1 = "Red Puncta Count", PSD95 = "Green Puncta Count",
             `Co-localized` = "Colocalized Puncta Count")
long <- rbindlist(lapply(names(METRICS), function(m) {
  v <- s[[METRICS[[m]]]]
  data.table(group = s$group, animal = s$animal, metric = m, count = v,
             fold_vs_WT_crop_mean = v / mean(v[s$group == "WT"]))
}))

cmp <- rbindlist(lapply(names(METRICS), function(m) {
  d <- long[metric == m]
  fit <- lmerTest::lmer(fold_vs_WT_crop_mean ~ group + (1 | animal), data = d)
  p_lmm <- summary(fit)$coefficients["groupdCKO", "Pr(>|t|)"]
  a <- d[, .(v = mean(fold_vs_WT_crop_mean)), by = .(group, animal)]
  tt <- t.test(a[group == "WT", v], a[group == "dCKO", v])
  mw <- suppressWarnings(wilcox.test(a[group == "WT", v], a[group == "dCKO", v]))
  data.table(metric = m,
             WT_set_to_1 = 1,
             dCKO_relative_to_WT = mean(a[group == "dCKO", v]) / mean(a[group == "WT", v]),
             WT_animal_mean_crop_count = mean(d[group == "WT", mean(count), by = animal]$V1),
             dCKO_animal_mean_crop_count = mean(d[group == "dCKO", mean(count), by = animal]$V1),
             LMM_pvalue = p_lmm,
             LMM_singular = lme4::isSingular(fit),
             Welch_p_animal_means = tt$p.value,
             MannWhitney_p_animal_means = mw$p.value,
             n_animal_per_group = a[, .N, by = group][, min(N)])
}))
print(cmp)

HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
OUT <- Sys.getenv("OUT_DIR", file.path(HERE, "..", "_rebuild")); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)   # archive 2026-10-23: every output goes to <panel>/_rebuild (OUT_DIR overrides)
fwrite(long, file.path(OUT, "synbot_fold_change_long.csv"))
fwrite(cmp, file.path(OUT, "synbot_group_comparison.csv"))
cat(sprintf("wrote synbot_fold_change_long.csv (%d rows) and synbot_group_comparison.csv\n", nrow(long)))
