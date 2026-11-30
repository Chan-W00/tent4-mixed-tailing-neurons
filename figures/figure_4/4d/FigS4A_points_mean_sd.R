# Figure S4A per-point table (written 2026-10-23 for the panel archive): evaluates actd_decay.R up to its panels (same
# reading, technical-duplicate averaging and fits) and writes mean, SD and the three biological values per gene/genotype/time.
# Run from a folder holding actd_decay.R; actd_decay.R also (re)writes FigS4_ActD_decay_stats.csv there.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
src <- readLines(file.path(HERE, "actd_decay.R")); src <- src[seq_len(grep("^# ---- panels ----", src) - 1)]
eval(parse(text = src))
s <- merge(summ, bio[, .(rep_values = paste(sprintf("%.4f", y[order(rep)]), collapse = ";")), by = .(gene, geno, t)], by = c("gene", "geno", "t"))
s[, drawn := gene != "Shank3"]; s[, `:=`(mean = round(mean, 4), sd = round(sd, 4), n_bio = 3L)]
setnames(s, c("geno", "t"), c("genotype", "ActD_h"))
fwrite(s[order(match(gene, c("Ddn","Ncdn","Kifc2","Ppp1r9b","Tbp","Shank3")), genotype, ActD_h)], file.path(OUTDIR, "FigS4A_ActD_points_mean_sd.csv"))
