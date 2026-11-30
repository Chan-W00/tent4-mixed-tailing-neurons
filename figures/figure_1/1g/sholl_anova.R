# Full two-way mixed ANOVA table for a Sholl panel, written to ../stats (added 2026-10-23 for the
# panel archive; the plotting script computes the same model but only prints the p values).
# Model exactly as in the plotting script: aov(y ~ group * dist + Error(cell / dist)), group between
# neurons, distance (factor) within neuron, every shell of the table (10-600 um), no sphericity correction.
# Usage: Rscript sholl_anova.R <table.csv> <mutant column prefix> <mutant label> <out.csv>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
SRC <- if (length(a) >= 1) a[1] else file.path(HERE, "..", "data", "vivo_sholl_supernova.csv")
PFX <- if (length(a) >= 2) a[2] else "dCKO_"
LAB <- if (length(a) >= 3) a[3] else "dCKO"
OUT <- if (length(a) >= 4) a[4] else file.path(HERE, "..", "_rebuild", "sholl_anova.csv")   # archive 2026-10-23: output to _rebuild
raw <- fread(SRC); x <- raw[[1]]
wt <- as.matrix(raw[, grep("^WT_", names(raw)), with = FALSE])
ko <- as.matrix(raw[, grep(paste0("^", PFX), names(raw)), with = FALSE])
long <- rbind(data.table(y = as.vector(wt), dist = rep(x, ncol(wt)), cell = rep(sprintf("WT%02d", seq_len(ncol(wt))), each = length(x)), group = "WT"),
              data.table(y = as.vector(ko), dist = rep(x, ncol(ko)), cell = rep(sprintf("KO%02d", seq_len(ncol(ko))), each = length(x)), group = LAB))
long[, `:=`(dist = factor(dist), cell = factor(cell), group = factor(group, c("WT", LAB)))]
fit <- summary(aov(y ~ group * dist + Error(cell / dist), data = long))
t1 <- fit[["Error: cell"]][[1]]; t2 <- fit[["Error: cell:dist"]][[1]]
res <- data.table(term = c("Group", "Distance", "Group x Distance"),
                  df_num = c(t1$Df[1], t2$Df[1], t2$Df[2]), df_den = c(t1$Df[2], t2$Df[3], t2$Df[3]),
                  F = c(t1$`F value`[1], t2$`F value`[1], t2$`F value`[2]),
                  p = c(t1$`Pr(>F)`[1], t2$`Pr(>F)`[1], t2$`Pr(>F)`[2]))
res[, `:=`(n_WT = ncol(wt), n_mutant = ncol(ko), mutant = LAB, shells = length(x),
           shell_range_um = sprintf("%g-%g", min(x), max(x)),
           test = "two-way mixed ANOVA aov(y ~ group * dist + Error(cell/dist)), uncorrected",
           stars_drawn = fifelse(term == "Group x Distance", "not drawn",
                          fifelse(p < 1e-4, "****", fifelse(p < 1e-3, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", "ns"))))))]
print(res)
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
fwrite(res, OUT)
