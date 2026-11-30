# Step 25. Two-way mixed ANOVA for the depth profiles (78 um bins, 16_depth_panels.R with BINS78=1):
# genotype (between mice) x depth bin (within mice), on the mouse means. Same model as the Sholl panels
# of Figure 1 (sholl_vivo.R: aov(y ~ group * dist + Error(cell / dist)), uncorrected), here with the
# mouse as the subject. A Greenhouse-Geisser corrected p for the within-mouse terms is added, since
# ten depth bins on 6 mice need not be spherical.
# Reported per marker: depth main effect, genotype main effect, genotype x depth interaction.
# Output: <ROOT>/tables/stats_depth_um_bins78_anova.csv
suppressPackageStartupMessages(library(data.table))
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROOT <- Sys.getenv("LAYER_OUT", file.path(HERE, "..", "_rebuild"))   # archive 2026-10-23: default was code/rebuilt
T <- file.path(ROOT, "tables")
SUF <- if (Sys.getenv("BINS50") == "1") "_bins50" else "_bins78"   # BINS50=1: the adopted 50 um bins
dm <- fread(file.path(T, paste0("depth_um", SUF, "_mouse.csv")))
dm[, geno := factor(geno, c("WT", "dCKO"))]; dm[, depth := factor(depth_um)]; dm[, mouse := factor(mouse)]

gg_eps <- function(d) {                       # Greenhouse-Geisser epsilon from the within-mouse covariance
  Y <- as.matrix(dcast(d, mouse + geno ~ depth, value.var = "y")[, -(1:2)])
  G <- d[, first(geno), by = mouse]$V1
  R <- Y - apply(Y, 2, function(x) ave(x, G))          # residuals after the genotype means
  S <- crossprod(R) / (nrow(Y) - nlevels(G))
  k <- ncol(Y); C <- contr.poly(k); M <- t(C) %*% S %*% C
  sum(diag(M))^2 / ((k - 1) * sum(M * M))
}

out <- list()
# markers as % of Hoechst+ nuclei (frac_, user 2026-09-28); all Hoechst+ nuclei as density (reference)
JOBS <- list(c("nuclei", "dens_nuclei"), c("TBR1", "frac_TBR1"), c("CTIP2", "frac_CTIP2"), c("SATB2", "frac_SATB2"),
             c("TBR1_density", "dens_TBR1"), c("CTIP2_density", "dens_CTIP2"), c("SATB2_density", "dens_SATB2"))
for (jb in JOBS) {
  m <- jb[1]
  d <- dm[, .(mouse, geno, depth, y = get(jb[2]))]
  stopifnot(!anyNA(d$y), all(d[, .N, by = mouse]$N == nlevels(d$depth)))
  s <- summary(aov(y ~ geno * depth + Error(mouse / depth), data = d))
  b <- s[["Error: mouse"]][[1]]; w <- s[["Error: mouse:depth"]][[1]]
  eps <- gg_eps(d)
  row <- function(tab, eff, gg) {
    r <- tab[trimws(rownames(tab)) == eff, ]; e <- tab[trimws(rownames(tab)) == "Residuals", ]
    p_gg <- if (gg) pf(r[["F value"]], r$Df * eps, e$Df * eps, lower.tail = FALSE) else NA
    data.table(marker = m, effect = eff, df1 = r$Df, df2 = e$Df, F = r[["F value"]], p = r[["Pr(>F)"]],
               GG_epsilon = if (gg) eps else NA, p_GG = p_gg,
               partial_eta2 = r[["Sum Sq"]] / (r[["Sum Sq"]] + e[["Sum Sq"]]))
  }
  out <- c(out, list(row(b, "geno", FALSE), row(w, "depth", TRUE), row(w, "geno:depth", TRUE)))
}
res <- rbindlist(out)
fwrite(res, file.path(T, paste0("stats_depth_um", SUF, "_anova.csv")))
print(res, digits = 3)
