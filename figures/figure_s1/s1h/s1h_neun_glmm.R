# Figure S1H statistic: binomial GLMM of NeuN+ nuclei out of Hoechst+ nuclei per image field.
#   glmer(cbind(NeuN, Hoechst - NeuN) ~ group + (1 | animal) + (1 | field), family = binomial)
#   (1 | field) is the observation-level random effect (one row per field) for overdispersion.
#   p = likelihood-ratio test against the same model without group (models fitted by ML, Laplace).
# Input : ../data/NeuN_Hoechst_analysis_ready.csv (101 fields; count = NeuN+, Hoechst_count = Hoechst+)
# Output: s1h_glmm_lrt.csv, s1h_mouse_fraction.csv, s1h_group_summary.csv in $STATS_OUT
#         (default ../_rebuild/stats; the archived copies are in ../stats)
# Usage : Rscript s1h_neun_glmm.R      (R 4.5.2, lme4, data.table)
suppressPackageStartupMessages({ library(lme4); library(data.table) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
STATS <- Sys.getenv("STATS_OUT", file.path(HERE, "..", "_rebuild", "stats"))
dir.create(STATS, recursive = TRUE, showWarnings = FALSE)
d <- fread(file.path(HERE, "..", "data", "NeuN_Hoechst_analysis_ready.csv"))
d[, group := factor(group, c("WT", "dCKO"))]
d[, field := source_file]
stopifnot(nrow(d) == 101, all(d$count <= d$Hoechst_count))
ctl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
m1 <- glmer(cbind(count, Hoechst_count - count) ~ group + (1 | animal) + (1 | field),
            data = d, family = binomial, control = ctl)
m0 <- update(m1, . ~ . - group)
lrt <- anova(m0, m1)
print(summary(m1)); print(lrt)
est <- fixef(m1)[["groupdCKO"]]; se <- sqrt(vcov(m1)[2, 2])
vc <- as.data.frame(VarCorr(m1))
out <- data.table(
  readout = "NeuN+ / Hoechst+ per field", comparison = "dCKO vs WT",
  model = "glmer(cbind(NeuN, Hoechst - NeuN) ~ group + (1|animal) + (1|field), binomial)",
  test = "likelihood-ratio test vs model without group",
  n_mice_WT = d[group == "WT", uniqueN(animal)], n_mice_dCKO = d[group == "dCKO", uniqueN(animal)],
  n_fields_WT = d[group == "WT", .N], n_fields_dCKO = d[group == "dCKO", .N],
  log_odds_ratio_dCKO_vs_WT = est, se = se, odds_ratio = exp(est),
  OR_95CI_wald_low = exp(est - 1.96 * se), OR_95CI_wald_high = exp(est + 1.96 * se),
  lrt_chisq = lrt$Chisq[2], lrt_df = lrt$Df[2], p_value = lrt$`Pr(>Chisq)`[2],
  sd_animal = vc$sdcor[vc$grp == "animal"], sd_field = vc$sdcor[vc$grp == "field"],
  singular_fit = isSingular(m1), lme4_version = as.character(packageVersion("lme4")))
fwrite(out, file.path(STATS, "s1h_glmm_lrt.csv"))
mouse <- d[, .(n_fields = .N, NeuN = sum(count), Hoechst = sum(Hoechst_count),
               mean_field_fraction = mean(NeuN_positive_fraction)), by = .(group, animal)]
setorder(mouse, group, animal)
summ <- mouse[, .(n_mice = .N, mean_of_mouse_means = mean(mean_field_fraction),
                  sem_of_mouse_means = sd(mean_field_fraction) / sqrt(.N)), by = group]
w <- t.test(mean_field_fraction ~ group, data = mouse, var.equal = FALSE)
fwrite(mouse, file.path(STATS, "s1h_mouse_fraction.csv"))
fwrite(cbind(summ, welch_p_mouse_means_secondary = w$p.value),
       file.path(STATS, "s1h_group_summary.csv"))
print(mouse); print(summ); cat(sprintf("GLMM LRT p = %.4f; per-mouse Welch p = %.3f (secondary)\n", out$p_value, w$p.value))
