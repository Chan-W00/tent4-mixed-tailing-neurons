# Statistics for the two human loop-retention panels: mixed-effects logistic regression (2026-10-19)
#
# Loops of one gene are not independent, so each mouse loop's fate (kept in human, yes / no) is modelled with a random
# intercept per gene (lme4::glmer, binomial):
#   bars   (fig6_loop_retention_abc.R)        kept ~ group + (1 | gene)               - overall excess, no adjustment
#   curve  (fig6_loop_retention_curve_abc.R)  kept ~ group + phastCons + (1 | gene)   - excess at equal conservation
# One model per definition and control: MixT-down vs that control (the two groups' loops only). Reported: odds ratio
# MixT-down / control with its 95 % Wald CI and p; BH over the 3 controls within a definition (the paper's rule: correct
# within one question, not across definitions).
# Robustness (Methods, not drawn): gene-level permutation - group labels shuffled across genes, loops stay with their
# gene, 1,000 x; statistic = pooled retention difference (bars) or the glm group coefficient with phastCons (curve).
# Data: stats/loop_retention_abc_loops_w100.csv (loop_retention_abc.py). Output: stats/loop_retention_glmm_w100.csv
suppressPackageStartupMessages({ library(data.table); library(lme4) })
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ST <- file.path(HERE, "..", "stats")
NPERM <- as.integer(Sys.getenv("NPERM", 1000))
WIN <- Sys.getenv("WINDOW", "100"); RSUF <- Sys.getenv("RSUF", "")
# NAGQ (2026-10-23): adaptive Gauss-Hermite points for the gene random intercept (default 1 = Laplace, as before). With
# sparse binary clusters the Laplace fit can settle on a degenerate optimum (+-50 nt, human A: gene SD 9.4, mt p 0.12;
# nAGQ = 10: SD 1.3, p 4e-4). Outputs suffixed _agq<N> when NAGQ > 1.
NAGQ <- as.integer(Sys.getenv("NAGQ", 1)); OSUF <- paste0(RSUF, if (NAGQ > 1) sprintf("_agq%d", NAGQ) else "")   # RSUF: alternative matched set (loop_retention_abc.py RSUF)   # retention window (+- nt); 50 / 200 = sensitivity (S6)
GRP <- c("MixT-down", "Expression/GC/length-matched", "Axon-translated", "Others")
L <- fread(file.path(ST, sprintf("loop_retention_abc_loops_w%s%s.csv", WIN, RSUF)))[is.finite(mean_phastCons)]
L[, kept := as.integer(retained)]

fit_glmm <- function(d, adjusted) {
  f <- if (adjusted) kept ~ mt + mean_phastCons + (1 | gene) else kept ~ mt + (1 | gene)
  m <- tryCatch(glmer(f, data = d, family = binomial, nAGQ = NAGQ, control = glmerControl(optimizer = "bobyqa")),
                error = function(e) NULL)
  if (is.null(m)) return(list(b = NA_real_, se = NA_real_, p = NA_real_, ok = FALSE, msg = "failed"))
  cs <- summary(m)$coefficients
  msg <- m@optinfo$conv$lme4$messages
  list(b = cs["mt", 1], se = cs["mt", 2], p = cs["mt", 4], ok = is.null(msg), msg = if (is.null(msg)) "" else paste(msg, collapse = "; "))
}
perm_p <- function(d, adjusted) {
  stat <- function(dd) if (adjusted) coef(suppressWarnings(glm(kept ~ mt + mean_phastCons, binomial, dd)))["mt"] else
    mean(dd$kept[dd$mt == 1]) - mean(dd$kept[dd$mt == 0])
  obs <- stat(d)
  gl <- unique(d[, .(gene, mt)]); n1 <- sum(gl$mt)
  null <- replicate(NPERM, {
    lab <- setNames(integer(nrow(gl)), gl$gene); lab[sample.int(nrow(gl), n1)] <- 1L
    dd <- copy(d)[, mt := lab[gene]]; stat(dd)
  })
  (1 + sum(abs(null) >= abs(obs))) / (NPERM + 1)
}
set.seed(20261019)
rows <- list()
for (D in c("A", "B", "C")) for (adj in c(FALSE, TRUE)) for (G in GRP[-1]) {
  d <- L[definition == D & group %in% c("MixT-down", G)][, mt := as.integer(group == "MixT-down")]
  if (d[mt == 0, .N] < 10 || d[mt == 1, .N] < 10) {
    rows[[length(rows) + 1]] <- data.table(definition = D, model = if (adj) "adjusted for phastCons" else "unadjusted", vs = G,
      loops_MT = d[mt == 1, .N], loops_ctrl = d[mt == 0, .N], genes_MT = d[mt == 1, uniqueN(gene)], genes_ctrl = d[mt == 0, uniqueN(gene)],
      OR = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_, p = NA_real_, converged = NA, note = "too few loops (< 10)", perm_p = NA_real_)
    next
  }
  f <- fit_glmm(d, adj)
  rows[[length(rows) + 1]] <- data.table(definition = D, model = if (adj) "adjusted for phastCons" else "unadjusted", vs = G,
    loops_MT = d[mt == 1, .N], loops_ctrl = d[mt == 0, .N], genes_MT = d[mt == 1, uniqueN(gene)], genes_ctrl = d[mt == 0, uniqueN(gene)],
    OR = exp(f$b), ci_lo = exp(f$b - 1.96 * f$se), ci_hi = exp(f$b + 1.96 * f$se), p = f$p, converged = f$ok, note = f$msg,
    perm_p = perm_p(d, adj))
  cat(D, if (adj) "adj" else "unadj", G, "done\n")
}
R <- rbindlist(rows)
R[!is.na(p), q := p.adjust(p, "BH"), by = .(definition, model)]
R[!is.na(perm_p), perm_q := p.adjust(perm_p, "BH"), by = .(definition, model)]
print(R[, .(definition, model, vs, loops_MT, loops_ctrl, OR = round(OR, 2), ci = sprintf("%.2f-%.2f", ci_lo, ci_hi),
            p = signif(p, 2), q = signif(q, 2), perm_p = signif(perm_p, 2), converged)])
fwrite(R, file.path(ST, sprintf("loop_retention_glmm_w%s%s.csv", WIN, OSUF)))
cat("wrote", sprintf("loop_retention_glmm_w%s%s.csv", WIN, OSUF), "\n")
