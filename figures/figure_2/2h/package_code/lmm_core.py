"""Baseline-adjusted linear mixed model, shared by lmm_ancova.py (table) and mea_bn.py (figure stars).

  log(y[well, day]) = group + day + group:day + b * log(y[well, baseline]) + u[well] + e
  (post-baseline days; u = random intercept per well; day coded sum-to-zero so 'group' = effect averaged
  over days)

Fitted in R with lme4/lmerTest (REML); every p value and 95 % CI uses Kenward-Roger degrees of freedom
(user, 2026-10-14: the small-sample standard in lmer-based papers; the earlier statsmodels z version was too
liberal at n = 15 wells). Group and per-day contrasts by contest1D, group x day by the KR F test.
Needs R with lmerTest + pbkrtest; Rscript is found under C:/Program Files/R or via env RSCRIPT.
"""
import glob
import math
import os
import subprocess
import tempfile

import pandas as pd

R_CODE = r'''
suppressMessages(library(lmerTest))
args <- commandArgs(TRUE); d <- read.csv(args[1], colClasses=c(dpt="character")); out <- list()
for (m in unique(d$metric)) {
  x <- d[d$metric == m, ]; x$dpt <- factor(x$dpt, levels=as.character(sort(unique(as.numeric(x$dpt)))))
  lv <- levels(x$dpt); k <- length(lv)
  r <- tryCatch({
    f <- if (k > 1) lmer(ly ~ cre * dpt + lb + (1 | well), x, contrasts=list(dpt="contr.sum")) else
                    lmer(ly ~ cre + lb + (1 | well), x)
    nm <- names(fixef(f))
    L <- function(v) { l <- setNames(rep(0, length(nm)), nm); l[names(v)] <- v; l }
    one <- function(term, v) { t <- contest1D(f, L(v), ddf="Kenward-Roger", confint=TRUE)
      data.frame(metric=m, term=term, est=t$Estimate, lo=t$lower, hi=t$upper, p=t$`Pr(>|t|)`, df=t$df) }
    rows <- list(one("group", c(cre=1)))
    ints <- grep("^cre:dpt", nm, value=TRUE)
    for (j in seq_len(k)) {
      v <- c(cre=1)
      if (k > 1) { if (j < k) v[ints[j]] <- 1 else v[ints] <- -1 }
      rows[[length(rows) + 1]] <- one(paste0("day:", lv[j]), v)
    }
    pint <- if (k > 1) anova(f, ddf="Kenward-Roger")["cre:dpt", "Pr(>F)"] else NA
    rows[[length(rows) + 1]] <- data.frame(metric=m, term="int", est=NA, lo=NA, hi=NA, p=pint, df=NA)
    rows[[length(rows) + 1]] <- data.frame(metric=m, term="slope", est=fixef(f)[["lb"]], lo=NA, hi=NA, p=NA, df=NA)
    do.call(rbind, rows)
  }, error=function(e) NULL)
  out[[m]] <- r
}
write.csv(do.call(rbind, out), args[2], row.names=FALSE)
'''


def rscript():
    if os.environ.get("RSCRIPT"):
        return os.environ["RSCRIPT"]
    hits = sorted(glob.glob(r"C:\Program Files\R\R-*\bin\Rscript.exe"))
    if not hits:
        raise RuntimeError("Rscript not found - set RSCRIPT")
    return hits[-1]


def fit_many(sets):
    """sets = {name: [(well, cre 0/1, dpt label, y, y_baseline)]} (y, y_baseline > 0 kept).
    Returns {name: dict(fold, lo, hi, p_group, p_int, slope, per_day={dpt: (fold, lo, hi, p)}) or None}."""
    recs = [(n, w, c, str(d), math.log(y), math.log(b)) for n, rows in sets.items() for w, c, d, y, b in rows
            if y > 0 and b > 0]
    df = pd.DataFrame(recs, columns=["metric", "well", "cre", "dpt", "ly", "lb"])
    df["lb"] -= df.groupby("metric")["lb"].transform("mean")
    ok = df.groupby("metric").filter(lambda x: x["cre"].nunique() == 2 and len(x) >= 6)
    res = {n: None for n in sets}
    if ok.empty:
        return res
    with tempfile.TemporaryDirectory() as tmp:
        src, dst, code = (os.path.join(tmp, f) for f in ("in.csv", "out.csv", "fit.R"))
        ok.to_csv(src, index=False)
        open(code, "w", encoding="utf-8").write(R_CODE)
        r = subprocess.run([rscript(), code, src, dst], capture_output=True, text=True)
        if r.returncode or not os.path.exists(dst):
            raise RuntimeError("R lmerTest fit failed:\n" + r.stderr[-2000:])
        t = pd.read_csv(dst, dtype={"metric": str})
    def _ex(v):                       # a degenerate fit (e.g. a metric near zero) can overflow exp()
        try:
            return math.exp(v)
        except OverflowError:
            return math.inf
    for n, g in t.groupby("metric"):
        g = g.set_index("term")
        per = {term[4:]: (_ex(row.est), _ex(row.lo), _ex(row.hi), row.p)
               for term, row in g.iterrows() if term.startswith("day:")}
        gr = g.loc["group"]
        res[n] = dict(fold=_ex(gr.est), lo=_ex(gr.lo), hi=_ex(gr.hi), p_group=gr.p,
                      p_int=g.loc["int", "p"] if not pd.isna(g.loc["int", "p"]) else math.nan,
                      slope=g.loc["slope", "est"], per_day=per)
    return res


def fit(rows):
    return fit_many({"x": rows})["x"]
