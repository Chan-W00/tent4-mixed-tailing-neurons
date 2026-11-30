# One figure row: the spine, puncta and two Sholl panels sit side by side, so their x axes must
# have the same length and the same left/right position on the page (user). Each script alone still
# draws a correct panel; this driver runs the row twice:
#   pass 1 (GEOM_ONLY=1) asks each script where its panel starts and ends on the output device,
#   pass 2 re-runs them with the common target, and the extra space goes into the plot margin.
# The target comes from REF only - the panels that were settled first. A new panel joins the row by
# fitting inside it; it must not push the settled ones around (user). If one does not fit, this
# says so instead of quietly widening everybody's margin.
# The x-axis height is made common too, but only within one canvas height and again from REF: the
# 35 mm panels take spine's, the 27 mm ones the Sholl pair's. A settled panel therefore never moves.
# Usage: Rscript row_align.R          (env such as STEP=20 is inherited by the child scripts)
# system2(env=) is ignored on Windows, so the variables are set here and inherited.
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
ROW <- list(spine  = c("spine_scatter.R",  "40", "35"),
            puncta = c("puncta_scatter.R", "40", "35"),
            vivo   = c("sholl_vivo.R",     "40", "27"),
            vitro  = c("sholl_vitro.R",    "40", "27"))
REF <- c("spine", "vivo", "vitro")
RSCRIPT <- file.path(R.home("bin"), "Rscript")

run <- function(a) {
  out <- system2(RSCRIPT, c(shQuote(file.path(HERE, a[1])), a[-1]), stdout = TRUE, stderr = TRUE)
  cat(paste0("  [", a[1], "] ", out, collapse = "\n"), "\n")
  out
}
num <- function(out, key) {
  m <- regmatches(out, regexpr(paste0(key, " = [0-9.]+"), out))
  as.numeric(sub(".* = ", "", m[nzchar(m)][1]))
}

cat("pass 1 - measuring\n")
Sys.setenv(GEOM_ONLY = "1")
for (v in c("ALIGN_LEFT", "ALIGN_RIGHT", "ALIGN_BOTTOM")) Sys.unsetenv(v)
g <- lapply(ROW, run)
left  <- max(sapply(g[REF], num, "left"))
right <- max(sapply(g[REF], num, "right"))
stopifnot(is.finite(left), is.finite(right))
cat(sprintf("common x axis (from %s): left %.2f mm, right %.2f mm -> length %.2f mm at 40 mm wide\n",
            paste(REF, collapse = "/"), left, right, 40 - left - right))
for (k in setdiff(names(ROW), REF)) {
  over <- c(left = num(g[[k]], "left") - left, right = num(g[[k]], "right") - right)
  if (any(over > 0.01)) cat(sprintf("  !! %s does not fit: %s mm too wide - its axis would be shorter\n",
      k, paste(sprintf("%s %+.2f", names(over), over), collapse = ", ")))
}
bottom27 <- max(sapply(g[c("vivo", "vitro")], num, "bottom"))   # both are REF
bottom35 <- num(g$spine, "bottom")                              # spine is the REF of its height
cat(sprintf("x-axis height: 27 mm panels %.2f mm, 35 mm panels %.2f mm from the bottom\n", bottom27, bottom35))
if (num(g$puncta, "bottom") > bottom35 + 0.01)
  cat(sprintf("  !! puncta sits %.2f mm lower than spine - its x labels are too deep\n",
              num(g$puncta, "bottom") - bottom35))
cat("\n")

cat("pass 2 - drawing\n")
Sys.unsetenv("GEOM_ONLY")
Sys.setenv(ALIGN_LEFT = left, ALIGN_RIGHT = right)
Sys.setenv(ALIGN_BOTTOM = bottom35); invisible(lapply(ROW[c("spine", "puncta")], run))
Sys.setenv(ALIGN_BOTTOM = bottom27); invisible(lapply(ROW[c("vivo", "vitro")], run))
