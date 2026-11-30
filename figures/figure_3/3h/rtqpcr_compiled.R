# The primary-neuron RT-qPCR table = the "Compiled" sheet of the workbook (read only, never edited) plus
# CFX exports the user pasted later, kept verbatim as rtqpcr_<gene>_<date>.csv in this folder
# (condition, Target, Biological Group, Control, Expression, error bars, P-Value; the treated row of each
# condition carries the expression vs its control = 1 and the p value).
#   2026-10-08  Shank3: Cre, RG7834 3 d, RG7834 5 d
# A gene the sheet already holds is not overwritten: a disagreement STOPS the script.
# Used by rtqpcr_heatmap.R, rtqpcr_boxplot.R and anchor_box.R (PANEL=rg7834).
read_compiled <- function(xlsx, dir = "DATA_ROOT/inputs/Desktop/Figure_3_claude") {
  d <- as.data.frame(readxl::read_excel(xlsx, sheet = "Compiled"))
  for (f in list.files(dir, "^rtqpcr_[A-Za-z0-9]+_[0-9]{4}-[0-9]{2}-[0-9]{2}[.]csv$", full.names = TRUE)) {
    s <- utils::read.csv(f, check.names = FALSE, na.strings = c("N/A", ""), stringsAsFactors = FALSE)
    s <- s[s$Target != "Gapdh" & is.na(s$Control), ]              # treated rows only
    for (g in unique(s$Target)) {
      row <- setNames(as.list(rep(NA, ncol(d))), names(d)); row$Gene <- g
      for (i in which(s$Target == g)) {
        row[[paste0(s$condition[i], "_Expression")]] <- s$Expression[i]
        row[[paste0(s$condition[i], "_pvalue")]] <- s[["P-Value"]][i]
      }
      if (g %in% d$Gene) {
        old <- d[d$Gene == g, names(d) != "Gene"]; new <- unlist(row[names(d) != "Gene"])
        if (!isTRUE(all.equal(as.numeric(old), as.numeric(new), tolerance = 1e-6)))
          stop(sprintf("%s: %s disagrees with the Compiled sheet", g, basename(f)))
        next
      }
      d <- rbind(d, as.data.frame(row, check.names = FALSE))
      cat(sprintf("added %s from %s\n", g, basename(f)))
    }
  }
  d
}
