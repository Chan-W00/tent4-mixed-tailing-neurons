# Enrichr (maayanlab.cloud) through its API: addList + export, which returns the same table as the web download
# (Term, Overlap, P-value, Adjusted P-value, Old P-value, Old Adjusted P-value, Odds Ratio, Combined Score, Genes).
# Input as in the original Figure 3 analysis: ALL dCKO-down genes, upper-case symbols (the original workbook's genes are
# all dCKO-down members, 209 of 420 outside the top-50 % subset its file name refers to).
# Usage: Rscript enrichr_disease.R <gene list txt> <output xlsx>
suppressPackageStartupMessages({ library(httr); library(openxlsx) })
a <- commandArgs(TRUE)
genes <- unique(toupper(trimws(readLines(a[1], warn = FALSE)))); genes <- genes[genes != ""]
LIBS <- c("DisGeNET" = "DisGeNET", "ClinVar 2025" = "ClinVar_2025", "GWAS Catalog 2025" = "GWAS_Catalog_2025",
          "GTEx Aging Signatures 2021" = "GTEx_Aging_Signatures_2021")
r <- POST("https://maayanlab.cloud/Enrichr/addList",
          body = list(list = paste(genes, collapse = "\n"), description = "TENT4 dCKO-down (2026-10-19 re-quantified)"),
          encode = "multipart", timeout(120))
stop_for_status(r)
id <- jsonlite::fromJSON(content(r, "text", encoding = "UTF-8"))$userListId
wb <- createWorkbook()
for (nm in names(LIBS)) {
  e <- GET("https://maayanlab.cloud/Enrichr/export",
           query = list(userListId = id, filename = "x", backgroundType = LIBS[[nm]]), timeout(300))
  stop_for_status(e)
  d <- read.delim(text = content(e, "text", encoding = "UTF-8"), check.names = FALSE, quote = "")
  addWorksheet(wb, nm); writeData(wb, nm, d)
  cat(sprintf("%-28s %5d terms; adj P < 0.05: %d\n", nm, nrow(d), sum(d[["Adjusted P-value"]] < 0.05)))
}
addWorksheet(wb, "about")
writeData(wb, "about", data.frame(item = c("retrieved", "genes submitted", "Enrichr userListId", "input"),
                                  value = c(format(Sys.time(), "%Y-%m-%d %H:%M %Z"), length(genes), id,
                                            "all dCKO-down genes (Figure 3 standard of 2026-10-19), upper-case")))
saveWorkbook(wb, a[2], overwrite = TRUE)
