# g:Profiler g:GOSt through its REST API (same engine and defaults as the web tool used for the original Figure 3 GO
# tables): organism mmusculus, all default sources, g:SCS correction, threshold 0.05, domain = annotated genes,
# unordered query. Output has the columns of the web CSV export, plus '#' metadata lines (g:Profiler version, date,
# query definition) so every table records how it was made.
# Usage: Rscript gprofiler_go.R <gene list txt, one symbol per line> <output csv> "<query description>" [sources]
#   sources: comma-separated g:Profiler sources; default "GO:BP,GO:CC,GO:MF" (2026-10-27: every GO panel in
#   this paper is GO only). Pass "all" for the full source set. Tested 2026-10-27 on the 526-gene Zcchc2
#   list: GO-only and all-sources return the same 139 GO terms with identical q, term, query and
#   intersection sizes - g:SCS is corrected per source - so the choice never moves a GO panel.
suppressPackageStartupMessages({ library(httr); library(jsonlite) })
a <- commandArgs(TRUE)
genes <- unique(trimws(readLines(a[1]))); genes <- genes[genes != ""]
out <- a[2]; desc <- if (length(a) >= 3) a[3] else ""
src <- if (length(a) >= 4 && nzchar(a[4])) a[4] else "GO:BP,GO:CC,GO:MF"
srcs <- if (identical(tolower(src), "all")) list() else as.list(trimws(strsplit(src, ",")[[1]]))

body <- list(organism = "mmusculus", query = genes, sources = srcs, user_threshold = 0.05,
             significance_threshold_method = "g_SCS", domain_scope = "annotated", ordered = FALSE,
             all_results = FALSE, no_evidences = FALSE, no_iea = FALSE)
r <- POST("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", body = toJSON(body, auto_unbox = TRUE),
          content_type_json(), timeout(300))
stop_for_status(r)
j <- fromJSON(content(r, "text", encoding = "UTF-8"), simplifyVector = FALSE)
meta <- j$meta
gm <- meta$genes_metadata$mapping   # query symbol -> ENSG
ens2sym <- list()
for (s in names(gm)) for (e in unlist(gm[[s]])) ens2sym[[e]] <- toupper(s)
rows <- lapply(j$result, function(x) {
  # intersections: for each query gene (in the order of genes_metadata$query$...$ensgs), a non-empty evidence list = hit
  ens <- unlist(meta$genes_metadata$query[[1]]$ensgs)
  hit <- vapply(x$intersections, function(e) length(e) > 0, logical(1))
  data.frame(source = x$source, term_name = x$name, term_id = x$native, adjusted_p_value = x$p_value,
             negative_log10_of_adjusted_p_value = -log10(x$p_value), term_size = x$term_size,
             query_size = x$query_size, intersection_size = x$intersection_size,
             effective_domain_size = x$effective_domain_size,
             intersections = paste(unique(unlist(ens2sym[ens[hit]])), collapse = ","), stringsAsFactors = FALSE)
})
res <- do.call(rbind, rows)
res <- res[order(res$source, res$adjusted_p_value), ]
hdr <- c(sprintf("# g:Profiler version %s (API), retrieved %s", meta$version, format(Sys.time(), "%Y-%m-%d %H:%M %Z")),
         sprintf("# organism mmusculus; g:SCS; threshold 0.05; domain annotated; unordered; query %d genes; sources %s",
                 length(genes), if (length(srcs) == 0) "all" else paste(unlist(srcs), collapse = ",")),
         sprintf("# query: %s", desc))
writeLines(hdr, out)
suppressWarnings(write.table(res, out, sep = ",", row.names = FALSE, append = TRUE, qmethod = "double"))
cat(sprintf("%s: %d genes, %d significant terms (GO %d), version %s\n", basename(out), length(genes), nrow(res),
            sum(grepl("^GO:", res$source)), meta$version))
