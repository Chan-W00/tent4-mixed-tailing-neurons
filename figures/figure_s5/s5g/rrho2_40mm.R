# RRHO2 panels redrawn at 35 x 35 mm (FIG_SIZE=40 for the 40 mm version; style: figure_style_guide.md from the
# motif density / phastCons figures: Arial 7 pt, 0.5 pt lines, PNG 600 dpi + PDF).
# Inputs, comparisons, preprocessing and RRHO2 settings are copied unchanged from
# 260605_rrho2/2026-06-06_half_size_refined_style_dcko_labels/
#   run_rrho2_all_comparisons_20260606_final_cortex_x_hippocampus_y.R
# The original folder is only read, never written.
#
# Usage: Rscript rrho2_40mm.R          (all comparisons)
#        Rscript rrho2_40mm.R 4        (only comparison #4)

suppressPackageStartupMessages(library(RRHO2))

# archive 2026-10-23: cache and figures go to OUTDIR (default ../_rebuild), never back into _external_inputs;
# with an empty OUTDIR the RRHO2 statistics are recomputed from the DESeq2 tables (no stored cache is read)
HERE <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
output_root <- Sys.getenv("OUTDIR", file.path(dirname(HERE), "_rebuild"))   # was _external_inputs/Desktop/RRHO2_claude

z14_path <- "DATA_ROOT/inputs/Desktop/z14_kd_mpn_rs/z14_kd_mpn_tri_rs_GRCm39.csv"
z2_path <- "DATA_ROOT/inputs/Desktop/z2_kd_mpn_rs/z2_kd_mpn_tri_rs_GRCm39.csv"
deleted_neuron_path <- "DATA_ROOT/inputs/Desktop/RNA-seq/featureCounts_output/TENT4_actd_0h_RNA-seq_GRCm39.csv"
tent4ab_inhibitor_path <- "DATA_ROOT/inputs/Desktop/inh_3dpt_mpn_rs/inh_pn_tri_RS_GRCm39.csv"
cortex_path <- "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq/TENT4_8-week_Cortex_RNA-seq_GRCm39.csv"
hippocampus_path <- "DATA_ROOT/source/Figure 3/Brain tissue bulk RNA-seq/TENT4_8-week_Hippocampus_RNA-seq_GRCm39.csv"

comparisons <- list(
  list(
    x_path = cortex_path,
    y_path = hippocampus_path,
    x_label = "Tent4a/b dCKO (Cortex)",
    y_label = "Tent4a/b dCKO (Hippocampus)",
    title = "RRHO2: Tent4a/b dCKO (Cortex) vs Tent4a/b dCKO (Hippocampus)",
    x_plot_label = expression(italic("Tent4a/b") ~ "dCKO (CTX)"),
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (HIP)"),
    plot_title = NULL,
    folder = "hippocampus_vs_cortex",
    basename = "TENT4_8week_Cortex_vs_Hippocampus_RRHO2_half_size_refined"
  ),
  list(
    x_path = z14_path,
    y_path = cortex_path,
    x_label = "Zcchc14 KD",
    y_label = "Tent4a/b dCKO (Cortex)",
    title = "RRHO2: Zcchc14 KD vs Tent4a/b dCKO (Cortex)",
    x_plot_label = expression(italic("Zcchc14") ~ "KD"),
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (CTX)"),
    plot_title = NULL,
    folder = "zcchc14kd_vs_cortex",
    basename = "Zcchc14KD_vs_Cortex_RRHO2_half_size_refined"
  ),
  list(
    x_path = z14_path,
    y_path = hippocampus_path,
    x_label = "Zcchc14 KD",
    y_label = "Tent4a/b dCKO (Hippocampus)",
    title = "RRHO2: Zcchc14 KD vs Tent4a/b dCKO (Hippocampus)",
    x_plot_label = expression(italic("Zcchc14") ~ "KD"),
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (HIP)"),
    plot_title = NULL,
    folder = "zcchc14kd_vs_hippocampus",
    basename = "Zcchc14KD_vs_Hippocampus_RRHO2_half_size_refined"
  ),
  list(
    x_path = z14_path,
    y_path = z2_path,
    x_label = "Zcchc14 KD",
    y_label = "Zcchc2 KD",
    title = "RRHO2: Zcchc14 KD vs Zcchc2 KD",
    x_plot_label = expression(italic("Zcchc14") ~ "KD"),
    y_plot_label = expression(italic("Zcchc2") ~ "KD"),
    plot_title = NULL,
    folder = "zcchc14kd_vs_zcchc2kd",
    basename = "Zcchc14KD_vs_Zcchc2KD_RRHO2_half_size_refined"
  ),
  list(
    x_path = z2_path,
    y_path = cortex_path,
    x_label = "Zcchc2 KD",
    y_label = "Tent4a/b dCKO (Cortex)",
    title = "RRHO2: Zcchc2 KD vs Tent4a/b dCKO (Cortex)",
    x_plot_label = expression(italic("Zcchc2") ~ "KD"),
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (CTX)"),
    plot_title = NULL,
    folder = "zcchc2kd_vs_cortex",
    basename = "Zcchc2KD_vs_Cortex_RRHO2_half_size_refined"
  ),
  list(
    x_path = z2_path,
    y_path = hippocampus_path,
    x_label = "Zcchc2 KD",
    y_label = "Tent4a/b dCKO (Hippocampus)",
    title = "RRHO2: Zcchc2 KD vs Tent4a/b dCKO (Hippocampus)",
    x_plot_label = expression(italic("Zcchc2") ~ "KD"),
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (HIP)"),
    plot_title = NULL,
    folder = "zcchc2kd_vs_hippocampus",
    basename = "Zcchc2KD_vs_Hippocampus_RRHO2_half_size_refined"
  ),
  list(
    x_path = deleted_neuron_path,
    y_path = cortex_path,
    x_label = "Tent4a/b-deleted neuron",
    y_label = "Tent4a/b dCKO (Cortex)",
    title = "RRHO2: Tent4a/b-deleted neuron vs Tent4a/b dCKO (Cortex)",
    x_plot_label = expression(italic("Tent4a/b") * "-deleted neuron"),
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (CTX)"),
    plot_title = NULL,
    folder = "tent4ab_deleted_neuron_vs_cortex",
    basename = "Tent4ab_deleted_neuron_vs_Cortex_RRHO2_half_size_refined"
  ),
  list(
    x_path = deleted_neuron_path,
    y_path = hippocampus_path,
    x_label = "Tent4a/b-deleted neuron",
    y_label = "Tent4a/b dCKO (Hippocampus)",
    title = "RRHO2: Tent4a/b-deleted neuron vs Tent4a/b dCKO (Hippocampus)",
    x_plot_label = expression(italic("Tent4a/b") * "-deleted neuron"),
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (HIP)"),
    plot_title = NULL,
    folder = "tent4ab_deleted_neuron_vs_hippocampus",
    basename = "Tent4ab_deleted_neuron_vs_Hippocampus_RRHO2_half_size_refined"
  ),
  list(
    x_path = deleted_neuron_path,
    y_path = z14_path,
    x_label = "Tent4a/b-deleted neuron",
    y_label = "Zcchc14 KD",
    title = "RRHO2: Tent4a/b-deleted neuron vs Zcchc14 KD",
    x_plot_label = expression(italic("Tent4a/b") * "-deleted neuron"),
    y_plot_label = expression(italic("Zcchc14") ~ "KD"),
    plot_title = NULL,
    folder = "tent4ab_deleted_neuron_vs_zcchc14kd",
    basename = "Tent4ab_deleted_neuron_vs_Zcchc14KD_RRHO2_half_size_refined"
  ),
  list(
    x_path = deleted_neuron_path,
    y_path = z2_path,
    x_label = "Tent4a/b-deleted neuron",
    y_label = "Zcchc2 KD",
    title = "RRHO2: Tent4a/b-deleted neuron vs Zcchc2 KD",
    x_plot_label = expression(italic("Tent4a/b") * "-deleted neuron"),
    y_plot_label = expression(italic("Zcchc2") ~ "KD"),
    plot_title = NULL,
    folder = "tent4ab_deleted_neuron_vs_zcchc2kd",
    basename = "Tent4ab_deleted_neuron_vs_Zcchc2KD_RRHO2_half_size_refined"
  ),
  list(
    x_path = tent4ab_inhibitor_path,
    y_path = cortex_path,
    x_label = "Inhibitor-treated",
    y_label = "Tent4a/b dCKO (Cortex)",
    title = "RRHO2: Inhibitor-treated vs Tent4a/b dCKO (Cortex)",
    x_plot_label = "Inhibitor-treated",
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (CTX)"),
    plot_title = NULL,
    folder = "tent4ab_inhibitor_vs_cortex",
    basename = "TENT4AB_inhibitor_vs_Cortex_RRHO2_half_size_refined"
  ),
  list(
    x_path = tent4ab_inhibitor_path,
    y_path = hippocampus_path,
    x_label = "Inhibitor-treated",
    y_label = "Tent4a/b dCKO (Hippocampus)",
    title = "RRHO2: Inhibitor-treated vs Tent4a/b dCKO (Hippocampus)",
    x_plot_label = "Inhibitor-treated",
    y_plot_label = expression(italic("Tent4a/b") ~ "dCKO (HIP)"),
    plot_title = NULL,
    folder = "tent4ab_inhibitor_vs_hippocampus",
    basename = "TENT4AB_inhibitor_vs_Hippocampus_RRHO2_half_size_refined"
  ),
  list(
    x_path = z14_path,
    y_path = tent4ab_inhibitor_path,
    x_label = "Zcchc14 KD",
    y_label = "Inhibitor-treated",
    title = "RRHO2: Zcchc14 KD vs Inhibitor-treated",
    x_plot_label = expression(italic("Zcchc14") ~ "KD"),
    y_plot_label = "Inhibitor-treated",
    plot_title = NULL,
    folder = "zcchc14kd_vs_inhibitor_treated",
    basename = "Zcchc14KD_vs_Inhibitor_treated_RRHO2_half_size_refined"
  ),
  list(
    x_path = z2_path,
    y_path = tent4ab_inhibitor_path,
    x_label = "Zcchc2 KD",
    y_label = "Inhibitor-treated",
    title = "RRHO2: Zcchc2 KD vs Inhibitor-treated",
    x_plot_label = expression(italic("Zcchc2") ~ "KD"),
    y_plot_label = "Inhibitor-treated",
    plot_title = NULL,
    folder = "zcchc2kd_vs_inhibitor_treated",
    basename = "Zcchc2KD_vs_Inhibitor_treated_RRHO2_half_size_refined"
  ),
  list(
    x_path = tent4ab_inhibitor_path,
    y_path = deleted_neuron_path,
    x_label = "Inhibitor-treated",
    y_label = "Tent4a/b-deleted neuron",
    title = "RRHO2: Inhibitor-treated vs Tent4a/b-deleted neuron",
    x_plot_label = "Inhibitor-treated",
    y_plot_label = expression(italic("Tent4a/b") * "-deleted neuron"),
    plot_title = NULL,
    folder = "tent4ab_inhibitor_vs_tent4ab_deleted_neuron",
    basename = "TENT4AB_inhibitor_vs_Tent4ab_deleted_neuron_RRHO2_half_size_refined"
  )
)


find_col <- function(dat, candidates, required_name) {
  nms <- names(dat)
  exact <- candidates[candidates %in% nms]
  if (length(exact) > 0) return(exact[1])
  lower_match <- match(tolower(candidates), tolower(nms), nomatch = 0)
  lower_match <- lower_match[lower_match > 0]
  if (length(lower_match) > 0) return(nms[lower_match[1]])
  stop("Could not detect ", required_name, " column. Actual column names: ",
       paste(nms, collapse = ", "), call. = FALSE)
}

find_gene_col <- function(dat) {
  nms <- names(dat)
  preferred <- c("Gene", "gene", "Geneid", "symbol", "SYMBOL", "external_gene_name")
  exact <- preferred[preferred %in% nms]
  if (length(exact) > 0) return(exact[1])
  lower_match <- match(tolower(preferred), tolower(nms), nomatch = 0)
  lower_match <- lower_match[lower_match > 0]
  if (length(lower_match) > 0) return(nms[lower_match[1]])
  unnamed <- which(nms == "" | grepl("^X\\.?[0-9]*$", nms) | grepl("^\\.\\.\\.[0-9]+$", nms))
  if (length(unnamed) > 0) return(nms[unnamed[1]])
  stop("Could not detect gene column. Actual column names: ", paste(nms, collapse = ", "), call. = FALSE)
}

usable_p <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  is.finite(x) & !is.na(x) & x >= 0 & x <= 1
}

select_p_col <- function(dat, dataset_name) {
  nms <- names(dat)
  for (preferred in c("pvalue", "p.value", "PValue", "p_val")) {
    hit <- nms[tolower(nms) == tolower(preferred)]
    if (length(hit) > 0 && any(usable_p(dat[[hit[1]]]))) return(hit[1])
  }
  for (fallback in c("padj", "FDR", "qvalue")) {
    hit <- nms[tolower(nms) == tolower(fallback)]
    if (length(hit) > 0 && any(usable_p(dat[[hit[1]]]))) return(hit[1])
  }
  stop("Could not detect usable p-value column for ", dataset_name, call. = FALSE)
}

preprocess <- function(path, dataset_name, base_mean_cutoff = 10) {
  if (!file.exists(path)) stop("Missing input file: ", path, call. = FALSE)
  dat <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)

  gene_col <- find_gene_col(dat)
  base_col <- find_col(dat, c("baseMean", "basemean", "base_mean", "mean"), "baseMean")
  lfc_col <- find_col(dat, c("log2FoldChange", "log2foldchange", "logFC", "log2FC"), "log2FoldChange")
  p_col <- select_p_col(dat, dataset_name)

  gene <- trimws(as.character(dat[[gene_col]]))
  base_mean <- suppressWarnings(as.numeric(dat[[base_col]]))
  lfc <- suppressWarnings(as.numeric(dat[[lfc_col]]))
  p_raw <- suppressWarnings(as.numeric(dat[[p_col]]))
  keep <- !is.na(gene) & gene != "" &
    is.finite(base_mean) & base_mean >= base_mean_cutoff &
    is.finite(lfc) & usable_p(p_raw)

  cleaned <- data.frame(
    gene = gene[keep],
    baseMean = base_mean[keep],
    log2FoldChange = lfc[keep],
    pvalue_for_ranking = p_raw[keep],
    stringsAsFactors = FALSE
  )
  cleaned <- cleaned[order(cleaned$gene, cleaned$pvalue_for_ranking, -cleaned$baseMean), ]
  cleaned <- cleaned[!duplicated(cleaned$gene), ]

  nonzero <- cleaned$pvalue_for_ranking[cleaned$pvalue_for_ranking > 0]
  if (length(nonzero) == 0) stop("All ranking p-values are zero for ", dataset_name, call. = FALSE)
  cleaned$pvalue_for_ranking[cleaned$pvalue_for_ranking == 0] <- min(nonzero, na.rm = TRUE) / 2
  cleaned$score <- -log10(cleaned$pvalue_for_ranking) * sign(cleaned$log2FoldChange)
  cleaned <- cleaned[is.finite(cleaned$score) & !is.na(cleaned$score), ]

  list(
    data = cleaned,
    columns = c(gene = gene_col, baseMean = base_col,
                log2FoldChange = lfc_col, pvalue = p_col),
    input_path = path,
    n_raw = nrow(dat),
    n_clean = nrow(cleaned)
  )
}

continuous_rank_values <- function(pos, n, boundary, strip) {
  zero <- boundary + (strip + 1) / 2
  vals <- numeric(length(pos))
  left <- pos <= zero
  vals[left] <- -1 + (pos[left] - 1) / max(zero - 1, 1)
  vals[!left] <- (pos[!left] - zero) / max(n - zero, 1)
  vals
}


# ---------------------------------------------------------------------------
# RRHO2 computation (same settings as the 2026-06-06 script), cached per
# comparison so the figure style can be changed without re-running RRHO2.
# ---------------------------------------------------------------------------
CACHE <- file.path(output_root, "cache")
# rank-bar colours. Default = "teal version": Up #8FC1D2 and Down #7B2CBF, both
# mixed 50 % with white (#C7E0E8 / #BD95DF), white at the up/down boundary.
# Other versions via environment variables:
#   UP_COLOR      "teal" (default) or "white" at the Up end
#   RANK_STRENGTH "half" (default, lighter) or "full" (#8FC1D2 / #7B2CBF as is)
# e.g. UP_COLOR=white RANK_STRENGTH=full Rscript rrho2_40mm.R
# PAL=house swaps the rank-bar pair for the one every other Figure 3 panel now uses
# (user, 2026-09-30): Down #196FB3 blue, Up #B11225 red, still lightened 50 % with white and
# still white at the boundary.  Output goes to figures_<size>mm_house, so the teal folder that
# the 2026-09-22 archive holds is never touched.  See [[heatmap-diverging-palette]].
FIG_SIZE      <- as.numeric(Sys.getenv("FIG_SIZE", "35"))   # panel size in mm (35 or 40)
PAL           <- Sys.getenv("PAL", "teal")
UP_COLOR      <- Sys.getenv("UP_COLOR", "teal")
RANK_STRENGTH <- Sys.getenv("RANK_STRENGTH", "half")
stopifnot(PAL %in% c("teal", "house"),
          UP_COLOR %in% c("white", "teal"), RANK_STRENGTH %in% c("half", "full"))
FIG <- file.path(output_root,
                 if (PAL == "house") sprintf("figures_%gmm_house", FIG_SIZE)
                 else if (UP_COLOR == "teal" && RANK_STRENGTH == "half") sprintf("figures_%gmm_teal", FIG_SIZE)
                 else sprintf("figures_%gmm_%s_up_%s", FIG_SIZE, UP_COLOR, RANK_STRENGTH))
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)
dir.create(FIG, recursive = TRUE, showWarnings = FALSE)

compute_rrho <- function(spec) {
  cache_file <- file.path(CACHE, paste0(spec$basename, ".rds"))
  if (file.exists(cache_file)) return(readRDS(cache_file))

  x <- preprocess(spec$x_path, spec$x_label)
  y <- preprocess(spec$y_path, spec$y_label)
  common_genes <- intersect(x$data$gene, y$data$gene)
  if (length(common_genes) < 100) stop("Too few intersected genes: ", length(common_genes), call. = FALSE)

  x_i <- x$data[match(common_genes, x$data$gene), c("gene", "score")]
  y_i <- y$data[match(common_genes, y$data$gene), c("gene", "score")]
  x_i <- x_i[order(x_i$score, decreasing = TRUE), ]
  y_i <- y_i[order(y_i$score, decreasing = TRUE), ]

  stepsize <- ceiling(sqrt(length(common_genes)))
  rrho <- RRHO2_initialize(x_i, y_i, stepsize = stepsize,
                           labels = c(spec$x_label, spec$y_label),
                           log10.ind = TRUE, multipleTesting = "none",
                           boundary = 0.1, method = "hyper")

  step1 <- seq(1, nrow(x_i), stepsize)
  step2 <- seq(1, nrow(y_i), stepsize)
  res <- list(
    hypermat  = rrho$hypermat,
    boundary1 = sum(x_i[step1, 2] > 0), boundary2 = sum(y_i[step2, 2] > 0),
    strip1    = round(length(step1) * 0.1), strip2 = round(length(step2) * 0.1),
    common_genes = length(common_genes), stepsize = stepsize,
    x_clean = x$n_clean, y_clean = y$n_clean
  )
  saveRDS(res, cache_file)
  res
}

# ---------------------------------------------------------------------------
# Figure style (figure_style_guide.md): 40 x 40 mm, Arial 7 pt for all text,
# all lines 0.5 pt, PNG 600 dpi + PDF (cairo_pdf, fonts embedded).
# Everything is placed on one canvas whose user coordinates are millimetres.
# ---------------------------------------------------------------------------
FONT     <- "Arial"
FONT_PT  <- 7
LINE_PT  <- 0.5
LWD      <- LINE_PT / 0.75          # base R: lwd 1 = 0.75 pt
SIZE_MM  <- FIG_SIZE
MARGIN   <- 1                       # mm, plot margin

# layout (mm)
HM        <- SIZE_MM - 20           # heatmap side (square): 20 mm at 40 mm, 15 mm at 35 mm; same in all panels
BAR       <- 2.6                    # thickness of the Up/Down rank bars (fits 7 pt text)
BAR_GAP   <- 0.6                    # rank bar <-> heatmap
BAR_INS   <- 0.6                    # Up/Down text inset from the bar ends
BAR_TEXT_PT <- 6                    # Up/Down text inside the rank bars (slightly smaller than 7 pt)
TITLE_GAP <- 0.8                    # axis title <-> rank bar (same for x and y)
SIG_GAP   <- 0.8                    # heatmap <-> significance colour bar
SIG_W     <- 1.8                    # significance colour bar width
TICK      <- 1                      # tick length
TICK_LAB_GAP  <- 0.4
SIG_TITLE_GAP <- 0.8
KEY_GAP   <- 0.8                    # heatmap top <-> dCKO-up / dCKO-down key
KEY_ICON  <- 1.8                    # quadrant icon side
KEY_TEXT_GAP <- 0.5
KEY_ROW   <- 2.8                    # row spacing of the key (7 pt line)
# vertical placement: the heatmap is centred on the panel, so the y title
# (up to ~35 mm for "Tent4a/b dCKO (Hippocampus)"), centred on the heatmap, fits in 40 mm

PURPLE    <- if (PAL == "house") "#196FB3" else "#7B2CBF"   # Down end
TEAL      <- if (PAL == "house") "#B11225" else "#8FC1D2"   # Up end
lighten   <- function(col) if (RANK_STRENGTH == "half") colorRampPalette(c("white", col))(3)[2] else col
DOWN_END  <- lighten(PURPLE)
UP_END    <- if (UP_COLOR == "teal") lighten(TEAL) else "white"
DOWN_TEXT <- "black"
# Up end -> white at the up/down boundary -> Down end
RANK_COLS <- colorRampPalette(c(UP_END, "white", DOWN_END))(4097)
SIG_COLS  <- colorRampPalette(c("#fbfbfb", "#111111"))(4096)

LINE_H <- FONT_PT * 25.4 / 72       # 1 em in mm, used for text spacing

map_cols <- function(v, lo, hi, cols) {
  cols[findInterval(v, seq(lo, hi, length.out = length(cols) + 1), all.inside = TRUE)]
}

hypermat_for_plot <- function(h) {
  finite <- h[is.finite(h)]
  h[is.infinite(h)] <- max(finite, na.rm = TRUE)
  h
}

draw_rrho_40mm <- function(r, x_lab, y_lab) {
  h  <- hypermat_for_plot(r$hypermat)
  n1 <- nrow(h); n2 <- ncol(h)
  lo <- min(h, na.rm = TRUE); hi <- max(h, na.rm = TRUE)
  if (isTRUE(all.equal(lo, hi))) hi <- lo + 1

  par(mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), family = FONT, ps = FONT_PT, cex = 1,
      xaxs = "i", yaxs = "i", lend = "butt", ljoin = "mitre")
  plot.new()
  plot.window(c(0, SIZE_MM), c(0, SIZE_MM))
  par(xpd = NA)

  ticks <- pretty(c(lo, hi), n = 4)
  ticks <- ticks[ticks >= lo & ticks <= hi]
  tick_lab <- as.character(round(ticks))   # no padding spaces (SVG renderers may drop them)
  tick_w <- max(strwidth(tick_lab))

  # horizontal: y title | rank bar | heatmap | sig bar | ticks | sig title
  y_title_x   <- MARGIN + LINE_H / 2
  lbar_x0     <- MARGIN + LINE_H + TITLE_GAP
  L           <- lbar_x0 + BAR + BAR_GAP
  R           <- L + HM
  sig_x0      <- R + SIG_GAP
  sig_x1      <- sig_x0 + SIG_W
  sig_title_x <- sig_x1 + TICK + TICK_LAB_GAP + tick_w + SIG_TITLE_GAP + LINE_H / 2
  right_edge  <- sig_title_x + LINE_H / 2
  if (right_edge > SIZE_MM - MARGIN + 1e-6)
    warning(sprintf("content reaches %.1f mm (> %g mm)", right_edge, SIZE_MM - MARGIN))

  # vertical: x title | rank bar | heatmap
  block_h   <- LINE_H + TITLE_GAP + BAR + BAR_GAP + HM
  y0        <- SIZE_MM / 2 - HM / 2 - (block_h - HM)
  x_title_y <- y0 + LINE_H / 2
  bbar_y0   <- y0 + LINE_H + TITLE_GAP
  B         <- bbar_y0 + BAR + BAR_GAP
  Tp        <- B + HM

  # heatmap cell index (edges 0.5 .. n + 0.5) -> mm
  mx <- function(i) L + (i - 0.5) / n1 * HM
  my <- function(j) B + (j - 0.5) / n2 * HM

  # heatmap; raster rows run top -> bottom
  cm <- matrix(map_cols(h, lo, hi, SIG_COLS), n1, n2)
  rasterImage(as.raster(t(cm)[n2:1, , drop = FALSE]), L, B, R, Tp, interpolate = FALSE)
  vx <- mx(c(r$boundary1, r$boundary1 + r$strip1) + 0.5)
  hy <- my(c(r$boundary2, r$boundary2 + r$strip2) + 0.5)
  segments(vx, B, vx, Tp, lty = 3, lwd = LWD, col = "#222222")
  segments(L, hy, R, hy, lty = 3, lwd = LWD, col = "#222222")
  rect(L, B, R, Tp, lwd = LWD)

  # dCKO-up / dCKO-down key above the heatmap (nothing is drawn on the heatmap):
  # two rows, each a small square with the matching corner filled + label,
  # left-aligned with the heatmap (dCKO-up on the lower row, dCKO-down above it)
  quad_icon <- function(x0, yc, corner) {
    y0 <- yc - KEY_ICON / 2; hs <- KEY_ICON / 2
    if (corner == "bottom_left") rect(x0, y0, x0 + hs, y0 + hs, col = "#555555", border = NA)
    else rect(x0 + hs, y0 + hs, x0 + KEY_ICON, y0 + KEY_ICON, col = "#555555", border = NA)
    rect(x0, y0, x0 + KEY_ICON, y0 + KEY_ICON, lwd = LWD)
  }
  key_y <- Tp + KEY_GAP + KEY_ICON / 2 + c(0, KEY_ROW)
  quad_icon(L, key_y[1], "bottom_left")
  text(L + KEY_ICON + KEY_TEXT_GAP, key_y[1], "dCKO-up", adj = c(0, 0.5))
  quad_icon(L, key_y[2], "top_right")
  text(L + KEY_ICON + KEY_TEXT_GAP, key_y[2], "dCKO-down", adj = c(0, 0.5))
  if (key_y[2] + LINE_H / 2 > SIZE_MM - MARGIN) warning("dCKO-up / dCKO-down key leaves the panel")

  # rank bars: Up end -> white at the up/down boundary -> Down end (white Up end = Up half
  # solid white); zero point = centre of the boundary strip, as in the original script
  bar_cols <- function(n, boundary, strip) {
    map_cols(continuous_rank_values(seq(1, n, length.out = 4000), n, boundary, strip),
             -1, 1, RANK_COLS)
  }
  rasterImage(as.raster(matrix(bar_cols(n1, r$boundary1, r$strip1), nrow = 1)),
              L, bbar_y0, R, bbar_y0 + BAR, interpolate = FALSE)
  rasterImage(as.raster(matrix(rev(bar_cols(n2, r$boundary2, r$strip2)), ncol = 1)),
              lbar_x0, B, lbar_x0 + BAR, Tp, interpolate = FALSE)
  rect(L, bbar_y0, R, bbar_y0 + BAR, lwd = LWD)
  rect(lbar_x0, B, lbar_x0 + BAR, Tp, lwd = LWD)
  # Up / Down anchored to the bar ends, plain black (readable on the light gradient)
  # placed by baseline so the capitals (Arial cap height 0.716 em) sit centred in the bar
  bar_cex <- BAR_TEXT_PT / FONT_PT
  cap <- 0.716 * LINE_H * bar_cex
  text(L + BAR_INS, bbar_y0 + BAR / 2 - cap / 2, "Up",   adj = c(0, 0), col = "black", cex = bar_cex)
  text(R - BAR_INS, bbar_y0 + BAR / 2 - cap / 2, "Down", adj = c(1, 0), col = DOWN_TEXT, cex = bar_cex)
  text(lbar_x0 + BAR / 2 + cap / 2, B + BAR_INS,  "Up",   adj = c(0, 0), col = "black", cex = bar_cex, srt = 90)
  text(lbar_x0 + BAR / 2 + cap / 2, Tp - BAR_INS, "Down", adj = c(1, 0), col = DOWN_TEXT, cex = bar_cex, srt = 90)

  # significance colour bar with ticks
  sv <- seq(lo, hi, length.out = 4000)
  rasterImage(as.raster(matrix(rev(map_cols(sv, lo, hi, SIG_COLS)), ncol = 1)),
              sig_x0, B, sig_x1, Tp, interpolate = FALSE)
  rect(sig_x0, B, sig_x1, Tp, lwd = LWD)
  ty <- B + (ticks - lo) / (hi - lo) * HM
  segments(sig_x1, ty, sig_x1 + TICK, ty, lwd = LWD)
  text(sig_x1 + TICK + TICK_LAB_GAP + tick_w, ty, tick_lab, adj = c(1, 0.5))   # right-aligned numbers
  # LOG_CAP=1 (user 2026-10-21): capital L, as every other axis in the paper ('-Log10'); unset = the old lower-case title
  text(sig_title_x, (B + Tp) / 2, if (Sys.getenv("LOG_CAP") == "1") expression("-Log"[10] * "(p-value)") else
       expression("-log"[10] * "(p-value)"), srt = 90)

  # axis titles, centred on the heatmap; if the x title reaches the y title's column, the y
  # title moves up just enough to clear it (0.5 mm), staying inside the panel
  xw <- strwidth(x_lab); yw <- strwidth(y_lab)
  x_span <- (L + R) / 2 + c(-1, 1) * xw / 2
  y_mid <- (B + Tp) / 2
  if (x_span[1] < y_title_x + LINE_H / 2)
    y_mid <- min(max(y_mid, x_title_y + LINE_H / 2 + 0.5 + yw / 2), SIZE_MM - MARGIN - yw / 2)
  y_span <- y_mid + c(-1, 1) * yw / 2
  text((L + R) / 2, x_title_y, x_lab)
  text(y_title_x, y_mid, y_lab, srt = 90)

  # long titles must stay inside the panel and must not touch each other
  if (x_span[1] < MARGIN || x_span[2] > SIZE_MM - MARGIN)
    warning(sprintf("x title spans %.1f-%.1f mm", x_span[1], x_span[2]))
  if (y_span[1] < MARGIN - 1e-6 || y_span[2] > SIZE_MM - MARGIN + 1e-6)
    warning(sprintf("y title spans %.1f-%.1f mm", y_span[1], y_span[2]))
  if (y_span[1] < x_title_y + LINE_H / 2 && x_span[1] < y_title_x + LINE_H / 2)
    warning("x and y titles overlap in the lower-left corner")

  invisible(list(right_edge = right_edge, max_log10p = hi))
}

# one file per format, in FIG/png, FIG/svg and FIG/pdf
save_panel <- function(spec, r) {
  name <- sub("_half_size_refined$", sprintf("_%gmm", SIZE_MM), spec$basename)
  out  <- function(ext) {
    d <- file.path(FIG, ext)
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
    file.path(d, paste0(name, ".", ext))
  }
  png(out("png"), width = SIZE_MM, height = SIZE_MM, units = "mm",
      res = 600, type = "cairo", pointsize = FONT_PT, family = FONT)
  info <- draw_rrho_40mm(r, spec$x_plot_label, spec$y_plot_label)
  dev.off()
  # SVG keeps text as editable text (font-family Arial); heatmap and bars are embedded images
  svglite::svglite(out("svg"), width = SIZE_MM / 25.4, height = SIZE_MM / 25.4,
                   pointsize = FONT_PT, system_fonts = list(sans = FONT))
  draw_rrho_40mm(r, spec$x_plot_label, spec$y_plot_label)
  dev.off()
  cairo_pdf(out("pdf"), width = SIZE_MM / 25.4, height = SIZE_MM / 25.4,
            pointsize = FONT_PT, family = FONT)
  draw_rrho_40mm(r, spec$x_plot_label, spec$y_plot_label)
  dev.off()
  cat(sprintf("%-58s max -log10p %6.1f  right edge %.1f mm
",
              name, info$max_log10p, info$right_edge))
  invisible(name)
}

args <- commandArgs(trailingOnly = TRUE)
todo <- if (length(args) > 0) comparisons[as.integer(args)] else comparisons
for (spec in todo) save_panel(spec, compute_rrho(spec))
