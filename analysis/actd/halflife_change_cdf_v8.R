############################################################
## In vitro TENT4A/B-regulated half-life change analysis
## CDF plots with inset boxplots
##
## Modified from Half-life_change_CDF.R
##  - CDF + inset layout is preserved
##  - Group comparison: Others vs dCKO-down
##  - Dot size, box color, median color/layer follow the reference scripts
##  - Median line color = #00FF00, drawn as the top layer
##  - Plot labels use lower-case log2FC, not Log2FC
##  - Text size increased 1.5-fold relative to the original CDF script
##  - Main CDF title removed
##  - Inset x-axis text removed
##  - Inset background is transparent
##  - Inset is positioned so that its vertical center aligns with the CDF y-axis center
##    and its right edge aligns with the far-right end of the x-axis
##  - Inset y-axis upper limit includes extra headroom so the significance stars are not clipped
##  - Inset boxplot now includes violin layer, matching the reference plot style
##  - Inset height remains enlarged, while inset width is reduced by 20% from the previous version and shifted further to the right
##  - CDF legend is aligned to the top of the y-axis
##  - Only one output size is saved: width = 5.2 in, height = 3.5 in
##  - Output is saved under the same Figure 4 base directory as the reference scripts
##
## Output:
##  - SVG + PNG + PDF files
############################################################

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(grid)
  library(svglite)
  library(purrr)
})

## ---------------------------
## 0) Inputs
## ---------------------------
actd_profile <- r"(DATA_ROOT\source\FIgure 4\ActD_mRNA_stability_assay.xlsx)"
hip_file     <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Hippocampus_RNA-seq_GRCm39.csv)"
ctx_file     <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Cortex_RNA-seq_GRCm39.csv)"

alpha_padj   <- 0.05
baseMean_cut <- 10

## FL-derived empirical 2.5–97.5 percentile range
## HL QC range: [2.524, 60.240]
hl_min <- 2.524
hl_max <- 60.240

## Text scaling: original CDF script × 1.5
text_scale       <- 1.5
cdf_base_size    <- 13 * text_scale
cdf_title_size   <- 12 * text_scale
inset_base_size  <- 9  * text_scale
inset_axis_size  <- 8  * text_scale
star_text_size   <- 4.2 * text_scale

## Style parameters matched to the reference scripts
others_box_fill  <- "#E0E0E0"
others_cdf_line  <- "#BDBDBD"
target_color     <- "#512888"
median_color     <- "#00FF00"
point_size       <- 0.28
point_alpha      <- 0.20
box_width        <- 0.25
box_linewidth    <- 0.25
median_linewidth <- 0.40

## Inset placement for the final 5.2 × 3.5 inch output
inset_width_frac <- 0.408  # 20% reduction from 0.51
inset_right_nudge_frac <- 0.06  # move inset further right in x-range units
inset_ymin       <- 0.065  # 1.5× taller inset, centered at y = 0.50
inset_ymax       <- 0.935  # 1.5× taller inset, centered at y = 0.50
inset_top_pad    <- 0.35   # extra y-axis headroom inside inset to prevent star clipping

## ---------------------------
## 1) Helper functions
## ---------------------------
drop_bad_colnames <- function(df) {
  bad <- is.na(colnames(df)) | colnames(df) == ""
  if (any(bad)) df <- df[, !bad, drop = FALSE]
  df
}

drop_index_like_cols <- function(df) {
  idx_candidates <- c("x", "unnamed: 0", "index", "idx")
  keep <- !(tolower(colnames(df)) %in% idx_candidates)
  df[, keep, drop = FALSE]
}

prep_deseq <- function(path, region_tag = c("ctx", "hip")) {
  region_tag <- match.arg(region_tag)
  
  x <- suppressMessages(readr::read_csv(path, show_col_types = FALSE))
  x <- as.data.frame(x, check.names = FALSE)
  x <- drop_bad_colnames(x)
  x <- drop_index_like_cols(x)
  
  colnames(x) <- tolower(colnames(x))
  
  required <- c("gene", "basemean", "log2foldchange", "padj")
  missing_required <- setdiff(required, colnames(x))
  
  if (length(missing_required) > 0) {
    stop(
      "Missing required columns in ", basename(path), ":\n",
      paste(missing_required, collapse = ", "),
      "\n\nAvailable columns:\n",
      paste(colnames(x), collapse = ", ")
    )
  }
  
  x_cleaned <- x %>%
    filter(!is.na(gene), gene != "") %>%
    mutate(
      gene = trimws(as.character(gene)),
      basemean = suppressWarnings(as.numeric(basemean)),
      log2foldchange = suppressWarnings(as.numeric(log2foldchange)),
      padj = suppressWarnings(as.numeric(padj))
    ) %>%
    arrange(is.na(padj), padj) %>%
    distinct(gene, .keep_all = TRUE)
  
  colnames(x_cleaned)[colnames(x_cleaned) == "basemean"]      <- paste0("basemean_", region_tag)
  colnames(x_cleaned)[colnames(x_cleaned) == "log2foldchange"] <- paste0("log2fc_", region_tag)
  colnames(x_cleaned)[colnames(x_cleaned) == "padj"]           <- paste0("padj_", region_tag)
  
  return(x_cleaned)
}

p_to_star <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("***")
  if (p < 0.01)  return("**")
  if (p < 0.05)  return("*")
  return("ns")
}

sem <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) <= 1) return(NA_real_)
  sd(x) / sqrt(length(x))
}

safe_name <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_$", "", x)
  x
}

## ---------------------------
## 2) Load CTX + HIP DESeq2 tables
## ---------------------------
ctx <- prep_deseq(ctx_file, "ctx")
hip <- prep_deseq(hip_file, "hip")

## ---------------------------
## 3) Define CTX-HIP concordant Co-down genes
## ---------------------------
m <- inner_join(ctx, hip, by = "gene") %>%
  mutate(
    pass_basemean = basemean_ctx >= baseMean_cut & basemean_hip >= baseMean_cut,
    shared_de = !is.na(padj_ctx) & !is.na(padj_hip) & padj_ctx < alpha_padj & padj_hip < alpha_padj,
    quadrant = case_when(
      log2fc_ctx < 0 & log2fc_hip < 0 ~ "Co-Down",
      log2fc_ctx > 0 & log2fc_hip > 0 ~ "Co-Up",
      TRUE ~ "Other"
    )
  )

m_filt <- m %>%
  filter(pass_basemean) %>%
  mutate(
    grp = if_else(shared_de & quadrant == "Co-Down", "Co-Down", "Others")
  )

co_down_all <- m_filt %>%
  filter(grp == "Co-Down") %>%
  pull(gene) %>%
  unique()

cat("\n==================================================\n")
cat("CTX-HIP Co-down gene set summary\n")
cat("==================================================\n")
cat("Joint CTX-HIP baseMean-filtered universe: ", nrow(m_filt), "\n")
cat("dCKO-down: ", length(co_down_all), "\n")

## ---------------------------
## 4) Load ActD profile table
## ---------------------------
iv <- read_excel(actd_profile)

required_actd_cols <- c("Gene", "BaseMean", "HL_FL", "HL_KO", "HL_L2FC")
missing_actd_cols <- setdiff(required_actd_cols, colnames(iv))

if (length(missing_actd_cols) > 0) {
  stop(
    "Missing required columns in ActD profile:\n",
    paste(missing_actd_cols, collapse = ", "),
    "\n\nAvailable columns:\n",
    paste(colnames(iv), collapse = ", ")
  )
}

iv2 <- iv %>%
  mutate(
    Gene     = trimws(as.character(Gene)),
    BaseMean = suppressWarnings(as.numeric(BaseMean)),
    HL_FL    = suppressWarnings(as.numeric(HL_FL)),
    HL_KO    = suppressWarnings(as.numeric(HL_KO)),
    HL_L2FC  = suppressWarnings(as.numeric(HL_L2FC))
  )

## ---------------------------
## 5) Universe filter
## ---------------------------
iv_filter_base <- iv2 %>%
  filter(
    !is.na(Gene), Gene != "",
    !is.na(BaseMean), BaseMean >= baseMean_cut,
    !is.na(HL_FL),
    !is.na(HL_KO),
    !is.na(HL_L2FC)
  )

iv_univ <- iv_filter_base %>%
  filter(
    HL_FL >= hl_min, HL_FL <= hl_max,
    HL_KO >= hl_min, HL_KO <= hl_max
  ) %>%
  distinct(Gene, .keep_all = TRUE)

cat("\n==================================================\n")
cat("ActD profile universe summary\n")
cat("==================================================\n")
cat("Filter logic:\n")
cat("  1) Gene is non-empty\n")
cat("  2) BaseMean >= ", baseMean_cut, "\n", sep = "")
cat("  3) HL_FL, HL_KO, and HL_L2FC are non-NA\n")
cat("  4) HL_FL and HL_KO are both within the FL-derived empirical 2.5–97.5 percentile range\n")
cat("HL QC range: [", hl_min, ", ", hl_max, "]\n", sep = "")
cat("Before HL range filter: ", nrow(iv_filter_base), "\n")
cat("After HL range filter: ", nrow(iv_univ), "\n")

## ---------------------------
## 6) Define analysis sets
## ---------------------------
analysis_sets <- list("dCKO-down" = co_down_all)

## ---------------------------
## 7) Build plot table
## ---------------------------
make_plot_df <- function(set_name, set_genes) {
  set_genes <- unique(trimws(as.character(set_genes)))
  target_n_in_actd <- sum(iv_univ$Gene %in% set_genes)
  
  iv_univ %>%
    mutate(
      Analysis    = paste0(set_name, " (n=", target_n_in_actd, ")"),
      TargetLabel = set_name,
      TargetGroup = set_name,
      is_target   = Gene %in% set_genes,
      group       = if_else(is_target, set_name, "Others"),
      group       = factor(group, levels = c("Others", set_name))
    )
}

iv_plot_all <- imap_dfr(
  analysis_sets,
  ~ make_plot_df(set_name = .y, set_genes = .x)
)

## ---------------------------
## 8) Wilcoxon test + summary
## ---------------------------
wilcox_summary <- iv_plot_all %>%
  group_by(Analysis) %>%
  group_modify(~ {
    df <- .x
    p_val <- if (length(unique(df$group)) < 2) {
      NA_real_
    } else {
      wilcox.test(HL_L2FC ~ group, data = df, exact = FALSE)$p.value
    }
    tibble(p_value = p_val, significance = p_to_star(p_val))
  }) %>%
  ungroup()

group_summary <- iv_plot_all %>%
  group_by(Analysis, group) %>%
  summarise(
    n = n(),
    mean_HL_L2FC   = mean(HL_L2FC, na.rm = TRUE),
    SEM_HL_L2FC    = sem(HL_L2FC),
    median_HL_L2FC = median(HL_L2FC, na.rm = TRUE),
    .groups        = "drop"
  )

cat("\n==================================================\n")
cat("Wilcoxon test summary\n")
cat("==================================================\n")
print(wilcox_summary, n = Inf)

cat("\n==================================================\n")
cat("Group summary\n")
cat("==================================================\n")
print(group_summary, n = Inf)

## ---------------------------
## 9) Plot function
## ---------------------------
make_cdf_inset_plot <- function(plot_df) {
  analysis_label <- unique(plot_df$Analysis)
  target_group   <- unique(plot_df$TargetGroup)
  
  stopifnot(length(analysis_label) == 1)
  stopifnot(length(target_group) == 1)
  
  plot_df <- plot_df %>%
    mutate(
      group = as.character(group),
      group = factor(group, levels = c("Others", target_group))
    )
  
  stat_row <- wilcox_summary %>% filter(Analysis == analysis_label)
  star <- stat_row$significance[1]
  
  y_rng <- range(plot_df$HL_L2FC, na.rm = TRUE)
  y_span <- diff(y_rng)
  if (!is.finite(y_span) || y_span == 0) {
    y_span <- 1
  }

  ## Put the star above the data, but keep additional upper headroom
  ## so that the star itself is not clipped inside the inset panel.
  y_star <- max(plot_df$HL_L2FC, na.rm = TRUE) + 0.10 * y_span
  y_top  <- max(plot_df$HL_L2FC, na.rm = TRUE) + inset_top_pad * y_span
  y_bottom <- min(plot_df$HL_L2FC, na.rm = TRUE) - 0.05 * y_span
  
  group_counts <- plot_df %>%
    group_by(group) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(label = paste0(as.character(group), "\n(n=", n, ")"))
  
  x_labels <- setNames(group_counts$label, as.character(group_counts$group))
  
  p_inset <- ggplot(plot_df, aes(x = group, y = HL_L2FC, fill = group)) +
    ## Layer 1: violin
    geom_violin(
      width = 0.95,
      alpha = 0.3,
      color = NA,
      trim = TRUE
    ) +
    ## Layer 2: box body, with default median hidden
    geom_boxplot(
      width = box_width,
      outlier.shape = NA,
      linewidth = box_linewidth,
      fatten = 0,
      alpha = 1
    ) +
    ## Layer 3: individual points
    geom_point(
      position = position_jitter(width = 0, height = 0),
      size = point_size,
      alpha = point_alpha
    ) +
    ## Layer 4: median line, drawn last/top
    stat_summary(
      fun = median,
      geom = "crossbar",
      width = box_width,
      linewidth = median_linewidth,
      colour = median_color
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_star,
      label = star,
      size = star_text_size,
      fontface = "bold"
    ) +
    scale_x_discrete(labels = x_labels) +
    scale_fill_manual(
      values = c(
        "Others" = others_box_fill,
        setNames(target_color, target_group)
      )
    ) +
    labs(
      y = expression("Half-life (" * log[2] * "FC)")
    ) +
    coord_cartesian(ylim = c(y_bottom, y_top), clip = "off") +
    theme_classic(base_size = inset_base_size) +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = inset_axis_size),
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.y  = element_text(size = inset_axis_size),
      panel.background = element_rect(fill = "transparent", colour = NA),
      plot.background  = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      plot.margin  = margin(10, 4, 4, 4)
    )
  
  g_inset <- ggplotGrob(p_inset)

  x_rng <- range(plot_df$HL_L2FC, na.rm = TRUE)
  x_span <- diff(x_rng)
  if (!is.finite(x_span) || x_span == 0) x_span <- 1

  inset_xmax <- x_rng[2] + inset_right_nudge_frac * x_span
  inset_xmin <- inset_xmax - inset_width_frac * x_span

  p_cdf_base <- ggplot(plot_df, aes(x = HL_L2FC, color = group)) +
    stat_ecdf(linewidth = 1.1) +
    annotation_custom(
      grob = g_inset,
      xmin = inset_xmin,
      xmax = inset_xmax,
      ymin = inset_ymin,
      ymax = inset_ymax
    ) +
    scale_color_manual(
      values = c(
        "Others" = others_cdf_line,
        setNames(target_color, target_group)
      ),
      name = NULL
    ) +
    labs(
      title = NULL,
      x = expression("Half-life (" * log[2] * "FC)"),
      y = "Cumulative fraction"
    ) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = cdf_base_size) +
    theme(
      plot.title = element_blank(),
      legend.position = c(0.05, 1.0),
      legend.justification = c(0, 1),
      legend.background = element_blank(),
      legend.key = element_blank(),
      plot.margin = margin(12, 12, 12, 12)
    )

  cdf_box <- function() {
    print(p_cdf_base)
  }

  return(list(
    cdf = p_cdf_base,
    inset = p_inset,
    draw = cdf_box
  ))
}

## ---------------------------
## 10) Generate plots + preview before saving
## ---------------------------
plot_obj_list <- iv_plot_all %>%
  mutate(TargetLabel = as.character(TargetLabel)) %>%
  split(.$TargetLabel) %>%
  purrr::map(~ make_cdf_inset_plot(plot_df = .x))

p_dcko_down <- plot_obj_list[["dCKO-down"]]

cat("\n==================================================\n")
cat("Previewing CDF plot in RStudio Plots panel before saving.\n")
cat("Plot: Others vs dCKO-down\n")
cat("==================================================\n")

p_dcko_down$draw()

if (interactive()) {
  readline(prompt = "Plot previewed. Press [Enter] to start saving files.")
}

## ---------------------------
## 11) Save loop
## ---------------------------
base_dir <- r"(DATA_ROOT\source\FIgure 4)"
outdir   <- file.path(base_dir, "CDF_HL_L2FC_CoDown_vs_Others")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

save_sizes <- tibble(
  width = 5.2,
  height = 3.5
)

cat("Output size combinations: ", nrow(save_sizes), "\n", sep = "")
print(save_sizes)

for (plot_name in names(plot_obj_list)) {
  plot_name_safe <- safe_name(plot_name)
  draw_fun <- plot_obj_list[[plot_name]]$draw
  
  for (i in seq_len(nrow(save_sizes))) {
    w <- save_sizes$width[i]
    h <- save_sizes$height[i]
    base_name <- sprintf("cumulative_%s_w%.1f_h%.1f", plot_name_safe, w, h)

    svg_file <- file.path(outdir, paste0(base_name, ".svg"))
    svglite(svg_file, width = w, height = h)
    draw_fun()
    dev.off()

    png_file <- file.path(outdir, paste0(base_name, ".png"))
    png(png_file, width = w, height = h, units = "in", res = 600, bg = "transparent")
    draw_fun()
    dev.off()

    pdf_file <- file.path(outdir, paste0(base_name, ".pdf"))
    pdf(pdf_file, width = w, height = h)
    draw_fun()
    dev.off()
  }
}

cat("\n==================================================\n")
cat("[완료] CDF half-life log2FC analysis finished.\n")
cat("Input profile object name: actd_profile\n")
cat("Co-down genes were recalculated directly from CTX and HIP RNA-seq files.\n")
cat("Analysis: Others vs dCKO-down\n")
cat("HL QC range: FL-derived empirical 2.5–97.5 percentile [", hl_min, ", ", hl_max, "]\n", sep = "")
cat("Applied to both HL_FL and HL_KO because this analysis uses HL_L2FC.\n")
cat("Output size combinations: ", nrow(save_sizes), "\n", sep = "")
cat("Saved size: w=5.2, h=3.5 inches\n")
cat("Output folder: ", outdir, "\n", sep = "")
cat("==================================================\n")
