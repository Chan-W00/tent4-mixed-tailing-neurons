############################################################
## In vitro TENT4A/B-regulated half-life analysis
## CDF plots with inset boxplots
##
## Input gene sets generated directly from CTX-HIP concordant Co-down genes:
##  - Co-down all vs Others
##  - Co-down rank top 100 vs Others
##
## Filters:
##  - BaseMean >= 10
##  - HL_FL and HL_KO within FL-derived empirical 2.5–97.5% range
##  - FL-derived half-life range: [2.524, 60.240]
##  - HL_L2FC non-NA
##
## Output:
##  - SVG, PNG, PDF files
##  - Saved into a new folder in current working directory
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
actd_profile <- r"(DATA_ROOT/inputs/In vitro.xlsx)"

hip_file <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Hippocampus_RNA-seq_GRCm39.csv)"

ctx_file <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Cortex_RNA-seq_GRCm39.csv)"

alpha_padj   <- 0.05
baseMean_cut <- 10

## FL-derived empirical 2.5–97.5 percentile range
## Defined from HL_FL, then applied to both HL_FL and HL_KO
hl_min <- 2.524
hl_max <- 60.240

rank_top_n <- 100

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
  
  colnames(x_cleaned)[colnames(x_cleaned) == "basemean"]       <- paste0("basemean_", region_tag)
  colnames(x_cleaned)[colnames(x_cleaned) == "log2foldchange"] <- paste0("log2fc_", region_tag)
  colnames(x_cleaned)[colnames(x_cleaned) == "padj"]           <- paste0("padj_", region_tag)
  
  return(x_cleaned)
}

p_to_star <- function(p) {
  if (is.na(p)) {
    return("")
  } else if (p < 0.001) {
    return("***")
  } else if (p < 0.01) {
    return("**")
  } else if (p < 0.05) {
    return("*")
  } else {
    return("ns")
  }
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
    
    shared_de = !is.na(padj_ctx) & !is.na(padj_hip) &
      padj_ctx < alpha_padj & padj_hip < alpha_padj,
    
    quadrant = case_when(
      log2fc_ctx > 0 & log2fc_hip > 0 ~ "Co-Up",
      log2fc_ctx < 0 & log2fc_hip < 0 ~ "Co-Down",
      log2fc_ctx > 0 & log2fc_hip < 0 ~ "Opposite",
      log2fc_ctx < 0 & log2fc_hip > 0 ~ "Opposite",
      TRUE ~ "Other"
    )
  )

m_filt <- m %>%
  filter(pass_basemean) %>%
  mutate(
    rank_pct_lfc_ctx = percent_rank(log2fc_ctx) * 100,
    rank_pct_lfc_hip = percent_rank(log2fc_hip) * 100,
    mean_global_pct  = (rank_pct_lfc_ctx + rank_pct_lfc_hip) / 2,
    
    grp = case_when(
      shared_de & quadrant == "Co-Down"  ~ "Co-Down",
      shared_de & quadrant == "Co-Up"    ~ "Co-Up",
      shared_de & quadrant == "Opposite" ~ "Opposite",
      TRUE ~ "Non-significant"
    )
  )

co_down_rank_summary <- m_filt %>%
  filter(grp == "Co-Down") %>%
  select(
    gene,
    log2fc_ctx, log2fc_hip,
    padj_ctx, padj_hip,
    global_pct_cortex = rank_pct_lfc_ctx,
    global_pct_hippocampus = rank_pct_lfc_hip,
    mean_global_pct
  ) %>%
  arrange(mean_global_pct) %>%
  mutate(
    rank = row_number(),
    co_down_group_pct = (rank / n()) * 100
  ) %>%
  select(
    rank, co_down_group_pct, gene,
    log2fc_ctx, log2fc_hip,
    mean_global_pct,
    global_pct_cortex, global_pct_hippocampus,
    padj_ctx, padj_hip
  )

co_down_all <- co_down_rank_summary %>%
  pull(gene) %>%
  unique()

co_down_rank100 <- co_down_rank_summary %>%
  filter(rank <= rank_top_n) %>%
  pull(gene) %>%
  unique()

cat("\n==================================================\n")
cat("CTX-HIP Co-down gene set summary\n")
cat("==================================================\n")
cat("Joint CTX-HIP baseMean-filtered universe: ", nrow(m_filt), "\n")
cat("Co-down all: ", length(co_down_all), "\n")
cat("Co-down rank top ", rank_top_n, ": ", length(co_down_rank100), "\n", sep = "")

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
analysis_sets <- list(
  co_down_all,
  co_down_rank100
)

names(analysis_sets) <- c(
  "Co-down all",
  paste0("Co-down rank top ", rank_top_n)
)

## ---------------------------
## 7) Build plot table
## ---------------------------
make_plot_df <- function(set_name, set_genes) {
  
  set_genes <- unique(trimws(as.character(set_genes)))
  target_n_in_actd <- sum(iv_univ$Gene %in% set_genes)
  
  target_group <- ifelse(
    set_name == "Co-down all",
    "Co-down all",
    paste0("Rank top ", rank_top_n)
  )
  
  iv_univ %>%
    mutate(
      Analysis = paste0(set_name, " (n=", target_n_in_actd, ")"),
      TargetLabel = set_name,
      TargetGroup = target_group,
      is_target = Gene %in% set_genes,
      group = if_else(is_target, target_group, "Others"),
      group = factor(group, levels = c("Others", target_group))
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
    
    tibble(
      p_value = p_val,
      significance = p_to_star(p_val)
    )
  }) %>%
  ungroup()

group_summary <- iv_plot_all %>%
  group_by(Analysis, group) %>%
  summarise(
    n = n(),
    mean_HL_L2FC = mean(HL_L2FC, na.rm = TRUE),
    SEM_HL_L2FC = sem(HL_L2FC),
    median_HL_L2FC = median(HL_L2FC, na.rm = TRUE),
    .groups = "drop"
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
  target_group <- unique(plot_df$TargetGroup)
  
  stopifnot(length(analysis_label) == 1)
  stopifnot(length(target_group) == 1)
  
  plot_df <- plot_df %>%
    mutate(
      group = as.character(group),
      group = factor(group, levels = c("Others", target_group))
    )
  
  stat_row <- wilcox_summary %>%
    filter(Analysis == analysis_label)
  
  star <- stat_row$significance[1]
  
  y_star <- max(plot_df$HL_L2FC, na.rm = TRUE) * 1.1
  
  p_inset <- ggplot(plot_df, aes(x = group, y = HL_L2FC, fill = group)) +
    geom_boxplot(
      width = 0.6,
      outlier.shape = NA,
      linewidth = 0.3
    ) +
    geom_point(
      position = position_jitter(width = 0, height = 0),
      size = 0.9,
      alpha = 0.25
    ) +
    annotate(
      "text",
      x = 1.5,
      y = y_star,
      label = star,
      size = 4.2,
      fontface = "bold"
    ) +
    scale_fill_manual(
      values = c(
        "Others" = "#E0E0E0",
        setNames("#7B2CBF", target_group)
      )
    ) +
    labs(
      y = expression("Half-life (" * Log[2] * "FC)")
    ) +
    theme_classic(base_size = 9) +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 8),
      axis.text.x = element_text(size = 8),
      axis.text.y = element_text(size = 8)
    )
  
  g_inset <- ggplotGrob(p_inset)
  
  p_cdf_base <- ggplot(plot_df, aes(x = HL_L2FC, color = group)) +
    stat_ecdf(linewidth = 1.1) +
    scale_color_manual(
      values = c(
        "Others" = "#BDBDBD",
        setNames("#7B2CBF", target_group)
      ),
      name = NULL
    ) +
    labs(
      title = analysis_label,
      x = expression("Half-life (" * Log[2] * "FC)"),
      y = "Cumulative fraction"
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(size = 12, hjust = 0.5),
      legend.position = c(0.05, 0.9),
      legend.justification = c(0, 1),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
  
  cdf_box <- function() {
    grid.newpage()
    grid.draw(ggplotGrob(p_cdf_base))
    pushViewport(viewport(x = 0.75, y = 0.52, width = 0.32, height = 0.58))
    grid.draw(g_inset)
    popViewport()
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

p_co_down_all <- plot_obj_list[["Co-down all"]]
p_co_down_rank100 <- plot_obj_list[[paste0("Co-down rank top ", rank_top_n)]]

cat("\n==================================================\n")
cat("Previewing CDF plots in RStudio Plots panel before saving...\n")
cat("Plot 1: Co-down all vs Others\n")
cat("Plot 2: Co-down rank top ", rank_top_n, " vs Others\n", sep = "")
cat("==================================================\n")

## Preview Plot 1
p_co_down_all$draw()

if (interactive()) {
  readline(prompt = "Plot 1 previewed. Press [Enter] to preview Plot 2...")
}

## Preview Plot 2
p_co_down_rank100$draw()

if (interactive()) {
  readline(prompt = "Plot 2 previewed. Press [Enter] to start saving files...")
}

## ---------------------------
## 11) Save loop
## ---------------------------
outdir <- file.path(getwd(), "CDF_HL_L2FC_CoDown_vs_Others")
dir.create(outdir, showWarnings = FALSE)

size_range <- seq(3.0, 6.0, by = 0.5)

for (plot_name in names(plot_obj_list)) {
  
  plot_name_safe <- safe_name(plot_name)
  draw_fun <- plot_obj_list[[plot_name]]$draw
  
  for (w in size_range) {
    for (h in size_range) {
      
      base_name <- sprintf("cumulative_%s_w%.1f_h%.1f", plot_name_safe, w, h)
      
      svg_file <- file.path(outdir, paste0(base_name, ".svg"))
      svglite(svg_file, width = w, height = h)
      draw_fun()
      dev.off()
      
      png_file <- file.path(outdir, paste0(base_name, ".png"))
      png(png_file, width = w, height = h, units = "in", res = 600)
      draw_fun()
      dev.off()
      
      pdf_file <- file.path(outdir, paste0(base_name, ".pdf"))
      pdf(pdf_file, width = w, height = h)
      draw_fun()
      dev.off()
    }
  }
}

cat("\n==================================================\n")
cat("[완료] CDF half-life L2FC analysis finished.\n")
cat("Input profile object name: actd_profile\n")
cat("Co-down genes were recalculated directly from CTX and HIP RNA-seq files.\n")
cat("Analysis 1: Co-down all vs Others\n")
cat("Analysis 2: Co-down rank top ", rank_top_n, " vs Others\n", sep = "")
cat("HL QC range: FL-derived empirical 2.5–97.5 percentile [", hl_min, ", ", hl_max, "]\n", sep = "")
cat("Applied to both HL_FL and HL_KO because this analysis uses HL_L2FC.\n")
cat("Output folder: ", outdir, "\n", sep = "")
cat("==================================================\n")