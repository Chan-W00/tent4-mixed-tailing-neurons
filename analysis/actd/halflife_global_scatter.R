############################################################
## ActD global scatter
## x = L2FC
## y = HL_L2FC
##
## Input gene sets generated from CTX-HIP concordant Co-down genes:
##  - Co-down all vs Others
##  - Co-down rank top 100 vs Others
##
## Filters:
##  - BaseMean >= 10
##  - HL_FL and HL_KO within the FL-derived empirical 2.5–97.5% range
##  - FL-derived half-life range: [2.524, 60.240]
##
## Output:
##  - Square SVG + PNG files
##  - Saved into a new folder under current working directory
############################################################

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(svglite)
  library(grid)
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
## This range is calculated from HL_FL only.
## For HL_L2FC scatter, the same control-derived reliable range is applied to both HL_FL and HL_KO.
hl_min <- 2.524
hl_max <- 60.240

hl_lfc_cut <- 0.5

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
      shared_de & quadrant == "Co-Down" ~ "Co-Down",
      shared_de & quadrant == "Co-Up"   ~ "Co-Up",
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

write_csv(
  co_down_rank_summary,
  "co_down_lfc_ranking_results_recalculated_from_CTX_HIP.csv"
)

## ---------------------------
## 4) Label genes
## ---------------------------
label_genes <- c(
  "Clstn1","Ddn","Git1","Kctd13","Kifc2",
  "Ncdn","Pcsk1n","Ppp1r9b","Psd","Thra"
)

## ---------------------------
## 5) Load ActD profile table
## ---------------------------
iv <- read_excel(actd_profile)

## ---------------------------
## 6) Coerce types
## ---------------------------
iv2 <- iv %>%
  mutate(
    Gene     = trimws(as.character(Gene)),
    BaseMean = suppressWarnings(as.numeric(BaseMean)),
    HL_FL    = suppressWarnings(as.numeric(HL_FL)),
    HL_KO    = suppressWarnings(as.numeric(HL_KO)),
    L2FC     = suppressWarnings(as.numeric(L2FC)),
    HL_L2FC  = suppressWarnings(as.numeric(HL_L2FC))
  )

## ---------------------------
## 7) Universe filter
## ---------------------------
iv_univ <- iv2 %>%
  filter(
    !is.na(Gene), Gene != "",
    !is.na(BaseMean), BaseMean >= baseMean_cut,
    !is.na(HL_FL), HL_FL >= hl_min, HL_FL <= hl_max,
    !is.na(HL_KO), HL_KO >= hl_min, HL_KO <= hl_max,
    !is.na(L2FC), !is.na(HL_L2FC)
  )

cat("\n==================================================\n")
cat("ActD profile universe summary\n")
cat("==================================================\n")
cat("ActD universe genes: ", nrow(iv_univ), "\n")
cat("Half-life QC range source: HL_FL empirical 2.5–97.5 percentile\n")
cat("Applied half-life range: [", hl_min, ", ", hl_max, "]\n", sep = "")
cat("Applied to: HL_FL and HL_KO, because the scatter uses HL_L2FC\n")

## ---------------------------
## 8) Define analysis sets
## ---------------------------
analysis_sets <- list(
  "Co-down all" = co_down_all,
  "Co-down rank top 100" = co_down_rank100
)

## ---------------------------
## 9) Build plot table for each analysis
## ---------------------------
make_plot_df <- function(set_name, set_genes) {
  
  set_genes <- unique(trimws(as.character(set_genes)))
  target_n_in_actd <- sum(iv_univ$Gene %in% set_genes)
  
  iv_univ %>%
    mutate(
      Analysis = paste0(set_name, " (n=", target_n_in_actd, ")"),
      TargetLabel = set_name,
      is_target = Gene %in% set_genes,
      comparison_group = if_else(is_target, set_name, "Others"),
      region = case_when(
        is_target ~ set_name,
        HL_L2FC >=  hl_lfc_cut ~ "Stabilized",
        HL_L2FC <= -hl_lfc_cut ~ "Destabilized",
        TRUE ~ "NS"
      )
    )
}

iv_plot_all <- imap_dfr(
  analysis_sets,
  ~ make_plot_df(set_name = .y, set_genes = .x)
)

## ---------------------------
## 10) Print target vs Others summary
## ---------------------------
comparison_summary <- iv_plot_all %>%
  group_by(Analysis, comparison_group) %>%
  summarise(
    n = n(),
    mean_L2FC = mean(L2FC, na.rm = TRUE),
    median_L2FC = median(L2FC, na.rm = TRUE),
    mean_HL_L2FC = mean(HL_L2FC, na.rm = TRUE),
    median_HL_L2FC = median(HL_L2FC, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n==================================================\n")
cat("Target vs Others summary\n")
cat("==================================================\n")
print(comparison_summary, n = Inf)

cat("\n==================================================\n")
cat("Region count summary\n")
cat("==================================================\n")
print(table(iv_plot_all$Analysis, iv_plot_all$region))

## ---------------------------
## 11) Plot function
## ---------------------------
make_scatter_plot <- function(plot_df) {
  
  target_label <- unique(plot_df$TargetLabel)
  stopifnot(length(target_label) == 1)
  
  plot_df <- plot_df %>%
    mutate(
      region = factor(
        region,
        levels = c("NS", "Stabilized", "Destabilized", target_label)
      )
    )
  
  p_scatter <- ggplot(plot_df, aes(x = L2FC, y = HL_L2FC)) +
    geom_point(
      data = subset(plot_df, region == "NS"),
      aes(color = region),
      size = 1,
      alpha = 0.25
    ) +
    geom_point(
      data = subset(plot_df, region %in% c("Stabilized", "Destabilized")),
      aes(color = region),
      size = 1,
      alpha = 0.5
    ) +
    geom_point(
      data = subset(plot_df, region == target_label),
      aes(color = region),
      size = 1,
      alpha = 0.5
    ) +
    geom_hline(
      yintercept = c(-hl_lfc_cut, hl_lfc_cut),
      linetype = "dashed",
      linewidth = 0.45
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.45,
      color = "gray"
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.45,
      color = "gray"
    ) +
    geom_label_repel(
      data = plot_df %>% filter(Gene %in% label_genes),
      aes(label = Gene),
      size = 4,
      fontface = "italic",
      seed = 123,
      fill = scales::alpha("white", 0.7),
      label.size = 0,
      box.padding = 1,
      point.padding = 0.1,
      label.padding = unit(0.10, "lines"),
      segment.color = "gray60",
      segment.size = 0.4,
      min.segment.length = 0,
      max.overlaps = Inf,
      max.iter = 10000
    ) +
    scale_color_manual(
      values = c(
        "NS" = "#E0E0E0",
        "Stabilized" = "#2C7BE5",
        "Destabilized" = "#F39C12",
        setNames("#7B2CBF", target_label)
      ),
      breaks = c("NS", "Stabilized", "Destabilized", target_label),
      name = NULL
    ) +
    guides(
      color = guide_legend(
        nrow = 2,
        byrow = TRUE,
        override.aes = list(size = 2.5, alpha = 1)
      )
    ) +
    labs(
      title = unique(plot_df$Analysis),
      x = expression("RNA level ("*Log[2]*"FC)"),
      y = expression("Half-life ("*Log[2]*"FC)")
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(size = 12, hjust = 0.5),
      legend.position = "bottom",
      legend.box.margin = margin(t = -10, l = 20),
      legend.text = element_text(size = 10),
      legend.key.size = unit(0.2, "cm"),
      plot.margin = margin(10, 10, 10, 10)
    )
  
  return(p_scatter)
}

## ---------------------------
## 12) Generate plots & Display
## ---------------------------
plot_list <- iv_plot_all %>%
  split(.$TargetLabel) %>%
  map(~ make_scatter_plot(plot_df = .x))

p_co_down_all     <- plot_list[["Co-down all"]]
p_co_down_rank100 <- plot_list[["Co-down rank top 100"]]

# RStudio 등에서 즉시 플롯을 확인할 수 있도록 명시적으로 화면 출력
cat("\n[출력] 기기에 플롯을 렌더링합니다...\n")
print(p_co_down_all)
print(p_co_down_rank100)

## ---------------------------
## 13) Save square versions
## ---------------------------
outdir <- file.path(getwd(), "ActD_Global_Scatter_CoDown_vs_Others_square")
dir.create(outdir, showWarnings = FALSE)

sizes <- c(3.5, 4.0, 4.5, 5.0, 5.5)

cat("\n[저장 시작] 다양한 크기로 SVG 및 PNG 파일을 저장합니다...\n")

for (plot_name in names(plot_list)) {
  
  p_scatter <- plot_list[[plot_name]]
  plot_name_safe <- safe_name(plot_name)
  
  cat(sprintf(" -> '%s' 그룹 플롯 생성 중...\n", plot_name))
  
  for (s in sizes) {
    
    ## SVG 저장 및 파일 경로 출력
    svg_file <- file.path(
      outdir,
      sprintf("ActD_Global_Scatter_%s_%0.1f.svg", plot_name_safe, s)
    )
    svglite(svg_file, width = s, height = s)
    print(p_scatter)
    dev.off()
    cat(sprintf("    Saved SVG: %s\n", basename(svg_file)))
    
    ## PNG 저장 및 파일 경로 출력
    png_file <- file.path(
      outdir,
      sprintf("ActD_Global_Scatter_%s_%0.1f.png", plot_name_safe, s)
    )
    png(png_file, width = s, height = s, units = "in", res = 300)
    print(p_scatter)
    dev.off()
    cat(sprintf("    Saved PNG: %s\n", basename(png_file)))
  }
}

## ---------------------------
## 13) Save square versions
## ---------------------------
outdir <- file.path(getwd(), "ActD_Global_Scatter_CoDown_vs_Others_square")
dir.create(outdir, showWarnings = FALSE)

sizes <- c(3.5, 4.0, 4.5, 5.0, 5.5)

for (plot_name in names(plot_list)) {
  
  p_scatter <- plot_list[[plot_name]]
  plot_name_safe <- safe_name(plot_name)
  
  for (s in sizes) {
    
    ## SVG
    svg_file <- file.path(
      outdir,
      sprintf("ActD_Global_Scatter_%s_%0.1f.svg", plot_name_safe, s)
    )
    svglite(svg_file, width = s, height = s)
    print(p_scatter)
    dev.off()
    
    ## PNG
    png_file <- file.path(
      outdir,
      sprintf("ActD_Global_Scatter_%s_%0.1f.png", plot_name_safe, s)
    )
    png(png_file, width = s, height = s, units = "in", res = 300)
    print(p_scatter)
    dev.off()
  }
}

cat("\n==================================================\n")
cat("[완료] ActD global scatter analysis finished.\n")
cat("Input profile object name: actd_profile\n")
cat("Co-down genes were recalculated directly from CTX and HIP RNA-seq files.\n")
cat("Analysis 1: Co-down all vs Others\n")
cat("Analysis 2: Co-down rank top 100 vs Others\n")
cat("Half-life QC range: HL_FL-derived empirical 2.5–97.5 percentile [", hl_min, ", ", hl_max, "]\n", sep = "")
cat("Applied to both HL_FL and HL_KO because the scatter uses HL_L2FC.\n")
cat("Output folder: ", outdir, "\n", sep = "")
cat("==================================================\n")