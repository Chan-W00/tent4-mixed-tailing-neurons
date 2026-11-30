############################################################
## RNA level (L2FC)
##  - dCKO-down vs Others (전체 Co-down 사용)
##  - Rank top 100 완전 제외 (Scenario A 적용 완료)
##
## Co-down genes are recalculated directly from CTX-HIP RNA-seq files.
##
## Filters:
##  - BaseMean >= 10
##  - HL_FL and HL_KO within FL-derived empirical 2.5–97.5% range
##  - FL-derived half-life range: [2.524, 60.240]
##  - L2FC non-NA
##
## Plot:
##  - y = L2FC
##  - Median Line Color = #00FF00 (Green), **가장 위 레이어**
##
## Output:
##  - SVG + PNG + PDF files
##  - Saved into a specific folder in Figure 4 directory
############################################################

suppressPackageStartupMessages({
  library(readxl)
  library(readr)
  library(dplyr)
  library(ggplot2)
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
hl_min <- 2.524
hl_max <- 60.240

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
## 3) Define CTX-HIP concordant Co-down genes & Exclude Top 100
## ---------------------------
ctx_ranked <- ctx %>% mutate(rank_pct_lfc_ctx = percent_rank(log2fc_ctx) * 100)
hip_ranked <- hip %>% mutate(rank_pct_lfc_hip = percent_rank(log2fc_hip) * 100)

m <- inner_join(ctx_ranked, hip_ranked, by = "gene") %>%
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

# 동반 감소 경향이 가장 극심한 상위 100개 유전자 추출
co_down_top100 <- m_filt %>%
  filter(grp == "Co-Down") %>%
  mutate(mean_global_pct = (rank_pct_lfc_ctx + rank_pct_lfc_hip) / 2) %>%
  arrange(mean_global_pct) %>%
  slice_head(n = 100) %>%
  pull(gene)

# Scenario A: Co-Down 그룹 전체 리스트에서 상위 100개 유전자를 완전히 제외
co_down_all <- m_filt %>%
  filter(grp == "Co-Down") %>%
  filter(!(gene %in% co_down_top100)) %>% 
  pull(gene) %>%
  unique()

cat("\n==================================================\n")
cat("CTX-HIP Co-down gene set summary (Excluding Top 100)\n")
cat("==================================================\n")
cat("Joint CTX-HIP baseMean-filtered universe: ", nrow(m_filt), "\n")
cat("Excluded Top 100 genes count: ", length(intersect(m_filt$gene, co_down_top100)), "\n")
cat("dCKO-down (Filtered Analysis Set): ", length(co_down_all), "\n")

## ---------------------------
## 4) Load ActD profile table
## ---------------------------
iv <- read_excel(actd_profile)

required_actd_cols <- c("Gene", "BaseMean", "HL_FL", "HL_KO", "L2FC")
missing_actd_cols <- setdiff(required_actd_cols, colnames(iv))

if (length(missing_actd_cols) > 0) {
  stop("Missing required columns in ActD profile:\n", paste(missing_actd_cols, collapse = ", "))
}

iv2 <- iv %>%
  mutate(
    Gene     = trimws(as.character(Gene)),
    BaseMean = suppressWarnings(as.numeric(BaseMean)),
    HL_FL    = suppressWarnings(as.numeric(HL_FL)),
    HL_KO    = suppressWarnings(as.numeric(HL_KO)),
    L2FC     = suppressWarnings(as.numeric(L2FC))
  )

## ---------------------------
## 5) Universe filter
## ---------------------------
iv_filter_base <- iv2 %>%
  filter(
    !is.na(Gene), Gene != "",
    !is.na(BaseMean), BaseMean >= baseMean_cut,
    !is.na(HL_FL), !is.na(HL_KO), !is.na(L2FC)
  )

iv_univ <- iv_filter_base %>%
  filter(
    HL_FL >= hl_min, HL_FL <= hl_max,
    HL_KO >= hl_min, HL_KO <= hl_max
  ) %>%
  distinct(Gene, .keep_all = TRUE)

## ---------------------------
## 6) Define analysis sets
## ---------------------------
analysis_sets <- list("dCKO-down" = co_down_all)

## ---------------------------
## 7) Build plot table
## ---------------------------
make_plot_df <- function(set_name, set_genes) {
  set_genes <- unique(trimws(as.character(set_genes)))
  # [교정 완료] %in% 오타 수정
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

iv_plot_all <- imap_dfr(analysis_sets, ~ make_plot_df(set_name = .y, set_genes = .x))

## ---------------------------
## 8) Wilcoxon test + summary
## ---------------------------
wilcox_summary <- iv_plot_all %>%
  group_by(Analysis) %>%
  group_modify(~ {
    df <- .x
    p_val <- if (length(unique(df$group)) < 2) NA_real_ else wilcox.test(L2FC ~ group, data = df, exact = FALSE)$p.value
    tibble(p_value = p_val, significance = p_to_star(p_val))
  }) %>%
  ungroup()

group_summary <- iv_plot_all %>%
  group_by(Analysis, group) %>%
  summarise(
    n = n(),
    mean_L2FC   = mean(L2FC, na.rm = TRUE),
    SEM_L2FC    = sem(L2FC),
    median_L2FC = median(L2FC, na.rm = TRUE),
    .groups     = "drop"
  )

print(wilcox_summary)
print(group_summary)

## ---------------------------
## 9) Plot function (최고 상단 미디안 레이어 구성)
## ---------------------------
make_l2fc_plot <- function(plot_df) {
  analysis_label <- unique(plot_df$Analysis)
  target_group   <- unique(plot_df$TargetGroup)
  
  stat_row <- wilcox_summary %>% filter(Analysis == analysis_label)
  star     <- stat_row$significance[1]
  
  y_rng  <- range(plot_df$L2FC, na.rm = TRUE)
  y_star <- max(plot_df$L2FC, na.rm = TRUE) + 0.10 * diff(y_rng)
  
  group_counts <- plot_df %>%
    group_by(group) %>%
    summarise(n = n(), .groups = "drop") %>%
    mutate(label = paste0(as.character(group), "\n(n=", n, ")"))
  
  x_labels <- setNames(group_counts$label, as.character(group_counts$group))
  
  ggplot(plot_df, aes(x = group, y = L2FC, fill = group)) +
    geom_violin(width = 0.95, alpha = 0.3, color = NA, trim = TRUE) +
    geom_boxplot(width = 0.25, outlier.shape = NA, linewidth = 0.25, fatten = 0, alpha = 1) +
    geom_point(position = position_jitter(width = 0, height = 0), size = 0.28, alpha = 0.2) +
    stat_summary(fun = median, geom = "crossbar", width = 0.25, linewidth = 0.4, colour = "#00ff00") +
    
    annotate("text", x = 1.5, y = y_star, label = star, size = 6, fontface = "bold") +
    scale_x_discrete(labels = x_labels) +
    scale_fill_manual(values = c("Others" = "#E0E0E0", setNames("#512888", target_group))) +
    labs(title = NULL, x = NULL, y = expression("RNA level (" * log[2] * "FC)")) +
    theme_classic(base_size = 14) +
    theme(
      legend.position = "none",
      axis.text.x      = element_text(size = 11),
      plot.margin      = margin(8, 8, 8, 8)
    )
}

## ---------------------------
## 10) Generate plots
## ---------------------------
plot_list <- iv_plot_all %>%
  mutate(TargetLabel = as.character(TargetLabel)) %>%
  split(.$TargetLabel) %>%
  purrr::map(~ make_l2fc_plot(plot_df = .x))

p_dcko_down <- plot_list[["dCKO-down"]]
print(p_dcko_down)

## ---------------------------
## 11) Save loop (지정하신 Figure 4 절대경로 반영)
## ---------------------------
base_dir <- r"(DATA_ROOT\source\FIgure 4)"
outdir   <- file.path(base_dir, "ActD_Global_RNA_level_CoDown_vs_Others")

if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

save_sizes <- data.frame(
  width  = c(2.0, 2.5, 3.0, 3.5),
  height = c(2.0, 2.5, 3.0, 3.5)
)

for (plot_name in names(plot_list)) {
  p_plot <- plot_list[[plot_name]]
  plot_name_safe <- safe_name(plot_name)
  
  for (i in seq_len(nrow(save_sizes))) {
    w <- save_sizes$width[i]
    # [교정 완료] := 대입 연산자 오타 수정
    h <- save_sizes$height[i]
    
    # SVG 저장
    svg_file <- file.path(outdir, sprintf("rna_level_%s_w%.1f_h%.1f.svg", plot_name_safe, w, h))
    svglite(svg_file, width = w, height = h)
    print(p_plot)
    dev.off()
    
    # PNG 저장
    png_file <- file.path(outdir, sprintf("rna_level_%s_w%.1f_h%.1f.png", plot_name_safe, w, h))
    png(png_file, width = w, height = h, units = "in", res = 300)
    print(p_plot)
    dev.off()
    
    # PDF 저장
    pdf_file <- file.path(outdir, sprintf("rna_level_%s_w%.1f_h%.1f.pdf", plot_name_safe, w, h))
    pdf(pdf_file, width = w, height = h)
    print(p_plot)
    dev.off()
  }
}

cat("\n==================================================\n")
cat("[완료] Top 100이 완벽히 제거되고, 구문 오류 검수가 완료된 RNA level 분석이 종료되었습니다.\n")
cat("Output folder: ", outdir, "\n", sep = "")
cat("==================================================\n")