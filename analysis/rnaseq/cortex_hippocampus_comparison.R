############################################################
## CTX vs HIP sign concordance + Co-Down LFC Percentile Ranking (FIXED)
## - Vocabulary: Co-Up, Co-Down, Opposite, Non-significant
## - Fix 1: Z-order corrected (Non-significant points at bottom)
## - Fix 2: Column name matching error resolved (log2fc_ctx / log2fc_dg)
## - Fix 3: Solved encoding issue by converting all column names to clear English
## - Feature 1: Variable storage for p1 lists
## - Feature 2: Calculate Global, Mean, and Cumulative Group Percentile
## - Feature 3: Automatically export the detailed ranking table to CSV
## - Modified: Removed P2, Changed Export format to 4x4 inch PNG/PDF
############################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(binom)
  library(readr)
  library(tidyr)
})

## ---------------------------
## User inputs
## ---------------------------
ctx_file <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Cortex_RNA-seq_GRCm39.csv)"
dg_file  <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Hippocampus_RNA-seq_GRCm39.csv)"

alpha_padj   <- 0.05
baseMean_cut <- 10

scatter_xlim <- c(-3.5, 3.5)
scatter_ylim <- c(-3.5, 3.5)

# [수정] 요청하신 아웃풋 절대 경로 반영 (Raw string 처리)
outdir <- r"(DATA_ROOT\source\Figure 3\Cortex_Hippocampus_comparison)"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

## ---------------------------
## Helpers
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

prep_deseq <- function(path, region_tag = c("ctx", "dg")) {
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
      gene = as.character(gene),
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

print_compact_list <- function(gene_vector, label, var_name, max_show = 50) {
  cat(paste0("\n▶ ", label, " (총 ", length(gene_vector), "개 - '", var_name, "' 변수에 전량 저장됨):\n"))
  if (length(gene_vector) == 0) {
    cat("  (없음)\n")
  } else {
    show_part <- head(gene_vector, max_show)
    cat("  ", paste(show_part, collapse = ", "), "\n")
    if (length(gene_vector) > max_show) {
      cat("  ...외 ", length(gene_vector) - max_show, "개 생략\n")
    }
  }
}

## ---------------------------
## Load & merge
## ---------------------------
ctx <- prep_deseq(ctx_file, "ctx")
dg  <- prep_deseq(dg_file,  "dg")

# 전체 유전자 배경 대비 감소 강도 백분위 계산
ctx_ranked <- ctx %>% mutate(rank_pct_lfc_ctx = percent_rank(log2fc_ctx) * 100)
dg_ranked  <- dg  %>% mutate(rank_pct_lfc_dg  = percent_rank(log2fc_dg) * 100)

m <- inner_join(ctx_ranked, dg_ranked, by = "gene") %>%
  mutate(
    pass_basemean = (basemean_ctx >= baseMean_cut) & (basemean_dg >= baseMean_cut),
    
    shared_de = !is.na(padj_ctx) & !is.na(padj_dg) &
      (padj_ctx < alpha_padj) & (padj_dg < alpha_padj),
    
    quadrant = case_when(
      log2fc_ctx > 0 & log2fc_dg > 0 ~ "Co-Up",
      log2fc_ctx < 0 & log2fc_dg < 0 ~ "Co-Down",
      log2fc_ctx > 0 & log2fc_dg < 0 ~ "Opposite",
      log2fc_ctx < 0 & log2fc_dg > 0 ~ "Opposite",
      TRUE ~ "Other"
    )
  )

m_filt <- m %>%
  filter(pass_basemean) %>%
  mutate(
    rank_pct_lfc_ctx = percent_rank(log2fc_ctx) * 100,
    rank_pct_lfc_dg  = percent_rank(log2fc_dg) * 100
  )

## =========================================================
## [PART 1] Plot 1 데이터 정제 및 변수 저장
## =========================================================
m_plot_p1 <- m_filt %>%
  mutate(
    grp = case_when(
      shared_de & quadrant == "Co-Up"   ~ "Co-Up",
      shared_de & quadrant == "Co-Down" ~ "Co-Down",
      shared_de & quadrant == "Opposite" ~ "Opposite",
      TRUE                               ~ "Non-significant"
    )
  ) %>%
  mutate(grp = factor(grp, levels = c("Co-Down", "Co-Up", "Opposite", "Non-significant"))) %>%
  arrange(desc(grp))

co_up_genes   <- m_plot_p1 %>% filter(grp == "Co-Up")   %>% pull(gene)
co_down_genes <- m_plot_p1 %>% filter(grp == "Co-Down") %>% pull(gene)
opposite_genes   <- m_plot_p1 %>% filter(grp == "Opposite")         %>% pull(gene)
nonsig_genes     <- m_plot_p1 %>% filter(grp == "Non-significant") %>% pull(gene)

## =========================================================
## [RANK & CSV SAVE] 깔끔한 영문 컬럼명 및 종합 누적 백분율 지표 추가
## =========================================================
co_down_rank_summary <- m_plot_p1 %>%
  filter(grp == "Co-Down") %>%
  select(
    gene, 
    log2fc_ctx, log2fc_dg, 
    padj_ctx, padj_dg,
    global_pct_cortex = rank_pct_lfc_ctx, 
    global_pct_hippocampus = rank_pct_lfc_dg
  ) %>%
  # 양 조직 전체 백분위의 평균값 계산
  mutate(mean_global_pct = (global_pct_cortex + global_pct_hippocampus) / 2) %>%
  # 동반 감소 효율이 뛰어난 순서로 정렬
  arrange(mean_global_pct) %>%
  # 순위(rank)와 Co-Down 그룹 내 종합 누적 백분율(co_down_group_pct) 생성
  mutate(
    rank = row_number(),
    co_down_group_pct = (rank / n()) * 100
  ) %>%
  # 인코딩이 깨지지 않는 깔끔한 영문 기반 컬럼 구조로 배치
  select(rank, co_down_group_pct, gene, log2fc_ctx, log2fc_dg, mean_global_pct, global_pct_cortex, global_pct_hippocampus, padj_ctx, padj_dg)

# [수정] 지정된 아웃풋 디렉토리 경로에 CSV 파일 추출
csv_filepath <- file.path(outdir, "co_down_lfc_ranking_results.csv")
write.csv(co_down_rank_summary, csv_filepath, row.names = FALSE)


## =========================================================
## 콘솔 출력 섹션
## =========================================================
cat("\n==================================================\n")
cat(" [1] Plot 1 그룹별 유전자 개수 (전체 배경 데이터 기준)\n")
cat("==================================================\n")
print(table(m_plot_p1$grp))

cat("\n==================================================\n")
cat(" [2] Plot 1 유전자 리스트 요약 (Gene Lists - p1)\n")
cat("==================================================\n")
print_compact_list(co_down_genes,  "Co-Down",         "co_down_genes")
print_compact_list(co_up_genes,    "Co-Up",           "co_up_genes")
print_compact_list(opposite_genes, "Opposite",        "opposite_genes")
print_compact_list(nonsig_genes,   "Non-significant", "nonsig_genes")

# 수정된 영문 테이블 출력 예시
cat("\n==================================================\n")
cat(" ⭐️ [RANK SUMMARY] Co-Down Genes Percentile Rank Table (Top 15)\n")
cat("  - co_down_group_pct: Cumulative percentile within Co-Down group (Look for ~50.0% line)\n")
cat("==================================================\n")
print(head(co_down_rank_summary, 15), row.names = FALSE)
cat(paste0("\n👉 전체 랭킹 테이블은 안심 영문 컬럼명 스펙으로 '", csv_filepath, "' 파일에 저장되었습니다.\n"))


## =========================================================
## 시각화 - Plot 1 생성 및 저장 (PNG & PDF 동시 저장, 4x4 inch)
## =========================================================
label_genes_p1 <- m_plot_p1 %>%
  filter(grp == "Co-Down") %>%
  mutate(min_effect = pmin(abs(log2fc_ctx), abs(log2fc_dg))) %>%
  arrange(desc(min_effect)) %>%
  slice_head(n = 10)

p1 <- ggplot(m_plot_p1, aes(x = log2fc_ctx, y = log2fc_dg)) +
  geom_point(aes(color = grp), size = 0.8, alpha = 0.6) +
  
  ggrepel::geom_text_repel(
    data = label_genes_p1,
    aes(label = gene),
    size = 3,
    fontface = "italic",
    color = "black",
    box.padding = 0.5,
    point.padding = 0.1,
    max.overlaps = Inf,
    segment.color = "grey50",
    segment.size = 0.3
  ) +
  
  geom_abline(
    slope = 1, 
    intercept = 0, 
    linetype = "dashed", 
    color = "black", 
    linewidth = 0.3,   # 선 두께 슬림화 (점 크기 0.5에 대응)
    alpha = 0.4        # 선 투명도 40%로 흐리게 조절
  ) +
  coord_cartesian(xlim = scatter_xlim, ylim = scatter_ylim) +
  
  scale_color_manual(
    name = NULL, # [수정] 범례 타이틀 제거 (scale 내부 설정)
    values = c(
      "Co-Up"           = "#2B4C7E",
      "Co-Down"         = "#512888",
      "Opposite"        = "#F4A261",
      "Non-significant" = "#E0E0E0"
    ),
    drop = FALSE
  ) +
  
  labs(
    x = expression(log[2] * FC ~ "(Cortex)"),
    y = expression(log[2] * FC ~ "(Hippocampus)")
  ) + 
  
  theme_classic() +
  theme(
    legend.title      = element_blank(), # [수정] 범례 타이틀 완전 제거 보장
    legend.position   = "right",
    legend.background = element_blank()
  )

# [수정] 고해상도 PNG 파일 지정 경로에 저장 (4x4 inch, 300 DPI)
png_filepath <- file.path(outdir, "ctx_hip_comparison_scatter.png")
ggsave(filename = png_filepath, 
       plot = p1, 
       width = 3.5, 
       height = 2, 
       units = "in", 
       dpi = 300)

# [수정] 벡터 포맷 PDF 파일 지정 경로에 저장 (4x4 inch)
pdf_filepath <- file.path(outdir, "ctx_hip_comparison_scatter.pdf")
ggsave(filename = pdf_filepath, 
       plot = p1, 
       width = 3.5, 
       height = 2, 
       units = "in")

cat("\n==================================================\n")
cat("[완료] p2 세션 제거, 영문 스펙 컬럼 전환, CSV 파일 저장 및 범례 타이틀이 제거된 PNG/PDF 피겨 출리가 완벽히 완료되었습니다.\n")
cat("저장 폴더: ", outdir, "\n")
cat("==================================================\n")