############################################################
## Project: Disease Enrichment Analysis (Final Polish)
## Updated: Fix overlapping text/dots, Adjust height & point size
##          Compatible with new Enrichr file columns (Term, Adjusted P-value)
############################################################

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(stringr)
  library(forcats)
  library(viridis)
  library(purrr)
  library(extrafont)
  library(patchwork)
})

loadfonts(device = "win", quiet = TRUE)

infile <- "Disease_GO_co-downregulated_bin_quantile_50pct_-0.5_30-500.xlsx"
out_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))   # archive path 2026-10-23: write beside the script
if (!dir.exists(out_dir)) dir.create(out_dir)

sheet_names <- excel_sheets(infile)
top_n_terms <- 10

# 1. 데이터 로드 및 글로벌 스케일 계산 (새로운 컬럼 이름 반영)
all_data_list <- map(sheet_names, function(s) {
  read_excel(infile, sheet = s) %>%
    # 새로운 데이터 컬럼명(Term, Adjusted P-value)에 맞게 rename 변경
    rename(term_name = Term, q = `Adjusted P-value`, OR = `Odds Ratio`) %>%
    mutate(sheet = s, 
           neglog10q = -log10(pmax(as.numeric(q), 1e-300)),
           OR = as.numeric(OR)) %>%
    arrange(q) %>%
    head(top_n_terms)
})

combined_df <- bind_rows(all_data_list)
global_or_range <- range(combined_df$OR, na.rm = TRUE)
global_q_range <- range(combined_df$neglog10q, na.rm = TRUE)

# 2. 플랏 생성 함수
create_plot <- function(df, is_combined = FALSE) {
  
  if(is_combined) {
    # 통합 플랏: 시트 이름 포함 + 줄바꿈 폭 확대
    df <- df %>% mutate(term_label = fct_reorder(paste0("[", sheet, "] ", str_wrap(term_name, 50)), neglog10q))
    plot_title <- "Combined Disease Enrichment Analysis"
  } else {
    # 개별 플랏: 줄바꿈 폭 40으로 확대 (겹침 방지)
    df <- df %>% mutate(term_label = fct_reorder(str_wrap(term_name, width = 40), neglog10q))
    plot_title <- NULL
  }
  
  p <- ggplot(df, aes(x = sheet, y = term_label)) +
    geom_point(aes(size = OR, color = neglog10q), alpha = 0.8) +
    theme_bw(base_size = 16) + 
    scale_color_viridis(
      name = expression(-log[10]("Adj.P")),
      option = "magma", direction = -1, limits = global_q_range
    ) +
    scale_size_continuous(
      name = "Odds Ratio", 
      limits = global_or_range, 
      range = c(3, 8) # 점 크기를 축소하여 겹침 방지
    ) +
    labs(title = plot_title, x = NULL, y = NULL) +
    theme(
      text = element_text(family = "Arial"),
      plot.title = element_text(face = "bold", size = 18, hjust = 0.5),
      axis.text.x = element_text(face = "bold", size = 14, color = "black"),
      # 행간(lineheight)을 1.0으로 늘려 텍스트 겹침 방지
      axis.text.y = element_text(size = 12, color = "black", lineheight = 1.0), 
      panel.grid.major = element_line(color = "gray95"),
      aspect.ratio = 2.5/1 # 세로로 더 길게 조정
    )
  
  return(p)
}

# 3. 플랏 생성
individual_plots <- map(all_data_list, ~create_plot(.x, is_combined = FALSE))
combined_plot <- create_plot(combined_df, is_combined = TRUE) + theme(aspect.ratio = NULL)

# 4. 저장 (높이를 충분히 확보)
walk2(individual_plots, sheet_names, function(p, name) {
  clean_name <- str_replace_all(name, "[^[:alnum:]]", "_")
  # 세로 높이를 9인치로 늘림
  ggsave(file.path(out_dir, paste0("Dotplot_", clean_name, ".png")), p, width = 7, height = 9, dpi = 300)
  ggsave(file.path(out_dir, paste0("Dotplot_", clean_name, ".pdf")), p, width = 7, height = 9, device = cairo_pdf)
})

# 통합 패널 저장
ggsave(file.path(out_dir, "Combined_Disease_Enrichment.png"), combined_plot, width = 11, height = 16, dpi = 300)

# 갤러리 생성 (2x2 배치)
gallery <- wrap_plots(individual_plots, ncol = 2, guides = "collect") & 
  theme(text = element_text(family = "Arial"))

## 갤러리 저장 (PNG) - 요청하신 사이즈 유지
ggsave(file.path(out_dir, "Gallery_Disease_Enrichment_Fixed.png"), 
       gallery, width = 12, height = 8, dpi = 300)

## 갤러리 저장 (PDF) - 동일 사이즈로 추가
ggsave(file.path(out_dir, "Gallery_Disease_Enrichment_Fixed.pdf"), 
       gallery, width = 12, height = 8, device = cairo_pdf)

cat("\n✅ 새로운 컬럼 기준 및 설정하신 사이즈(12x8)로 PNG 및 PDF 저장이 완료되었습니다.\n")