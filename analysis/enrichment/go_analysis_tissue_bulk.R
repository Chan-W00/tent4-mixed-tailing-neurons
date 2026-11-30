suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(forcats)
  library(viridis)  # install.packages("viridis")
  library(svglite)  # install.packages("svglite")
})

## ✅ 1. 입력 파일 리스트
infiles <- c(
  r"(DATA_ROOT\source\Figure 3\Tissue bulk RNA-seq GO analysis\GO_TENT4_8-week_Hippocampus_RNA-seq_GRCm39_-0.5_30-500.csv)"
)

## ✅ 2. 고정 파라미터
top_n_each    <- 5      # BP/CC/MF each top N terms

## ---------------------------
## 3. 전체 파일 반복 실행 (Loop)
## ---------------------------
for (infile in infiles) {
  
  ## 파일 이름에서 min_term_size와 max_term_size 조건을 자동으로 추출
  size_match <- str_match(basename(infile), "_(\\d+)-(\\d+)\\.csv$")
  min_term_size <- as.numeric(size_match[1, 2])
  max_term_size <- as.numeric(size_match[1, 3])
  
  ## ---------------------------
  ## Load (skip metadata lines starting with '#')
  ## ---------------------------
  dat <- read_csv(
    infile,
    comment = "#",
    show_col_types = FALSE
  )
  
  ## ---------------------------
  ## Filter + select GO only
  ## ---------------------------
  go <- dat %>%
    filter(source %in% c("GO:BP","GO:CC","GO:MF")) %>%
    mutate(
      group = recode(source, `GO:BP`="BP", `GO:CC`="CC", `GO:MF`="MF"),
      q = as.numeric(adjusted_p_value),
      neglog10q = -log10(pmax(q, 1e-300)), 
      term_size = as.integer(term_size),
      k = as.numeric(intersection_size) / as.numeric(query_size) 
    ) %>%
    filter(term_size >= min_term_size, term_size <= max_term_size) %>%
    filter(!is.na(q), !is.na(term_size), !is.na(k), !is.na(neglog10q))
  
  if (nrow(go) == 0) {
    warning(paste("조건에 맞는 데이터가 없음:", basename(infile)))
    next
  }
  
  ## ---------------------------
  ## Pick top N per group 
  ## ---------------------------
  top <- go %>%
    arrange(group, q, desc(k), term_name) %>%
    group_by(group) %>%
    slice_head(n = top_n_each) %>%
    ungroup()
  
  if (nrow(top) == 0) next
  
  ## ---------------------------
  ## Make y-axis: "category-wise blocks"
  ## ---------------------------
  top <- top %>%
    group_by(group) %>%
    arrange(q, desc(k), .by_group = TRUE) %>%
    mutate(rank_in_group = row_number()) %>%
    ungroup() %>%
    mutate(
      ## 6x3.5 규격 최적화 자동 줄바꿈 (45자)
      wrapped_name = str_wrap(term_name, width = 45),
      term_label = paste0(wrapped_name, " (", term_id, ")"),
      uid = paste0(group, "_", term_id) 
    )
  
  top <- top %>%
    mutate(group = factor(group, levels = c("BP","CC","MF"))) %>%
    arrange(group, q, desc(k)) %>%
    mutate(uid = factor(uid, levels = rev(unique(uid))))
  
  label_mapping <- setNames(top$term_label, top$uid)
  
  ## ---------------------------
  ## Plot
  ## ---------------------------
  p <- ggplot(top, aes(x = group, y = uid)) + 
    geom_point(aes(size = k, color = neglog10q), alpha = 0.95) +
    theme_classic(base_size = 10) + 
    scale_color_viridis(
      name = expression(-log[10]("Q-value")),
      option = "viridis",
      direction = 1
    ) +
    scale_size_continuous(name = "Gene Ratio") +
    scale_y_discrete(labels = label_mapping) + 
    labs(
      title = NULL,
      x = NULL,
      y = NULL
    ) +
    ## 💡 레전드 순서 고정: color(Q-value)가 위(1번), size(Gene Ratio)가 아래(2번)
    guides(
      color = guide_colorbar(order = 1),
      size = guide_legend(order = 2)
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "plain"),
      ## 💡 안 겹치는 6x3.5 최적 폰트 사이즈 완벽 고정
      axis.text.y = element_text(size = 7.5, lineheight = 0.9), 
      axis.text.x = element_text(size = 9),
      axis.title.x = element_text(margin = margin(t = 5)),
      axis.title.y = element_text(margin = margin(r = 5)),
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 7.5),
      legend.box = "vertical",
      legend.spacing.y = unit(0.2, "cm") # 두 범례 사이의 간격 살짝 조정
    )
  
  print(p)
  
  ## ---------------------------
  ## Save Results (가로 6, 세로 3.5 고정)
  ## ---------------------------
  outfile_png <- str_replace(infile, "\\.csv$", ".png")
  ggsave(outfile_png, plot = p, width = 6, height = 3.5, dpi = 300)
  
  outfile_pdf <- str_replace(infile, "\\.csv$", ".pdf")
  ggsave(outfile_pdf, plot = p, width = 6, height = 3.5, device = "pdf")
  
  outfile_svg <- str_replace(infile, "\\.csv$", ".svg")
  ggsave(outfile_svg, plot = p, width = 6, height = 3.5, device = "svg")
}