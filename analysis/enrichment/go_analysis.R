suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(forcats)
  library(viridis)  # install.packages("viridis")
})

## ✅ 1. 입력 파일 리스트
infiles <- c(
  r"(DATA_ROOT/inputs/GO_rank150_30-500.csv)"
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
      neglog10q = -log10(pmax(q, 1e-300)), # 색상 매핑용 안전장치
      term_size = as.integer(term_size),
      k = as.numeric(intersection_size) / as.numeric(query_size) # Gene Ratio
    ) %>%
    filter(term_size >= min_term_size, term_size <= max_term_size) %>%
    filter(!is.na(q), !is.na(term_size), !is.na(k), !is.na(neglog10q))
  
  if (nrow(go) == 0) {
    warning(paste("조건에 맞는 데이터가 없음:", basename(infile)))
    next
  }
  
  ## ---------------------------
  ## Pick top N per group (동점자 정렬 논리 보완)
  ## ---------------------------
  top <- go %>%
    # 1순위: 원본 q값(오름차순), 2순위: Gene Ratio 크기(내림차순), 3순위: 이름 알파벳 순
    arrange(group, q, desc(k), term_name) %>%
    group_by(group) %>%
    slice_head(n = top_n_each) %>%
    ungroup()
  
  if (nrow(top) == 0) next
  
  ## ---------------------------
  ## Make y-axis: "category-wise blocks" (중복 라벨 버그 방지)
  ## ---------------------------
  top <- top %>%
    group_by(group) %>%
    arrange(q, desc(k), .by_group = TRUE) %>%
    mutate(rank_in_group = row_number()) %>%
    ungroup() %>%
    mutate(
      term_label = paste0(term_name, " (", term_id, ")"),
      # 다른 group 간 동일 GO term이 존재할 경우 축 꼬임 방지를 위한 고유 ID 조합
      uid = paste0(group, "_", term_id) 
    )
  
  top <- top %>%
    mutate(group = factor(group, levels = c("BP","CC","MF"))) %>%
    arrange(group, q, desc(k)) %>%
    # 고유 ID를 기준으로 y축 factor 순서(레벨) 결정
    mutate(uid = factor(uid, levels = rev(unique(uid))))
  
  ## 고유 ID와 실제 출력용 라벨 매칭 벡터 생성 (scale_y_discrete 매핑용)
  label_mapping <- setNames(top$term_label, top$uid)
  
  ## ---------------------------
  ## Plot
  ## ---------------------------
  p <- ggplot(top, aes(x = group, y = uid)) + # y축에 고유 ID 대입
    geom_point(aes(size = k, color = neglog10q), alpha = 0.95) +
    theme_classic(base_size = 12) +
    scale_color_viridis(
      name = expression(-log[10]("Q-value")),
      option = "viridis",
      direction = 1
    ) +
    scale_size_continuous(name = "Gene Ratio") +
    # 고유 ID 대신 실제 논문에 노출될 GO Term 라벨을 출력하도록 변환
    scale_y_discrete(labels = label_mapping) + 
    labs(
      title = NULL,
      x = NULL,
      y = NULL
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "plain"),
      axis.text.y = element_text(size = 10),
      axis.title.x = element_text(margin = margin(t = 8)),
      axis.title.y = element_text(margin = margin(r = 8)),
      legend.box = "vertical"
    )
  
  print(p)
  
  ## 각 CSV 파일 명칭 기반으로 PNG 파일 자동 저장
  outfile <- str_replace(infile, "\\.csv$", ".png")
  ggsave(outfile, plot = p, width = 8, height = 6, dpi = 300)
}
