  ############################################################
  ## Heatmap: final layout polish
  ## - x gene labels italic
  ## - only "Cre" italic on y label
  ## - 10-step palette
  ## - TRUE whitespace gap between 3 blocks (no extra cells/genes)
  ## - stars turn white when log2FC < -2.0 for better contrast
  ## - UPDATED for 3 conditions:
  ##   Cre / Inhibitor 3d / Inhibitor 5d
  ############################################################
  
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(ggtext)   # element_markdown
    library(tibble)
    library(svglite)
    library(readxl)
  })
  
  ## ---------------------------
  ## 1) Data: import from Excel
  ## ---------------------------
  excel_path <- "./RT-qPCR data.xlsx"   # 파일 경로 수정 가능
  sheet_name <- "Compiled"
  
  dat <- read_excel(excel_path, sheet = sheet_name) %>%
    mutate(
      Gene = as.character(Gene),
      Cre_Expression = as.numeric(Cre_Expression),
      Cre_pvalue = as.numeric(Cre_pvalue),
      Inhibitor_3d_Expression = as.numeric(Inhibitor_3d_Expression),
      Inhibitor_3d_pvalue = as.numeric(Inhibitor_3d_pvalue),
      Inhibitor_5d_Expression = as.numeric(Inhibitor_5d_Expression),
      Inhibitor_5d_pvalue = as.numeric(Inhibitor_5d_pvalue)
    )
  
  ## ---------------------------
  ## 2) Helper
  ## ---------------------------
  p_to_stars <- function(p) {
    if (is.na(p)) return("")
    if (p < 0.0001) return("****")
    if (p < 0.001)  return("***")
    if (p < 0.01)   return("**")
    if (p < 0.05)   return("*")
    return("ns")
  }
  
  ## ---------------------------
  ## 3) Gene order: 3 blocks
  ## ---------------------------
  special_first <- c("Tent4a", "Tent4b")
  special_last  <- c("Polr2a", "Tbp", "Ranbp1", "Tsc1")
  others <- setdiff(dat$Gene, c(special_first, special_last))
  
  gene_order <- c(special_first, sort(others), sort(special_last))
  
  ## ---------------------------
  ## 3.5) TRUE whitespace gaps via numeric x positions
  ## ---------------------------
  gap_size <- 0.2
  
  genes1 <- special_first
  genes2 <- sort(others)
  genes3 <- special_last
  
  xpos <- numeric(length(gene_order))
  xpos[1] <- 1
  
  if (length(gene_order) > 1) {
    steps_between <- c(
      rep(1, max(length(genes1) - 1, 0)),
      if (length(genes1) > 0 && length(genes2) > 0) 1 + gap_size else NULL,
      rep(1, max(length(genes2) - 1, 0)),
      if (length(genes2) > 0 && length(genes3) > 0) 1 + gap_size else NULL,
      rep(1, max(length(genes3) - 1, 0))
    )
    xpos[-1] <- 1 + cumsum(steps_between)
  }
  
  gene_pos <- tibble(
    Gene = gene_order,
    x = xpos
  )
  
  ## ---------------------------
  ## 4) Long format (stars only)
  ## ---------------------------
  cre_label  <- "<i>Cre</i>-infected"
  inh3_label <- "Inhibitor-treated (3-dpt)"
  inh5_label <- "Inhibitor-treated (5-dpt)"
  
  long <- dat %>%
    mutate(
      Cre_sig  = vapply(Cre_pvalue, p_to_stars, character(1)),
      Inh3_sig = vapply(Inhibitor_3d_pvalue, p_to_stars, character(1)),
      Inh5_sig = vapply(Inhibitor_5d_pvalue, p_to_stars, character(1))
    ) %>%
    pivot_longer(
      cols = c(Cre_Expression, Inhibitor_3d_Expression, Inhibitor_5d_Expression),
      names_to = "Group",
      values_to = "Expression"
    ) %>%
    mutate(
      Group = recode(
        Group,
        "Cre_Expression"          = cre_label,
        "Inhibitor_3d_Expression" = inh3_label,
        "Inhibitor_5d_Expression" = inh5_label
      ),
      sig = case_when(
        Group == cre_label  ~ Cre_sig,
        Group == inh3_label ~ Inh3_sig,
        Group == inh5_label ~ Inh5_sig,
        TRUE ~ ""
      ),
      log2FC = log2(Expression),
      Group = factor(Group, levels = c(inh5_label, inh3_label, cre_label)),
      sig = ifelse(is.na(Expression), "", sig),
      star_color = ifelse(!is.na(log2FC) & log2FC < -2.0, "white", "black")
    ) %>%
    left_join(gene_pos, by = "Gene") %>%
    mutate(
      y = as.numeric(Group)
    ) %>%
    select(Gene, Group, x, y, log2FC, sig, star_color)
  
  ## ---------------------------
  ## 5) Plot (TRUE whitespace gaps)
  ## ---------------------------
  p <- ggplot(long, aes(x = x, y = y)) +
    geom_tile(
      aes(fill = log2FC),
      color = "grey60",
      linewidth = 0.5,
      width = 1,
      height = 1
    ) +
    geom_text(
      aes(label = sig, color = star_color),
      size = 4,
      na.rm = TRUE
    ) +
    scale_color_identity() +
    scale_fill_gradientn(
      colors = c(
        "#440154", "#482878", "#3E4989", "#31688E", "#26828E",
        "#1F9E89", "#35B779", "#6CCE59", "#B4DE2C", "#FDE725"
      ),
      na.value = "white",
      name = expression(Log[2]*FC)
    ) +
    scale_x_continuous(
      breaks = gene_pos$x,
      labels = gene_pos$Gene,
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = c(1, 2, 3),
      labels = c(inh5_label, inh3_label, cre_label),
      expand = c(0, 0)
    ) +
    coord_fixed() +
    theme_void(base_size = 12) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        face = "italic",
        margin = margin(t = -15)
      ),
      axis.text.y = element_markdown(
        hjust = 1,
        margin = margin(r = 5)
      ),
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      axis.ticks.length = unit(2, "pt")
    )
  
  print(p)
  
  svglite("RT-qPCR_in_vitro_3groups.svg", width = 8.5, height = 2.6)
  print(p)
  dev.off()