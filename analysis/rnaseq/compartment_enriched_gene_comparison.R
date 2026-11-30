suppressPackageStartupMessages({
  library(tidyverse)
  library(viridis)
  library(svglite)
  library(ggh4x)
})

## ---------------------------
## Inputs
## ---------------------------
ctx_file <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Cortex_RNA-seq_GRCm39.csv)"

hip_file <- r"(DATA_ROOT\source\Figure 3\Brain tissue bulk RNA-seq\TENT4_8-week_Hippocampus_RNA-seq_GRCm39.csv)"

axon_file <- r"(DATA_ROOT\source\Figure 3\Previously_reported_compartment_specifically_enriched_gene_list.csv)"

alpha_padj   <- 0.05
baseMean_cut <- 10
font_size    <- 15
fdr_cutoff   <- 0.05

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
  colnames(x_cleaned)[colnames(x_cleaned) == "padj"]            <- paste0("padj_", region_tag)
  
  return(x_cleaned)
}

## ---------------------------
## 1) Load CTX + HIP DESeq2 tables
## ---------------------------
ctx <- prep_deseq(ctx_file, "ctx")
hip <- prep_deseq(hip_file, "hip")

## ---------------------------
## 2) Merge and define joint CTX-HIP universe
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
      shared_de & quadrant == "Co-Up"    ~ "Co-Up",
      shared_de & quadrant == "Co-Down"  ~ "Co-Down",
      shared_de & quadrant == "Opposite" ~ "Opposite",
      TRUE ~ "Non-significant"
    )
  )

universe_genes <- m_filt %>%
  pull(gene) %>%
  unique()

M <- length(universe_genes)

message("Joint CTX-HIP universe (M): ", M)
message("Co-Down genes: ", sum(m_filt$grp == "Co-Down"))
message("Co-Up genes: ", sum(m_filt$grp == "Co-Up"))

## ---------------------------
## 3) Make Co-Down and Co-Up ranking tables (저장 유지)
## ---------------------------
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
    group_pct = (rank / n()) * 100,
    Direction = "Co-Down"
  ) %>%
  select(
    Direction, rank, group_pct, gene,
    log2fc_ctx, log2fc_hip,
    mean_global_pct,
    global_pct_cortex, global_pct_hippocampus,
    padj_ctx, padj_hip
  )

co_up_rank_summary <- m_filt %>%
  filter(grp == "Co-Up") %>%
  select(
    gene,
    log2fc_ctx, log2fc_hip,
    padj_ctx, padj_hip,
    global_pct_cortex = rank_pct_lfc_ctx,
    global_pct_hippocampus = rank_pct_lfc_hip,
    mean_global_pct
  ) %>%
  arrange(desc(mean_global_pct)) %>%
  mutate(
    rank = row_number(),
    group_pct = (rank / n()) * 100,
    Direction = "Co-Up"
  ) %>%
  select(
    Direction, rank, group_pct, gene,
    log2fc_ctx, log2fc_hip,
    mean_global_pct,
    global_pct_cortex, global_pct_hippocampus,
    padj_ctx, padj_hip
  )

write_csv(
  co_down_rank_summary,
  "co_down_lfc_ranking_results_joint_CTX_HIP_all.csv"
)

write_csv(
  co_up_rank_summary,
  "co_up_lfc_ranking_results_joint_CTX_HIP_all.csv"
)

## ---------------------------
## 4) Use all Co-Down and all Co-Up input genes
## ---------------------------
input_down <- co_down_rank_summary %>%
  pull(gene) %>%
  unique()

input_up <- co_up_rank_summary %>%
  pull(gene) %>%
  unique()

input_down_in_universe <- intersect(input_down, universe_genes)
input_up_in_universe   <- intersect(input_up, universe_genes)

input_down_not_in_universe <- setdiff(input_down, universe_genes)
input_up_not_in_universe   <- setdiff(input_up, universe_genes)

## ---------------------------
## 5) Load axon gene lists
## ---------------------------
axon_df <- read_csv(axon_file, show_col_types = FALSE)

# 기존 파일 안의 'Down' 컬럼은 제외
cols_to_test <- colnames(axon_df)[tolower(colnames(axon_df)) != "down"]

## ---------------------------
## 6) Helper: enrichment test for each direction
## ---------------------------
run_overlap_enrichment <- function(input_genes, direction_label) {
  
  input_genes <- input_genes %>%
    as.character() %>%
    trimws() %>%
    unique()
  
  input_genes <- intersect(input_genes, universe_genes)
  K <- length(input_genes)
  
  message(direction_label, " input genes in universe (K): ", K)
  
  results <- tibble()
  overlap_gene_table <- tibble()
  
  for (col in cols_to_test) {
    
    axon_raw <- axon_df[[col]] %>%
      na.omit() %>%
      as.character() %>%
      trimws() %>%
      unique()
    
    axon_raw <- axon_raw[axon_raw != ""]
    
    axon_in_universe <- intersect(axon_raw, universe_genes)
    
    set_size <- length(axon_in_universe)
    overlap_genes <- intersect(input_genes, axon_in_universe)
    overlap <- length(overlap_genes)
    
    if (set_size == 0 || K == 0) {
      
      pval_hypergeom <- NA_real_
      pval_fisher    <- NA_real_
      odds_ratio     <- NA_real_
      
    } else {
      
      pval_hypergeom <- phyper(
        q = overlap - 1,
        m = K,
        n = M - K,
        k = set_size,
        lower.tail = FALSE
      )
      
      a <- overlap
      b <- K - overlap
      c <- set_size - overlap
      d <- M - K - set_size + overlap
      
      fisher_mat <- matrix(
        c(a, b, c, d),
        nrow = 2,
        byrow = TRUE,
        dimnames = list(
          Input = c("In_input", "Not_input"),
          AxonSet = c("In_axon_set", "Not_axon_set")
        )
      )
      
      fisher_res <- fisher.test(fisher_mat, alternative = "greater")
      
      pval_fisher <- fisher_res$p.value
      odds_ratio  <- unname(fisher_res$estimate)
    }
    
    results <- bind_rows(results, tibble(
      Direction           = direction_label,
      Column              = col,
      Overlap             = overlap,
      AxonSetSize         = set_size,
      AxonSetSizeRaw      = length(axon_raw),
      InputSize           = K,
      UniverseSize        = M,
      FractionOfInput     = ifelse(K > 0, overlap / K, NA_real_),
      FractionOfAxonSet   = ifelse(set_size > 0, overlap / set_size, NA_real_),
      OddsRatio           = odds_ratio,
      pval_hypergeom      = pval_hypergeom,
      pval_fisher         = pval_fisher
    ))
    
    if (overlap > 0) {
      overlap_gene_table <- bind_rows(
        overlap_gene_table,
        tibble(
          Direction = direction_label,
          Column    = col,
          Gene      = overlap_genes
        )
      )
    }
  }
  
  list(
    results = results,
    overlap_genes = overlap_gene_table
  )
}

## ---------------------------
## 7) Run Co-Down and Co-Up enrichment
## ---------------------------
down_enrich <- run_overlap_enrichment(input_down, "Co-Down")
up_enrich   <- run_overlap_enrichment(input_up,   "Co-Up")

results <- bind_rows(
  down_enrich$results,
  up_enrich$results
)

overlap_gene_table <- bind_rows(
  down_enrich$overlap_genes,
  up_enrich$overlap_genes
)

## ---------------------------
## 8) FDR correction
## ---------------------------
plot_df <- results %>%
  group_by(Direction) %>%
  mutate(
    FDR_hypergeom = p.adjust(pval_hypergeom, method = "BH"),
    FDR_fisher    = p.adjust(pval_fisher, method = "BH"),
    neglog10FDR   = -log10(pmax(FDR_hypergeom, .Machine$double.xmin))
  ) %>%
  ungroup() %>%
  filter(!is.na(FDR_hypergeom))

down_label <- paste0("Co-Down (n=", length(input_down_in_universe), ")")
up_label   <- paste0("Co-Up (n=", length(input_up_in_universe), ")")

plot_df <- plot_df %>%
  mutate(
    Direction = case_when(
      Direction == "Co-Down" ~ down_label,
      Direction == "Co-Up"   ~ up_label,
      TRUE ~ Direction
    )
  )

down_column_order <- plot_df %>%
  filter(Direction == down_label) %>%
  arrange(desc(neglog10FDR)) %>%
  pull(Column) %>%
  unique()

plot_df <- plot_df %>%
  mutate(
    Direction = factor(Direction, levels = c(down_label, up_label)),
    Column = factor(Column, levels = rev(down_column_order)),
    frac_in_DE = FractionOfInput
  ) %>%
  arrange(Direction, desc(neglog10FDR))

## ---------------------------
## 9) FDR value + PASS/FAIL only
## ---------------------------
fdr_simple <- plot_df %>%
  mutate(
    Status = ifelse(FDR_hypergeom <= fdr_cutoff, "PASS", "FAIL")
  ) %>%
  select(
    Direction,
    Column,
    FDR = FDR_hypergeom,
    Status
  ) %>%
  arrange(Direction, FDR)

cat("\n==================================================\n")
cat("FDR status only\n")
cat("Criterion: FDR <= ", fdr_cutoff, "\n", sep = "")
cat("==================================================\n")
print(fdr_simple, n = Inf)

## ---------------------------
## 10) Dot plot
## ---------------------------
p_dir <- ggplot(plot_df, aes(x = neglog10FDR, y = Column)) +
  geom_vline(
    xintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_point(
    aes(size = Overlap, fill = frac_in_DE),
    shape = 21,
    color = "black",
    stroke = 0.3
  ) +
  facet_wrap(
    ~Direction,
    nrow = 1,
    scales = "free_y"
  ) +
  ggh4x::facetted_pos_scales(
    y = list(
      Direction == down_label ~ scale_y_discrete(),
      Direction == up_label   ~ scale_y_discrete(labels = NULL, breaks = NULL)
    )
  ) +
  scale_fill_viridis_c(
    option = "C",
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_size(
    range = c(2, 8)
  ) +
  labs(
    x = expression(-log[10]~"(FDR)"),
    y = NULL,
    fill = "Fraction",
    size = "Overlap"
  ) +
  theme_classic(base_size = font_size) +
  theme(
    axis.text.x  = element_text(size = font_size),
    axis.text.y  = element_text(size = font_size, lineheight = 0.75, color = "black"),
    axis.title.x = element_text(size = font_size),
    axis.title.y = element_text(size = font_size),
    
    legend.text  = element_text(size = font_size),
    legend.title = element_text(size = font_size),
    
    strip.text = element_text(size = font_size),
    strip.background = element_blank(),
    
    panel.spacing.x = unit(3, "lines"),
    legend.position = "right"
  )

## ---------------------------
## 11) Save Results (가로 11.5, 세로 4 고정)
## ---------------------------
outfile_base <- "Comparison_between_previous_list_and_coregulated_genes"

ggsave(paste0(outfile_base, ".png"), plot = p_dir, width = 11.5, height = 4, dpi = 300)
ggsave(paste0(outfile_base, ".pdf"), plot = p_dir, width = 11.5, height = 4, device = "pdf")
ggsave(paste0(outfile_base, ".svg"), plot = p_dir, width = 11.5, height = 4, device = "svg")

cat("\n==================================================\n")
cat("[완료] Original Co-Down/Co-Up overlap plot style restored.\n")
cat("Universe: joint CTX-HIP baseMean >= 10 genes.\n")
cat("Input: all Co-Down and all Co-Up genes.\n")
cat("FDR correction: Benjamini-Hochberg within each direction.\n")
cat("==================================================\n")