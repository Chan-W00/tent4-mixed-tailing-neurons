############################################################
## RNA-seq analysis: DMSO vs RG7834
## - plots saved as SVG using svglite
## - output dir: DATA_ROOT/inputs/Desktop/inh_3dpt_mpn_rs
## - ComBat-seq applied before DESeq2
## - selected-gene relative expression barplot vs DMSO added
## - volcano plots use adjusted p-value (padj)
## - volcano FC cutoff: |log2FC| >= 0.5
## - volcano x-axis range: -2 to 2
############################################################


suppressPackageStartupMessages({
  library(dplyr)
  library(gplots)
  library(ggplot2)
  library(sva)
  library(DESeq2)
  library(RColorBrewer)
  library(pheatmap)
  library(genefilter)
  library(DEGreport)
  library(ggpubr)
  library(EnhancedVolcano)
  library(clusterProfiler)
  library(ggnewscale)
  library(magrittr)
  library(svglite)
  library(grid)
  library(tibble)
  library(tidyr)
})


## ---------------------------
## 0. Output directory
## ---------------------------

outdir <- "DATA_ROOT/inputs/Desktop/inh_3dpt_mpn_rs"

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)


## ---------------------------
## 1. Data import
## ---------------------------

countdata <- read.table(
  "inh_primary_neuron.gene_counts.txt",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

colnames(countdata)[6:11] <- c(
  "DMSO-1",
  "DMSO-2",
  "DMSO-3",
  "RG7834-1",
  "RG7834-2",
  "RG7834-3"
)

countdata <- countdata[, 6:ncol(countdata)]
countdata <- as.matrix(countdata)

head(countdata)


## ---------------------------
## 2. Barplot of library size
## ---------------------------

librarySizes <- colSums(countdata)
sampleNames <- colnames(countdata)

group <- c(
  "DMSO",
  "DMSO",
  "DMSO",
  "RG7834",
  "RG7834",
  "RG7834"
)

df <- data.frame(
  Sample = factor(
    sampleNames,
    levels = sampleNames
  ),
  Group = factor(
    group,
    levels = c("DMSO", "RG7834")
  ),
  LibrarySize = round(
    librarySizes / 1e6,
    1
  )
)

group_colors <- c(
  "DMSO" = "#404040",
  "RG7834" = "#990000"
)

p_libsize <- ggplot(
  df,
  aes(
    x = Sample,
    y = LibrarySize,
    fill = Group
  )
) +
  geom_bar(
    stat = "identity",
    width = 0.5,
    color = "black",
    linewidth = 0.4
  ) +
  scale_fill_manual(
    values = group_colors
  ) +
  geom_text(
    aes(label = LibrarySize),
    vjust = -0.6,
    size = 3.2,
    fontface = "bold"
  ) +
  geom_hline(
    yintercept = c(10, 20),
    linetype = "dashed",
    color = "gray40",
    linewidth = 0.4
  ) +
  labs(
    y = "Library size (Million reads)",
    x = ""
  ) +
  scale_y_continuous(
    limits = c(
      0,
      max(df$LibrarySize) * 1.2
    ),
    expand = expansion(
      mult = c(0, 0.05)
    ),
    breaks = seq(
      0,
      ceiling(
        max(df$LibrarySize) * 1.2
      ),
      by = 5
    )
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    axis.text.x = element_text(
      size = 12,
      face = "bold"
    ),
    axis.text.y = element_text(
      size = 11
    ),
    axis.title.y = element_text(
      size = 13,
      face = "bold"
    ),
    axis.ticks.length = unit(
      0.2,
      "cm"
    ),
    axis.ticks = element_line(
      linewidth = 0.4
    ),
    legend.position = "none",
    plot.margin = margin(
      10,
      10,
      10,
      10
    )
  )

print(p_libsize)

svglite(
  file.path(
    outdir,
    "01_library_size_barplot.svg"
  ),
  width = 6,
  height = 4.5
)

print(p_libsize)
dev.off()


## ---------------------------
## 3. ComBat-seq batch correction
## ---------------------------

## Samples were sequentially processed as paired batches:
## DMSO-1 / RG7834-1 = batch 1
## DMSO-2 / RG7834-2 = batch 2
## DMSO-3 / RG7834-3 = batch 3

batch <- c(
  1,
  2,
  3,
  1,
  2,
  3
)

countdata <- ComBat_seq(
  countdata,
  batch = batch,
  group = NULL
)


## ---------------------------
## 4. Running DESeq2 and setting cutoff
## ---------------------------

condition <- factor(
  c(
    rep("DMSO", 3),
    rep("RG7834", 3)
  )
)

coldata <- data.frame(
  row.names = colnames(countdata),
  condition
)

dds <- DESeqDataSetFromMatrix(
  countData = countdata,
  colData = coldata,
  design = ~ condition
)

cutoff <- rowSums(
  counts(dds)
) >= 10

dds <- dds[
  cutoff,
]

dds$condition <- relevel(
  dds$condition,
  ref = "DMSO"
)

dds <- DESeq(dds)

dds


## ---------------------------
## 5. Log transformation
## ---------------------------

vsd <- vst(
  dds,
  blind = FALSE
)

rld <- rlog(
  dds,
  blind = FALSE
)

head(
  assay(vsd),
  3
)

head(
  assay(rld),
  3
)


## ---------------------------
## 6. Sample distance heatmap
## ---------------------------

mycols <- brewer.pal(
  8,
  "Set3"
)[1:length(unique(condition))]

sampleDists <- as.matrix(
  dist(
    t(
      assay(rld)
    )
  )
)

svglite(
  file.path(
    outdir,
    "02_sample_distance_heatmap.svg"
  ),
  width = 6,
  height = 6
)

heatmap.2(
  as.matrix(sampleDists),
  col = colorpanel(
    90,
    "black",
    "white"
  ),
  ColSideColors = mycols[condition],
  RowSideColors = mycols[condition],
  margins = c(10, 10),
  trace = "none",
  key = FALSE,
  cexCol = 2,
  cexRow = 2,
  key.title = ""
)

dev.off()


## ---------------------------
## 7. Sample PCA
## ---------------------------

p_pca <- plotPCA(vsd)

print(p_pca)

svglite(
  file.path(
    outdir,
    "03_sample_PCA.svg"
  ),
  width = 5,
  height = 5
)

print(p_pca)
dev.off()


## ---------------------------
## 8. Result documentation
## ---------------------------

res <- results(dds)

table(
  res$padj < 0.05
)

res <- res[
  order(res$padj),
]

resdata <- merge(
  as.data.frame(res),
  as.data.frame(
    counts(
      dds,
      normalized = TRUE
    )
  ),
  by = "row.names",
  sort = FALSE
)

names(resdata)[1] <- "Gene"

head(resdata)

write.csv(
  resdata,
  file = file.path(
    outdir,
    "inh_pn_tri_RS_GRCm39.csv"
  ),
  row.names = FALSE
)


## ---------------------------
## 9. p-value histogram
## ---------------------------

## Raw p-value distribution is retained here as a
## diagnostic plot. DEG significance and volcano plots
## use adjusted p-values (padj).

svglite(
  file.path(
    outdir,
    "04_pvalue_histogram.svg"
  ),
  width = 5,
  height = 5
)

hist(
  res$pvalue,
  breaks = 50,
  col = "grey",
  xlab = "p-value",
  main = ""
)

dev.off()


## ---------------------------
## 10. DEG heatmap
## ---------------------------

desired_order <- c(
  "DMSO-1",
  "DMSO-2",
  "DMSO-3",
  "RG7834-1",
  "RG7834-2",
  "RG7834-3"
)

top_genes <- res %>%
  as.data.frame() %>%
  dplyr::filter(
    !is.na(padj),
    padj <= 0.05,
    baseMean >= 10
  ) %>%
  dplyr::arrange(
    log2FoldChange
  ) %>%
  head(50) %>%
  rownames()

mat_heat <- assay(rld)[
  top_genes,
] %>%
  {
    . - rowMeans(.)
  } %>%
  {
    .[, desired_order]
  }

anno <- colData(rld) %>%
  as.data.frame() %>%
  dplyr::select(
    condition
  ) %>%
  .[
    desired_order,
    ,
    drop = FALSE
  ]

p_heat <- pheatmap(
  mat_heat,
  annotation_col = anno,
  cluster_cols = FALSE,
  cluster_rows = FALSE,
  color = colorRampPalette(
    rev(
      brewer.pal(
        11,
        "RdBu"
      )
    )
  )(100),
  legend = TRUE,
  border_color = "grey60",
  silent = TRUE
)

grid.newpage()

grid.draw(
  p_heat$gtable
)

svglite(
  file.path(
    outdir,
    "06_DEG_heatmap_top50.svg"
  ),
  width = 6,
  height = 10
)

grid.newpage()

grid.draw(
  p_heat$gtable
)

dev.off()


## ---------------------------
## 11. Gene-wise relative expression barplot
## ---------------------------
## - normalized counts
## - each gene scaled to DMSO mean = 1
## - bar = mean, error bar = SEM
## - significance = DESeq2 padj stars
## - genes: TENT4A/B-related, validated hits,
##   and reference candidates
## ---------------------------

plot_relative_bar <- function(
    dds,
    res,
    genes,
    group_col = "condition",
    control_group = "DMSO"
) {
  
  meta <- as.data.frame(
    colData(dds)
  ) %>%
    tibble::rownames_to_column(
      "sample"
    )
  
  norm_mat <- counts(
    dds,
    normalized = TRUE
  )
  
  genes_present <- intersect(
    genes,
    rownames(norm_mat)
  )
  
  genes_missing <- setdiff(
    genes,
    rownames(norm_mat)
  )
  
  if (
    length(genes_present) == 0
  ) {
    stop(
      "None of the requested genes were found in rownames(dds)."
    )
  }
  
  df_long <- norm_mat[
    genes_present,
    ,
    drop = FALSE
  ] %>%
    as.data.frame() %>%
    tibble::rownames_to_column(
      "Gene"
    ) %>%
    pivot_longer(
      cols = -Gene,
      names_to = "sample",
      values_to = "norm_count"
    ) %>%
    left_join(
      meta,
      by = "sample"
    )
  
  ctrl_mean_df <- df_long %>%
    dplyr::filter(
      .data[[group_col]] ==
        control_group
    ) %>%
    group_by(Gene) %>%
    summarise(
      control_mean = mean(
        norm_count,
        na.rm = TRUE
      ),
      .groups = "drop"
    )
  
  df_rel <- df_long %>%
    left_join(
      ctrl_mean_df,
      by = "Gene"
    ) %>%
    mutate(
      rel_expr =
        norm_count /
        control_mean
    )
  
  summary_df <- df_rel %>%
    group_by(
      Gene,
      .data[[group_col]]
    ) %>%
    summarise(
      n = sum(
        !is.na(rel_expr)
      ),
      mean = mean(
        rel_expr,
        na.rm = TRUE
      ),
      sem = sd(
        rel_expr,
        na.rm = TRUE
      ) /
        sqrt(n),
      .groups = "drop"
    ) %>%
    rename(
      Group = all_of(group_col)
    )
  
  summary_df$Gene <- factor(
    summary_df$Gene,
    levels = genes_present
  )
  
  stat_df <- as.data.frame(
    res
  ) %>%
    tibble::rownames_to_column(
      "Gene"
    ) %>%
    dplyr::filter(
      Gene %in% genes_present
    ) %>%
    dplyr::select(
      Gene,
      pvalue,
      padj,
      log2FoldChange
    )
  
  stat_df <- summary_df %>%
    group_by(Gene) %>%
    summarise(
      ymax = max(
        mean + sem,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    left_join(
      stat_df,
      by = "Gene"
    ) %>%
    mutate(
      label = case_when(
        is.na(padj) ~ "ns",
        padj < 1e-4 ~ "****",
        padj < 1e-3 ~ "***",
        padj < 1e-2 ~ "**",
        padj < 0.05 ~ "*",
        TRUE ~ "ns"
      ),
      y.position = ymax * 1.12
    )
  
  p <- ggplot(
    summary_df,
    aes(
      x = Gene,
      y = mean,
      fill = Group
    )
  ) +
    geom_col(
      position = position_dodge(
        width = 0.75
      ),
      width = 0.65,
      color = "black",
      linewidth = 0.35
    ) +
    geom_errorbar(
      aes(
        ymin = mean - sem,
        ymax = mean + sem
      ),
      position = position_dodge(
        width = 0.75
      ),
      width = 0.18,
      linewidth = 0.35
    ) +
    geom_hline(
      yintercept = 1,
      linetype = "dashed",
      color = "gray40",
      linewidth = 0.4
    ) +
    geom_text(
      data = stat_df,
      aes(
        x = Gene,
        y = y.position,
        label = label
      ),
      inherit.aes = FALSE,
      size = 5,
      fontface = "bold"
    ) +
    scale_fill_manual(
      values = c(
        "DMSO" = "#404040",
        "RG7834" = "#990000"
      )
    ) +
    scale_y_continuous(
      expand = expansion(
        mult = c(0, 0.12)
      )
    ) +
    labs(
      x = NULL,
      y = paste0(
        "Normalized expression relative to ",
        control_group,
        " (mean ± SEM)"
      )
    ) +
    theme_classic(
      base_size = 12
    ) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        face = "italic"
      ),
      axis.text.y = element_text(
        size = 11
      ),
      axis.title.y = element_text(
        size = 12,
        face = "bold"
      ),
      legend.title = element_blank(),
      legend.position = "top"
    )
  
  list(
    plot = p,
    summary = summary_df,
    raw = df_rel,
    stats = stat_df,
    missing_genes = genes_missing
  )
}


selected_genes <- c(
  "Tent4a",
  "Tent4b",
  "Clstn1",
  "Ddn",
  "Git1",
  "Kctd13",
  "Kifc2",
  "Ncdn",
  "Pcsk1n",
  "Ppp1r9b",
  "Psd",
  "Thra",
  "Polr2a",
  "Ranbp1",
  "Tbp",
  "Tsc1"
)

selected_res <- plot_relative_bar(
  dds,
  res,
  selected_genes,
  group_col = "condition",
  control_group = "DMSO"
)

print(
  selected_res$plot
)

svglite(
  file.path(
    outdir,
    "09_relative_bar_selected_genes_vs_DMSO.svg"
  ),
  width = 11,
  height = 6.2
)

print(
  selected_res$plot
)

dev.off()


## ---------------------------
## 12. DEG MA plot
## ---------------------------

options(
  ggrepel.max.overlaps = Inf
)

ma <- ggmaplot(
  res,
  main = expression(""),
  fdr = 0.05,
  fc = 1.5,
  size = 2,
  alpha = 0.5,
  palette = c(
    "#B31B21",
    "#1465AC",
    "#404040"
  ),
  genenames = rownames(res),
  legend = "top",
  top = 20,
  font.label = c(
    "italic",
    "bold",
    10
  ),
  font.legend = "bold",
  font.main = "bold",
  ggtheme = ggplot2::theme_bw(),
  label.rectangle = FALSE,
  ylab = "Log2 FC"
) +
  theme(
    legend.text = element_text(
      size = 16
    )
  )

print(ma)

svglite(
  file.path(
    outdir,
    "11_MA_plot.svg"
  ),
  width = 7.5,
  height = 6
)

print(ma)

dev.off()


## ---------------------------
## 13. DEG volcano plot
##     Original labeling
## ---------------------------
##
## Y-axis:
##   -log10(adjusted P value)
##
## Significance thresholds:
##   padj < 0.05
##   |log2FC| >= 0.5
##
## Displayed x-axis:
##   -2 to 2
##
## Colors:
##   Genes satisfying BOTH cutoffs = #990000
##   All other genes = #404040
##
## Labeling:
##   Original EnhancedVolcano labeling behavior
## ---------------------------

p_volcano <- EnhancedVolcano(
  res,
  
  lab = rownames(res),
  
  x = "log2FoldChange",
  
  y = "padj",
  
  xlim = c(
    -2,
    2
  ),
  
  xlab = expression(
    Log[2] ~ "fold change"
  ),
  
  ylab = expression(
    -Log[10] ~ "(adjusted P value)"
  ),
  
  title = NULL,
  
  caption = NULL,
  
  subtitle = NULL,
  
  pCutoff = 0.05,
  
  FCcutoff = 0.5,
  
  pointSize = 3.0,
  
  col = c(
    "#404040",
    "#404040",
    "#404040",
    "#990000"
  ),
  
  labSize = 6.0,
  
  gridlines.major = FALSE,
  
  gridlines.minor = FALSE,
  
  drawConnectors = TRUE,
  
  widthConnectors = 1,
  
  boxedLabels = FALSE,
  
  colAlpha = 0.5,
  
  legendPosition = "none"
)

print(
  p_volcano
)

svglite(
  file.path(
    outdir,
    "12_volcano_plot.svg"
  ),
  width = 10,
  height = 5
)

print(
  p_volcano
)

dev.off()


## ---------------------------
## 14. DEG volcano plot
##     Selected gene labels
## ---------------------------
##
## Same axes and statistical thresholds as plot 12.
##
## Selected genes:
##   Clstn1, Ddn, Git1, Kctd13, Kifc2,
##   Ncdn, Pcsk1n, Ppp1r9b, Psd, Thra
##
## Color rule:
##   selected genes = #990000
##   all other genes = #404040
##
## Layer rule:
##   selected-gene dots are drawn again as the final
##   point layer so that they remain above all other dots.
## ---------------------------

volcano_label_genes <- c(
  "Clstn1",
  "Ddn",
  "Git1",
  "Kctd13",
  "Kifc2",
  "Ncdn",
  "Pcsk1n",
  "Ppp1r9b",
  "Psd",
  "Thra"
)


## ---------------------------
## Custom colors
## ---------------------------

volcano_selected_colors <- ifelse(
  rownames(res) %in% volcano_label_genes,
  "#990000",
  "#404040"
)

names(volcano_selected_colors) <- ifelse(
  rownames(res) %in% volcano_label_genes,
  "Selected genes",
  "Other genes"
)


## ---------------------------
## Data for selected-gene top layer
## ---------------------------

selected_volcano_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("Gene") %>%
  dplyr::filter(
    Gene %in% volcano_label_genes,
    !is.na(log2FoldChange),
    !is.na(padj),
    padj > 0
  )


## ---------------------------
## Base EnhancedVolcano
## ---------------------------

p_volcano_selected <- EnhancedVolcano(
  res,
  
  lab = rownames(res),
  
  selectLab = volcano_label_genes,
  
  x = "log2FoldChange",
  
  y = "padj",
  
  xlim = c(
    -2,
    2
  ),
  
  xlab = expression(
    Log[2] ~ "fold change"
  ),
  
  ylab = expression(
    -Log[10] ~ "(adjusted P value)"
  ),
  
  title = NULL,
  
  caption = NULL,
  
  subtitle = NULL,
  
  pCutoff = 0.05,
  
  FCcutoff = 0.5,
  
  pointSize = 3.0,
  
  colCustom = volcano_selected_colors,
  
  labSize = 6.0,
  
  gridlines.major = FALSE,
  
  gridlines.minor = FALSE,
  
  drawConnectors = TRUE,
  
  widthConnectors = 1,
  
  boxedLabels = FALSE,
  
  colAlpha = 0.5,
  
  legendPosition = "none"
)


## ---------------------------
## Draw selected genes again on TOP
## ---------------------------

p_volcano_selected <- p_volcano_selected +
  
  geom_point(
    data = selected_volcano_df,
    
    aes(
      x = log2FoldChange,
      y = -log10(padj)
    ),
    
    inherit.aes = FALSE,
    
    color = "#990000",
    
    size = 3.0,
    
    alpha = 1
  )


## ---------------------------
## Display and save
## ---------------------------

print(
  p_volcano_selected
)

svglite(
  file.path(
    outdir,
    "13_volcano_plot_selected_genes.svg"
  ),
  width = 10,
  height = 5
)

print(
  p_volcano_selected
)

dev.off()


## ---------------------------
## 15. Convert all SVG → PNG
## ---------------------------

suppressPackageStartupMessages(
  library(rsvg)
)

svg_files <- list.files(
  outdir,
  pattern = "\\.svg$",
  full.names = TRUE
)

for (f in svg_files) {
  
  png_file <- sub(
    "\\.svg$",
    ".png",
    f
  )
  
  rsvg_png(
    f,
    file = png_file,
    width = 4000,
    height = 4000
  )
}

cat(
  length(svg_files),
  "SVG files converted to high-resolution PNG\n"
)