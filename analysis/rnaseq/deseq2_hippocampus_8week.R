# =========================================================================
# [설정 구역] 분석할 인풋 파일명만 여기에 적어주세요.
# =========================================================================
input_file <- "TENT4_8-week_Hippocampus_RNA-seq_GRCm39.txt"

# =========================================================================
# 자동 파일명 생성을 위한 기반 문자열 정리
# =========================================================================
base_name  <- sub("\\.txt$", "", input_file)
output_csv <- paste0(base_name, ".csv")
output_png <- paste0(base_name, "_volcanoplot.png")
output_pdf <- paste0(base_name, "_volcanoplot.pdf")

# 필요한 패키지 목록 로드
pkgs <- c("dplyr", "magrittr", "gplots", "ggplot2", "sva", "DESeq2", 
          "RColorBrewer", "pheatmap", "DEGreport", "ggpubr", "EnhancedVolcano")
invisible(lapply(pkgs, library, character.only = TRUE))

# 1. Data import
countdata <- read.table(input_file, header = TRUE, row.names = 1)
colnames(countdata)[6:9] <- c("WT-1", "WT-2", "dCKO-1", "dCKO-2")
countdata <- countdata[, 6:ncol(countdata)]
countdata <- as.matrix(countdata)
head(countdata)

# 2. Barplot of library size
librarySizes <- colSums(countdata)
sampleNames <- colnames(countdata)
group <- c("WT", "WT", "dCKO", "dCKO")
df <- data.frame(
  Sample = factor(sampleNames, levels = sampleNames),
  Group = factor(group, levels = c("WT", "dCKO")),
  LibrarySize = round(librarySizes / 1e6, 1)
)
group_colors <- c("WT" = "#404040", "dCKO" = "#990000")

ggplot(df, aes(x = Sample, y = LibrarySize, fill = Group)) +
  geom_bar(stat = "identity", width = 0.5, color = "black", size = 0.4) +
  scale_fill_manual(values = group_colors) +
  geom_text(aes(label = LibrarySize), vjust = -0.6, size = 3.2, fontface = "bold") +
  geom_hline(yintercept = c(5, 20), linetype = "dashed", color = "gray40", size = 0.4) +
  labs(y = "Library size (Million reads)", x = "") +
  scale_y_continuous(limits = c(0, max(df$LibrarySize) * 1.2),
                     expand = expansion(mult = c(0, 0.05)),
                     breaks = seq(0, ceiling(max(df$LibrarySize) * 1.2), by = 5)) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 13, face = "bold"),
    axis.ticks.length = unit(0.2, "cm"),
    axis.ticks = element_line(size = 0.4),
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  )

# 3. Batch correction
batch <- c(1, 2, 2, 1)
countdata <- ComBat_seq(countdata, batch = batch, group = NULL)

# 4. Running DESeq2 and setting cutoff
condition <- factor(c(rep("WT", 2), rep("dCKO", 2)))
coldata <- data.frame(row.names = colnames(countdata), condition)
dds <- DESeqDataSetFromMatrix(countData = countdata, colData = coldata, design = ~condition)
cutoff <- rowSums(counts(dds)) >= 10
dds <- dds[cutoff, ]
dds$condition <- relevel(dds$condition, ref = "WT")
dds <- DESeq(dds)

# 5. Log formation
rld <- rlog(dds, blind = FALSE)

# 6. Sample heatmap
mycols <- brewer.pal(8, "Set3")[1:length(unique(condition))]
sampleDists <- as.matrix(dist(t(assay(rld))))
heatmap.2(as.matrix(sampleDists),
          col = colorpanel(90, "black", "white"),
          ColSideColors = mycols[condition], 
          RowSideColors = mycols[condition],
          margins = c(10, 10),
          trace = "none",
          key = FALSE,
          cexCol = 2,
          cexRow = 2, 
          key.title = "")

# 7. Sample PCA
pca <- plotPCA(rld)
pca + coord_fixed(ylim = c(-7, 7), xlim = c(-7, 7))

# 9. Result documentation (파일명 자동 연동 저장)
res <- results(dds)
table(res$padj < 0.05)
res <- res[order(res$padj), ]
resdata <- merge(as.data.frame(res), as.data.frame(counts(dds, normalized = TRUE)), by = "row.names", sort = FALSE)
names(resdata)[1] <- "Gene"
head(resdata)

write.csv(resdata, file = output_csv)

# 10. p-value histogram
hist(res$pvalue, breaks = 50, col = "grey", xlab = "p-value", main = "")

# 11. Dispersion plotting
plotDispEsts(dds)

# 12. DEG heatmap
desired_order <- c("WT-1", "WT-2", "dCKO-1", "dCKO-2")
top_genes <- res %>%
  as.data.frame() %>%
  dplyr::filter(!is.na(padj), padj <= 0.05, baseMean >= 10) %>%
  dplyr::arrange(log2FoldChange) %>%
  head(50) %>%
  rownames()

assay(rld)[top_genes, ] %>%
  { . - rowMeans(.) } %>%
  { .[, desired_order] } %>%
  {
    mat <- .
    anno <- colData(rld) %>%
      as.data.frame() %>%
      dplyr::select(condition) %>%
      .[desired_order, , drop = FALSE]
    
    pheatmap(mat,
             annotation_col = anno,
             cluster_cols = FALSE,
             cluster_rows = TRUE,
             color = brewer.pal(11, "RdBu"),
             legend = TRUE,
             border_color = "grey60")
  }

# 13. Count plotting
tent_genes <- c("Tent4a", "Tent4b", "Tent2", "Tent5a", "Mtpap", "Tut1", "Tut4", "Tut7")
degPlotWide(dds, tent_genes, group = "condition")

cytopa_genes <- c("Tubb3", "Pabpc1", "Cpeb1", "Cpeb2", "Cpeb3", "Cpeb4", "Zcchc14", "Fmr1", "Zcchc2")
degPlotWide(dds, cytopa_genes, group = "condition")

#14. DEG Ma plotting
options(ggrepel.max.overlaps = Inf)

# log2FC +-0.5 기준 적용을 위해 fc = 2^0.5 (약 1.414) 세팅
ma <- ggmaplot(res, main = expression(""),
               fdr = 0.05, 
               fc = 2^0.5,             # [수정] log2FC 기준으로 +-0.5 컷오프 설정
               size = 2, alpha = 0.6,
               palette = c("#2B4C7E", "#512888", "#E0E0E0"), # [정렬] Up, Down, NS 순서 매핑
               genenames = as.vector(res$Gene),
               legend = "top", top = 30,
               font.label = c("italic", "bold", 10),
               font.legend = "bold",
               font.main = "bold",
               ggtheme = ggplot2::theme_bw(),
               label.select = c(""),
               label.rectangle = FALSE,
               ylab = "Log2 FC", 
               xlim = c(2, 21),
               ylim = c(-2.5, 2.5))

ma + theme(
  legend.text = element_text(size = 16),
  panel.grid.major = element_blank(),  # 논문용 깔끔한 스타일을 위해 그리드 제거 옵션 (필요시 유지)
  panel.grid.minor = element_blank()
)

# 15. DEG volcano plotting & Export (Non-coding 유전자 배제 버전)
p_volcano <- res %>%
  # [1 단계] 행 이름(유전자명)에서 italic 태그 청소
  {
    rownames(.) <- gsub("italic\\('|'\\)", "", rownames(.))
    .
  } %>%
  # [추가] 정규식을 이용해 배제하고 싶은 non-coding 유전자 필터링
  as.data.frame() %>%
  dplyr::filter(
    !grepl("^[A-Z]{2}[0-9]{6}$", rownames(.)), # AY036118 같은 알파벳2+숫자6 패턴 제거
    !grepl("^Gm[0-9]+", rownames(.)),          # Gm12345 같은 미검증 non-coding 제거
    !grepl("-Rik$", rownames(.))               # Rik 기원의 ncRNA 제거 (필요 없으면 이 줄만 삭제 가능)
  ) %>%
  # [2 단계] 필터링된 데이터로 EnhancedVolcano 실행
  {
    current_res <- .
    keyvals.color <- rep('#E0E0E0', nrow(current_res))
    names(keyvals.color) <- rep('NS', nrow(current_res))
    
    up_idx <- !is.na(current_res$padj) & current_res$padj < 0.05 & current_res$log2FoldChange > 0.5
    keyvals.color[up_idx] <- '#2B4C7E'
    names(keyvals.color)[up_idx] <- 'Up'
    
    down_idx <- !is.na(current_res$padj) & current_res$padj < 0.05 & current_res$log2FoldChange < -0.5
    keyvals.color[down_idx] <- '#512888'
    names(keyvals.color)[down_idx] <- 'Down'
    
    EnhancedVolcano(current_res,
                    lab = paste0("italic('", rownames(current_res), "')"),
                    x = 'log2FoldChange', y = 'padj',
                    title = NULL, caption = NULL, subtitle = NULL,
                    xlab = expression(log[2]~fold~change),
                    ylab = expression(-log[10]~(italic(p)[adj])),
                    pCutoff = 0.05, FCcutoff = 0.5, pointSize = 2,
                    colCustom = keyvals.color, labSize = 6.0,
                    parseLabels = TRUE, gridlines.major = FALSE, gridlines.minor = FALSE,
                    drawConnectors = TRUE, widthConnectors = 1, boxedLabels = FALSE,
                    colAlpha = 0.6, legendPosition = 'none', xlim = c(-2.5, 2.5))
  }

# PNG 자동 저장 (4x4 inch, 300 DPI)
ggsave(filename = output_png, plot = p_volcano, width = 4, height = 4, units = "in", dpi = 300)

# PDF 자동 저장 (4x4 inch)
ggsave(filename = output_pdf, plot = p_volcano, width = 4, height = 4, units = "in")