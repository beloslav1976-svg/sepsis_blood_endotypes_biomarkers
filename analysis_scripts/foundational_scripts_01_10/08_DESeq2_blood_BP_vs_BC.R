# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 08: Blood sepsis BP vs blood control BC
# ============================================================

library(DESeq2)
library(tidyverse)
library(writexl)
library(pheatmap)
library(EnhancedVolcano)

# Создаём папку для результатов
dir.create("results/blood_BP_vs_BC", recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 1. Load counts and metadata
# ============================================================

counts_df <- read.csv(
  "data/counts_clinical.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata <- read.csv(
  "data/metadata_clinical.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Проверка
print(dim(counts_df))
print(dim(metadata))

# ============================================================
# 2. Prepare count matrix
# ============================================================

# Gene в rownames
counts_mat <- counts_df
rownames(counts_mat) <- counts_mat$Gene
counts_mat$Gene <- NULL

# Counts должны быть integer
counts_mat <- as.matrix(counts_mat)
counts_mat <- round(counts_mat)
mode(counts_mat) <- "integer"

# ============================================================
# 3. Subset: only blood samples BP and BC
# ============================================================

meta_blood <- metadata %>%
  filter(material == "blood", sample_type %in% c("BP", "BC"))

# Порядок samples должен совпадать с columns counts
counts_blood <- counts_mat[, meta_blood$sample_id]

# Проверка совпадения
print(all(colnames(counts_blood) == meta_blood$sample_id))
print(table(meta_blood$sample_type))
print(table(meta_blood$condition))

# Факторы
meta_blood$condition <- factor(meta_blood$condition, levels = c("control", "sepsis"))
meta_blood$sample_type <- factor(meta_blood$sample_type, levels = c("BC", "BP"))
meta_blood$batch <- factor(meta_blood$batch)

rownames(meta_blood) <- meta_blood$sample_id

# ============================================================
# 4. DESeq2 dataset
# ============================================================

dds <- DESeqDataSetFromMatrix(
  countData = counts_blood,
  colData = meta_blood,
  design = ~ condition
)

# Фильтрация низкоэкспрессированных генов
# Оставляем гены с count >= 10 минимум в 3 образцах
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

print(dds)

# ============================================================
# 5. Run DESeq2
# ============================================================

dds <- DESeq(dds)

res <- results(
  dds,
  contrast = c("condition", "sepsis", "control"),
  alpha = 0.05
)

res_df <- as.data.frame(res)
res_df$Gene <- rownames(res_df)

res_df <- res_df %>%
  arrange(padj)

# DEG criteria
deg <- res_df %>%
  filter(!is.na(padj)) %>%
  filter(padj < 0.05, abs(log2FoldChange) >= 1)

deg_up <- deg %>%
  filter(log2FoldChange > 0)

deg_down <- deg %>%
  filter(log2FoldChange < 0)

# Summary
print(summary(res))
print(paste("All tested genes:", nrow(res_df)))
print(paste("DEG total:", nrow(deg)))
print(paste("DEG up in sepsis:", nrow(deg_up)))
print(paste("DEG down in sepsis:", nrow(deg_down)))

# ============================================================
# 6. Save results
# ============================================================

write.csv(
  res_df,
  "results/blood_BP_vs_BC/blood_BP_vs_BC_all_genes.csv",
  row.names = FALSE
)

write.csv(
  deg,
  "results/blood_BP_vs_BC/blood_BP_vs_BC_DEG_padj005_log2FC1.csv",
  row.names = FALSE
)

write.csv(
  deg_up,
  "results/blood_BP_vs_BC/blood_BP_vs_BC_DEG_UP_in_sepsis.csv",
  row.names = FALSE
)

write.csv(
  deg_down,
  "results/blood_BP_vs_BC/blood_BP_vs_BC_DEG_DOWN_in_sepsis.csv",
  row.names = FALSE
)

write_xlsx(
  list(
    all_genes = res_df,
    DEG_all = deg,
    DEG_up_in_sepsis = deg_up,
    DEG_down_in_sepsis = deg_down
  ),
  "results/blood_BP_vs_BC/blood_BP_vs_BC_DESeq2_results.xlsx"
)

# Normalized counts
norm_counts <- counts(dds, normalized = TRUE)
write.csv(
  norm_counts,
  "results/blood_BP_vs_BC/blood_BP_vs_BC_normalized_counts.csv"
)

# Save DESeq2 object
saveRDS(dds, "results/blood_BP_vs_BC/blood_BP_vs_BC_dds.rds")

# ============================================================
# 7. PCA using VST
# ============================================================

vsd <- vst(dds, blind = FALSE)

pca_data <- plotPCA(
  vsd,
  intgroup = c("condition"),
  returnData = TRUE
)

percentVar <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(PC1, PC2, color = condition)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_bw() +
  ggtitle("Blood: BP sepsis vs BC control")

ggsave(
  "results/blood_BP_vs_BC/PCA_blood_BP_vs_BC_condition.png",
  p_pca,
  width = 7,
  height = 5,
  dpi = 300
)

# PCA by batch
pca_batch <- plotPCA(
  vsd,
  intgroup = c("batch"),
  returnData = TRUE
)

percentVar_batch <- round(100 * attr(pca_batch, "percentVar"))

p_pca_batch <- ggplot(pca_batch, aes(PC1, PC2, color = batch, shape = condition)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", percentVar_batch[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar_batch[2], "% variance")) +
  theme_bw() +
  ggtitle("Blood: PCA by batch")

ggsave(
  "results/blood_BP_vs_BC/PCA_blood_BP_vs_BC_batch.png",
  p_pca_batch,
  width = 8,
  height = 6,
  dpi = 300
)

# ============================================================
# 8. Volcano plot
# ============================================================

p_volcano <- EnhancedVolcano(
  res_df,
  lab = res_df$Gene,
  x = "log2FoldChange",
  y = "padj",
  title = "Blood: Sepsis vs Control",
  subtitle = "DESeq2: BP vs BC",
  pCutoff = 0.05,
  FCcutoff = 1,
  pointSize = 2.0,
  labSize = 3.0
)

ggsave(
  "results/blood_BP_vs_BC/Volcano_blood_BP_vs_BC.png",
  p_volcano,
  width = 8,
  height = 7,
  dpi = 300
)

# ============================================================
# 9. Heatmap top 50 DEG
# ============================================================

top50 <- res_df %>%
  filter(!is.na(padj)) %>%
  arrange(padj) %>%
  head(50) %>%
  pull(Gene)

mat_top50 <- assay(vsd)[top50, ]
mat_top50_z <- t(scale(t(mat_top50)))

annotation_col <- as.data.frame(colData(vsd)[, c("condition", "sample_type", "batch")])

png(
  "results/blood_BP_vs_BC/Heatmap_top50_blood_BP_vs_BC.png",
  width = 2400,
  height = 1800,
  res = 300
)

pheatmap(
  mat_top50_z,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 6,
  clustering_distance_rows = "correlation",
  clustering_distance_cols = "correlation",
  main = "Top 50 genes: Blood BP vs BC"
)

dev.off()

# ============================================================
# 10. Ranked list for GSEA
# ============================================================

ranked <- res_df %>%
  filter(!is.na(log2FoldChange)) %>%
  dplyr::select(Gene, log2FoldChange) %>%
  arrange(desc(log2FoldChange))

write.table(
  ranked,
  "results/blood_BP_vs_BC/blood_BP_vs_BC_ranked_log2FC.rnk",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

message("DONE: Blood BP vs BC DESeq2 analysis completed.")