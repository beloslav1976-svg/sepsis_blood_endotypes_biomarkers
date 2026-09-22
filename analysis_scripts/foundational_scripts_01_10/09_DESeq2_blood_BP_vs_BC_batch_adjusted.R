# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 09: Blood BP vs BC with batch adjustment
# ============================================================

library(DESeq2)
library(tidyverse)
library(writexl)
library(EnhancedVolcano)

dir.create("results/blood_BP_vs_BC_batch_adjusted", recursive = TRUE, showWarnings = FALSE)

# Load data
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

# Prepare counts
counts_mat <- counts_df
rownames(counts_mat) <- counts_mat$Gene
counts_mat$Gene <- NULL

counts_mat <- as.matrix(counts_mat)
counts_mat <- round(counts_mat)
mode(counts_mat) <- "integer"

# Blood only
meta_blood <- metadata %>%
  filter(material == "blood", sample_type %in% c("BP", "BC"))

counts_blood <- counts_mat[, meta_blood$sample_id]

# Factors
meta_blood$condition <- factor(meta_blood$condition, levels = c("control", "sepsis"))
meta_blood$batch <- factor(meta_blood$batch)
rownames(meta_blood) <- meta_blood$sample_id

# Check batch-condition structure
print(table(meta_blood$batch, meta_blood$condition))

# Build DESeq2 object
dds_batch <- DESeqDataSetFromMatrix(
  countData = counts_blood,
  colData = meta_blood,
  design = ~ batch + condition
)

# Filter low counts
keep <- rowSums(counts(dds_batch) >= 10) >= 3
dds_batch <- dds_batch[keep, ]

print(dds_batch)

# Run DESeq2
dds_batch <- DESeq(dds_batch)

res_batch <- results(
  dds_batch,
  contrast = c("condition", "sepsis", "control"),
  alpha = 0.05
)

res_batch_df <- as.data.frame(res_batch)
res_batch_df$Gene <- rownames(res_batch_df)

res_batch_df <- res_batch_df %>%
  arrange(padj)

deg_batch <- res_batch_df %>%
  filter(!is.na(padj)) %>%
  filter(padj < 0.05, abs(log2FoldChange) >= 1)

deg_batch_up <- deg_batch %>%
  filter(log2FoldChange > 0)

deg_batch_down <- deg_batch %>%
  filter(log2FoldChange < 0)

# Summary
print(summary(res_batch))
print(paste("All tested genes:", nrow(res_batch_df)))
print(paste("Batch-adjusted DEG total:", nrow(deg_batch)))
print(paste("Batch-adjusted DEG up in sepsis:", nrow(deg_batch_up)))
print(paste("Batch-adjusted DEG down in sepsis:", nrow(deg_batch_down)))

# Save
write.csv(
  res_batch_df,
  "results/blood_BP_vs_BC_batch_adjusted/blood_BP_vs_BC_batch_adjusted_all_genes.csv",
  row.names = FALSE
)

write.csv(
  deg_batch,
  "results/blood_BP_vs_BC_batch_adjusted/blood_BP_vs_BC_batch_adjusted_DEG_padj005_log2FC1.csv",
  row.names = FALSE
)

write.csv(
  deg_batch_up,
  "results/blood_BP_vs_BC_batch_adjusted/blood_BP_vs_BC_batch_adjusted_DEG_UP_in_sepsis.csv",
  row.names = FALSE
)

write.csv(
  deg_batch_down,
  "results/blood_BP_vs_BC_batch_adjusted/blood_BP_vs_BC_batch_adjusted_DEG_DOWN_in_sepsis.csv",
  row.names = FALSE
)

write_xlsx(
  list(
    all_genes = res_batch_df,
    DEG_all = deg_batch,
    DEG_up_in_sepsis = deg_batch_up,
    DEG_down_in_sepsis = deg_batch_down
  ),
  "results/blood_BP_vs_BC_batch_adjusted/blood_BP_vs_BC_batch_adjusted_DESeq2_results.xlsx"
)

# Volcano
p_volcano_batch <- EnhancedVolcano(
  res_batch_df,
  lab = res_batch_df$Gene,
  x = "log2FoldChange",
  y = "padj",
  title = "Blood: Sepsis vs Control",
  subtitle = "DESeq2 adjusted for batch",
  pCutoff = 0.05,
  FCcutoff = 1,
  pointSize = 2.0,
  labSize = 3.0
)

ggsave(
  "results/blood_BP_vs_BC_batch_adjusted/Volcano_blood_BP_vs_BC_batch_adjusted.png",
  p_volcano_batch,
  width = 8,
  height = 7,
  dpi = 300
)

message("DONE: Batch-adjusted Blood BP vs BC DESeq2 analysis completed.")