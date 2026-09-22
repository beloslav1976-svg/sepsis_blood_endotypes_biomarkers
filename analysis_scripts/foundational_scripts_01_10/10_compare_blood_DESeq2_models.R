# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 10: compare unadjusted and batch-adjusted blood DESeq2
# ============================================================

library(tidyverse)
library(writexl)

dir.create("results/blood_BP_vs_BC_model_comparison", recursive = TRUE, showWarnings = FALSE)

# Load unadjusted results
res_simple <- read.csv(
  "results/blood_BP_vs_BC/blood_BP_vs_BC_all_genes.csv",
  stringsAsFactors = FALSE
)

deg_simple <- read.csv(
  "results/blood_BP_vs_BC/blood_BP_vs_BC_DEG_padj005_log2FC1.csv",
  stringsAsFactors = FALSE
)

# Load batch-adjusted results
res_batch <- read.csv(
  "results/blood_BP_vs_BC_batch_adjusted/blood_BP_vs_BC_batch_adjusted_all_genes.csv",
  stringsAsFactors = FALSE
)

deg_batch <- read.csv(
  "results/blood_BP_vs_BC_batch_adjusted/blood_BP_vs_BC_batch_adjusted_DEG_padj005_log2FC1.csv",
  stringsAsFactors = FALSE
)

# Add direction
deg_simple <- deg_simple %>%
  mutate(direction_simple = ifelse(log2FoldChange > 0, "UP", "DOWN"))

deg_batch <- deg_batch %>%
  mutate(direction_batch = ifelse(log2FoldChange > 0, "UP", "DOWN"))

# Compare all genes
comparison_all <- res_simple %>%
  dplyr::select(
    Gene,
    baseMean_simple = baseMean,
    log2FC_simple = log2FoldChange,
    padj_simple = padj
  ) %>%
  left_join(
    res_batch %>%
      dplyr::select(
        Gene,
        baseMean_batch = baseMean,
        log2FC_batch = log2FoldChange,
        padj_batch = padj
      ),
    by = "Gene"
  ) %>%
  mutate(
    DEG_simple = !is.na(padj_simple) & padj_simple < 0.05 & abs(log2FC_simple) >= 1,
    DEG_batch = !is.na(padj_batch) & padj_batch < 0.05 & abs(log2FC_batch) >= 1,
    direction_simple = case_when(
      DEG_simple & log2FC_simple > 0 ~ "UP",
      DEG_simple & log2FC_simple < 0 ~ "DOWN",
      TRUE ~ "not_DEG"
    ),
    direction_batch = case_when(
      DEG_batch & log2FC_batch > 0 ~ "UP",
      DEG_batch & log2FC_batch < 0 ~ "DOWN",
      TRUE ~ "not_DEG"
    ),
    core_DEG = DEG_simple & DEG_batch & direction_simple == direction_batch
  )

# Core DEG: significant in both models and same direction
core_deg <- comparison_all %>%
  filter(core_DEG == TRUE) %>%
  arrange(padj_batch)

core_up <- core_deg %>%
  filter(direction_batch == "UP")

core_down <- core_deg %>%
  filter(direction_batch == "DOWN")

# Genes significant only in simple model
simple_only <- comparison_all %>%
  filter(DEG_simple == TRUE, DEG_batch == FALSE)

# Genes significant only in batch-adjusted model
batch_only <- comparison_all %>%
  filter(DEG_simple == FALSE, DEG_batch == TRUE)

# Direction conflicts
direction_conflict <- comparison_all %>%
  filter(
    DEG_simple == TRUE,
    DEG_batch == TRUE,
    direction_simple != direction_batch
  )

# Summary
print(paste("Simple DEG:", nrow(deg_simple)))
print(paste("Batch-adjusted DEG:", nrow(deg_batch)))
print(paste("Core DEG same direction:", nrow(core_deg)))
print(paste("Core UP:", nrow(core_up)))
print(paste("Core DOWN:", nrow(core_down)))
print(paste("Simple only:", nrow(simple_only)))
print(paste("Batch only:", nrow(batch_only)))
print(paste("Direction conflicts:", nrow(direction_conflict)))

# Top core genes
print("Top 30 core UP:")
print(head(core_up, 30))

print("Top 30 core DOWN:")
print(head(core_down, 30))

# Save
write.csv(
  comparison_all,
  "results/blood_BP_vs_BC_model_comparison/blood_model_comparison_all_genes.csv",
  row.names = FALSE
)

write.csv(
  core_deg,
  "results/blood_BP_vs_BC_model_comparison/blood_core_DEG_same_direction.csv",
  row.names = FALSE
)

write.csv(
  core_up,
  "results/blood_BP_vs_BC_model_comparison/blood_core_UP_in_sepsis.csv",
  row.names = FALSE
)

write.csv(
  core_down,
  "results/blood_BP_vs_BC_model_comparison/blood_core_DOWN_in_sepsis.csv",
  row.names = FALSE
)

write_xlsx(
  list(
    all_genes_comparison = comparison_all,
    core_DEG_same_direction = core_deg,
    core_UP_in_sepsis = core_up,
    core_DOWN_in_sepsis = core_down,
    simple_only = simple_only,
    batch_only = batch_only,
    direction_conflict = direction_conflict
  ),
  "results/blood_BP_vs_BC_model_comparison/blood_DESeq2_model_comparison.xlsx"
)

message("DONE: model comparison completed.")