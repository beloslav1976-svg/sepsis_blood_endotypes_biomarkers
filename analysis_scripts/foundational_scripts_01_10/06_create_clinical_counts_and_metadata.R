# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 06: create clinical counts matrix and metadata
# ============================================================

library(tidyverse)
library(writexl)

# Читаем полную матрицу counts
counts_all <- read.csv(
  "data/counts_all.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Все образцы, кроме Gene
all_samples <- setdiff(names(counts_all), "Gene")

# Оставляем только клинические образцы:
# BP, UP, BC, UC
clinical_samples <- all_samples[
  grepl("^(BP|UP|BC|UC)[0-9]+$", all_samples)
]

# Проверяем, что осталось
print(length(all_samples))
print(length(clinical_samples))
print(clinical_samples)

# Создаём чистую матрицу counts
counts_clinical <- counts_all[, c("Gene", clinical_samples)]

# Проверки
print(dim(counts_all))
print(dim(counts_clinical))

# Сохраняем чистую матрицу
write.csv(
  counts_clinical,
  "data/counts_clinical.csv",
  row.names = FALSE
)

write_xlsx(
  counts_clinical,
  "data/counts_clinical.xlsx"
)

# ============================================================
# Создаём metadata для клинических образцов
# ============================================================

metadata <- data.frame(
  sample_id = clinical_samples,
  stringsAsFactors = FALSE
)

metadata <- metadata %>%
  mutate(
    sample_type = case_when(
      grepl("^BP[0-9]+$", sample_id) ~ "BP",
      grepl("^UP[0-9]+$", sample_id) ~ "UP",
      grepl("^BC[0-9]+$", sample_id) ~ "BC",
      grepl("^UC[0-9]+$", sample_id) ~ "UC",
      TRUE ~ "other"
    ),

    material = case_when(
      sample_type %in% c("BP", "BC") ~ "blood",
      sample_type %in% c("UP", "UC") ~ "urine",
      TRUE ~ "other"
    ),

    condition = case_when(
      sample_type %in% c("BP", "UP") ~ "sepsis",
      sample_type %in% c("BC", "UC") ~ "control",
      TRUE ~ "other"
    ),

    patient_number = str_extract(sample_id, "[0-9]+"),

    patient_id = case_when(
      sample_type %in% c("BP", "UP") ~ paste0("P", patient_number),
      sample_type == "BC" ~ paste0("BC", patient_number),
      sample_type == "UC" ~ paste0("UC", patient_number),
      TRUE ~ sample_id
    )
  ) %>%
  dplyr::select(
    sample_id,
    patient_id,
    patient_number,
    sample_type,
    material,
    condition
  )