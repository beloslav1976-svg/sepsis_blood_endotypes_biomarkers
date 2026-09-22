# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 07: add chip/batch information to clinical metadata
# ============================================================

library(tidyverse)
library(writexl)

# Читаем metadata клинических образцов
metadata <- read.csv(
  "data/metadata_clinical_template.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Читаем карту проб из bc_summary
sample_map <- read.csv(
  "data/sample_map_from_bc_summary.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Оставляем только нужные колонки из sample_map
batch_map <- sample_map %>%
  dplyr::select(
    Sample.Name,
    Barcode.ID,
    Mapped.Reads,
    Valid.Reads,
    Targets.Detected,
    summary_file,
    chip_id
  ) %>%
  dplyr::rename(
    sample_id = Sample.Name,
    barcode_id = Barcode.ID,
    mapped_reads = Mapped.Reads,
    valid_reads = Valid.Reads,
    targets_detected = Targets.Detected
  )

# Добавляем batch/chip к metadata
metadata2 <- metadata %>%
  left_join(batch_map, by = "sample_id") %>%
  mutate(
    chip_short = str_match(chip_id, "AmpliSeq_([^_]+)_s5")[, 2],
    batch = paste0("chip_", chip_short)
  )

# Проверки
print(dim(metadata2))
print(metadata2)

# Проверка, есть ли образцы без batch
print(metadata2 %>% filter(is.na(batch)))

# Распределение образцов по типам
print(table(metadata2$sample_type))

# Распределение sample_type по batch
print(table(metadata2$batch, metadata2$sample_type))

# Распределение material/condition
print(table(metadata2$material, metadata2$condition))

# Сохраняем финальную metadata для DESeq2
write.csv(
  metadata2,
  "data/metadata_clinical.csv",
  row.names = FALSE
)

write_xlsx(
  metadata2,
  "data/metadata_clinical.xlsx"
)

message("DONE: metadata_clinical.csv and metadata_clinical.xlsx created.")