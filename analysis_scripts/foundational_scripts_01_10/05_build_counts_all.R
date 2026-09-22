# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 05: build combined raw counts matrix from bcmatrix files
# ============================================================

library(tidyverse)
library(readr)
library(writexl)

# Загружаем sample map
sample_map <- read.csv(
  "data/sample_map_from_bc_summary.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# Список raw bcmatrix файлов
chip_files <- list.files(
  path = "data/chips_raw",
  pattern = "\\.bcmatrix\\.xls$",
  full.names = TRUE
)

print(length(chip_files))
print(basename(chip_files))

read_one_bcmatrix <- function(file) {

  message("Reading: ", basename(file))

  # chip_id должен совпадать с chip_id из sample_map
  chip_id <- gsub("\\.bcmatrix\\.xls$", "", basename(file))

  # Читаем bcmatrix как tab-delimited файл
  x <- read.delim(
    file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  # Проверка базовых колонок
  if (!"Gene" %in% names(x)) {
    stop("No Gene column in file: ", basename(file))
  }

  # Колонки counts
  count_cols <- grep("^IonCode_", names(x), value = TRUE)

  message("Found count columns: ", paste(count_cols, collapse = ", "))

  # Берём карту проб для этого чипа
  map_chip <- sample_map %>%
    filter(chip_id == !!chip_id)

  if (nrow(map_chip) == 0) {
    stop("No matching bc_summary for chip_id: ", chip_id)
  }

  # Оставляем только те IonCode, которые есть и в bcmatrix, и в summary
  matched_cols <- intersect(count_cols, map_chip$Barcode.ID)

  message("Matched columns: ", paste(matched_cols, collapse = ", "))

  if (length(matched_cols) == 0) {
    stop("No matched IonCode columns for chip_id: ", chip_id)
  }

  # Подтаблица Gene + counts
  y <- x[, c("Gene", matched_cols)]

  # Переименовываем IonCode в реальные sample names
  new_names <- map_chip$Sample.Name[match(matched_cols, map_chip$Barcode.ID)]
  names(y) <- c("Gene", new_names)

  return(y)
}

# Читаем все чипы
count_list <- lapply(chip_files, read_one_bcmatrix)

# Объединяем по Gene
counts_all_df <- Reduce(
  function(x, y) full_join(x, y, by = "Gene"),
  count_list
)

# Если где-то NA после объединения — заменяем на 0
counts_all_df[is.na(counts_all_df)] <- 0

# Проверки
print(dim(counts_all_df))
print(names(counts_all_df)[1:20])
print(head(counts_all_df[, 1:min(10, ncol(counts_all_df))]))

# Проверяем дубликаты генов
print(sum(duplicated(counts_all_df$Gene)))

# Проверяем дубликаты sample columns
sample_cols <- setdiff(names(counts_all_df), "Gene")
print(sample_cols[duplicated(sample_cols)])

# Сохраняем итоговую матрицу
write.csv(
  counts_all_df,
  "data/counts_all.csv",
  row.names = FALSE
)

write_xlsx(
  counts_all_df,
  "data/counts_all.xlsx"
)

# Также сохраняем только размер и имена образцов
sample_names <- data.frame(sample_id = sample_cols)

write.csv(
  sample_names,
  "data/sample_names_from_counts_all.csv",
  row.names = FALSE
)

write_xlsx(
  sample_names,
  "data/sample_names_from_counts_all.xlsx"
)

message("DONE: counts_all.csv and counts_all.xlsx created.")