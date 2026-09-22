# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 04: build sample map from all bc_summary files
# ============================================================

library(tidyverse)
library(readr)
library(writexl)

summary_files <- list.files(
  path = "data/chips_summary",
  pattern = "bc_summary.*\\.xls$",
  full.names = TRUE
)

print(length(summary_files))
print(basename(summary_files))

read_one_summary <- function(file) {

  x <- read.delim(
    file,
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  x$summary_file <- basename(file)
  x$chip_id <- gsub("\\.bc_summary\\.xls$", "", basename(file))

  return(x)
}

# ВАЖНО: bind_rows объединяет таблицы даже если набор колонок немного отличается
sample_map <- dplyr::bind_rows(
  lapply(summary_files, read_one_summary)
)

# Переименуем колонки в удобный формат
names(sample_map) <- make.names(names(sample_map))

# Смотрим результат
print(dim(sample_map))
print(names(sample_map))
print(sample_map)

# Проверка всех sample names
print(table(sample_map$Sample.Name))

# Проверка повторяющихся sample names
duplicated_samples <- sample_map$Sample.Name[duplicated(sample_map$Sample.Name)]
print(unique(duplicated_samples))

# Сохраняем карту проб
write.csv(
  sample_map,
  "data/sample_map_from_bc_summary.csv",
  row.names = FALSE
)

write_xlsx(
  sample_map,
  "data/sample_map_from_bc_summary.xlsx"
)