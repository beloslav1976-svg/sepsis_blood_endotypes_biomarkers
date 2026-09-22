# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 02: import Ion AmpliSeq bcmatrix files
# ============================================================

# Пакет для чтения Excel .xls
if (!requireNamespace("readxl", quietly = TRUE)) {
  install.packages("readxl")
}

library(readxl)
library(tidyverse)

# Список bcmatrix-файлов
chip_files <- list.files(
  path = "data/chips_raw",
  pattern = "\\.bcmatrix\\.xls$",
  full.names = TRUE
)

# Проверяем, сколько файлов найдено
length(chip_files)

# Показываем имена файлов
basename(chip_files)

# Берём первый файл для проверки
test_file <- chip_files[1]
test_file

# Читаем bcmatrix как текстовую tab-delimited таблицу
raw1 <- read.delim(
  test_file,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Размер таблицы
print(dim(raw1))

# Названия колонок
print(names(raw1))

# Первые строки и первые 10 колонок
print(head(raw1[, 1:min(10, ncol(raw1))], 10))