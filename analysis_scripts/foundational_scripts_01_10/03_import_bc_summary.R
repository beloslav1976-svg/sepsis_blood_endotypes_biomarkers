# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 03: inspect Ion AmpliSeq bc_summary files
# ============================================================

library(tidyverse)

# Список bc_summary файлов
summary_files <- list.files(
  path = "data/chips_summary",
  pattern = "bc_summary.*\\.xls$",
  full.names = TRUE
)

# Сколько файлов найдено
print(length(summary_files))

# Имена файлов
print(basename(summary_files))

# Берём первый файл
test_summary <- summary_files[1]
print(test_summary)

# Смотрим первые строки как текст
lines1 <- readLines(test_summary, warn = FALSE)
print(lines1)

# Пробуем прочитать как таблицу с табуляцией
summary1 <- read.delim(
  test_summary,
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Размер таблицы
print(dim(summary1))

# Названия колонок
print(names(summary1))

# Содержимое таблицы
print(summary1)