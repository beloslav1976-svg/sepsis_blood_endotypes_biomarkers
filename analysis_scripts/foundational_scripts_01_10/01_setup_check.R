# ============================================================
# Sepsis RNA-seq DESeq2 project
# Script 01: setup and package check
# ============================================================

library(DESeq2)
library(tidyverse)
library(readr)
library(writexl)
library(pheatmap)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)

# Проверка рабочей папки проекта
getwd()

# Проверка структуры проекта
dir()

# Создать папки, если их вдруг нет
dir.create("data", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)
dir.create("scripts", showWarnings = FALSE)

# Информация о R и пакетах
sessionInfo()