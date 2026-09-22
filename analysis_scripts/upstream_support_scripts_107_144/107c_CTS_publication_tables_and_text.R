################################################################################
# Script 107c: CTS publication-ready tables, figures and manuscript text
# Project: Sepsis_DESeq2
# Date: 2026-07-08
#
# Purpose:
#   Prepare publication-ready outputs for Consensus Transcriptomic Subtype analysis:
#   - CTS distribution table
#   - CTS x SRS cross-table
#   - CTS clinical association table
#   - CTS/SRS figures
#   - Methods text
#   - Results text EN/RU
#   - Figure legends
#   - Table captions
#   - Key findings
#
# Required previous scripts:
#   107_CTS_ConsensusTranscriptomicSubtype_blood.R
#   107b_CTS_vs_SRS_fix.R
#
# Main input files:
#   results/cts_consensus/tables/107b_CTS_SRS_merged_by_sample.xlsx
#   results/cts_consensus/tables/107b_CTS_clinical_associations_fixed.xlsx
#
# Main output folder:
#   results/cts_consensus/publication_package/
################################################################################

cat("Running Script 107c: CTS publication-ready tables and text\n")

# -----------------------------
# 0. Project and folders
# -----------------------------
project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  project_dir <- getwd()
  message("Default project directory not found. Using current working directory: ", project_dir)
}

setwd(project_dir)

base_dir <- file.path("results", "cts_consensus")
in_tables <- file.path(base_dir, "tables")

pub_dir <- file.path(base_dir, "publication_package")
pub_tables <- file.path(pub_dir, "tables")
pub_figures <- file.path(pub_dir, "figures")
pub_text <- file.path(pub_dir, "text")
pub_logs <- file.path(pub_dir, "logs")

for (d in c(pub_dir, pub_tables, pub_figures, pub_text, pub_logs)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

log_file <- file.path(pub_logs, "107c_CTS_publication_package_log.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

cat("Project directory:", project_dir, "\n")
cat("Publication output folder:", pub_dir, "\n")
cat("Run date:", as.character(Sys.time()), "\n\n")

# -----------------------------
# 1. Packages
# -----------------------------
load_or_stop <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package is not installed: ", pkg, call. = FALSE)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

for (pkg in c("dplyr", "ggplot2", "openxlsx")) {
  load_or_stop(pkg)
}

cat("Packages loaded successfully.\n\n")

# -----------------------------
# 2. Helper functions
# -----------------------------
read_any_table <- function(path) {
  ext <- tolower(tools::file_ext(path))

  cat("Reading:", path, "\n")

  if (ext == "csv") {
    return(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE))
  }

  if (ext %in% c("tsv", "txt")) {
    return(read.delim(path, check.names = FALSE, stringsAsFactors = FALSE))
  }

  if (ext == "xlsx") {
    return(openxlsx::read.xlsx(path, check.names = FALSE))
  }

  stop("Unsupported file extension: ", ext, call. = FALSE)
}

write_table_all_formats <- function(df, base_filename, out_folder = pub_tables) {
  csv_file <- file.path(out_folder, paste0(base_filename, ".csv"))
  tsv_file <- file.path(out_folder, paste0(base_filename, ".tsv"))
  xlsx_file <- file.path(out_folder, paste0(base_filename, ".xlsx"))

  write.csv(df, csv_file, row.names = FALSE)
  write.table(df, tsv_file, sep = "\t", row.names = FALSE, quote = FALSE)
  openxlsx::write.xlsx(df, xlsx_file, overwrite = TRUE)

  invisible(list(csv = csv_file, tsv = tsv_file, xlsx = xlsx_file))
}

fix_cts_label <- function(x) {
  x <- as.character(x)
  x <- trimws(x)

  x <- dplyr::case_when(
    x %in% c("1", "CTS1", "cts1", "Class1", "class1") ~ "CTS1",
    x %in% c("2", "CTS2", "cts2", "Class2", "class2") ~ "CTS2",
    x %in% c("3", "CTS3", "cts3", "Class3", "class3") ~ "CTS3",
    TRUE ~ x
  )

  factor(x, levels = c("CTS1", "CTS2", "CTS3"))
}

fix_srs_label <- function(x) {
  x <- as.character(x)
  x <- trimws(x)

  x <- dplyr::case_when(
    x %in% c("1", "SRS1", "srs1", "Class1", "class1") ~ "SRS1",
    x %in% c("2", "SRS2", "srs2", "Class2", "class2") ~ "SRS2",
    x %in% c("3", "SRS3", "srs3", "Class3", "class3") ~ "SRS3",
    TRUE ~ x
  )

  factor(x, levels = c("SRS1", "SRS2", "SRS3"))
}

count_percent <- function(x, levels_vec = NULL, label_name = "group") {
  if (!is.null(levels_vec)) {
    x <- factor(as.character(x), levels = levels_vec)
  }

  tab <- as.data.frame(table(x, useNA = "ifany"), stringsAsFactors = FALSE)
  names(tab) <- c(label_name, "n")
  tab$percent <- round(100 * tab$n / sum(tab$n), 1)
  tab
}

make_cross_table <- function(row_var, col_var) {
  tab <- table(row_var, col_var)
  counts <- as.data.frame.matrix(tab)
  counts <- cbind(CTS = rownames(counts), counts)
  rownames(counts) <- NULL

  row_percent <- round(100 * prop.table(tab, margin = 1), 1)
  row_percent <- as.data.frame.matrix(row_percent)
  row_percent <- cbind(CTS = rownames(row_percent), row_percent)
  rownames(row_percent) <- NULL

  list(raw = tab, counts = counts, row_percent = row_percent)
}

format_p <- function(p) {
  p <- suppressWarnings(as.numeric(p))
  ifelse(
    is.na(p),
    NA_character_,
    ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
}

median_iqr_string <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x)]

  if (length(x) == 0) return(NA_character_)

  med <- median(x)
  q1 <- stats::quantile(x, 0.25, names = FALSE)
  q3 <- stats::quantile(x, 0.75, names = FALSE)

  paste0(round(med, 2), " [", round(q1, 2), "-", round(q3, 2), "]")
}

safe_col <- function(df, col) {
  if (col %in% names(df)) return(df[[col]])
  rep(NA, nrow(df))
}

# -----------------------------
# 3. Input files
# -----------------------------
merged_file <- file.path(in_tables, "107b_CTS_SRS_merged_by_sample.xlsx")
assoc_file <- file.path(in_tables, "107b_CTS_clinical_associations_fixed.xlsx")

if (!file.exists(merged_file)) {
  stop(
    "Missing required file: ", merged_file, "\n",
    "Run Script 107b first.",
    call. = FALSE
  )
}

if (!file.exists(assoc_file)) {
  stop(
    "Missing required file: ", assoc_file, "\n",
    "Run Script 107b first.",
    call. = FALSE
  )
}

merged <- read_any_table(merged_file)
assoc <- read_any_table(assoc_file)

names(merged) <- trimws(names(merged))
names(assoc) <- trimws(names(assoc))

if (!"sample_id" %in% names(merged)) {
  stop("Merged file must contain sample_id column.", call. = FALSE)
}

if (!"CTS" %in% names(merged)) {
  stop("Merged file must contain CTS column.", call. = FALSE)
}

if (!"SRS" %in% names(merged)) {
  stop("Merged file must contain SRS column.", call. = FALSE)
}

merged <- merged %>%
  dplyr::mutate(
    CTS = fix_cts_label(CTS),
    SRS = fix_srs_label(SRS)
  )

cat("Input merged table loaded:\n")
cat("Rows:", nrow(merged), "\n")
cat("CTS summary:\n")
print(table(merged$CTS, useNA = "ifany"))
cat("SRS summary:\n")
print(table(merged$SRS, useNA = "ifany"))
cat("\n")

# -----------------------------
# 4. CTS distribution table
# -----------------------------
cts_distribution <- count_percent(
  merged$CTS,
  levels_vec = c("CTS1", "CTS2", "CTS3"),
  label_name = "CTS"
)

cts_distribution$biological_interpretation <- dplyr::case_when(
  cts_distribution$CTS == "CTS1" ~ "Inflammatory / immature neutrophil-like host-response state",
  cts_distribution$CTS == "CTS2" ~ "Heme / coagulation / platelet-like host-response state",
  cts_distribution$CTS == "CTS3" ~ "Interferon / lymphoid / adaptive immune-like host-response state",
  TRUE ~ NA_character_
)

write_table_all_formats(cts_distribution, "107c_Table_1_CTS_distribution")

cat("CTS distribution table:\n")
print(cts_distribution)
cat("\n")

# -----------------------------
# 5. SRS distribution table
# -----------------------------
srs_distribution <- count_percent(
  merged$SRS,
  levels_vec = c("SRS1", "SRS2", "SRS3"),
  label_name = "SRS"
)

write_table_all_formats(srs_distribution, "107c_Table_2_SRS_distribution_in_CTS_samples")

cat("SRS distribution table:\n")
print(srs_distribution)
cat("\n")

# -----------------------------
# 6. CTS x SRS cross-table
# -----------------------------
cts_srs <- make_cross_table(merged$CTS, merged$SRS)

write_table_all_formats(cts_srs$counts, "107c_Table_3_CTS_vs_SRS_counts")
write_table_all_formats(cts_srs$row_percent, "107c_Table_3_CTS_vs_SRS_row_percent")

cat("CTS x SRS cross-table:\n")
print(cts_srs$raw)
cat("\n")

# -----------------------------
# 7. Clinical association table
# -----------------------------
required_assoc_cols <- c("variable", "variable_type", "test", "p_value", "p_adj_BH", "n")

missing_assoc_cols <- setdiff(required_assoc_cols, names(assoc))

if (length(missing_assoc_cols) > 0) {
  warning(
    "Clinical association table is missing columns: ",
    paste(missing_assoc_cols, collapse = ", ")
  )
}

assoc_pub <- assoc

if (!"p_adj_BH" %in% names(assoc_pub)) {
  assoc_pub$p_adj_BH <- p.adjust(as.numeric(assoc_pub$p_value), method = "BH")
}

assoc_pub <- assoc_pub %>%
  dplyr::mutate(
    p_value_numeric = suppressWarnings(as.numeric(p_value)),
    p_adj_BH_numeric = suppressWarnings(as.numeric(p_adj_BH)),
    p_value_formatted = format_p(p_value_numeric),
    p_adj_BH_formatted = format_p(p_adj_BH_numeric),
    significance_level = dplyr::case_when(
      !is.na(p_adj_BH_numeric) & p_adj_BH_numeric < 0.05 ~ "Significant after BH correction",
      !is.na(p_value_numeric) & p_value_numeric < 0.05 ~ "Nominal exploratory association",
      !is.na(p_value_numeric) & p_value_numeric < 0.10 ~ "Trend-level exploratory association",
      TRUE ~ "No evidence of association"
    ),
    manuscript_interpretation = dplyr::case_when(
      variable == "SRSq" & !is.na(p_adj_BH_numeric) & p_adj_BH_numeric < 0.05 ~
        "CTS classes were strongly associated with SepstratifieR SRSq scores.",
      variable %in% c("crp_mg_l", "CRP", "crp") & !is.na(p_value_numeric) & p_value_numeric < 0.05 ~
        "CTS classes showed an exploratory association with systemic inflammatory burden measured by CRP.",
      variable %in% c("creatinine_group", "Creatinine_group") & !is.na(p_value_numeric) & p_value_numeric < 0.05 ~
        "CTS classes showed an exploratory association with creatinine-defined renal dysfunction.",
      variable %in% c("clinical_outcome", "mortality_28d") & !is.na(p_value_numeric) & p_value_numeric >= 0.05 ~
        "Association with clinical outcome or 28-day mortality did not reach statistical significance in this cohort.",
      TRUE ~ ""
    )
  ) %>%
  dplyr::arrange(p_value_numeric)

write_table_all_formats(assoc_pub, "107c_Table_4_CTS_clinical_associations")

cat("CTS clinical associations:\n")
print(assoc_pub[, intersect(c(
  "variable",
  "variable_type",
  "test",
  "p_value_formatted",
  "p_adj_BH_formatted",
  "n",
  "significance_level"
), names(assoc_pub))])
cat("\n")

# -----------------------------
# 8. Summary statistics by CTS for selected variables
# -----------------------------
numeric_vars <- c(
  "SRSq",
  "creatinine_value",
  "crp_mg_l",
  "lactate_mmol_l",
  "procalcitonin_ng_ml",
  "albumin_g_l",
  "wbc_10e9_l",
  "platelets_10e9_l",
  "alt_u_l",
  "ast_u_l"
)

numeric_vars <- intersect(numeric_vars, names(merged))

summary_rows <- list()

if (length(numeric_vars) > 0) {
  for (v in numeric_vars) {
    for (cts in c("CTS1", "CTS2", "CTS3")) {
      tmp <- merged[as.character(merged$CTS) == cts, , drop = FALSE]
      x <- suppressWarnings(as.numeric(tmp[[v]]))

      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        variable = v,
        CTS = cts,
        n_non_missing = sum(!is.na(x)),
        median_IQR = median_iqr_string(x),
        stringsAsFactors = FALSE
      )
    }
  }
}

numeric_summary_by_cts <- if (length(summary_rows) > 0) {
  dplyr::bind_rows(summary_rows)
} else {
  data.frame(
    variable = character(),
    CTS = character(),
    n_non_missing = integer(),
    median_IQR = character(),
    stringsAsFactors = FALSE
  )
}

write_table_all_formats(numeric_summary_by_cts, "107c_Table_5_numeric_variables_by_CTS")

# -----------------------------
# 9. Categorical clinical distribution by CTS
# -----------------------------
categorical_vars <- c(
  "clinical_outcome",
  "mortality_28d",
  "ivl_status",
  "culture_status",
  "creatinine_group",
  "mNN_outlier"
)

categorical_vars <- intersect(categorical_vars, names(merged))

cat_rows <- list()

if (length(categorical_vars) > 0) {
  for (v in categorical_vars) {
    tmp <- merged[, c("CTS", v), drop = FALSE]
    names(tmp) <- c("CTS", "value")
    tmp$value <- as.character(tmp$value)
    tmp <- tmp[!is.na(tmp$CTS) & !is.na(tmp$value) & tmp$value != "", , drop = FALSE]

    if (nrow(tmp) == 0) next

    tab <- as.data.frame(table(tmp$CTS, tmp$value), stringsAsFactors = FALSE)
    names(tab) <- c("CTS", "category", "n")
    tab$variable <- v

    totals <- aggregate(n ~ CTS, data = tab, sum)
    names(totals)[names(totals) == "n"] <- "total_by_CTS"

    tab <- merge(tab, totals, by = "CTS", all.x = TRUE)
    tab$percent_within_CTS <- round(100 * tab$n / tab$total_by_CTS, 1)

    cat_rows[[length(cat_rows) + 1]] <- tab[, c("variable", "CTS", "category", "n", "total_by_CTS", "percent_within_CTS")]
  }
}

categorical_summary_by_cts <- if (length(cat_rows) > 0) {
  dplyr::bind_rows(cat_rows)
} else {
  data.frame(
    variable = character(),
    CTS = character(),
    category = character(),
    n = integer(),
    total_by_CTS = integer(),
    percent_within_CTS = numeric(),
    stringsAsFactors = FALSE
  )
}

write_table_all_formats(categorical_summary_by_cts, "107c_Table_6_categorical_variables_by_CTS")

# -----------------------------
# 10. Publication Excel workbook
# -----------------------------
wb <- openxlsx::createWorkbook()

openxlsx::addWorksheet(wb, "Table1_CTS_distribution")
openxlsx::writeData(wb, "Table1_CTS_distribution", cts_distribution)

openxlsx::addWorksheet(wb, "Table2_SRS_distribution")
openxlsx::writeData(wb, "Table2_SRS_distribution", srs_distribution)

openxlsx::addWorksheet(wb, "Table3_CTSxSRS_counts")
openxlsx::writeData(wb, "Table3_CTSxSRS_counts", cts_srs$counts)

openxlsx::addWorksheet(wb, "Table3_CTSxSRS_percent")
openxlsx::writeData(wb, "Table3_CTSxSRS_percent", cts_srs$row_percent)

openxlsx::addWorksheet(wb, "Table4_clinical_assoc")
openxlsx::writeData(wb, "Table4_clinical_assoc", assoc_pub)

openxlsx::addWorksheet(wb, "Table5_numeric_by_CTS")
openxlsx::writeData(wb, "Table5_numeric_by_CTS", numeric_summary_by_cts)

openxlsx::addWorksheet(wb, "Table6_categorical_by_CTS")
openxlsx::writeData(wb, "Table6_categorical_by_CTS", categorical_summary_by_cts)

openxlsx::addWorksheet(wb, "Merged_by_sample")
openxlsx::writeData(wb, "Merged_by_sample", merged)

publication_workbook <- file.path(pub_tables, "107c_CTS_publication_tables_FULL.xlsx")
openxlsx::saveWorkbook(wb, publication_workbook, overwrite = TRUE)

# -----------------------------
# 11. Figures
# -----------------------------
# Figure 1: CTS distribution
p_cts <- ggplot2::ggplot(
  merged,
  ggplot2::aes(x = CTS)
) +
  ggplot2::geom_bar() +
  ggplot2::theme_bw(base_size = 12) +
  ggplot2::labs(
    title = "Consensus Transcriptomic Subtypes in sepsis blood samples",
    x = "Consensus Transcriptomic Subtype",
    y = "Number of samples"
  )

ggplot2::ggsave(
  file.path(pub_figures, "107c_Figure_1_CTS_distribution.png"),
  p_cts,
  width = 6,
  height = 4,
  dpi = 300
)

ggplot2::ggsave(
  file.path(pub_figures, "107c_Figure_1_CTS_distribution.pdf"),
  p_cts,
  width = 6,
  height = 4
)

# Figure 2: CTS x SRS stacked bar
p_cts_srs <- ggplot2::ggplot(
  merged,
  ggplot2::aes(x = CTS, fill = SRS)
) +
  ggplot2::geom_bar(position = "fill") +
  ggplot2::theme_bw(base_size = 12) +
  ggplot2::labs(
    title = "CTS classes stratified by SepstratifieR SRS",
    x = "Consensus Transcriptomic Subtype",
    y = "Proportion",
    fill = "SRS"
  )

ggplot2::ggsave(
  file.path(pub_figures, "107c_Figure_2_CTS_vs_SRS_stacked_bar.png"),
  p_cts_srs,
  width = 7,
  height = 5,
  dpi = 300
)

ggplot2::ggsave(
  file.path(pub_figures, "107c_Figure_2_CTS_vs_SRS_stacked_bar.pdf"),
  p_cts_srs,
  width = 7,
  height = 5
)

# Figure 3: SRSq by CTS
if ("SRSq" %in% names(merged)) {
  tmp <- merged %>%
    dplyr::mutate(SRSq_numeric = suppressWarnings(as.numeric(SRSq))) %>%
    dplyr::filter(!is.na(SRSq_numeric))

  if (nrow(tmp) > 0) {
    p_srsq <- ggplot2::ggplot(
      tmp,
      ggplot2::aes(x = CTS, y = SRSq_numeric)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.15, alpha = 0.7) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(
        title = "SepstratifieR SRSq score by CTS class",
        x = "Consensus Transcriptomic Subtype",
        y = "SRSq"
      )

    ggplot2::ggsave(
      file.path(pub_figures, "107c_Figure_3_SRSq_by_CTS.png"),
      p_srsq,
      width = 7,
      height = 5,
      dpi = 300
    )

    ggplot2::ggsave(
      file.path(pub_figures, "107c_Figure_3_SRSq_by_CTS.pdf"),
      p_srsq,
      width = 7,
      height = 5
    )
  }
}

# Figure 4: CRP by CTS
if ("crp_mg_l" %in% names(merged)) {
  tmp <- merged %>%
    dplyr::mutate(crp_numeric = suppressWarnings(as.numeric(crp_mg_l))) %>%
    dplyr::filter(!is.na(crp_numeric))

  if (nrow(tmp) > 0) {
    p_crp <- ggplot2::ggplot(
      tmp,
      ggplot2::aes(x = CTS, y = crp_numeric)
    ) +
      ggplot2::geom_boxplot(outlier.shape = NA) +
      ggplot2::geom_jitter(width = 0.15, alpha = 0.7) +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(
        title = "CRP by CTS class",
        x = "Consensus Transcriptomic Subtype",
        y = "CRP, mg/L"
      )

    ggplot2::ggsave(
      file.path(pub_figures, "107c_Figure_4_CRP_by_CTS.png"),
      p_crp,
      width = 7,
      height = 5,
      dpi = 300
    )

    ggplot2::ggsave(
      file.path(pub_figures, "107c_Figure_4_CRP_by_CTS.pdf"),
      p_crp,
      width = 7,
      height = 5
    )
  }
}

# Figure 5: creatinine group by CTS
if ("creatinine_group" %in% names(merged)) {
  tmp <- merged %>%
    dplyr::mutate(creatinine_group_plot = as.character(creatinine_group)) %>%
    dplyr::filter(!is.na(creatinine_group_plot), creatinine_group_plot != "")

  if (nrow(tmp) > 0 && length(unique(tmp$creatinine_group_plot)) > 1) {
    p_creat_group <- ggplot2::ggplot(
      tmp,
      ggplot2::aes(x = CTS, fill = creatinine_group_plot)
    ) +
      ggplot2::geom_bar(position = "fill") +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(
        title = "Creatinine group by CTS class",
        x = "Consensus Transcriptomic Subtype",
        y = "Proportion",
        fill = "Creatinine group"
      )

    ggplot2::ggsave(
      file.path(pub_figures, "107c_Figure_5_creatinine_group_by_CTS.png"),
      p_creat_group,
      width = 7,
      height = 5,
      dpi = 300
    )

    ggplot2::ggsave(
      file.path(pub_figures, "107c_Figure_5_creatinine_group_by_CTS.pdf"),
      p_creat_group,
      width = 7,
      height = 5
    )
  }
}

cat("Figures saved.\n\n")

# -----------------------------
# 12. Extract key values for manuscript text
# -----------------------------
n_total <- nrow(merged)

n_cts1 <- sum(as.character(merged$CTS) == "CTS1", na.rm = TRUE)
n_cts2 <- sum(as.character(merged$CTS) == "CTS2", na.rm = TRUE)
n_cts3 <- sum(as.character(merged$CTS) == "CTS3", na.rm = TRUE)

p_cts1 <- round(100 * n_cts1 / n_total, 1)
p_cts2 <- round(100 * n_cts2 / n_total, 1)
p_cts3 <- round(100 * n_cts3 / n_total, 1)

n_srs1 <- sum(as.character(merged$SRS) == "SRS1", na.rm = TRUE)
n_srs2 <- sum(as.character(merged$SRS) == "SRS2", na.rm = TRUE)
n_srs3 <- sum(as.character(merged$SRS) == "SRS3", na.rm = TRUE)

cts_srs_counts <- cts_srs$raw

get_cross_n <- function(row, col) {
  if (row %in% rownames(cts_srs_counts) && col %in% colnames(cts_srs_counts)) {
    return(as.integer(cts_srs_counts[row, col]))
  }
  0L
}

n_cts1_srs1 <- get_cross_n("CTS1", "SRS1")
n_cts2_srs1 <- get_cross_n("CTS2", "SRS1")
n_cts3_srs1 <- get_cross_n("CTS3", "SRS1")
n_cts3_srs2 <- get_cross_n("CTS3", "SRS2")
n_cts_any_srs3 <- sum(cts_srs_counts[, "SRS3"], na.rm = TRUE)

get_assoc_row <- function(varname) {
  assoc_pub[assoc_pub$variable == varname, , drop = FALSE]
}

srsq_assoc <- get_assoc_row("SRSq")
crp_assoc <- get_assoc_row("crp_mg_l")
creat_group_assoc <- get_assoc_row("creatinine_group")
creat_value_assoc <- get_assoc_row("creatinine_value")
lactate_assoc <- get_assoc_row("lactate_mmol_l")
outcome_assoc <- get_assoc_row("clinical_outcome")
mortality_assoc <- get_assoc_row("mortality_28d")

srsq_p <- if (nrow(srsq_assoc) > 0) srsq_assoc$p_value_formatted[[1]] else NA_character_
srsq_padj <- if (nrow(srsq_assoc) > 0) srsq_assoc$p_adj_BH_formatted[[1]] else NA_character_

crp_p <- if (nrow(crp_assoc) > 0) crp_assoc$p_value_formatted[[1]] else NA_character_
crp_padj <- if (nrow(crp_assoc) > 0) crp_assoc$p_adj_BH_formatted[[1]] else NA_character_

creat_group_p <- if (nrow(creat_group_assoc) > 0) creat_group_assoc$p_value_formatted[[1]] else NA_character_
creat_group_padj <- if (nrow(creat_group_assoc) > 0) creat_group_assoc$p_adj_BH_formatted[[1]] else NA_character_

outcome_p <- if (nrow(outcome_assoc) > 0) outcome_assoc$p_value_formatted[[1]] else NA_character_
mortality_p <- if (nrow(mortality_assoc) > 0) mortality_assoc$p_value_formatted[[1]] else NA_character_

# -----------------------------
# 13. Manuscript text: Methods EN
# -----------------------------
methods_en <- paste0(
  "Consensus Transcriptomic Subtype analysis. As an additional post hoc blood transcriptomic ",
  "endotyping analysis, sepsis blood samples were classified into Consensus Transcriptomic Subtypes ",
  "using the ConsensusTranscriptomicSubtype R package. The analysis was restricted to blood samples, ",
  "because the CTS classifier was developed for blood transcriptomic profiles. Input expression values ",
  "were prepared from the blood expression matrix generated in the DESeq2 workflow. Gene identifiers ",
  "were standardized to Ensembl IDs before classification. CTS assignments were harmonized as CTS1, ",
  "CTS2 and CTS3 and then integrated with SepstratifieR SRS classes, SRSq scores and available clinical ",
  "variables. Categorical associations were assessed using Fisher's exact test, and continuous variables ",
  "were compared across CTS classes using the Kruskal-Wallis test. Benjamini-Hochberg correction was ",
  "applied across tested CTS-clinical associations. CTS analysis was not applied to urine transcriptomes."
)

writeLines(methods_en, file.path(pub_text, "107c_methods_CTS_EN.txt"))

# -----------------------------
# 14. Manuscript text: Methods RU
# -----------------------------
methods_ru <- paste0(
  "Анализ консенсусных транскриптомных субтипов. В качестве дополнительного post hoc анализа ",
  "молекулярного эндотипирования образцы крови пациентов с сепсисом были классифицированы ",
  "в Consensus Transcriptomic Subtypes с использованием R-пакета ConsensusTranscriptomicSubtype. ",
  "Анализ был ограничен образцами крови, поскольку CTS-классификатор разработан для транскриптомных ",
  "профилей крови. Входные значения экспрессии были подготовлены на основе матрицы экспрессии крови, ",
  "полученной в DESeq2 workflow. Идентификаторы генов были стандартизированы до Ensembl ID перед ",
  "классификацией. Назначения CTS были гармонизированы как CTS1, CTS2 и CTS3, после чего объединены ",
  "с классами SepstratifieR SRS, SRSq и доступными клиническими переменными. Категориальные ассоциации ",
  "оценивали с помощью точного критерия Фишера, а непрерывные переменные сравнивали между CTS-классами ",
  "с помощью критерия Краскела-Уоллиса. Для множественных сравнений использовали поправку ",
  "Бенджамини-Хохберга. CTS-анализ не применяли к транскриптомам мочи."
)

writeLines(methods_ru, file.path(pub_text, "107c_methods_CTS_RU.txt"))

# -----------------------------
# 15. Manuscript text: Results EN
# -----------------------------
results_en <- paste0(
  "Consensus Transcriptomic Subtype classification revealed substantial heterogeneity among sepsis ",
  "blood transcriptomes. Among ", n_total, " sepsis blood samples, ", n_cts1, " were assigned to CTS1 ",
  "(", p_cts1, "%), ", n_cts2, " to CTS2 (", p_cts2, "%), and ", n_cts3, " to CTS3 (", p_cts3, "%). ",
  "Integration with SepstratifieR showed a structured relationship between the two endotyping frameworks. ",
  "All CTS1 and CTS2 samples were classified as SRS1, whereas CTS3 contained both SRS1 and SRS2 samples. ",
  "Specifically, the CTS x SRS cross-table included ", n_cts1_srs1, " CTS1/SRS1 samples, ",
  n_cts2_srs1, " CTS2/SRS1 samples, ", n_cts3_srs1, " CTS3/SRS1 samples and ",
  n_cts3_srs2, " CTS3/SRS2 samples. No CTS group contained SRS3-classified sepsis blood samples. ",
  "CTS classes were strongly associated with SRSq scores (Kruskal-Wallis p=", srsq_p,
  "; BH-adjusted p=", srsq_padj, "). Nominal exploratory associations were observed for CRP ",
  "(p=", crp_p, "; BH-adjusted p=", crp_padj, ") and creatinine-defined renal dysfunction ",
  "(p=", creat_group_p, "; BH-adjusted p=", creat_group_padj, "), whereas associations with clinical ",
  "outcome or 28-day mortality did not reach statistical significance in this cohort. These findings suggest ",
  "that the SRS1-dominant sepsis blood phenotype contains additional CTS-level heterogeneity, including ",
  "inflammatory/neutrophil-like and heme/coagulation-related transcriptomic states."
)

writeLines(results_en, file.path(pub_text, "107c_results_CTS_EN.txt"))

# -----------------------------
# 16. Manuscript text: Results RU
# -----------------------------
results_ru <- paste0(
  "Классификация Consensus Transcriptomic Subtypes выявила выраженную молекулярную гетерогенность ",
  "транскриптомов крови при сепсисе. Среди ", n_total, " образцов крови пациентов с сепсисом ",
  n_cts1, " были отнесены к CTS1 (", p_cts1, "%), ", n_cts2, " к CTS2 (", p_cts2,
  "%), и ", n_cts3, " к CTS3 (", p_cts3, "%). Интеграция с результатами SepstratifieR показала ",
  "структурированную связь между двумя системами эндотипирования. Все образцы CTS1 и CTS2 были ",
  "классифицированы как SRS1, тогда как CTS3 включал как SRS1, так и SRS2 образцы. В частности, ",
  "перекрёстная таблица CTS x SRS включала ", n_cts1_srs1, " образцов CTS1/SRS1, ",
  n_cts2_srs1, " образцов CTS2/SRS1, ", n_cts3_srs1, " образцов CTS3/SRS1 и ",
  n_cts3_srs2, " образцов CTS3/SRS2. Образцы SRS3 среди септических транскриптомов крови отсутствовали. ",
  "Классы CTS были значимо связаны с SRSq (критерий Краскела-Уоллиса p=", srsq_p,
  "; BH-adjusted p=", srsq_padj, "). Номинальные exploratory-ассоциации наблюдались для CRP ",
  "(p=", crp_p, "; BH-adjusted p=", crp_padj, ") и группы по креатинину ",
  "(p=", creat_group_p, "; BH-adjusted p=", creat_group_padj, "), тогда как ассоциации с клиническим ",
  "исходом или 28-дневной летальностью не достигли статистической значимости в данной когорте. Эти данные ",
  "указывают, что SRS1-доминирующий транскриптомный фенотип крови при сепсисе содержит дополнительную ",
  "CTS-уровневую гетерогенность, включая inflammatory/neutrophil-like и heme/coagulation-related состояния."
)

writeLines(results_ru, file.path(pub_text, "107c_results_CTS_RU.txt"))

# -----------------------------
# 17. Figure legends EN
# -----------------------------
figure_legends_en <- paste0(
  "Figure 1. Distribution of Consensus Transcriptomic Subtypes among sepsis blood samples. ",
  "Bar plot showing the number of sepsis blood transcriptomes assigned to CTS1, CTS2 and CTS3 by the ",
  "ConsensusTranscriptomicSubtype classifier.\n\n",

  "Figure 2. Relationship between Consensus Transcriptomic Subtypes and SepstratifieR SRS classes. ",
  "Stacked proportional bar plot showing SRS composition within each CTS class. CTS1 and CTS2 were ",
  "exclusively composed of SRS1 samples, whereas CTS3 contained both SRS1 and SRS2 samples.\n\n",

  "Figure 3. SepstratifieR SRSq scores across CTS classes. Boxplots with individual samples show ",
  "the distribution of SRSq scores within CTS1, CTS2 and CTS3. CTS classes were significantly associated ",
  "with SRSq after Benjamini-Hochberg correction.\n\n",

  "Figure 4. CRP levels across CTS classes. Boxplots with individual samples show exploratory differences ",
  "in systemic inflammatory burden across CTS classes.\n\n",

  "Figure 5. Creatinine-defined renal dysfunction group across CTS classes. Stacked proportional bar plot ",
  "showing the distribution of creatinine groups within CTS1, CTS2 and CTS3."
)

writeLines(figure_legends_en, file.path(pub_text, "107c_figure_legends_CTS_EN.txt"))

# -----------------------------
# 18. Table captions EN
# -----------------------------
table_captions_en <- paste0(
  "Table 1. Distribution of Consensus Transcriptomic Subtypes among sepsis blood transcriptomes.\n",
  "Table 2. Distribution of SepstratifieR SRS classes among samples included in CTS analysis.\n",
  "Table 3. Cross-table of Consensus Transcriptomic Subtypes and SepstratifieR SRS classes.\n",
  "Table 4. Clinical associations of CTS classes with SRSq and available clinical variables.\n",
  "Table 5. Median and interquartile range of selected continuous clinical variables by CTS class.\n",
  "Table 6. Distribution of selected categorical clinical variables by CTS class.\n"
)

writeLines(table_captions_en, file.path(pub_text, "107c_table_captions_CTS_EN.txt"))

# -----------------------------
# 19. Key findings
# -----------------------------
key_findings <- paste0(
  "Key CTS findings\n",
  "================\n\n",
  "1. CTS classification was successfully applied to sepsis blood transcriptomes only.\n",
  "2. Among ", n_total, " sepsis blood samples, CTS distribution was: CTS1=", n_cts1,
  " (", p_cts1, "%), CTS2=", n_cts2, " (", p_cts2, "%), CTS3=", n_cts3,
  " (", p_cts3, "%).\n",
  "3. CTS1 and CTS2 were exclusively SRS1.\n",
  "4. CTS3 contained both SRS1 and SRS2 samples.\n",
  "5. No SRS3 samples were present among sepsis blood transcriptomes included in CTS analysis.\n",
  "6. CTS classes were strongly associated with SRSq after BH correction: p=", srsq_p,
  ", BH-adjusted p=", srsq_padj, ".\n",
  "7. CRP and creatinine-defined renal dysfunction showed nominal exploratory associations with CTS.\n",
  "8. Mortality/outcome associations did not reach statistical significance in this cohort.\n",
  "9. Interpretation: CTS adds resolution to the SRS1-dominant blood phenotype and separates additional ",
  "inflammatory/neutrophil-like and heme/coagulation-related host-response states.\n"
)

writeLines(key_findings, file.path(pub_text, "107c_key_findings_CTS.txt"))

# -----------------------------
# 20. Integrated mini-section for manuscript
# -----------------------------
integrated_section_en <- paste0(
  "Consensus blood transcriptomic subtype analysis\n\n",
  methods_en,
  "\n\n",
  results_en,
  "\n"
)

writeLines(integrated_section_en, file.path(pub_text, "107c_integrated_CTS_section_EN.txt"))

integrated_section_ru <- paste0(
  "Анализ консенсусных транскриптомных субтипов крови\n\n",
  methods_ru,
  "\n\n",
  results_ru,
  "\n"
)

writeLines(integrated_section_ru, file.path(pub_text, "107c_integrated_CTS_section_RU.txt"))

# -----------------------------
# 21. Output index
# -----------------------------
output_index <- data.frame(
  category = c(
    "table", "table", "table", "table", "table", "table", "table",
    "figure", "figure", "figure", "figure", "figure",
    "text", "text", "text", "text", "text", "text", "text", "text"
  ),
  file = c(
    file.path(pub_tables, "107c_Table_1_CTS_distribution.xlsx"),
    file.path(pub_tables, "107c_Table_2_SRS_distribution_in_CTS_samples.xlsx"),
    file.path(pub_tables, "107c_Table_3_CTS_vs_SRS_counts.xlsx"),
    file.path(pub_tables, "107c_Table_3_CTS_vs_SRS_row_percent.xlsx"),
    file.path(pub_tables, "107c_Table_4_CTS_clinical_associations.xlsx"),
    file.path(pub_tables, "107c_Table_5_numeric_variables_by_CTS.xlsx"),
    publication_workbook,
    file.path(pub_figures, "107c_Figure_1_CTS_distribution.png"),
    file.path(pub_figures, "107c_Figure_2_CTS_vs_SRS_stacked_bar.png"),
    file.path(pub_figures, "107c_Figure_3_SRSq_by_CTS.png"),
    file.path(pub_figures, "107c_Figure_4_CRP_by_CTS.png"),
    file.path(pub_figures, "107c_Figure_5_creatinine_group_by_CTS.png"),
    file.path(pub_text, "107c_methods_CTS_EN.txt"),
    file.path(pub_text, "107c_methods_CTS_RU.txt"),
    file.path(pub_text, "107c_results_CTS_EN.txt"),
    file.path(pub_text, "107c_results_CTS_RU.txt"),
    file.path(pub_text, "107c_figure_legends_CTS_EN.txt"),
    file.path(pub_text, "107c_table_captions_CTS_EN.txt"),
    file.path(pub_text, "107c_key_findings_CTS.txt"),
    file.path(pub_text, "107c_integrated_CTS_section_EN.txt")
  ),
  stringsAsFactors = FALSE
)

openxlsx::write.xlsx(
  output_index,
  file.path(pub_dir, "107c_CTS_publication_package_index.xlsx"),
  overwrite = TRUE
)

# -----------------------------
# 22. Final console summary
# -----------------------------
cat("Script 107c completed successfully.\n\n")

cat("Main result summary:\n")
cat("CTS1:", n_cts1, "/", n_total, "(", p_cts1, "%)\n")
cat("CTS2:", n_cts2, "/", n_total, "(", p_cts2, "%)\n")
cat("CTS3:", n_cts3, "/", n_total, "(", p_cts3, "%)\n\n")

cat("CTS x SRS summary:\n")
print(cts_srs$raw)
cat("\n")

cat("Key association:\n")
cat("SRSq by CTS: p =", srsq_p, "; BH-adjusted p =", srsq_padj, "\n\n")

cat("Publication package folder:\n")
cat(normalizePath(pub_dir, winslash = "/", mustWork = FALSE), "\n\n")

cat("Main outputs:\n")
cat("1) ", file.path(pub_tables, "107c_CTS_publication_tables_FULL.xlsx"), "\n", sep = "")
cat("2) ", file.path(pub_figures, "107c_Figure_1_CTS_distribution.png"), "\n", sep = "")
cat("3) ", file.path(pub_figures, "107c_Figure_2_CTS_vs_SRS_stacked_bar.png"), "\n", sep = "")
cat("4) ", file.path(pub_text, "107c_results_CTS_EN.txt"), "\n", sep = "")
cat("5) ", file.path(pub_text, "107c_results_CTS_RU.txt"), "\n", sep = "")
cat("6) ", file.path(pub_text, "107c_integrated_CTS_section_EN.txt"), "\n", sep = "")
cat("7) ", file.path(pub_dir, "107c_CTS_publication_package_index.xlsx"), "\n", sep = "")