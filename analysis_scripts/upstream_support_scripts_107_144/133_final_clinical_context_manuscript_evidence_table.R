###############################################################################
# Script 133: Final clinical-context manuscript evidence table
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Build the final publication/manuscript evidence package for the clinical
#   context of corrected SRS / CTS / qPCR-ddPCR biomarker panels.
#
# This script does NOT run new biological analysis.
# It consolidates validated results from Scripts 131c, 132 and 132b.
#
# Main inputs:
#   1) results/clinical_context_STRICT_fixed_131c/tables/
#        131c_clinical_context_STRICT_fixed_results.xlsx
#   2) results/publication_ready_clinical_context_132/tables/
#        132_publication_ready_clinical_context_package.xlsx
#   3) results/publication_ready_clinical_context_132b_polished/tables/
#        132b_polished_clinical_context_figures_package.xlsx
#
# Main output:
#   results/final_clinical_context_evidence_133
#
# Output contents:
#   - Final manuscript evidence table
#   - Key numbers table
#   - Figure-to-result mapping
#   - Figure captions EN/RU
#   - Results paragraphs EN/RU
#   - Limitations wording EN/RU
#   - Reviewer-safe interpretation table
###############################################################################

cat("\nRunning Script 133: final clinical-context manuscript evidence table\n\n")

###############################################################################
# 0. Project setup
###############################################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  project_dir <- normalizePath("~/Sepsis_DESeq2", winslash = "/", mustWork = FALSE)
}

if (!dir.exists(project_dir)) {
  stop("Project directory not found. Please check project_dir.")
}

setwd(project_dir)

cat("Project directory:", normalizePath(project_dir, winslash = "/"), "\n\n")

in_131c_xlsx <- file.path(
  project_dir,
  "results",
  "clinical_context_STRICT_fixed_131c",
  "tables",
  "131c_clinical_context_STRICT_fixed_results.xlsx"
)

in_132_xlsx <- file.path(
  project_dir,
  "results",
  "publication_ready_clinical_context_132",
  "tables",
  "132_publication_ready_clinical_context_package.xlsx"
)

in_132b_xlsx <- file.path(
  project_dir,
  "results",
  "publication_ready_clinical_context_132b_polished",
  "tables",
  "132b_polished_clinical_context_figures_package.xlsx"
)

if (!file.exists(in_131c_xlsx)) {
  stop("Missing Script 131c workbook:\n", in_131c_xlsx)
}

if (!file.exists(in_132_xlsx)) {
  stop("Missing Script 132 workbook:\n", in_132_xlsx)
}

if (!file.exists(in_132b_xlsx)) {
  stop("Missing Script 132b workbook:\n", in_132b_xlsx)
}

out_dir <- file.path(project_dir, "results", "final_clinical_context_evidence_133")
table_dir <- file.path(out_dir, "tables")
text_dir <- file.path(out_dir, "text")
doc_dir <- file.path(out_dir, "manuscript_blocks")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(doc_dir, recursive = TRUE, showWarnings = FALSE)

run_time <- Sys.time()

###############################################################################
# 1. Packages
###############################################################################

required_packages <- c(
  "readxl",
  "openxlsx",
  "dplyr",
  "tidyr",
  "stringr",
  "tibble",
  "purrr"
)

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package is not installed: ", pkg)
  }
}

suppressPackageStartupMessages({
  library(readxl)
  library(openxlsx)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(purrr)
})

cat("Packages loaded successfully.\n\n")

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) y else x
}

###############################################################################
# 2. Helper functions
###############################################################################

clean_colname <- function(x) {
  x <- as.character(x)
  x <- stringr::str_replace_all(x, "\u00A0", " ")
  x <- stringr::str_replace_all(x, "\ufeff", "")
  x <- stringr::str_replace_all(x, "\\s+", "_")
  x <- stringr::str_replace_all(x, "[^A-Za-zА-Яа-я0-9_\\.]+", "_")
  x <- stringr::str_replace_all(x, "_+", "_")
  x <- stringr::str_trim(x, side = "both")
  make.unique(x)
}

safe_read_sheet <- function(file, sheet) {
  sheets <- readxl::excel_sheets(file)

  if (!sheet %in% sheets) {
    return(tibble::tibble())
  }

  x <- readxl::read_excel(file, sheet = sheet, guess_max = 10000)
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  names(x) <- clean_colname(names(x))
  tibble::as_tibble(x)
}

safe_num <- function(x) {
  if (is.numeric(x)) {
    return(as.numeric(x))
  }

  x <- as.character(x)
  x <- stringr::str_replace_all(x, ",", ".")
  x <- stringr::str_replace_all(x, "\\s+", "")
  x <- stringr::str_replace_all(x, "[^0-9\\.\\-]+", "")
  suppressWarnings(as.numeric(x))
}

safe_chr <- function(x) {
  x <- as.character(x)
  x <- stringr::str_replace_all(x, "\u00A0", " ")
  stringr::str_trim(x)
}

fmt_p <- function(p) {
  p <- safe_num(p)

  if (length(p) == 0 || is.na(p[1])) {
    return("NA")
  }

  p <- p[1]

  if (p < 0.001) {
    return(formatC(p, format = "e", digits = 2))
  }

  formatC(p, format = "f", digits = 3)
}

fmt_num <- function(x, digits = 3) {
  x <- safe_num(x)

  if (length(x) == 0 || is.na(x[1])) {
    return("NA")
  }

  formatC(x[1], format = "f", digits = digits)
}

fmt_rho <- function(x) {
  fmt_num(x, digits = 2)
}

fmt_auc <- function(x) {
  fmt_num(x, digits = 3)
}

write_sheet_safe <- function(wb, sheet_name, data) {
  sheet_name <- substr(sheet_name, 1, 31)

  if (sheet_name %in% names(wb)) {
    openxlsx::removeWorksheet(wb, sheet_name)
  }

  openxlsx::addWorksheet(wb, sheet_name)

  if (is.null(data)) {
    data <- tibble::tibble(message = "Object is NULL")
  }

  data <- as.data.frame(data)

  if (nrow(data) == 0) {
    data <- tibble::tibble(message = "No rows available")
  }

  openxlsx::writeData(wb, sheet_name, data)

  try({
    openxlsx::freezePane(wb, sheet_name, firstRow = TRUE)
    openxlsx::setColWidths(
      wb,
      sheet = sheet_name,
      cols = seq_len(ncol(data)),
      widths = "auto"
    )
  }, silent = TRUE)

  invisible(TRUE)
}

scalar_value <- function(x, default = "NA") {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) {
    return(default)
  }
  as.character(x[1])
}

get_key <- function(key_table, item_name, default = "not_available") {
  if (is.null(key_table) || nrow(key_table) == 0) {
    return(default)
  }

  if (!all(c("item", "value") %in% names(key_table))) {
    return(default)
  }

  x <- key_table %>%
    dplyr::filter(item == item_name) %>%
    dplyr::pull(value)

  scalar_value(x, default = default)
}

find_score_rows <- function(df, patterns, material_filter = NA_character_) {
  if (is.null(df) || nrow(df) == 0) {
    return(tibble::tibble())
  }

  label_cols <- intersect(
    c("score_label", "score_short", "score", "item", "result_block", "variable_label"),
    names(df)
  )

  if (length(label_cols) == 0) {
    return(tibble::tibble())
  }

  tmp <- df

  if (!is.na(material_filter) && "material" %in% names(tmp)) {
    tmp <- tmp %>%
      dplyr::filter(as.character(material) == material_filter)
  }

  if (nrow(tmp) == 0) {
    return(tibble::tibble())
  }

  label_text <- rep("", nrow(tmp))

  for (lc in label_cols) {
    label_text <- paste(label_text, as.character(tmp[[lc]]))
  }

  label_text <- tolower(label_text)

  keep <- rep(TRUE, length(label_text))

  for (p in patterns) {
    keep <- keep & stringr::str_detect(label_text, tolower(p))
  }

  tmp[keep, , drop = FALSE]
}

get_corr_summary <- function(corr_df, patterns, material = "blood") {
  x <- find_score_rows(corr_df, patterns, material_filter = material)

  if (nrow(x) == 0) {
    return("not_available")
  }

  x <- x %>%
    dplyr::mutate(
      rho = safe_num(rho),
      p_value = if ("p_value" %in% names(.)) safe_num(p_value) else NA_real_,
      p_value_global_BH = if ("p_value_global_BH" %in% names(.)) safe_num(p_value_global_BH) else NA_real_
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value, dplyr::desc(abs(rho)))

  label <- if ("score_label" %in% names(x)) {
    scalar_value(x$score_label)
  } else if ("score_short" %in% names(x)) {
    scalar_value(x$score_short)
  } else {
    "score"
  }

  paste0(
    label,
    ": rho=",
    fmt_rho(x$rho[1]),
    ", p=",
    fmt_p(x$p_value[1]),
    ", BH=",
    fmt_p(x$p_value_global_BH[1])
  )
}

get_auc_summary <- function(auc_df, patterns, material = "blood") {
  x <- find_score_rows(auc_df, patterns, material_filter = material)

  if (nrow(x) == 0) {
    return("not_available")
  }

  x <- x %>%
    dplyr::mutate(
      auc_oriented = safe_num(auc_oriented)
    ) %>%
    dplyr::arrange(dplyr::desc(auc_oriented))

  label <- if ("score_label" %in% names(x)) {
    scalar_value(x$score_label)
  } else if ("score_short" %in% names(x)) {
    scalar_value(x$score_short)
  } else {
    "score"
  }

  paste0(
    label,
    ": AUC=",
    fmt_auc(x$auc_oriented[1])
  )
}

get_test_summary <- function(test_df, dataset_value, framework_value, variable_pattern) {
  if (is.null(test_df) || nrow(test_df) == 0) {
    return("test_not_available")
  }

  needed <- c("dataset", "framework", "variable_label", "p_value", "p_value_global_BH")

  if (!all(needed %in% names(test_df))) {
    return("test_not_available")
  }

  x <- test_df %>%
    dplyr::filter(
      dataset == dataset_value,
      framework == framework_value,
      stringr::str_detect(tolower(variable_label), tolower(variable_pattern))
    ) %>%
    dplyr::mutate(
      p_value = safe_num(p_value),
      p_value_global_BH = safe_num(p_value_global_BH)
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value)

  if (nrow(x) == 0) {
    return("test_not_available")
  }

  test_name <- if ("test" %in% names(x)) scalar_value(x$test) else "test"

  paste0(
    test_name,
    ": p=",
    fmt_p(x$p_value[1]),
    ", BH=",
    fmt_p(x$p_value_global_BH[1])
  )
}

get_rate_from_key <- function(key_table, item_name) {
  get_key(key_table, item_name, default = "not_available")
}

###############################################################################
# 3. Read input tables
###############################################################################

cat("Reading input workbooks...\n\n")

# Script 132b
figure_recommendation <- safe_read_sheet(in_132b_xlsx, "01_figure_recommendation")
figure_captions_132b <- safe_read_sheet(in_132b_xlsx, "02_figure_captions")
key_numbers_132b <- safe_read_sheet(in_132b_xlsx, "03_key_numbers")
interpretation_summary_132b <- safe_read_sheet(in_132b_xlsx, "04_interpretation_summary")
blood_corr_plot_data <- safe_read_sheet(in_132b_xlsx, "10_blood_corr_plot_data")
urine_corr_plot_data <- safe_read_sheet(in_132b_xlsx, "11_urine_corr_plot_data")
blood_auc_plot_data <- safe_read_sheet(in_132b_xlsx, "12_blood_auc_plot_data")
urine_auc_plot_data <- safe_read_sheet(in_132b_xlsx, "13_urine_auc_plot_data")
cross_table_plot_data <- safe_read_sheet(in_132b_xlsx, "14_cross_table_plot_data")

# Script 132
clinical_availability <- safe_read_sheet(in_132_xlsx, "05_clinical_availability")
creatinine_by_endotype <- safe_read_sheet(in_132_xlsx, "06_creatinine_by_endotype")
event_rates_compact <- safe_read_sheet(in_132_xlsx, "07_event_rates_compact")
creatinine_correlations_all <- safe_read_sheet(in_132_xlsx, "08_creatinine_correlations")
auc_creatinine_gt110_all <- safe_read_sheet(in_132_xlsx, "09_AUC_creatinine_gt110")
endotype_creatinine_tests <- safe_read_sheet(in_132_xlsx, "10_endotype_creatinine_tests")
cross_srs_cts <- safe_read_sheet(in_132_xlsx, "11_cross_SRS_CTS")

# Script 131c
key_results_131c <- safe_read_sheet(in_131c_xlsx, "15_key_results")
clinical_source_chosen <- safe_read_sheet(in_131c_xlsx, "02_clinical_source_chosen")
clinical_mapping <- safe_read_sheet(in_131c_xlsx, "04_clinical_mapping")

cat("Tables loaded successfully.\n\n")

###############################################################################
# 4. Standardize numeric columns
###############################################################################

if (nrow(blood_corr_plot_data) > 0) {
  blood_corr_plot_data <- blood_corr_plot_data %>%
    dplyr::mutate(
      rho = safe_num(rho),
      p_value = if ("p_value" %in% names(.)) safe_num(p_value) else NA_real_,
      p_value_global_BH = if ("p_value_global_BH" %in% names(.)) safe_num(p_value_global_BH) else NA_real_,
      material = if ("material" %in% names(.)) as.character(material) else "blood"
    )
}

if (nrow(urine_corr_plot_data) > 0) {
  urine_corr_plot_data <- urine_corr_plot_data %>%
    dplyr::mutate(
      rho = safe_num(rho),
      p_value = if ("p_value" %in% names(.)) safe_num(p_value) else NA_real_,
      p_value_global_BH = if ("p_value_global_BH" %in% names(.)) safe_num(p_value_global_BH) else NA_real_,
      material = if ("material" %in% names(.)) as.character(material) else "urine"
    )
}

if (nrow(blood_auc_plot_data) > 0) {
  blood_auc_plot_data <- blood_auc_plot_data %>%
    dplyr::mutate(
      auc_oriented = safe_num(auc_oriented),
      material = if ("material" %in% names(.)) as.character(material) else "blood"
    )
}

if (nrow(urine_auc_plot_data) > 0) {
  urine_auc_plot_data <- urine_auc_plot_data %>%
    dplyr::mutate(
      auc_oriented = safe_num(auc_oriented),
      material = if ("material" %in% names(.)) as.character(material) else "urine"
    )
}

if (nrow(creatinine_correlations_all) > 0) {
  creatinine_correlations_all <- creatinine_correlations_all %>%
    dplyr::mutate(
      rho = safe_num(rho),
      p_value = if ("p_value" %in% names(.)) safe_num(p_value) else NA_real_,
      p_value_global_BH = if ("p_value_global_BH" %in% names(.)) safe_num(p_value_global_BH) else NA_real_
    )
}

if (nrow(auc_creatinine_gt110_all) > 0) {
  auc_creatinine_gt110_all <- auc_creatinine_gt110_all %>%
    dplyr::mutate(
      auc_oriented = safe_num(auc_oriented)
    )
}

if (nrow(endotype_creatinine_tests) > 0) {
  endotype_creatinine_tests <- endotype_creatinine_tests %>%
    dplyr::mutate(
      p_value = safe_num(p_value),
      p_value_global_BH = safe_num(p_value_global_BH)
    )
}

###############################################################################
# 5. Key number extraction
###############################################################################

corrected_srs_distribution <- get_key(
  key_numbers_132b,
  "Corrected SRS distribution"
)

blood_cts_distribution <- get_key(
  key_numbers_132b,
  "Blood CTS distribution"
)

blood_cts1_creat_gt110 <- get_rate_from_key(
  key_numbers_132b,
  "Blood CTS1 creatinine >110"
)

blood_cts2_creat_gt110 <- get_rate_from_key(
  key_numbers_132b,
  "Blood CTS2 creatinine >110"
)

blood_cts3_creat_gt110 <- get_rate_from_key(
  key_numbers_132b,
  "Blood CTS3 creatinine >110"
)

srs1_creat_gt110 <- get_rate_from_key(
  key_numbers_132b,
  "Corrected SRS1 creatinine >110"
)

srs2_creat_gt110 <- get_rate_from_key(
  key_numbers_132b,
  "Corrected SRS2 creatinine >110"
)

urine_cts1_creat_gt110 <- get_rate_from_key(
  key_numbers_132b,
  "Urine CTS-like CTS1 creatinine >110"
)

urine_cts3_creat_gt110 <- get_rate_from_key(
  key_numbers_132b,
  "Urine CTS-like CTS3 creatinine >110"
)

top_blood_corr_key <- get_key(
  key_numbers_132b,
  "Top blood creatinine correlation"
)

top_urine_corr_key <- get_key(
  key_numbers_132b,
  "Top urine creatinine correlation"
)

top_blood_auc_key <- get_key(
  key_numbers_132b,
  "Top blood AUC for Creatinine >110"
)

top_urine_auc_key <- get_key(
  key_numbers_132b,
  "Top urine AUC for Creatinine >110"
)

primary_corr_summary <- get_corr_summary(
  blood_corr_plot_data,
  patterns = c("primary", "5"),
  material = "blood"
)

myeloid_corr_summary <- get_corr_summary(
  blood_corr_plot_data,
  patterns = c("myeloid"),
  material = "blood"
)

irak3_corr_summary <- get_corr_summary(
  blood_corr_plot_data,
  patterns = c("IRAK3"),
  material = "blood"
)

cd177_corr_summary <- get_corr_summary(
  blood_corr_plot_data,
  patterns = c("CD177"),
  material = "blood"
)

hk3_corr_summary <- get_corr_summary(
  blood_corr_plot_data,
  patterns = c("HK3"),
  material = "blood"
)

primary_auc_summary <- get_auc_summary(
  blood_auc_plot_data,
  patterns = c("primary", "5"),
  material = "blood"
)

myeloid_auc_summary <- get_auc_summary(
  blood_auc_plot_data,
  patterns = c("myeloid"),
  material = "blood"
)

irak3_auc_summary <- get_auc_summary(
  blood_auc_plot_data,
  patterns = c("IRAK3"),
  material = "blood"
)

supporting_auc_summary <- get_auc_summary(
  blood_auc_plot_data,
  patterns = c("supporting", "5"),
  material = "blood"
)

urine_top_auc_summary <- get_auc_summary(
  urine_auc_plot_data,
  patterns = c(),
  material = "urine"
)

blood_cts_creatinine_test <- get_test_summary(
  endotype_creatinine_tests,
  dataset_value = "Blood BP",
  framework_value = "blood CTS",
  variable_pattern = "Creatinine$|Creatinine"
)

blood_srs_creatinine_test <- get_test_summary(
  endotype_creatinine_tests,
  dataset_value = "Blood BP",
  framework_value = "corrected SRS",
  variable_pattern = "Creatinine$|Creatinine"
)

urine_ctslike_creatinine_test <- get_test_summary(
  endotype_creatinine_tests,
  dataset_value = "Urine UP",
  framework_value = "urine CTS-like",
  variable_pattern = "Creatinine$|Creatinine"
)

###############################################################################
# 6. Manuscript evidence table
###############################################################################

manuscript_evidence_table <- tibble::tribble(
  ~evidence_id, ~result_block, ~evidence_statement, ~key_numbers, ~statistical_support, ~interpretation, ~recommended_location, ~related_figure,

  "E01",
  "Validated endotype structure",
  "Corrected SRS and blood CTS labels were successfully consolidated from validated sources.",
  paste0("Corrected SRS: ", corrected_srs_distribution, "; blood CTS: ", blood_cts_distribution),
  "Source validation from Scripts 129b, 130, 131c, 132 and 132b.",
  "The endotype analysis is based on corrected SRS assignment and validated CTS labels, avoiding the previously identified gene-table source error.",
  "Methods / Results QC paragraph",
  "132bH",

  "E02",
  "CTS clinical enrichment",
  "Blood CTS1 was enriched for elevated creatinine compared with CTS2 and CTS3.",
  paste0("CTS1: ", blood_cts1_creat_gt110, "; CTS2: ", blood_cts2_creat_gt110, "; CTS3: ", blood_cts3_creat_gt110),
  blood_cts_creatinine_test,
  "CTS1 represents a renal-dysfunction-enriched molecular endotype in this cohort.",
  "Main Results",
  "132bA; 132bC",

  "E03",
  "Corrected SRS clinical enrichment",
  "Corrected SRS showed a weaker separation by elevated creatinine than blood CTS.",
  paste0("SRS1: ", srs1_creat_gt110, "; SRS2: ", srs2_creat_gt110),
  blood_srs_creatinine_test,
  "SRS1 is broad and heterogeneous; CTS provides finer clinical separation within the SRS1-dominated cohort.",
  "Main Results",
  "132bA; 132bC; 132bH",

  "E04",
  "SRS-to-CTS relationship",
  "SRS2 mapped entirely to CTS3, whereas SRS1 was heterogeneous and included CTS1, CTS2 and part of CTS3.",
  "SRS1: CTS1=18, CTS2=5, CTS3=5; SRS2: CTS3=7.",
  "Cross-table counts and row percentages.",
  "CTS refines the SRS framework by separating clinically relevant substructure within SRS1.",
  "Results / Supplementary Results",
  "132bH",

  "E05",
  "Blood biomarker-panel creatinine correlation",
  "The blood primary 5-gene panel showed the strongest positive correlation with creatinine.",
  primary_corr_summary,
  "Spearman correlation with global BH correction.",
  "The primary blood panel captures a creatinine-associated host-response state.",
  "Main Results",
  "132bD",

  "E06",
  "Blood myeloid axis",
  "The blood myeloid UP axis showed a strong positive correlation with creatinine.",
  myeloid_corr_summary,
  "Spearman correlation with global BH correction.",
  "The creatinine-associated signal is mainly driven by myeloid/neutrophil biology.",
  "Main Results",
  "132bD",

  "E07",
  "Individual myeloid genes",
  "IRAK3, CD177 and HK3 were among the individual genes most positively associated with creatinine.",
  paste0(irak3_corr_summary, "; ", cd177_corr_summary, "; ", hk3_corr_summary),
  "Spearman correlation with global BH correction.",
  "Individual myeloid genes support the multi-gene panel signal, but the panel provides the strongest integrated association.",
  "Main or Supplementary Results",
  "132bD",

  "E08",
  "Blood biomarker AUC",
  "The primary blood 5-gene panel showed the highest internal oriented AUC for Creatinine >110 µmol/L.",
  primary_auc_summary,
  "Internal oriented rank-based AUC; not external clinical validation.",
  "The primary 5-gene panel outperforms individual genes for the elevated-creatinine phenotype in the discovery cohort.",
  "Main Results",
  "132bF",

  "E09",
  "Blood AUC supporting hierarchy",
  "The myeloid axis, IRAK3 and supporting 5-gene panel also showed high internal AUC values for Creatinine >110 µmol/L.",
  paste0(myeloid_auc_summary, "; ", irak3_auc_summary, "; ", supporting_auc_summary),
  "Internal oriented rank-based AUC.",
  "The AUC hierarchy reinforces the biological importance of the myeloid/neutrophil panel.",
  "Main or Supplementary Results",
  "132bF",

  "E10",
  "Urine CTS-like renal signal",
  "Urine CTS-like CTS1 was enriched for elevated creatinine compared with urine CTS-like CTS3.",
  paste0("Urine CTS-like CTS1: ", urine_cts1_creat_gt110, "; urine CTS-like CTS3: ", urine_cts3_creat_gt110),
  urine_ctslike_creatinine_test,
  "Urine transcriptomic stratification captures renal-dysfunction-associated biology better than the selected urine marker panel alone.",
  "Supplementary Results",
  "132bB; 132bC",

  "E11",
  "Urine marker-panel limitation",
  "The exploratory AGMAT/CNTRL/CYBRD1 urine marker panel showed weaker creatinine association than blood myeloid features.",
  paste0(top_urine_corr_key, "; ", top_urine_auc_key),
  "Exploratory urine marker correlations and internal AUC.",
  "Urine CTS-like structure is informative, but the current three-gene urine marker panel requires further optimization.",
  "Supplementary Results / Limitations",
  "132bE; 132bG",

  "E12",
  "Clinical-variable limitation",
  "Creatinine was the only robustly mapped continuous clinical variable available for all BP and UP samples.",
  "SOFA, CRP, procalcitonin, lactate, WBC and platelets were not robustly available in the mapped clinical metadata.",
  "Clinical availability table from Script 131c/132.",
  "The clinical-context conclusions should be framed around renal dysfunction rather than broad clinical severity.",
  "Limitations",
  "Table / Supplementary Table",

  "E13",
  "Validation limitation",
  "All clinical associations and AUC estimates are internal discovery-cohort findings.",
  paste0("Top blood AUC: ", top_blood_auc_key),
  "No external validation cohort; no prospective clinical prediction model.",
  "The panel should be described as a renal-dysfunction-associated host-response signature, not as a validated clinical diagnostic or prognostic test.",
  "Limitations",
  "132bF"
)

###############################################################################
# 7. Figure-to-result mapping
###############################################################################

figure_to_result_mapping <- tibble::tribble(
  ~figure_id, ~file_base, ~recommended_position, ~main_message, ~supports_evidence_ids, ~manuscript_use,

  "132bA",
  "132bA_polished_blood_creatinine_by_CTS_and_SRS",
  "Main Figure",
  "CTS1 shows higher creatinine burden than CTS2/CTS3; corrected SRS separation is weaker.",
  "E02; E03",
  "Use as the main clinical-endotype figure.",

  "132bC",
  "132bC_polished_clinical_event_rates",
  "Main Figure",
  "Clinical event-rate heatmap summarizes creatinine >110, culture positivity and mortality across molecular endotypes.",
  "E02; E03; E10",
  "Use as compact clinical phenotype summary.",

  "132bD",
  "132bD_polished_blood_correlations_with_creatinine",
  "Main Figure",
  "Blood primary 5-gene panel, myeloid axis and myeloid genes show strongest positive correlations with creatinine.",
  "E05; E06; E07",
  "Use as core biomarker-clinical bridge figure.",

  "132bF",
  "132bF_polished_blood_AUC_creatinine_gt110",
  "Main Figure",
  "Blood primary 5-gene panel has the best internal oriented AUC for Creatinine >110.",
  "E08; E09; E13",
  "Use as internal performance figure with clear discovery-cohort caveat.",

  "132bB",
  "132bB_polished_urine_creatinine_by_transcriptomic_strata",
  "Supplementary Figure",
  "Urine CTS-like CTS1 and paired blood-derived CTS1/SRS1 groups show higher creatinine burden.",
  "E10",
  "Use to support exploratory urine endotype interpretation.",

  "132bE",
  "132bE_polished_urine_correlations_with_creatinine",
  "Supplementary Figure",
  "Urine marker-level correlations with creatinine are weak.",
  "E11",
  "Use to justify urine marker-panel limitation.",

  "132bG",
  "132bG_polished_urine_AUC_creatinine_gt110",
  "Supplementary Figure",
  "Urine marker-level AUCs for Creatinine >110 are modest.",
  "E11",
  "Use to justify urine marker-panel limitation.",

  "132bH",
  "132bH_polished_corrected_SRS_vs_blood_CTS_cross_table",
  "Supplementary Figure",
  "Corrected SRS2 maps to CTS3, whereas SRS1 contains CTS1/CTS2/CTS3 substructure.",
  "E01; E04",
  "Use to document SRS/CTS relationship and why CTS is more granular."
)

###############################################################################
# 8. Reviewer-safe interpretation table
###############################################################################

reviewer_safe_interpretation <- tibble::tribble(
  ~topic, ~strong_claim_allowed, ~avoid_overclaiming, ~preferred_wording,

  "Blood CTS1",
  "CTS1 is enriched for elevated creatinine and myeloid/neutrophil biomarker activity.",
  "Do not claim CTS1 is a universal renal-failure subtype without external validation.",
  "CTS1 represented a renal-dysfunction-enriched, myeloid/neutrophil-high host-response endotype in this discovery cohort.",

  "Corrected SRS",
  "Corrected SRS showed weaker creatinine separation than CTS.",
  "Do not frame SRS as incorrect; it is broader and less granular here.",
  "Corrected SRS captured a broader host-response axis, whereas CTS provided finer clinical separation.",

  "Blood primary 5-gene panel",
  "The panel showed the strongest association with creatinine and highest internal AUC for Creatinine >110.",
  "Do not call it a validated diagnostic/prognostic model.",
  "The primary 5-gene panel captured a renal-dysfunction-associated myeloid/neutrophil host-response signal.",

  "AUC analysis",
  "Internal oriented AUC supports discovery-cohort performance.",
  "Do not present internal AUC as clinical validation.",
  "Internal rank-based AUC estimates were used to compare candidate biomarker features within the discovery cohort.",

  "Urine CTS-like",
  "Urine CTS-like grouping showed renal-dysfunction enrichment.",
  "Do not overstate the three-gene urine panel as clinically ready.",
  "Urinary transcriptomic endotype structure appeared more informative for renal dysfunction than the selected exploratory urine marker panel.",

  "Clinical variables",
  "Creatinine was robustly mapped and interpretable.",
  "Do not imply SOFA/CRP/PCT/lactate/WBC/platelets were analyzed if unavailable.",
  "Clinical-context analysis was focused on creatinine because it was the only robustly mapped continuous clinical variable across BP and UP samples."
)

###############################################################################
# 9. Final key results table
###############################################################################

final_key_results <- tibble::tibble(
  category = c(
    "Corrected SRS distribution",
    "Blood CTS distribution",
    "CTS1 Creatinine >110",
    "CTS2 Creatinine >110",
    "CTS3 Creatinine >110",
    "SRS1 Creatinine >110",
    "SRS2 Creatinine >110",
    "Top blood creatinine correlation",
    "Top blood AUC for Creatinine >110",
    "Urine CTS-like CTS1 Creatinine >110",
    "Urine CTS-like CTS3 Creatinine >110",
    "Top urine creatinine correlation",
    "Top urine AUC for Creatinine >110"
  ),
  value = c(
    corrected_srs_distribution,
    blood_cts_distribution,
    blood_cts1_creat_gt110,
    blood_cts2_creat_gt110,
    blood_cts3_creat_gt110,
    srs1_creat_gt110,
    srs2_creat_gt110,
    top_blood_corr_key,
    top_blood_auc_key,
    urine_cts1_creat_gt110,
    urine_cts3_creat_gt110,
    top_urine_corr_key,
    top_urine_auc_key
  ),
  interpretation = c(
    "Corrected SRS labels were successfully restored and validated.",
    "CTS labels provide three molecular endotype groups in the blood cohort.",
    "CTS1 is enriched for elevated creatinine.",
    "CTS2 has the lowest elevated-creatinine rate.",
    "CTS3 has an intermediate elevated-creatinine rate.",
    "SRS1 shows moderate elevated-creatinine enrichment.",
    "SRS2 shows weaker elevated-creatinine enrichment than CTS1.",
    "The primary blood panel is the strongest creatinine-associated biomarker feature.",
    "The primary blood panel has the highest internal AUC for the elevated-creatinine phenotype.",
    "Urine CTS-like CTS1 is enriched for elevated creatinine.",
    "Urine CTS-like CTS3 has lower elevated-creatinine rate.",
    "Urine marker-level creatinine correlation is weak.",
    "Urine marker-level AUC is modest."
  )
)

###############################################################################
# 10. Manuscript Results paragraphs
###############################################################################

results_paragraph_en <- c(
  "Clinical context of molecular endotypes and candidate biomarker panels",
  "",
  paste0(
    "Using the corrected SRS assignment and validated CTS labels, the blood cohort was stratified into ",
    corrected_srs_distribution,
    " and ",
    blood_cts_distribution,
    ". Creatinine was the only continuous clinical variable robustly mapped across the available BP and UP samples."
  ),
  paste0(
    "Blood CTS1 was enriched for elevated creatinine, with Creatinine >110 µmol/L observed in ",
    blood_cts1_creat_gt110,
    ", compared with ",
    blood_cts2_creat_gt110,
    " in CTS2 and ",
    blood_cts3_creat_gt110,
    " in CTS3. The corrected SRS framework showed a weaker separation, with elevated creatinine in ",
    srs1_creat_gt110,
    " of SRS1 and ",
    srs2_creat_gt110,
    " of SRS2 patients."
  ),
  paste0(
    "The SRS-to-CTS cross-table indicated that all SRS2 samples mapped to CTS3, whereas SRS1 was heterogeneous and included CTS1, CTS2 and a subset of CTS3. This suggests that CTS provides more granular clinical stratification within the SRS1-dominated cohort."
  ),
  paste0(
    "Among blood biomarker features, the strongest association with creatinine was observed for the primary 5-gene panel and the myeloid UP axis. Specifically, ",
    primary_corr_summary,
    ", while ",
    myeloid_corr_summary,
    ". Individual myeloid genes, including IRAK3, CD177 and HK3, supported the same direction of association."
  ),
  paste0(
    "For the binary phenotype Creatinine >110 µmol/L, the primary blood 5-gene panel showed the highest internal oriented AUC (",
    primary_auc_summary,
    "), followed by the myeloid axis and individual myeloid-associated features. These AUC estimates should be interpreted as internal discovery-cohort performance rather than clinical validation."
  ),
  paste0(
    "In urine, CTS-like stratification showed stronger renal-dysfunction enrichment than the selected AGMAT/CNTRL/CYBRD1 marker panel alone: Creatinine >110 µmol/L was observed in ",
    urine_cts1_creat_gt110,
    " of urine CTS-like CTS1 samples compared with ",
    urine_cts3_creat_gt110,
    " of urine CTS-like CTS3 samples. In contrast, urine marker-level correlations and AUC values were modest."
  ),
  "",
  "Overall, these findings support a model in which the blood primary 5-gene panel captures a renal-dysfunction-associated myeloid/neutrophil host-response state, while urine transcriptomic endotype structure may capture renal biology beyond the selected exploratory urine marker panel."
)

results_paragraph_ru <- c(
  "Клинический контекст молекулярных эндотипов и кандидатных biomarker panels",
  "",
  paste0(
    "После использования corrected SRS assignment и validated CTS labels кровяная когорта была стратифицирована как ",
    corrected_srs_distribution,
    " и ",
    blood_cts_distribution,
    ". Креатинин был единственной непрерывной клинической переменной, надежно сопоставленной для доступных BP и UP samples."
  ),
  paste0(
    "Blood CTS1 был обогащен пациентами с повышенным креатинином: Creatinine >110 мкмоль/л наблюдался у ",
    blood_cts1_creat_gt110,
    ", по сравнению с ",
    blood_cts2_creat_gt110,
    " в CTS2 и ",
    blood_cts3_creat_gt110,
    " в CTS3. Corrected SRS показывал более слабое разделение: повышенный креатинин отмечался у ",
    srs1_creat_gt110,
    " пациентов SRS1 и ",
    srs2_creat_gt110,
    " пациентов SRS2."
  ),
  paste0(
    "Cross-table SRS-to-CTS показала, что все SRS2 samples соответствовали CTS3, тогда как SRS1 был неоднородным и включал CTS1, CTS2 и часть CTS3. Это указывает, что CTS обеспечивает более детальную клиническую стратификацию внутри SRS1-dominated cohort."
  ),
  paste0(
    "Среди blood biomarker features наиболее сильная связь с креатинином наблюдалась для primary 5-gene panel и myeloid UP axis. В частности, ",
    primary_corr_summary,
    ", а ",
    myeloid_corr_summary,
    ". Отдельные myeloid genes, включая IRAK3, CD177 и HK3, поддерживали то же направление ассоциации."
  ),
  paste0(
    "Для бинарного фенотипа Creatinine >110 мкмоль/л primary blood 5-gene panel показала наибольший internal oriented AUC (",
    primary_auc_summary,
    "), за ней следовали myeloid axis и отдельные myeloid-associated features. Эти AUC estimates следует интерпретировать как internal discovery-cohort performance, а не как клиническую валидацию."
  ),
  paste0(
    "В моче urine CTS-like stratification демонстрировала более выраженное обогащение по renal-dysfunction signal, чем выбранная AGMAT/CNTRL/CYBRD1 marker panel: Creatinine >110 мкмоль/л наблюдался у ",
    urine_cts1_creat_gt110,
    " urine CTS-like CTS1 samples по сравнению с ",
    urine_cts3_creat_gt110,
    " urine CTS-like CTS3 samples. При этом marker-level correlations и AUC для мочевой панели были умеренными."
  ),
  "",
  "В целом эти результаты поддерживают модель, согласно которой blood primary 5-gene panel отражает renal-dysfunction-associated myeloid/neutrophil host-response state, тогда как urine transcriptomic endotype structure может улавливать renal biology шире, чем выбранная exploratory urine marker panel."
)

###############################################################################
# 11. Limitations wording
###############################################################################

limitations_en <- c(
  "Clinical-context limitations",
  "",
  "1. The clinical-context analysis was limited by the availability of clinical metadata. Creatinine was the only continuous clinical variable robustly mapped across BP and UP samples; SOFA, CRP, procalcitonin, lactate, WBC and platelet counts were not available in a form suitable for this analysis.",
  "2. The elevated-creatinine phenotype was defined using an internal threshold of >110 µmol/L and should be interpreted as a renal-dysfunction-associated clinical phenotype rather than a formal acute kidney injury classification.",
  "3. AUC values are internal, oriented, rank-based discovery-cohort estimates and do not represent external clinical validation or a deployed prediction model.",
  "4. The urine AGMAT/CNTRL/CYBRD1 marker panel remains exploratory; urine CTS-like structure showed stronger renal-dysfunction enrichment than the selected three-gene urine panel.",
  "5. CTS and SRS findings require validation in independent cohorts and preferably with prospectively collected clinical metadata.",
  "6. The cohort size is modest, particularly for CTS2 and urine subgroup analyses, and subgroup-level estimates should therefore be interpreted cautiously."
)

limitations_ru <- c(
  "Ограничения clinical-context анализа",
  "",
  "1. Clinical-context analysis был ограничен доступностью клинических метаданных. Креатинин был единственной непрерывной клинической переменной, надежно сопоставленной для BP и UP samples; SOFA, CRP, procalcitonin, lactate, WBC и platelet counts не были доступны в форме, пригодной для данного анализа.",
  "2. Фенотип повышенного креатинина был определен с использованием внутреннего порога >110 мкмоль/л и должен интерпретироваться как renal-dysfunction-associated clinical phenotype, а не как формальная классификация acute kidney injury.",
  "3. AUC values являются internal, oriented, rank-based discovery-cohort estimates и не представляют внешнюю клиническую валидацию или готовую prediction model.",
  "4. Urine AGMAT/CNTRL/CYBRD1 marker panel остается exploratory; urine CTS-like structure показала более выраженное обогащение по renal-dysfunction signal, чем выбранная three-gene urine panel.",
  "5. CTS и SRS findings требуют валидации в независимых когортах, желательно с prospectively collected clinical metadata.",
  "6. Размер когорты умеренный, особенно для CTS2 и urine subgroup analyses, поэтому subgroup-level estimates следует интерпретировать осторожно."
)

###############################################################################
# 12. Figure captions polished EN/RU
###############################################################################

final_figure_captions <- tibble::tribble(
  ~figure_id, ~recommended_position, ~caption_en, ~caption_ru,

  "132bA",
  "Main Figure",
  "Creatinine levels across blood CTS and corrected SRS endotypes in BP sepsis samples. CTS1 showed enrichment for elevated creatinine compared with CTS2 and CTS3, whereas corrected SRS showed weaker separation.",
  "Уровни креатинина по blood CTS и corrected SRS эндотипам в BP sepsis samples. CTS1 был обогащен пациентами с повышенным креатинином по сравнению с CTS2 и CTS3, тогда как corrected SRS демонстрировал менее выраженное разделение.",

  "132bC",
  "Main Figure",
  "Clinical event rates across molecular endotypes, including Creatinine >110 µmol/L, culture positivity and mortality. Rates are exploratory and based on available validated clinical metadata.",
  "Частоты клинических событий по молекулярным эндотипам, включая Creatinine >110 мкмоль/л, положительный посев и летальность. Частоты являются exploratory и основаны на доступных валидированных клинических метаданных.",

  "132bD",
  "Main Figure",
  "Spearman correlations between blood biomarker-panel scores/candidate genes and creatinine. The primary 5-gene panel and myeloid UP axis showed the strongest positive associations. Asterisks indicate nominal or BH-adjusted significance.",
  "Корреляции Spearman между blood biomarker-panel scores/candidate genes и креатинином. Primary 5-gene panel и myeloid UP axis показали наиболее сильные положительные ассоциации. Звездочки обозначают nominal или BH-adjusted significance.",

  "132bF",
  "Main Figure",
  "Internal oriented rank-based AUC of blood biomarker features for Creatinine >110 µmol/L. The primary 5-gene panel showed the highest internal discovery-cohort AUC. The dotted line marks AUC=0.80.",
  "Internal oriented rank-based AUC blood biomarker features для Creatinine >110 мкмоль/л. Primary 5-gene panel показала наибольший internal discovery-cohort AUC. Пунктирная линия соответствует AUC=0.80.",

  "132bB",
  "Supplementary Figure",
  "Creatinine levels in UP sepsis samples stratified by urine CTS-like groups and paired blood-derived endotypes.",
  "Уровни креатинина в UP sepsis samples при стратификации по urine CTS-like groups и paired blood-derived endotypes.",

  "132bE",
  "Supplementary Figure",
  "Spearman correlations between urine biomarker-panel scores/candidate genes and creatinine. Urine marker-level associations were weaker than blood myeloid features.",
  "Корреляции Spearman между urine biomarker-panel scores/candidate genes и креатинином. Marker-level associations в моче были слабее, чем blood myeloid features.",

  "132bG",
  "Supplementary Figure",
  "Internal oriented rank-based AUC of urine biomarker features for Creatinine >110 µmol/L. The dotted line marks AUC=0.80.",
  "Internal oriented rank-based AUC urine biomarker features для Creatinine >110 мкмоль/л. Пунктирная линия соответствует AUC=0.80.",

  "132bH",
  "Supplementary Figure",
  "Cross-table between corrected SRS and blood CTS endotypes, showing counts and row percentages. All SRS2 samples mapped to CTS3, whereas SRS1 was heterogeneous.",
  "Cross-table между corrected SRS и blood CTS эндотипами с количеством образцов и row percentages. Все SRS2 samples соответствовали CTS3, тогда как SRS1 был неоднородным."
)

###############################################################################
# 13. Methods-ready note
###############################################################################

methods_note_en <- c(
  "Clinical-context analysis method note",
  "",
  "Clinical-context analysis was performed using corrected SRS assignments and validated CTS labels obtained from the finalized endotype integration workflow. Candidate blood and urine biomarker scores were evaluated against available clinical metadata. Because creatinine was the only continuous clinical variable robustly mapped across BP and UP samples, the main clinical-context analysis focused on creatinine and the binary phenotype Creatinine >110 µmol/L. Associations between continuous biomarker scores and creatinine were assessed using Spearman correlation. Exploratory internal performance for Creatinine >110 µmol/L was estimated using oriented rank-based AUC. These AUC estimates were used only for within-cohort comparison of candidate features and were not interpreted as external clinical validation."
)

methods_note_ru <- c(
  "Методическая вставка для clinical-context analysis",
  "",
  "Clinical-context analysis выполнялся с использованием corrected SRS assignments и validated CTS labels, полученных из финального endotype integration workflow. Candidate blood and urine biomarker scores оценивались относительно доступных clinical metadata. Поскольку креатинин был единственной непрерывной клинической переменной, надежно сопоставленной для BP и UP samples, основной clinical-context analysis был сфокусирован на creatinine и бинарном фенотипе Creatinine >110 мкмоль/л. Ассоциации между continuous biomarker scores и creatinine оценивались с помощью Spearman correlation. Exploratory internal performance для Creatinine >110 мкмоль/л оценивался с использованием oriented rank-based AUC. Эти AUC estimates использовались только для within-cohort comparison of candidate features и не интерпретировались как external clinical validation."
)

###############################################################################
# 14. Export text files
###############################################################################

writeLines(
  results_paragraph_en,
  file.path(doc_dir, "133_results_paragraph_EN.txt")
)

writeLines(
  results_paragraph_ru,
  file.path(doc_dir, "133_results_paragraph_RU.txt")
)

writeLines(
  c(results_paragraph_en, "", "---------------- RU ----------------", "", results_paragraph_ru),
  file.path(doc_dir, "133_results_paragraph_EN_RU.txt")
)

writeLines(
  limitations_en,
  file.path(doc_dir, "133_limitations_EN.txt")
)

writeLines(
  limitations_ru,
  file.path(doc_dir, "133_limitations_RU.txt")
)

writeLines(
  c(limitations_en, "", "---------------- RU ----------------", "", limitations_ru),
  file.path(doc_dir, "133_limitations_EN_RU.txt")
)

writeLines(
  methods_note_en,
  file.path(doc_dir, "133_methods_note_EN.txt")
)

writeLines(
  methods_note_ru,
  file.path(doc_dir, "133_methods_note_RU.txt")
)

writeLines(
  c(methods_note_en, "", "---------------- RU ----------------", "", methods_note_ru),
  file.path(doc_dir, "133_methods_note_EN_RU.txt")
)

###############################################################################
# 15. Export workbook and CSV files
###############################################################################

cat("Exporting workbook and CSV files...\n")

wb <- openxlsx::createWorkbook()

run_info <- tibble::tibble(
  parameter = c(
    "script",
    "run_time",
    "project_dir",
    "input_131c_workbook",
    "input_132_workbook",
    "input_132b_workbook",
    "output_dir",
    "analysis_type"
  ),
  value = c(
    "133_final_clinical_context_manuscript_evidence_table.R",
    as.character(run_time),
    normalizePath(project_dir, winslash = "/"),
    normalizePath(in_131c_xlsx, winslash = "/"),
    normalizePath(in_132_xlsx, winslash = "/"),
    normalizePath(in_132b_xlsx, winslash = "/"),
    normalizePath(out_dir, winslash = "/"),
    "No new biological analysis; manuscript evidence consolidation only"
  )
)

write_sheet_safe(wb, "00_run_info", run_info)
write_sheet_safe(wb, "01_final_evidence_table", manuscript_evidence_table)
write_sheet_safe(wb, "02_key_results", final_key_results)
write_sheet_safe(wb, "03_figure_mapping", figure_to_result_mapping)
write_sheet_safe(wb, "04_figure_captions", final_figure_captions)
write_sheet_safe(wb, "05_reviewer_safe_wording", reviewer_safe_interpretation)
write_sheet_safe(wb, "06_limitations_points", tibble::tibble(limitation_en = limitations_en, limitation_ru = c(limitations_ru, rep(NA_character_, max(0, length(limitations_en) - length(limitations_ru))))))
write_sheet_safe(wb, "07_methods_note", tibble::tibble(methods_note_en = methods_note_en, methods_note_ru = c(methods_note_ru, rep(NA_character_, max(0, length(methods_note_en) - length(methods_note_ru))))))
write_sheet_safe(wb, "08_results_text_EN", tibble::tibble(text = results_paragraph_en))
write_sheet_safe(wb, "09_results_text_RU", tibble::tibble(text = results_paragraph_ru))
write_sheet_safe(wb, "10_creatinine_by_endotype", creatinine_by_endotype)
write_sheet_safe(wb, "11_event_rates_compact", event_rates_compact)
write_sheet_safe(wb, "12_blood_corr_plot_data", blood_corr_plot_data)
write_sheet_safe(wb, "13_blood_auc_plot_data", blood_auc_plot_data)
write_sheet_safe(wb, "14_urine_corr_plot_data", urine_corr_plot_data)
write_sheet_safe(wb, "15_urine_auc_plot_data", urine_auc_plot_data)
write_sheet_safe(wb, "16_cross_SRS_CTS", cross_table_plot_data)
write_sheet_safe(wb, "17_endotype_tests", endotype_creatinine_tests)
write_sheet_safe(wb, "18_clinical_availability", clinical_availability)
write_sheet_safe(wb, "19_clinical_source", clinical_source_chosen)
write_sheet_safe(wb, "20_clinical_mapping", clinical_mapping)

xlsx_file <- file.path(table_dir, "133_final_clinical_context_manuscript_evidence_package.xlsx")

openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)

write.csv(
  manuscript_evidence_table,
  file.path(table_dir, "133_final_manuscript_evidence_table.csv"),
  row.names = FALSE
)

write.csv(
  final_key_results,
  file.path(table_dir, "133_final_key_results.csv"),
  row.names = FALSE
)

write.csv(
  figure_to_result_mapping,
  file.path(table_dir, "133_figure_to_result_mapping.csv"),
  row.names = FALSE
)

write.csv(
  final_figure_captions,
  file.path(table_dir, "133_final_figure_captions_EN_RU.csv"),
  row.names = FALSE
)

write.csv(
  reviewer_safe_interpretation,
  file.path(table_dir, "133_reviewer_safe_interpretation.csv"),
  row.names = FALSE
)

###############################################################################
# 16. Export verification
###############################################################################

sheet_names <- openxlsx::getSheetNames(xlsx_file)

verification <- purrr::map_dfr(sheet_names, function(sh) {
  dat <- tryCatch(openxlsx::read.xlsx(xlsx_file, sheet = sh), error = function(e) NULL)

  tibble::tibble(
    sheet = sh,
    n_rows = ifelse(is.null(dat), NA_integer_, nrow(dat)),
    n_cols = ifelse(is.null(dat), NA_integer_, ncol(dat))
  )
})

verification_file <- file.path(table_dir, "133_export_verification_sheet_dimensions.csv")

write.csv(
  verification,
  verification_file,
  row.names = FALSE
)

###############################################################################
# 17. Console summary
###############################################################################

cat("\nScript 133 completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir, winslash = "\\"), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(xlsx_file, winslash = "\\"), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "133_final_manuscript_evidence_table.csv"), winslash = "\\"), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "133_final_key_results.csv"), winslash = "\\"), "\n", sep = "")
cat("4) ", normalizePath(file.path(table_dir, "133_figure_to_result_mapping.csv"), winslash = "\\"), "\n", sep = "")
cat("5) ", normalizePath(file.path(table_dir, "133_final_figure_captions_EN_RU.csv"), winslash = "\\"), "\n", sep = "")
cat("6) ", normalizePath(file.path(doc_dir, "133_results_paragraph_EN_RU.txt"), winslash = "\\"), "\n", sep = "")
cat("7) ", normalizePath(file.path(doc_dir, "133_limitations_EN_RU.txt"), winslash = "\\"), "\n", sep = "")
cat("8) ", normalizePath(file.path(doc_dir, "133_methods_note_EN_RU.txt"), winslash = "\\"), "\n", sep = "")
cat("9) Verification CSV: ", normalizePath(verification_file, winslash = "\\"), "\n\n", sep = "")

cat("Open first workbook sheets:\n")
cat("01_final_evidence_table\n")
cat("02_key_results\n")
cat("03_figure_mapping\n")
cat("04_figure_captions\n")
cat("05_reviewer_safe_wording\n")
cat("08_results_text_EN\n")
cat("09_results_text_RU\n\n")

cat("Final key results:\n")
print(final_key_results, n = nrow(final_key_results))

cat("\nMain manuscript figures recommended:\n")
print(
  figure_to_result_mapping %>%
    dplyr::filter(recommended_position == "Main Figure"),
  n = Inf
)

cat("\nCore manuscript conclusion:\n")
cat(
  "Blood CTS1 is a myeloid/neutrophil-high, creatinine-enriched endotype. ",
  "The primary blood 5-gene panel captures this renal-dysfunction-associated host-response state ",
  "better than individual genes in the discovery cohort.\n",
  sep = ""
)

cat("\nDone.\n")