###############################################################################
# Script 131c: STRICT clinical context analysis
#              corrected SRS + CTS + biomarker panels
#
# Project: Sepsis_DESeq2
#
# IMPORTANT:
#   This script REPLACES the previous 131c.
#
# Main corrections:
#   1) CTS/SRS/panel scores are taken ONLY from validated Script 130 outputs.
#   2) Clinical metadata is searched ONLY in data/, metadata/, or project root.
#   3) Results/ gene tables are never accepted as clinical metadata.
#   4) sample_id / barcode / gene/statistic columns are banned as clinical variables.
#   5) Empty result tables are handled safely.
#
# Main inputs:
#   results/corrected_SRS_CTS_biomarker_endotype_analysis_130/tables/
#     130_blood_scores_with_corrected_SRS_CTS.csv
#     130_urine_scores_with_corrected_SRS_CTS.csv
#
# Expected validated blood endotypes:
#   corrected SRS: SRS1=28, SRS2=7, SRS3=0
#   blood CTS: CTS1=18, CTS2=5, CTS3=12
#
# Output:
#   results/clinical_context_STRICT_fixed_131c
###############################################################################

cat("\nRunning Script 131c: STRICT clinical context analysis\n")
cat("Replacement version: fixed clinical source + fixed CTS/SRS source\n\n")

###############################################################################
# 0. Project setup
###############################################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  project_dir <- normalizePath("~/Sepsis_DESeq2", winslash = "/", mustWork = FALSE)
}

if (!dir.exists(project_dir)) {
  stop("Project directory was not found. Please check project_dir.")
}

setwd(project_dir)

cat("Project directory:", normalizePath(project_dir, winslash = "/"), "\n\n")

out_dir <- file.path(project_dir, "results", "clinical_context_STRICT_fixed_131c")
table_dir <- file.path(out_dir, "tables")
fig_dir <- file.path(out_dir, "figures")
text_dir <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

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
  "ggplot2",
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
  library(ggplot2)
  library(tibble)
  library(purrr)
})

cat("Packages loaded successfully.\n\n")

`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) y else x
}

###############################################################################
# 2. Manual override settings
###############################################################################

# Usually keep NA. If auto-detection fails, set exact file path, for example:
# clinical_file_manual <- "data/Пациенты Сепсис.xlsx"
# clinical_sheet_manual <- "Sheet1"
clinical_file_manual <- NA_character_
clinical_sheet_manual <- NA_character_

# Main validated Script 130 outputs
blood_130_file <- file.path(
  project_dir,
  "results",
  "corrected_SRS_CTS_biomarker_endotype_analysis_130",
  "tables",
  "130_blood_scores_with_corrected_SRS_CTS.csv"
)

urine_130_file <- file.path(
  project_dir,
  "results",
  "corrected_SRS_CTS_biomarker_endotype_analysis_130",
  "tables",
  "130_urine_scores_with_corrected_SRS_CTS.csv"
)

main_130_xlsx <- file.path(
  project_dir,
  "results",
  "corrected_SRS_CTS_biomarker_endotype_analysis_130",
  "tables",
  "130_corrected_SRS_CTS_biomarker_endotype_analysis.xlsx"
)

###############################################################################
# 3. Helper functions
###############################################################################

clean_string <- function(x) {
  x <- as.character(x)
  x <- stringr::str_replace_all(x, "\u00A0", " ")
  x <- stringr::str_replace_all(x, "\ufeff", "")
  stringr::str_trim(x)
}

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

standardize_sample_id <- function(x) {
  x0 <- toupper(clean_string(x))
  m <- stringr::str_match(x0, "(BP|BC|UP|UC)[_\\-\\s]*0*([0-9]+)")
  out <- ifelse(
    !is.na(m[, 1]),
    paste0(m[, 2], as.integer(m[, 3])),
    x0
  )
  out
}

extract_patient_id <- function(x) {
  x0 <- clean_string(x)
  m <- stringr::str_match(toupper(x0), "(BP|UP|BC|UC)[_\\-\\s]*0*([0-9]+)")
  out <- ifelse(
    !is.na(m[, 1]),
    as.character(as.integer(m[, 3])),
    stringr::str_extract(x0, "[0-9]+")
  )
  out <- ifelse(is.na(out) | out == "", NA_character_, as.character(as.integer(out)))
  out
}

safe_as_numeric <- function(x) {
  if (is.numeric(x)) {
    return(as.numeric(x))
  }
  x <- as.character(x)
  x <- stringr::str_replace_all(x, ",", ".")
  x <- stringr::str_replace_all(x, "\\s+", "")
  x <- stringr::str_replace_all(x, "[^0-9\\.\\-]+", "")
  suppressWarnings(as.numeric(x))
}

mode_value <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) {
    return(NA_character_)
  }
  names(sort(table(x), decreasing = TRUE))[1]
}

first_non_na_numeric <- function(x) {
  x <- as.numeric(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) {
    return(NA_real_)
  }
  x[1]
}

safe_read_csv <- function(file) {
  x <- read.csv(
    file,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA", "<NA>", "NaN", "NULL", "null")
  )
  names(x) <- clean_colname(names(x))
  tibble::as_tibble(x)
}

safe_read_table <- function(file, sheet = NULL) {
  ext <- tolower(tools::file_ext(file))

  out <- tryCatch({
    if (ext %in% c("xlsx", "xls")) {
      if (is.null(sheet) || is.na(sheet)) {
        sheet <- readxl::excel_sheets(file)[1]
      }
      readxl::read_excel(file, sheet = sheet, guess_max = 10000)
    } else if (ext == "csv") {
      read.csv(
        file,
        check.names = FALSE,
        stringsAsFactors = FALSE,
        na.strings = c("", "NA", "<NA>", "NaN", "NULL", "null")
      )
    } else if (ext %in% c("tsv", "txt")) {
      read.delim(
        file,
        check.names = FALSE,
        stringsAsFactors = FALSE,
        na.strings = c("", "NA", "<NA>", "NaN", "NULL", "null")
      )
    } else {
      NULL
    }
  }, error = function(e) {
    NULL
  })

  if (is.null(out)) {
    return(NULL)
  }

  out <- as.data.frame(out, stringsAsFactors = FALSE)
  names(out) <- clean_colname(names(out))
  tibble::as_tibble(out)
}

safe_sheet_names <- function(file) {
  tryCatch(readxl::excel_sheets(file), error = function(e) character(0))
}

is_banned_col <- function(colname) {
  x <- tolower(as.character(colname))

  banned_exact <- c(
    "sample_id", "sample", "barcode", "barcode_id", "barcode_id.x",
    "barcode_id.y", "library", "library_id", "run", "run_id",
    "file", "filename", "gene", "genes", "gene_id", "symbol",
    "variance", "anova_p", "p_value", "padj", "fdr", "q_value",
    "log2fc", "logfc", "score", "rank", "condition", "group"
  )

  if (x %in% banned_exact) {
    return(TRUE)
  }

  stringr::str_detect(
    x,
    "sample|barcode|library|run_id|filename|gene|symbol|variance|anova|padj|fdr|log2fc|logfc|rank"
  )
}

detect_sample_col <- function(df, expected_samples) {
  if (is.null(df) || nrow(df) == 0) {
    return(NA_character_)
  }

  hits <- purrr::map_int(names(df), function(nm) {
    vals <- standardize_sample_id(df[[nm]])
    sum(vals %in% expected_samples, na.rm = TRUE)
  })

  if (all(hits == 0)) {
    return(NA_character_)
  }

  names(df)[which.max(hits)]
}

detect_patient_col <- function(df, expected_patients) {
  if (is.null(df) || nrow(df) == 0) {
    return(NA_character_)
  }

  name_bonus <- purrr::map_int(names(df), function(nm) {
    x <- tolower(nm)
    as.integer(stringr::str_detect(x, "patient|пациент|больн|id|номер|код"))
  })

  overlap <- purrr::map_int(names(df), function(nm) {
    vals <- extract_patient_id(df[[nm]])
    sum(vals %in% expected_patients, na.rm = TRUE)
  })

  score <- overlap * 10 + name_bonus

  if (all(score == 0)) {
    return(NA_character_)
  }

  names(df)[which.max(score)]
}

find_col_by_patterns <- function(df, patterns, exclude_patterns = character()) {
  if (is.null(df) || ncol(df) == 0) {
    return(NA_character_)
  }

  cn <- names(df)
  cn_low <- tolower(cn)

  hit <- rep(FALSE, length(cn))
  for (p in patterns) {
    hit <- hit | stringr::str_detect(cn_low, p)
  }

  if (length(exclude_patterns) > 0) {
    bad <- rep(FALSE, length(cn))
    for (p in exclude_patterns) {
      bad <- bad | stringr::str_detect(cn_low, p)
    }
    hit <- hit & !bad
  }

  banned <- purrr::map_lgl(cn, is_banned_col)
  hit <- hit & !banned

  cols <- cn[hit]

  if (length(cols) == 0) {
    return(NA_character_)
  }

  cols[1]
}

safe_p <- function(expr) {
  out <- tryCatch(expr, error = function(e) NA_real_)
  as.numeric(out)
}

zscore <- function(x) {
  x <- as.numeric(x)
  if (all(is.na(x))) {
    return(rep(NA_real_, length(x)))
  }
  s <- stats::sd(x, na.rm = TRUE)
  m <- mean(x, na.rm = TRUE)
  if (is.na(s) || s == 0) {
    return(rep(0, length(x)))
  }
  (x - m) / s
}

format_group_sizes <- function(x) {
  tab <- table(x, useNA = "no")
  if (length(tab) == 0) {
    return(NA_character_)
  }
  paste(paste0(names(tab), "=", as.integer(tab)), collapse = ";")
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

###############################################################################
# 4. Empty schemas
###############################################################################

empty_endotype_test_schema <- function() {
  tibble::tibble(
    dataset = character(),
    framework = character(),
    variable = character(),
    variable_label = character(),
    group_col = character(),
    n_samples = integer(),
    n_groups = integer(),
    group_sizes = character(),
    test = character(),
    p_value = numeric(),
    effect_summary = character(),
    p_value_global_BH = numeric(),
    significance_flag = character()
  )
}

empty_panel_cat_schema <- function() {
  tibble::tibble(
    dataset = character(),
    material = character(),
    score = character(),
    score_label = character(),
    clinical_variable = character(),
    clinical_label = character(),
    n_samples = integer(),
    n_categories = integer(),
    category_sizes = character(),
    test = character(),
    p_value = numeric(),
    effect_summary = character(),
    p_value_global_BH = numeric(),
    significance_flag = character()
  )
}

empty_cor_schema <- function() {
  tibble::tibble(
    dataset = character(),
    material = character(),
    score = character(),
    score_label = character(),
    clinical_variable = character(),
    clinical_label = character(),
    n_samples = integer(),
    rho = numeric(),
    p_value = numeric(),
    p_value_global_BH = numeric(),
    significance_flag = character()
  )
}

empty_auc_schema <- function() {
  tibble::tibble(
    dataset = character(),
    material = character(),
    score = character(),
    score_label = character(),
    clinical_variable = character(),
    clinical_label = character(),
    case_level = character(),
    control_level = character(),
    n = integer(),
    n_case = integer(),
    n_control = integer(),
    auc_oriented = numeric(),
    direction = character()
  )
}

empty_event_rate_schema <- function() {
  tibble::tibble(
    dataset = character(),
    framework = character(),
    group_col = character(),
    group = character(),
    clinical_variable = character(),
    clinical_label = character(),
    event_level = character(),
    n_event = integer(),
    n_total = integer(),
    rate = numeric(),
    label = character()
  )
}

add_bh_significance <- function(df, schema_fun) {
  if (is.null(df) || nrow(df) == 0 || !"p_value" %in% names(df)) {
    return(schema_fun())
  }

  df %>%
    dplyr::mutate(
      p_value_global_BH = p.adjust(p_value, method = "BH"),
      significance_flag = dplyr::case_when(
        !is.na(p_value_global_BH) & p_value_global_BH < 0.05 ~ "BH_global_lt_0.05",
        !is.na(p_value) & p_value < 0.05 ~ "nominal_p_lt_0.05",
        !is.na(p_value) & p_value < 0.10 ~ "trend_p_lt_0.10",
        TRUE ~ "not_significant"
      )
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value)
}

###############################################################################
# 5. Read validated Script 130 outputs
###############################################################################

cat("Reading validated Script 130 biomarker/endotype outputs...\n")

if (!file.exists(blood_130_file)) {
  stop("Missing validated blood Script 130 file:\n", blood_130_file)
}

if (!file.exists(urine_130_file)) {
  stop("Missing validated urine Script 130 file:\n", urine_130_file)
}

blood_130 <- safe_read_csv(blood_130_file)
urine_130 <- safe_read_csv(urine_130_file)

if (!"sample_id" %in% names(blood_130)) {
  stop("Blood Script 130 table does not contain sample_id.")
}

if (!"patient_id" %in% names(blood_130)) {
  blood_130$patient_id <- extract_patient_id(blood_130$sample_id)
}

if (!"sample_id" %in% names(urine_130)) {
  stop("Urine Script 130 table does not contain sample_id.")
}

if (!"patient_id" %in% names(urine_130)) {
  urine_130$patient_id <- extract_patient_id(urine_130$sample_id)
}

blood_130 <- blood_130 %>%
  dplyr::mutate(
    sample_id = standardize_sample_id(sample_id),
    patient_id = extract_patient_id(patient_id)
  )

urine_130 <- urine_130 %>%
  dplyr::mutate(
    sample_id = standardize_sample_id(sample_id),
    patient_id = extract_patient_id(patient_id)
  )

required_blood_cols <- c("corrected_SRS_endotype", "CTS_endotype")
missing_blood_cols <- setdiff(required_blood_cols, names(blood_130))

if (length(missing_blood_cols) > 0) {
  stop(
    "Blood Script 130 table is missing required columns:\n",
    paste(missing_blood_cols, collapse = ", ")
  )
}

blood_130 <- blood_130 %>%
  dplyr::mutate(
    corrected_SRS_endotype = factor(
      as.character(corrected_SRS_endotype),
      levels = c("SRS1", "SRS2", "SRS3")
    ),
    CTS_endotype = factor(
      as.character(CTS_endotype),
      levels = c("CTS1", "CTS2", "CTS3")
    )
  )

urine_130 <- urine_130 %>%
  dplyr::mutate(
    corrected_blood_SRS_by_patient = if ("corrected_blood_SRS_by_patient" %in% names(.)) {
      factor(as.character(corrected_blood_SRS_by_patient), levels = c("SRS1", "SRS2", "SRS3"))
    } else {
      factor(NA_character_, levels = c("SRS1", "SRS2", "SRS3"))
    },
    blood_CTS_endotype_by_patient = if ("blood_CTS_endotype_by_patient" %in% names(.)) {
      factor(as.character(blood_CTS_endotype_by_patient), levels = c("CTS1", "CTS2", "CTS3"))
    } else {
      factor(NA_character_, levels = c("CTS1", "CTS2", "CTS3"))
    },
    urine_CTS_like_endotype = if ("urine_CTS_like_endotype" %in% names(.)) {
      factor(as.character(urine_CTS_like_endotype), levels = c("CTS1", "CTS2", "CTS3"))
    } else {
      factor(NA_character_, levels = c("CTS1", "CTS2", "CTS3"))
    }
  )

blood_srs_distribution <- blood_130 %>%
  dplyr::count(corrected_SRS_endotype, name = "n", .drop = FALSE)

blood_cts_distribution <- blood_130 %>%
  dplyr::count(CTS_endotype, name = "n", .drop = FALSE)

cat("Blood rows:", nrow(blood_130), "\n")
cat("Urine rows:", nrow(urine_130), "\n\n")

cat("Validated corrected SRS distribution from Script 130:\n")
print(blood_srs_distribution)

cat("\nValidated blood CTS distribution from Script 130:\n")
print(blood_cts_distribution)

cat("\n")

if (sum(!is.na(blood_130$CTS_endotype)) < 30) {
  stop(
    "CTS coverage is unexpectedly low in Script 130 blood table. ",
    "Expected close to 35 BP samples. Check Script 130 output."
  )
}

###############################################################################
# 6. Clinical metadata detection: ONLY data/, metadata/, and project root
###############################################################################

cat("Searching clinical metadata in data/, metadata/, and project root only...\n")

clinical_candidate_files <- c(
  clinical_file_manual,
  file.path(project_dir, "data", "metadata_clinical_annotated.csv"),
  file.path(project_dir, "data", "metadata_clinical.csv"),
  file.path(project_dir, "data", "clinical_metadata.csv"),
  file.path(project_dir, "data", "sepsis_clinical_metadata.csv"),
  file.path(project_dir, "data", "patients_sepsis.xlsx"),
  file.path(project_dir, "data", "Пациенты Сепсис.xlsx"),
  file.path(project_dir, "metadata", "metadata_clinical_annotated.csv"),
  file.path(project_dir, "metadata", "clinical_metadata.csv"),
  file.path(project_dir, "metadata", "Пациенты Сепсис.xlsx"),
  file.path(project_dir, "Пациенты Сепсис.xlsx"),
  file.path(project_dir, "metadata_clinical_annotated.csv"),
  file.path(project_dir, "clinical_metadata.csv")
)

clinical_candidate_files <- unique(clinical_candidate_files)
clinical_candidate_files <- clinical_candidate_files[
  !is.na(clinical_candidate_files) & file.exists(clinical_candidate_files)
]

if (length(clinical_candidate_files) == 0) {
  stop(
    "No clinical metadata file found in data/, metadata/, or project root.\n",
    "Place the clinical file here, for example:\n",
    file.path(project_dir, "data", "Пациенты Сепсис.xlsx"),
    "\nOr set clinical_file_manual at the top of this script."
  )
}

cat("Candidate clinical files:\n")
print(clinical_candidate_files)
cat("\n")

expected_patient_ids <- unique(blood_130$patient_id)
expected_patient_ids <- expected_patient_ids[!is.na(expected_patient_ids)]

expected_sample_ids <- unique(c(blood_130$sample_id, urine_130$sample_id))
expected_sample_ids <- expected_sample_ids[!is.na(expected_sample_ids)]

clinical_patterns <- list(
  SOFA = c("^sofa$", "sofa_score", "sofa_total", "софа"),
  Creatinine = c("creatinine_value", "^creatinine$", "creatinin", "креатинин", "креат"),
  Age = c("^age$", "age_year", "возраст"),
  CRP = c("^crp$", "crp_value", "c_reactive", "c.reactive", "c-reactive", "срб"),
  Procalcitonin = c("^pct$", "pct_value", "procalcitonin", "прокальц", "пкт"),
  Lactate = c("^lactate$", "lactat", "лактат"),
  WBC = c("^wbc$", "wbc_value", "leukocyte", "leucocyte", "лейкоц"),
  Platelets = c("^platelet", "platelets", "^plt$", "thrombocyte", "тромбоц"),
  Outcome = c("clinical_outcome", "^outcome$", "mortality", "death", "died", "исход", "умер", "летал", "смерт"),
  Culture_status = c("culture_status", "^culture$", "blood_culture", "bacter", "посев", "бактериолог", "рост"),
  Pathogen_group = c("^pathogen$", "pathogen_group", "organism", "isolate", "microorganism", "возбуд", "микроорган", "патоген"),
  Ventilation = c("ventilation", "^ivl$", "ивл", "mechanical", "respirat"),
  AMR_status = c("^amr$", "amr_status", "resistance", "resistant", "mdr", "xdr", "mrsa", "mrse", "резист")
)

score_clinical_table <- function(df, file, sheet) {
  if (is.null(df) || nrow(df) == 0 || ncol(df) < 2) {
    return(NULL)
  }

  sample_col <- detect_sample_col(df, expected_sample_ids)
  patient_col <- detect_patient_col(df, expected_patient_ids)

  sample_overlap <- if (!is.na(sample_col)) {
    sum(standardize_sample_id(df[[sample_col]]) %in% expected_sample_ids, na.rm = TRUE)
  } else {
    0
  }

  patient_overlap <- if (!is.na(patient_col)) {
    sum(extract_patient_id(df[[patient_col]]) %in% expected_patient_ids, na.rm = TRUE)
  } else {
    0
  }

  detected <- purrr::map_chr(names(clinical_patterns), function(v) {
    col <- find_col_by_patterns(df, clinical_patterns[[v]])
    ifelse(is.na(col), NA_character_, v)
  })

  detected <- detected[!is.na(detected)]

  filename_bonus <- ifelse(
    stringr::str_detect(
      tolower(basename(file)),
      "metadata_clinical|clinical|patient|patients|пациент|сепсис"
    ),
    500,
    0
  )

  manual_bonus <- ifelse(!is.na(clinical_file_manual) && file == clinical_file_manual, 1000, 0)

  row_bonus <- ifelse(nrow(df) >= 20 && nrow(df) <= 200, 100, 0)

  score <- max(sample_overlap, patient_overlap) * 1000 +
    length(detected) * 200 +
    filename_bonus +
    manual_bonus +
    row_bonus

  tibble::tibble(
    file = file,
    sheet = sheet %||% NA_character_,
    n_rows = nrow(df),
    n_cols = ncol(df),
    sample_col = sample_col %||% NA_character_,
    patient_col = patient_col %||% NA_character_,
    sample_overlap = sample_overlap,
    patient_overlap = patient_overlap,
    detected_variables = paste(detected, collapse = ";"),
    n_detected_variables = length(detected),
    score = score
  )
}

clinical_candidate_scan <- list()
clinical_tables <- list()
idx <- 1

for (f in clinical_candidate_files) {
  ext <- tolower(tools::file_ext(f))
  sheets <- if (ext %in% c("xlsx", "xls")) safe_sheet_names(f) else NA_character_

  if (length(sheets) == 0) {
    sheets <- NA_character_
  }

  if (!is.na(clinical_sheet_manual) && f == clinical_file_manual) {
    sheets <- clinical_sheet_manual
  }

  for (sh in sheets) {
    df <- safe_read_table(f, sheet = sh)

    if (is.null(df) || nrow(df) == 0 || ncol(df) < 2) {
      next
    }

    if (nrow(df) > 2000) {
      next
    }

    sc <- score_clinical_table(df, f, sh)

    if (is.null(sc)) {
      next
    }

    clinical_candidate_scan[[idx]] <- sc
    clinical_tables[[idx]] <- df
    idx <- idx + 1
  }
}

clinical_candidate_scan <- dplyr::bind_rows(clinical_candidate_scan)

if (nrow(clinical_candidate_scan) == 0) {
  stop("No readable clinical metadata candidate table found.")
}

clinical_candidate_scan <- clinical_candidate_scan %>%
  dplyr::mutate(candidate_index = dplyr::row_number()) %>%
  dplyr::arrange(dplyr::desc(score), dplyr::desc(patient_overlap), dplyr::desc(n_detected_variables))

chosen_index <- clinical_candidate_scan$candidate_index[1]
clinical_raw <- clinical_tables[[chosen_index]]
clinical_chosen_info <- clinical_candidate_scan %>%
  dplyr::filter(candidate_index == chosen_index)

cat("Chosen clinical metadata:\n")
print(clinical_chosen_info)
cat("\n")

if (clinical_chosen_info$n_detected_variables[1] == 0) {
  stop(
    "Clinical metadata file was found but no valid clinical variables were detected.\n",
    "Open the chosen file/sheet and check column names. ",
    "You may set clinical_file_manual and clinical_sheet_manual at the top of the script."
  )
}

###############################################################################
# 7. Clinical column mapping and standardization
###############################################################################

map_clinical_columns <- function(df) {
  purrr::map_dfr(names(clinical_patterns), function(v) {
    col <- find_col_by_patterns(df, clinical_patterns[[v]])

    tibble::tibble(
      target_variable = v,
      source_column = col %||% NA_character_,
      status = ifelse(is.na(col), "not_found", "found")
    )
  })
}

clinical_mapping <- map_clinical_columns(clinical_raw)

patient_col <- clinical_chosen_info$patient_col[1]
sample_col <- clinical_chosen_info$sample_col[1]

if (is.na(patient_col) || patient_col == "") {
  if (!is.na(sample_col) && sample_col != "") {
    clinical_raw$patient_id_internal <- extract_patient_id(clinical_raw[[sample_col]])
    patient_col <- "patient_id_internal"
  } else {
    stop("Could not detect patient_id or sample_id column in clinical metadata.")
  }
}

get_source_col <- function(target) {
  x <- clinical_mapping %>%
    dplyr::filter(target_variable == target, status == "found") %>%
    dplyr::pull(source_column)

  if (length(x) == 0) {
    return(NA_character_)
  }

  x[1]
}

recode_outcome <- function(x) {
  x0 <- tolower(clean_string(x))

  dplyr::case_when(
    is.na(x0) | x0 == "" ~ NA_character_,
    x0 %in% c("1", "yes", "y", "true", "dead", "died", "death", "умер") ~ "Died",
    x0 %in% c("0", "no", "n", "false", "alive", "survived", "выписан", "выписана") ~ "Survived",
    stringr::str_detect(x0, "умер|летал|смерт|died|dead|death") ~ "Died",
    stringr::str_detect(x0, "жив|выжил|выпис|surviv|alive|discharg") ~ "Survived",
    TRUE ~ clean_string(x)
  )
}

recode_culture <- function(x) {
  x0 <- tolower(clean_string(x))

  dplyr::case_when(
    is.na(x0) | x0 == "" ~ NA_character_,
    x0 %in% c("1", "yes", "y", "true", "+", "positive", "pos") ~ "Culture_positive",
    x0 %in% c("0", "no", "n", "false", "-", "negative", "neg") ~ "Culture_negative",
    stringr::str_detect(x0, "полож|positive|pos|growth|рост|выдел|обнаруж") ~ "Culture_positive",
    stringr::str_detect(x0, "отриц|negative|neg|no_growth|без_роста|нет") ~ "Culture_negative",
    TRUE ~ clean_string(x)
  )
}

recode_pathogen_group <- function(x) {
  x0 <- tolower(clean_string(x))

  dplyr::case_when(
    is.na(x0) | x0 == "" ~ NA_character_,
    stringr::str_detect(x0, "klebsiella|клеб") ~ "Klebsiella",
    stringr::str_detect(x0, "staph|стаф") ~ "Staphylococcus",
    stringr::str_detect(x0, "acinetobacter|ацинет") ~ "Acinetobacter",
    stringr::str_detect(x0, "pseudomonas|псевдо") ~ "Pseudomonas",
    stringr::str_detect(x0, "enterococcus|энтерок") ~ "Enterococcus",
    stringr::str_detect(x0, "e\\.\\s*coli|escherichia|кишеч") ~ "E_coli",
    stringr::str_detect(x0, "candida|кандид") ~ "Candida",
    stringr::str_detect(x0, "negative|отриц|нет|no_growth|без_роста") ~ "No_growth",
    TRUE ~ "Other_or_mixed"
  )
}

recode_yes_no <- function(x, yes_label, no_label) {
  x0 <- tolower(clean_string(x))

  dplyr::case_when(
    is.na(x0) | x0 == "" ~ NA_character_,
    x0 %in% c("1", "yes", "y", "true", "+", "да") ~ yes_label,
    x0 %in% c("0", "no", "n", "false", "-", "нет") ~ no_label,
    stringr::str_detect(x0, "yes|да|true|positive|полож|есть|провод") ~ yes_label,
    stringr::str_detect(x0, "no|нет|false|negative|отриц|не_провод") ~ no_label,
    TRUE ~ clean_string(x)
  )
}

clinical_std <- tibble::tibble(
  patient_id = extract_patient_id(clinical_raw[[patient_col]])
)

numeric_targets <- c(
  "SOFA",
  "Creatinine",
  "Age",
  "CRP",
  "Procalcitonin",
  "Lactate",
  "WBC",
  "Platelets"
)

for (v in numeric_targets) {
  col <- get_source_col(v)

  if (!is.na(col) && col %in% names(clinical_raw)) {
    clinical_std[[v]] <- safe_as_numeric(clinical_raw[[col]])
  } else {
    clinical_std[[v]] <- NA_real_
  }
}

col_outcome <- get_source_col("Outcome")
if (!is.na(col_outcome) && col_outcome %in% names(clinical_raw)) {
  clinical_std$Outcome <- recode_outcome(clinical_raw[[col_outcome]])
} else {
  clinical_std$Outcome <- NA_character_
}

col_culture <- get_source_col("Culture_status")
if (!is.na(col_culture) && col_culture %in% names(clinical_raw)) {
  clinical_std$Culture_status <- recode_culture(clinical_raw[[col_culture]])
} else {
  clinical_std$Culture_status <- NA_character_
}

col_pathogen <- get_source_col("Pathogen_group")
if (!is.na(col_pathogen) && col_pathogen %in% names(clinical_raw)) {
  clinical_std$Pathogen_group <- recode_pathogen_group(clinical_raw[[col_pathogen]])
} else {
  clinical_std$Pathogen_group <- NA_character_
}

col_vent <- get_source_col("Ventilation")
if (!is.na(col_vent) && col_vent %in% names(clinical_raw)) {
  clinical_std$Ventilation <- recode_yes_no(clinical_raw[[col_vent]], "Ventilation_yes", "Ventilation_no")
} else {
  clinical_std$Ventilation <- NA_character_
}

col_amr <- get_source_col("AMR_status")
if (!is.na(col_amr) && col_amr %in% names(clinical_raw)) {
  clinical_std$AMR_status <- recode_yes_no(clinical_raw[[col_amr]], "AMR_positive", "AMR_negative")
} else {
  clinical_std$AMR_status <- NA_character_
}

clinical_std$Creatinine_gt110 <- dplyr::case_when(
  !is.na(clinical_std$Creatinine) & clinical_std$Creatinine > 110 ~ "Creatinine_high_gt110",
  !is.na(clinical_std$Creatinine) & clinical_std$Creatinine <= 110 ~ "Creatinine_low_le110",
  TRUE ~ NA_character_
)

clinical_patient <- clinical_std %>%
  dplyr::filter(!is.na(patient_id)) %>%
  dplyr::group_by(patient_id) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(numeric_targets),
      first_non_na_numeric
    ),
    Outcome = mode_value(Outcome),
    Culture_status = mode_value(Culture_status),
    Creatinine_gt110 = mode_value(Creatinine_gt110),
    Pathogen_group = mode_value(Pathogen_group),
    Ventilation = mode_value(Ventilation),
    AMR_status = mode_value(AMR_status),
    .groups = "drop"
  )

###############################################################################
# 8. Clinical availability
###############################################################################

clinical_numeric_vars <- numeric_targets[
  purrr::map_lgl(numeric_targets, function(v) {
    if (!v %in% names(clinical_patient)) {
      return(FALSE)
    }
    x <- clinical_patient[[v]]
    sum(!is.na(x)) >= 5 && length(unique(na.omit(x))) >= 3
  })
]

clinical_categorical_vars <- c(
  "Outcome",
  "Culture_status",
  "Creatinine_gt110",
  "Pathogen_group",
  "Ventilation",
  "AMR_status"
)

clinical_categorical_vars <- clinical_categorical_vars[
  purrr::map_lgl(clinical_categorical_vars, function(v) {
    if (!v %in% names(clinical_patient)) {
      return(FALSE)
    }
    x <- clinical_patient[[v]]
    sum(!is.na(x) & x != "") >= 5 &&
      length(unique(na.omit(x[x != ""]))) >= 2
  })
]

clinical_labels <- c(
  SOFA = "SOFA",
  Creatinine = "Creatinine",
  Age = "Age",
  CRP = "CRP",
  Procalcitonin = "Procalcitonin",
  Lactate = "Lactate",
  WBC = "WBC",
  Platelets = "Platelets",
  Outcome = "Outcome",
  Culture_status = "Culture status",
  Creatinine_gt110 = "Creatinine >110",
  Pathogen_group = "Pathogen group",
  Ventilation = "Mechanical ventilation",
  AMR_status = "AMR status"
)

clinical_availability <- tibble::tibble(
  variable = c(numeric_targets, "Outcome", "Culture_status", "Creatinine_gt110", "Pathogen_group", "Ventilation", "AMR_status"),
  label = clinical_labels[variable],
  type = ifelse(variable %in% numeric_targets, "numeric", "categorical")
) %>%
  dplyr::mutate(
    n_non_missing_blood = purrr::map_int(variable, function(v) {
      if (!v %in% names(clinical_patient)) {
        return(0L)
      }
      pids <- blood_130$patient_id
      sum(!is.na(clinical_patient[[v]][match(pids, clinical_patient$patient_id)]) &
            as.character(clinical_patient[[v]][match(pids, clinical_patient$patient_id)]) != "")
    }),
    n_non_missing_urine = purrr::map_int(variable, function(v) {
      if (!v %in% names(clinical_patient)) {
        return(0L)
      }
      pids <- urine_130$patient_id
      sum(!is.na(clinical_patient[[v]][match(pids, clinical_patient$patient_id)]) &
            as.character(clinical_patient[[v]][match(pids, clinical_patient$patient_id)]) != "")
    }),
    status = dplyr::case_when(
      variable %in% clinical_numeric_vars ~ "usable_numeric",
      variable %in% clinical_categorical_vars ~ "usable_categorical",
      TRUE ~ "not_usable_or_missing"
    )
  )

cat("Clinical mapping:\n")
print(clinical_mapping)

cat("\nClinical availability:\n")
print(clinical_availability)

cat("\n")

###############################################################################
# 9. Merge clinical data
###############################################################################

blood_analytic <- blood_130 %>%
  dplyr::left_join(clinical_patient, by = "patient_id")

urine_analytic <- urine_130 %>%
  dplyr::left_join(clinical_patient, by = "patient_id")

###############################################################################
# 10. Feature sets
###############################################################################

blood_feature_vars <- c(
  "Blood_primary_5gene_score",
  "Blood_supporting_5gene_score",
  "Blood_myeloid_UP_axis",
  "Blood_adaptive_DOWN_axis",
  "Blood_DCAF17_anchor_score",
  "Blood_CARD11_anchor_score",
  "Blood_IKZF2_anchor_score",
  "gene_CD177_log2RPM",
  "gene_HK3_log2RPM",
  "gene_IRAK3_log2RPM",
  "gene_CARD11_log2RPM",
  "gene_DCAF17_log2RPM",
  "gene_IKZF2_log2RPM"
)

blood_feature_vars <- blood_feature_vars[
  blood_feature_vars %in% names(blood_analytic)
]

blood_feature_vars <- blood_feature_vars[
  purrr::map_lgl(blood_feature_vars, function(v) {
    sum(!is.na(safe_as_numeric(blood_analytic[[v]]))) >= 5
  })
]

urine_feature_vars <- c(
  "Urine_exploratory_3gene_score",
  "Urine_UP_comarker_axis",
  "Urine_AGMAT_anchor_score",
  "Urine_CNTRL_score",
  "Urine_CYBRD1_score",
  "gene_AGMAT_log2RPM",
  "gene_CNTRL_log2RPM",
  "gene_CYBRD1_log2RPM"
)

urine_feature_vars <- urine_feature_vars[
  urine_feature_vars %in% names(urine_analytic)
]

urine_feature_vars <- urine_feature_vars[
  purrr::map_lgl(urine_feature_vars, function(v) {
    sum(!is.na(safe_as_numeric(urine_analytic[[v]]))) >= 5
  })
]

score_labels <- c(
  Blood_primary_5gene_score = "Blood primary 5-gene panel",
  Blood_supporting_5gene_score = "Blood supporting 5-gene panel",
  Blood_myeloid_UP_axis = "Blood myeloid UP axis",
  Blood_adaptive_DOWN_axis = "Blood adaptive DOWN axis",
  Blood_DCAF17_anchor_score = "DCAF17 anchor score",
  Blood_CARD11_anchor_score = "CARD11 anchor score",
  Blood_IKZF2_anchor_score = "IKZF2 anchor score",
  gene_CD177_log2RPM = "CD177",
  gene_HK3_log2RPM = "HK3",
  gene_IRAK3_log2RPM = "IRAK3",
  gene_CARD11_log2RPM = "CARD11",
  gene_DCAF17_log2RPM = "DCAF17",
  gene_IKZF2_log2RPM = "IKZF2",
  Urine_exploratory_3gene_score = "Urine exploratory 3-gene panel",
  Urine_UP_comarker_axis = "Urine CNTRL/CYBRD1 axis",
  Urine_AGMAT_anchor_score = "AGMAT anchor score",
  Urine_CNTRL_score = "CNTRL score",
  Urine_CYBRD1_score = "CYBRD1 score",
  gene_AGMAT_log2RPM = "AGMAT",
  gene_CNTRL_log2RPM = "CNTRL",
  gene_CYBRD1_log2RPM = "CYBRD1"
)

###############################################################################
# 11. Statistical tests
###############################################################################

numeric_test_by_group <- function(df, dataset, framework, group_col, variables) {
  if (is.null(df) || nrow(df) == 0 || !group_col %in% names(df)) {
    return(empty_endotype_test_schema())
  }

  out <- purrr::map_dfr(variables, function(v) {
    if (!v %in% names(df)) {
      return(empty_endotype_test_schema())
    }

    tmp <- df %>%
      dplyr::select(
        group = dplyr::all_of(group_col),
        value = dplyr::all_of(v)
      ) %>%
      dplyr::mutate(value = safe_as_numeric(value)) %>%
      dplyr::filter(!is.na(group), !is.na(value))

    if (nrow(tmp) < 4 || dplyr::n_distinct(tmp$group) < 2) {
      return(empty_endotype_test_schema())
    }

    tmp$group <- as.factor(tmp$group)
    n_groups <- dplyr::n_distinct(tmp$group)

    p <- if (n_groups == 2) {
      safe_p(stats::wilcox.test(value ~ group, data = tmp, exact = FALSE)$p.value)
    } else {
      safe_p(stats::kruskal.test(value ~ group, data = tmp)$p.value)
    }

    means <- tmp %>%
      dplyr::group_by(group) %>%
      dplyr::summarise(mean_value = mean(value, na.rm = TRUE), .groups = "drop") %>%
      dplyr::arrange(dplyr::desc(mean_value))

    tibble::tibble(
      dataset = dataset,
      framework = framework,
      variable = v,
      variable_label = clinical_labels[v] %||% score_labels[v] %||% v,
      group_col = group_col,
      n_samples = nrow(tmp),
      n_groups = n_groups,
      group_sizes = format_group_sizes(tmp$group),
      test = ifelse(n_groups == 2, "Wilcoxon rank-sum", "Kruskal-Wallis"),
      p_value = p,
      effect_summary = paste0(
        "highest mean: ",
        means$group[1],
        " = ",
        round(means$mean_value[1], 3),
        "; lowest mean: ",
        means$group[nrow(means)],
        " = ",
        round(means$mean_value[nrow(means)], 3)
      )
    )
  })

  if (nrow(out) == 0 || !"p_value" %in% names(out)) {
    return(empty_endotype_test_schema())
  }

  out
}

categorical_test_by_group <- function(df, dataset, framework, group_col, variables) {
  if (is.null(df) || nrow(df) == 0 || !group_col %in% names(df)) {
    return(empty_endotype_test_schema())
  }

  out <- purrr::map_dfr(variables, function(v) {
    if (!v %in% names(df)) {
      return(empty_endotype_test_schema())
    }

    tmp <- df %>%
      dplyr::select(
        group = dplyr::all_of(group_col),
        value = dplyr::all_of(v)
      ) %>%
      dplyr::filter(!is.na(group), !is.na(value), as.character(value) != "")

    if (nrow(tmp) < 4 ||
        dplyr::n_distinct(tmp$group) < 2 ||
        dplyr::n_distinct(tmp$value) < 2) {
      return(empty_endotype_test_schema())
    }

    tab <- table(tmp$group, tmp$value)

    p <- safe_p(stats::fisher.test(tab)$p.value)

    rate_summary <- tmp %>%
      dplyr::group_by(group, value) %>%
      dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
      dplyr::group_by(group) %>%
      dplyr::mutate(total = sum(n), fraction = n / total) %>%
      dplyr::ungroup() %>%
      dplyr::arrange(group, dplyr::desc(fraction))

    effect <- rate_summary %>%
      dplyr::group_by(group) %>%
      dplyr::slice(1) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        txt = paste0(group, ": ", value, " ", n, "/", total, " = ", round(100 * fraction), "%")
      ) %>%
      dplyr::pull(txt) %>%
      paste(collapse = "; ")

    tibble::tibble(
      dataset = dataset,
      framework = framework,
      variable = v,
      variable_label = clinical_labels[v] %||% v,
      group_col = group_col,
      n_samples = nrow(tmp),
      n_groups = dplyr::n_distinct(tmp$group),
      group_sizes = format_group_sizes(tmp$group),
      test = "Fisher exact",
      p_value = p,
      effect_summary = effect
    )
  })

  if (nrow(out) == 0 || !"p_value" %in% names(out)) {
    return(empty_endotype_test_schema())
  }

  out
}

cor_one <- function(df, dataset, material, score, clinical_variable) {
  if (!score %in% names(df) || !clinical_variable %in% names(df)) {
    return(empty_cor_schema())
  }

  tmp <- df %>%
    dplyr::select(
      score_value = dplyr::all_of(score),
      clinical_value = dplyr::all_of(clinical_variable)
    ) %>%
    dplyr::mutate(
      score_value = safe_as_numeric(score_value),
      clinical_value = safe_as_numeric(clinical_value)
    ) %>%
    dplyr::filter(!is.na(score_value), !is.na(clinical_value))

  if (nrow(tmp) < 5 ||
      length(unique(tmp$score_value)) < 3 ||
      length(unique(tmp$clinical_value)) < 3) {
    return(empty_cor_schema())
  }

  ct <- tryCatch(
    suppressWarnings(stats::cor.test(tmp$score_value, tmp$clinical_value, method = "spearman", exact = FALSE)),
    error = function(e) NULL
  )

  if (is.null(ct)) {
    return(empty_cor_schema())
  }

  tibble::tibble(
    dataset = dataset,
    material = material,
    score = score,
    score_label = score_labels[score] %||% score,
    clinical_variable = clinical_variable,
    clinical_label = clinical_labels[clinical_variable] %||% clinical_variable,
    n_samples = nrow(tmp),
    rho = as.numeric(ct$estimate),
    p_value = as.numeric(ct$p.value)
  )
}

rank_auc <- function(score, label, case_level) {
  keep <- !is.na(score) & !is.na(label)
  score <- safe_as_numeric(score[keep])
  label <- as.character(label[keep])

  keep2 <- !is.na(score) & !is.na(label)
  score <- score[keep2]
  label <- label[keep2]

  if (length(score) < 4) {
    return(NA_real_)
  }

  y <- ifelse(label == case_level, 1, 0)

  if (length(unique(y)) < 2) {
    return(NA_real_)
  }

  n1 <- sum(y == 1)
  n0 <- sum(y == 0)

  r <- rank(score, ties.method = "average")
  auc <- (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  as.numeric(auc)
}

oriented_auc <- function(score, label, case_level) {
  auc <- rank_auc(score, label, case_level)

  if (is.na(auc)) {
    return(list(auc = NA_real_, direction = NA_character_))
  }

  if (auc < 0.5) {
    return(list(auc = 1 - auc, direction = "inverted"))
  }

  list(auc = auc, direction = "original")
}

###############################################################################
# 12. Run analyses
###############################################################################

cat("Running clinical-endotype and panel-clinical analyses...\n")

endotype_numeric_tests <- dplyr::bind_rows(
  numeric_test_by_group(blood_analytic, "Blood BP", "corrected SRS", "corrected_SRS_endotype", clinical_numeric_vars),
  numeric_test_by_group(blood_analytic, "Blood BP", "blood CTS", "CTS_endotype", clinical_numeric_vars),
  numeric_test_by_group(urine_analytic, "Urine UP", "blood corrected SRS", "corrected_blood_SRS_by_patient", clinical_numeric_vars),
  numeric_test_by_group(urine_analytic, "Urine UP", "blood CTS", "blood_CTS_endotype_by_patient", clinical_numeric_vars),
  numeric_test_by_group(urine_analytic, "Urine UP", "urine CTS-like", "urine_CTS_like_endotype", clinical_numeric_vars)
)

endotype_categorical_tests <- dplyr::bind_rows(
  categorical_test_by_group(blood_analytic, "Blood BP", "corrected SRS", "corrected_SRS_endotype", clinical_categorical_vars),
  categorical_test_by_group(blood_analytic, "Blood BP", "blood CTS", "CTS_endotype", clinical_categorical_vars),
  categorical_test_by_group(urine_analytic, "Urine UP", "blood corrected SRS", "corrected_blood_SRS_by_patient", clinical_categorical_vars),
  categorical_test_by_group(urine_analytic, "Urine UP", "blood CTS", "blood_CTS_endotype_by_patient", clinical_categorical_vars),
  categorical_test_by_group(urine_analytic, "Urine UP", "urine CTS-like", "urine_CTS_like_endotype", clinical_categorical_vars)
)

endotype_clinical_tests <- dplyr::bind_rows(
  endotype_numeric_tests,
  endotype_categorical_tests
)

endotype_clinical_tests <- add_bh_significance(
  endotype_clinical_tests,
  empty_endotype_test_schema
)

panel_cat_tests <- list()
idx <- 1

for (cv in clinical_categorical_vars) {
  panel_cat_tests[[idx]] <- numeric_test_by_group(
    blood_analytic,
    dataset = "Blood BP",
    framework = paste0("clinical phenotype: ", cv),
    group_col = cv,
    variables = blood_feature_vars
  ) %>%
    dplyr::transmute(
      dataset = dataset,
      material = "blood",
      score = variable,
      score_label = variable_label,
      clinical_variable = cv,
      clinical_label = clinical_labels[cv] %||% cv,
      n_samples = n_samples,
      n_categories = n_groups,
      category_sizes = group_sizes,
      test = test,
      p_value = p_value,
      effect_summary = effect_summary
    )
  idx <- idx + 1

  panel_cat_tests[[idx]] <- numeric_test_by_group(
    urine_analytic,
    dataset = "Urine UP",
    framework = paste0("clinical phenotype: ", cv),
    group_col = cv,
    variables = urine_feature_vars
  ) %>%
    dplyr::transmute(
      dataset = dataset,
      material = "urine",
      score = variable,
      score_label = variable_label,
      clinical_variable = cv,
      clinical_label = clinical_labels[cv] %||% cv,
      n_samples = n_samples,
      n_categories = n_groups,
      category_sizes = group_sizes,
      test = test,
      p_value = p_value,
      effect_summary = effect_summary
    )
  idx <- idx + 1
}

panel_categorical_tests <- dplyr::bind_rows(panel_cat_tests)

if (nrow(panel_categorical_tests) == 0 || !"p_value" %in% names(panel_categorical_tests)) {
  panel_categorical_tests <- empty_panel_cat_schema()
} else {
  panel_categorical_tests <- panel_categorical_tests %>%
    dplyr::mutate(
      p_value_global_BH = p.adjust(p_value, method = "BH"),
      significance_flag = dplyr::case_when(
        !is.na(p_value_global_BH) & p_value_global_BH < 0.05 ~ "BH_global_lt_0.05",
        !is.na(p_value) & p_value < 0.05 ~ "nominal_p_lt_0.05",
        !is.na(p_value) & p_value < 0.10 ~ "trend_p_lt_0.10",
        TRUE ~ "not_significant"
      )
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value)
}

panel_cor_tests <- list()
idx <- 1

for (sc in blood_feature_vars) {
  for (cv in clinical_numeric_vars) {
    panel_cor_tests[[idx]] <- cor_one(
      blood_analytic,
      dataset = "Blood BP",
      material = "blood",
      score = sc,
      clinical_variable = cv
    )
    idx <- idx + 1
  }
}

for (sc in urine_feature_vars) {
  for (cv in clinical_numeric_vars) {
    panel_cor_tests[[idx]] <- cor_one(
      urine_analytic,
      dataset = "Urine UP",
      material = "urine",
      score = sc,
      clinical_variable = cv
    )
    idx <- idx + 1
  }
}

panel_clinical_correlations <- dplyr::bind_rows(panel_cor_tests)

if (nrow(panel_clinical_correlations) == 0 || !"p_value" %in% names(panel_clinical_correlations)) {
  panel_clinical_correlations <- empty_cor_schema()
} else {
  panel_clinical_correlations <- panel_clinical_correlations %>%
    dplyr::mutate(
      p_value_global_BH = p.adjust(p_value, method = "BH"),
      significance_flag = dplyr::case_when(
        !is.na(p_value_global_BH) & p_value_global_BH < 0.05 ~ "BH_global_lt_0.05",
        !is.na(p_value) & p_value < 0.05 ~ "nominal_p_lt_0.05",
        !is.na(p_value) & p_value < 0.10 ~ "trend_p_lt_0.10",
        TRUE ~ "not_significant"
      )
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value)
}

###############################################################################
# 13. Exploratory AUC for binary clinical phenotypes
###############################################################################

binary_case_levels <- c(
  Outcome = "Died",
  Culture_status = "Culture_positive",
  Creatinine_gt110 = "Creatinine_high_gt110",
  Ventilation = "Ventilation_yes",
  AMR_status = "AMR_positive"
)

binary_case_levels <- binary_case_levels[
  names(binary_case_levels) %in% clinical_categorical_vars
]

auc_results <- list()
idx <- 1

for (cv in names(binary_case_levels)) {
  case_level <- binary_case_levels[[cv]]

  for (sc in blood_feature_vars) {
    if (!sc %in% names(blood_analytic) || !cv %in% names(blood_analytic)) {
      next
    }

    tmp <- blood_analytic %>%
      dplyr::select(score = dplyr::all_of(sc), label = dplyr::all_of(cv)) %>%
      dplyr::filter(!is.na(score), !is.na(label))

    if (nrow(tmp) >= 5 && dplyr::n_distinct(tmp$label) >= 2) {
      oa <- oriented_auc(tmp$score, tmp$label, case_level)

      auc_results[[idx]] <- tibble::tibble(
        dataset = "Blood BP",
        material = "blood",
        score = sc,
        score_label = score_labels[sc] %||% sc,
        clinical_variable = cv,
        clinical_label = clinical_labels[cv] %||% cv,
        case_level = case_level,
        control_level = paste(setdiff(unique(tmp$label), case_level), collapse = ";"),
        n = nrow(tmp),
        n_case = sum(tmp$label == case_level, na.rm = TRUE),
        n_control = sum(tmp$label != case_level, na.rm = TRUE),
        auc_oriented = oa$auc,
        direction = oa$direction
      )
      idx <- idx + 1
    }
  }

  for (sc in urine_feature_vars) {
    if (!sc %in% names(urine_analytic) || !cv %in% names(urine_analytic)) {
      next
    }

    tmp <- urine_analytic %>%
      dplyr::select(score = dplyr::all_of(sc), label = dplyr::all_of(cv)) %>%
      dplyr::filter(!is.na(score), !is.na(label))

    if (nrow(tmp) >= 5 && dplyr::n_distinct(tmp$label) >= 2) {
      oa <- oriented_auc(tmp$score, tmp$label, case_level)

      auc_results[[idx]] <- tibble::tibble(
        dataset = "Urine UP",
        material = "urine",
        score = sc,
        score_label = score_labels[sc] %||% sc,
        clinical_variable = cv,
        clinical_label = clinical_labels[cv] %||% cv,
        case_level = case_level,
        control_level = paste(setdiff(unique(tmp$label), case_level), collapse = ";"),
        n = nrow(tmp),
        n_case = sum(tmp$label == case_level, na.rm = TRUE),
        n_control = sum(tmp$label != case_level, na.rm = TRUE),
        auc_oriented = oa$auc,
        direction = oa$direction
      )
      idx <- idx + 1
    }
  }
}

clinical_auc_results <- dplyr::bind_rows(auc_results)

if (nrow(clinical_auc_results) == 0 || !"auc_oriented" %in% names(clinical_auc_results)) {
  clinical_auc_results <- empty_auc_schema()
} else {
  clinical_auc_results <- clinical_auc_results %>%
    dplyr::arrange(dplyr::desc(auc_oriented))
}

###############################################################################
# 14. Event rates across endotypes
###############################################################################

event_rate_one <- function(df, dataset, framework, group_col, clinical_variable, event_level) {
  if (!group_col %in% names(df) || !clinical_variable %in% names(df)) {
    return(empty_event_rate_schema())
  }

  tmp <- df %>%
    dplyr::select(
      group = dplyr::all_of(group_col),
      event = dplyr::all_of(clinical_variable)
    ) %>%
    dplyr::filter(!is.na(group), !is.na(event))

  if (nrow(tmp) == 0) {
    return(empty_event_rate_schema())
  }

  tmp %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n_event = sum(event == event_level, na.rm = TRUE),
      n_total = dplyr::n(),
      rate = n_event / n_total,
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      dataset = dataset,
      framework = framework,
      group_col = group_col,
      clinical_variable = clinical_variable,
      clinical_label = clinical_labels[clinical_variable] %||% clinical_variable,
      event_level = event_level,
      label = paste0(n_event, "/", n_total, "\n", round(100 * rate), "%")
    ) %>%
    dplyr::select(
      dataset,
      framework,
      group_col,
      group,
      clinical_variable,
      clinical_label,
      event_level,
      n_event,
      n_total,
      rate,
      label
    )
}

event_rates <- list()
idx <- 1

for (cv in names(binary_case_levels)) {
  event_level <- binary_case_levels[[cv]]

  event_rates[[idx]] <- event_rate_one(blood_analytic, "Blood BP", "corrected SRS", "corrected_SRS_endotype", cv, event_level)
  idx <- idx + 1

  event_rates[[idx]] <- event_rate_one(blood_analytic, "Blood BP", "blood CTS", "CTS_endotype", cv, event_level)
  idx <- idx + 1

  event_rates[[idx]] <- event_rate_one(urine_analytic, "Urine UP", "blood corrected SRS", "corrected_blood_SRS_by_patient", cv, event_level)
  idx <- idx + 1

  event_rates[[idx]] <- event_rate_one(urine_analytic, "Urine UP", "blood CTS", "blood_CTS_endotype_by_patient", cv, event_level)
  idx <- idx + 1

  event_rates[[idx]] <- event_rate_one(urine_analytic, "Urine UP", "urine CTS-like", "urine_CTS_like_endotype", cv, event_level)
  idx <- idx + 1
}

event_rates <- dplyr::bind_rows(event_rates)

if (nrow(event_rates) == 0) {
  event_rates <- empty_event_rate_schema()
}

###############################################################################
# 15. Endotype distributions and cross-tables
###############################################################################

endotype_distributions <- dplyr::bind_rows(
  blood_analytic %>%
    dplyr::filter(!is.na(corrected_SRS_endotype)) %>%
    dplyr::count(framework = "corrected SRS", endotype = as.character(corrected_SRS_endotype), name = "n"),
  blood_analytic %>%
    dplyr::filter(!is.na(CTS_endotype)) %>%
    dplyr::count(framework = "blood CTS", endotype = as.character(CTS_endotype), name = "n"),
  urine_analytic %>%
    dplyr::filter(!is.na(corrected_blood_SRS_by_patient)) %>%
    dplyr::count(framework = "urine by corrected blood SRS", endotype = as.character(corrected_blood_SRS_by_patient), name = "n"),
  urine_analytic %>%
    dplyr::filter(!is.na(blood_CTS_endotype_by_patient)) %>%
    dplyr::count(framework = "urine by blood CTS", endotype = as.character(blood_CTS_endotype_by_patient), name = "n"),
  urine_analytic %>%
    dplyr::filter(!is.na(urine_CTS_like_endotype)) %>%
    dplyr::count(framework = "urine CTS-like", endotype = as.character(urine_CTS_like_endotype), name = "n")
) %>%
  dplyr::group_by(framework) %>%
  dplyr::mutate(fraction = n / sum(n)) %>%
  dplyr::ungroup()

cross_srs_cts <- blood_analytic %>%
  dplyr::filter(!is.na(corrected_SRS_endotype), !is.na(CTS_endotype)) %>%
  dplyr::count(
    corrected_SRS_endotype,
    CTS_endotype,
    name = "n"
  ) %>%
  dplyr::group_by(corrected_SRS_endotype) %>%
  dplyr::mutate(row_fraction = n / sum(n)) %>%
  dplyr::ungroup()

###############################################################################
# 16. Figures
###############################################################################

theme_publication <- function(base_size = 12) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 3),
      plot.subtitle = ggplot2::element_text(size = base_size),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      legend.position = "top",
      panel.grid.minor = ggplot2::element_blank()
    )
}

save_plot_safe <- function(plot_obj, filename_base, width = 12, height = 8) {
  if (is.null(plot_obj)) {
    return(invisible(FALSE))
  }

  try(ggplot2::ggsave(file.path(fig_dir, paste0(filename_base, ".png")), plot_obj, width = width, height = height, dpi = 300), silent = TRUE)
  try(ggplot2::ggsave(file.path(fig_dir, paste0(filename_base, ".pdf")), plot_obj, width = width, height = height), silent = TRUE)
  try(ggplot2::ggsave(file.path(fig_dir, paste0(filename_base, ".tiff")), plot_obj, width = width, height = height, dpi = 300, compression = "lzw"), silent = TRUE)

  invisible(TRUE)
}

plot_clinical_by_endotype <- function(df, group_col, title, subtitle, filename_base) {
  if (length(clinical_numeric_vars) == 0) {
    return(NULL)
  }

  if (!group_col %in% names(df)) {
    return(NULL)
  }

  plot_df <- df %>%
    dplyr::select(
      group = dplyr::all_of(group_col),
      dplyr::all_of(clinical_numeric_vars)
    ) %>%
    dplyr::filter(!is.na(group)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(clinical_numeric_vars),
      names_to = "variable",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      value = safe_as_numeric(value),
      variable_label = clinical_labels[variable] %||% variable
    ) %>%
    dplyr::filter(!is.na(value))

  if (nrow(plot_df) == 0 || dplyr::n_distinct(plot_df$group) < 2) {
    return(NULL)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = group, y = value, fill = group)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.75) +
    ggplot2::geom_jitter(width = 0.15, size = 1.8, alpha = 0.75) +
    ggplot2::facet_wrap(~ variable_label, scales = "free_y", ncol = 3) +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = "Clinical value",
      fill = NULL
    ) +
    theme_publication()

  save_plot_safe(p, filename_base, width = 13, height = 8)
  p
}

plot_event_rates <- function(rate_df, filename_base) {
  if (is.null(rate_df) || nrow(rate_df) == 0 || !"rate" %in% names(rate_df)) {
    return(NULL)
  }

  plot_df <- rate_df %>%
    dplyr::filter(!is.na(rate), !is.na(group), !is.na(clinical_label)) %>%
    dplyr::mutate(
      panel = paste(dataset, framework, sep = " | "),
      group = as.factor(group)
    )

  if (nrow(plot_df) == 0) {
    return(NULL)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = group, y = clinical_label, fill = rate)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 3.2) +
    ggplot2::facet_wrap(~ panel, scales = "free_x", ncol = 2) +
    ggplot2::scale_fill_gradient(low = "white", high = "firebrick", limits = c(0, 1), na.value = "grey90") +
    ggplot2::labs(
      title = "Clinical event rates across molecular endotypes",
      subtitle = "Exploratory rates based on available clinical metadata",
      x = NULL,
      y = NULL,
      fill = "Rate"
    ) +
    theme_publication()

  save_plot_safe(p, filename_base, width = 14, height = 9)
  p
}

plot_correlation_heatmap <- function(cor_df, filename_base) {
  if (is.null(cor_df) || nrow(cor_df) == 0 || !"rho" %in% names(cor_df)) {
    return(NULL)
  }

  plot_df <- cor_df %>%
    dplyr::filter(!is.na(rho)) %>%
    dplyr::mutate(
      sig = dplyr::case_when(
        !is.na(p_value_global_BH) & p_value_global_BH < 0.05 ~ "**",
        !is.na(p_value) & p_value < 0.05 ~ "*",
        TRUE ~ ""
      ),
      label = paste0(round(rho, 2), sig)
    )

  if (nrow(plot_df) == 0) {
    return(NULL)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = score_label, y = clinical_label, fill = rho)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 3) +
    ggplot2::facet_wrap(~ material, scales = "free_x", ncol = 1) +
    ggplot2::scale_fill_gradient2(
      low = "steelblue",
      mid = "white",
      high = "firebrick",
      midpoint = 0,
      limits = c(-1, 1),
      na.value = "grey90"
    ) +
    ggplot2::labs(
      title = "Panel score correlations with continuous clinical variables",
      subtitle = "Spearman correlations; * nominal p<0.05, ** BH-adjusted p<0.05",
      x = NULL,
      y = NULL,
      fill = "Spearman rho"
    ) +
    theme_publication(base_size = 11)

  save_plot_safe(p, filename_base, width = 15, height = 9)
  p
}

plot_auc <- function(auc_df, filename_base) {
  if (is.null(auc_df) || nrow(auc_df) == 0 || !"auc_oriented" %in% names(auc_df)) {
    return(NULL)
  }

  plot_df <- auc_df %>%
    dplyr::filter(!is.na(auc_oriented)) %>%
    dplyr::group_by(clinical_label) %>%
    dplyr::slice_max(order_by = auc_oriented, n = 12, with_ties = FALSE) %>%
    dplyr::ungroup()

  if (nrow(plot_df) == 0) {
    return(NULL)
  }

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = score_label, y = auc_oriented, fill = material)) +
    ggplot2::geom_col(alpha = 0.85) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.3f", auc_oriented)), vjust = -0.25, size = 3) +
    ggplot2::geom_hline(yintercept = 0.80, linetype = "dotted") +
    ggplot2::facet_wrap(~ clinical_label, scales = "free_x", ncol = 1) +
    ggplot2::coord_cartesian(ylim = c(0.4, 1.05)) +
    ggplot2::labs(
      title = "Exploratory AUC of biomarker scores for clinical phenotypes",
      subtitle = "Internal rank-based oriented AUC; not a validated clinical prediction model",
      x = NULL,
      y = "Oriented AUC",
      fill = "Material"
    ) +
    theme_publication(base_size = 11)

  save_plot_safe(p, filename_base, width = 15, height = 10)
  p
}

plot_clinical_by_endotype(
  blood_analytic,
  group_col = "CTS_endotype",
  title = "Clinical variables across blood CTS endotypes",
  subtitle = "BP sepsis samples; validated Script 130 CTS labels",
  filename_base = "131c_A_clinical_variables_by_blood_CTS"
)

plot_clinical_by_endotype(
  blood_analytic,
  group_col = "corrected_SRS_endotype",
  title = "Clinical variables across corrected SRS endotypes",
  subtitle = "BP sepsis samples; corrected SepstratifieR source",
  filename_base = "131c_B_clinical_variables_by_corrected_SRS"
)

plot_event_rates(
  event_rates,
  filename_base = "131c_C_clinical_event_rates_by_endotypes"
)

plot_correlation_heatmap(
  panel_clinical_correlations,
  filename_base = "131c_D_panel_score_correlations_with_clinical_variables"
)

plot_auc(
  clinical_auc_results,
  filename_base = "131c_E_exploratory_AUC_for_clinical_phenotypes"
)

###############################################################################
# 17. Key result table
###############################################################################

top_endotype <- endotype_clinical_tests %>%
  dplyr::filter(!is.na(p_value)) %>%
  dplyr::slice_head(n = 10)

top_cor <- panel_clinical_correlations %>%
  dplyr::filter(!is.na(p_value)) %>%
  dplyr::slice_head(n = 10)

top_auc <- clinical_auc_results %>%
  dplyr::filter(!is.na(auc_oriented)) %>%
  dplyr::slice_head(n = 10)

key_results <- tibble::tibble(
  result_type = c(
    "corrected_SRS_distribution",
    "blood_CTS_distribution",
    "clinical_numeric_variables_detected",
    "clinical_categorical_variables_detected",
    "top_endotype_clinical_association",
    "top_panel_clinical_correlation",
    "top_clinical_AUC"
  ),
  value = c(
    endotype_distributions %>%
      dplyr::filter(framework == "corrected SRS") %>%
      dplyr::mutate(txt = paste0(endotype, "=", n)) %>%
      dplyr::pull(txt) %>%
      paste(collapse = ";"),
    endotype_distributions %>%
      dplyr::filter(framework == "blood CTS") %>%
      dplyr::mutate(txt = paste0(endotype, "=", n)) %>%
      dplyr::pull(txt) %>%
      paste(collapse = ";"),
    paste(clinical_numeric_vars, collapse = ";"),
    paste(clinical_categorical_vars, collapse = ";"),
    if (nrow(top_endotype) > 0) {
      paste0(
        top_endotype$framework[1],
        " / ",
        top_endotype$variable_label[1],
        " p=",
        signif(top_endotype$p_value[1], 3),
        ", BH=",
        signif(top_endotype$p_value_global_BH[1], 3)
      )
    } else {
      "none_available"
    },
    if (nrow(top_cor) > 0) {
      paste0(
        top_cor$score_label[1],
        " vs ",
        top_cor$clinical_label[1],
        " rho=",
        round(top_cor$rho[1], 3),
        ", p=",
        signif(top_cor$p_value[1], 3)
      )
    } else {
      "none_available"
    },
    if (nrow(top_auc) > 0) {
      paste0(
        top_auc$score_label[1],
        " for ",
        top_auc$clinical_label[1],
        " AUC=",
        round(top_auc$auc_oriented[1], 3)
      )
    } else {
      "none_available"
    }
  )
)

recommended_reporting <- tibble::tibble(
  section = c(
    "Endotype source",
    "Clinical source",
    "Blood biomarker panels",
    "Clinical associations",
    "Urine biomarker panel",
    "Manuscript caution"
  ),
  recommendation = c(
    "Use validated Script 130 output for corrected SRS and CTS labels. Do not re-scan CTS gene tables.",
    "Use only clinical metadata from data/, metadata/, or project root. Never use results/ gene/statistic tables as clinical metadata.",
    "Interpret blood qPCR/ddPCR panels as endotype-informative host-response signatures.",
    "Clinical associations are exploratory and depend on available clinical metadata.",
    "Urine AGMAT/CNTRL/CYBRD1 panel remains exploratory unless robust clinical/renal associations are confirmed.",
    "Do not present internal AUCs as clinical validation; describe them as discovery-cohort performance only."
  )
)

###############################################################################
# 18. Text summaries
###############################################################################

summary_ru <- c(
  "Script 131c replacement: STRICT clinical context analysis",
  "",
  "Главные исправления:",
  "- CTS/SRS/endotype labels взяты только из validated Script 130 outputs.",
  "- Clinical metadata ищется только в data/, metadata/ или корне проекта.",
  "- results/ gene/statistic tables не используются как clinical metadata.",
  "- sample_id/barcode/gene/statistical columns запрещены как clinical variables.",
  "- empty result tables теперь не ломают скрипт.",
  "",
  "Chosen clinical source:",
  paste0(clinical_chosen_info$file[1], " | sheet=", clinical_chosen_info$sheet[1]),
  "",
  "Corrected SRS distribution:",
  key_results$value[key_results$result_type == "corrected_SRS_distribution"],
  "",
  "Blood CTS distribution:",
  key_results$value[key_results$result_type == "blood_CTS_distribution"],
  "",
  "Detected numeric clinical variables:",
  key_results$value[key_results$result_type == "clinical_numeric_variables_detected"],
  "",
  "Detected categorical clinical variables:",
  key_results$value[key_results$result_type == "clinical_categorical_variables_detected"],
  "",
  "Top endotype-clinical association:",
  key_results$value[key_results$result_type == "top_endotype_clinical_association"],
  "",
  "Top panel-clinical correlation:",
  key_results$value[key_results$result_type == "top_panel_clinical_correlation"],
  "",
  "Top exploratory clinical AUC:",
  key_results$value[key_results$result_type == "top_clinical_AUC"],
  "",
  "Интерпретация:",
  "- corrected SRS и CTS теперь берутся из надежного источника Script 130;",
  "- если creatinine_value / Creatinine найден корректно, связи blood primary/myeloid panels с креатинином можно рассматривать как главный clinical bridge;",
  "- CTS остается основной системой молекулярной стратификации;",
  "- клинические связи являются exploratory и требуют осторожной формулировки."
)

summary_en <- c(
  "Script 131c replacement: STRICT clinical context analysis",
  "",
  "Main corrections:",
  "- CTS/SRS/endotype labels are taken only from validated Script 130 outputs.",
  "- Clinical metadata is searched only in data/, metadata/ or the project root.",
  "- results/ gene/statistical tables are not used as clinical metadata.",
  "- sample_id/barcode/gene/statistical columns are banned as clinical variables.",
  "- empty result tables no longer break the script.",
  "",
  "Chosen clinical source:",
  paste0(clinical_chosen_info$file[1], " | sheet=", clinical_chosen_info$sheet[1]),
  "",
  "Corrected SRS distribution:",
  key_results$value[key_results$result_type == "corrected_SRS_distribution"],
  "",
  "Blood CTS distribution:",
  key_results$value[key_results$result_type == "blood_CTS_distribution"],
  "",
  "Detected numeric clinical variables:",
  key_results$value[key_results$result_type == "clinical_numeric_variables_detected"],
  "",
  "Detected categorical clinical variables:",
  key_results$value[key_results$result_type == "clinical_categorical_variables_detected"],
  "",
  "Top endotype-clinical association:",
  key_results$value[key_results$result_type == "top_endotype_clinical_association"],
  "",
  "Top panel-clinical correlation:",
  key_results$value[key_results$result_type == "top_panel_clinical_correlation"],
  "",
  "Top exploratory clinical AUC:",
  key_results$value[key_results$result_type == "top_clinical_AUC"],
  "",
  "Interpretation:",
  "- corrected SRS and CTS are now taken from the validated Script 130 source;",
  "- if creatinine_value / Creatinine is correctly detected, blood primary/myeloid panel associations with creatinine can be treated as the main clinical bridge;",
  "- CTS remains the primary molecular stratification framework;",
  "- clinical associations are exploratory and should be worded cautiously."
)

writeLines(summary_ru, file.path(text_dir, "131c_clinical_context_summary_RU.txt"))
writeLines(summary_en, file.path(text_dir, "131c_clinical_context_summary_EN.txt"))
writeLines(
  c(summary_en, "", "----------------", "", summary_ru),
  file.path(text_dir, "131c_clinical_context_summary_EN_RU.txt")
)

###############################################################################
# 19. Export workbook and CSV files
###############################################################################

cat("Exporting workbook and CSV files...\n")

wb <- openxlsx::createWorkbook()

write_sheet_safe(wb, "00_run_info", tibble::tibble(
  parameter = c(
    "script",
    "run_time",
    "project_dir",
    "output_dir",
    "blood_130_file",
    "urine_130_file",
    "clinical_source_file",
    "clinical_source_sheet"
  ),
  value = c(
    "131c_clinical_context_STRICT_fixed_empty_results.R",
    as.character(run_time),
    normalizePath(project_dir, winslash = "/"),
    normalizePath(out_dir, winslash = "/"),
    blood_130_file,
    urine_130_file,
    clinical_chosen_info$file[1],
    clinical_chosen_info$sheet[1]
  )
))

write_sheet_safe(wb, "01_recommended_reporting", recommended_reporting)
write_sheet_safe(wb, "02_clinical_source_chosen", clinical_chosen_info)
write_sheet_safe(wb, "03_clinical_source_candidates", clinical_candidate_scan)
write_sheet_safe(wb, "04_clinical_mapping", clinical_mapping)
write_sheet_safe(wb, "05_clinical_availability", clinical_availability)
write_sheet_safe(wb, "06_endotype_distributions", endotype_distributions)
write_sheet_safe(wb, "07_cross_SRS_CTS", cross_srs_cts)
write_sheet_safe(wb, "08_blood_scores_clinical", blood_analytic)
write_sheet_safe(wb, "09_urine_scores_clinical", urine_analytic)
write_sheet_safe(wb, "10_endotype_clinical_tests", endotype_clinical_tests)
write_sheet_safe(wb, "11_panel_categorical_tests", panel_categorical_tests)
write_sheet_safe(wb, "12_panel_clinical_correlations", panel_clinical_correlations)
write_sheet_safe(wb, "13_clinical_AUC_results", clinical_auc_results)
write_sheet_safe(wb, "14_event_rates", event_rates)
write_sheet_safe(wb, "15_key_results", key_results)

xlsx_file <- file.path(table_dir, "131c_clinical_context_STRICT_fixed_results.xlsx")

openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)

write.csv(endotype_clinical_tests, file.path(table_dir, "131c_endotype_clinical_tests.csv"), row.names = FALSE)
write.csv(panel_categorical_tests, file.path(table_dir, "131c_panel_categorical_tests.csv"), row.names = FALSE)
write.csv(panel_clinical_correlations, file.path(table_dir, "131c_panel_clinical_correlations.csv"), row.names = FALSE)
write.csv(clinical_auc_results, file.path(table_dir, "131c_clinical_AUC_results.csv"), row.names = FALSE)
write.csv(event_rates, file.path(table_dir, "131c_event_rates.csv"), row.names = FALSE)
write.csv(key_results, file.path(table_dir, "131c_key_results.csv"), row.names = FALSE)

###############################################################################
# 20. Export verification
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

verification_file <- file.path(table_dir, "131c_export_verification_sheet_dimensions.csv")

write.csv(verification, verification_file, row.names = FALSE)

###############################################################################
# 21. Console summary
###############################################################################

cat("\nScript 131c completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir, winslash = "\\"), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(xlsx_file, winslash = "\\"), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "131c_endotype_clinical_tests.csv"), winslash = "\\"), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "131c_panel_clinical_correlations.csv"), winslash = "\\"), "\n", sep = "")
cat("4) ", normalizePath(file.path(table_dir, "131c_clinical_AUC_results.csv"), winslash = "\\"), "\n", sep = "")
cat("5) ", normalizePath(file.path(text_dir, "131c_clinical_context_summary_EN_RU.txt"), winslash = "\\"), "\n", sep = "")
cat("6) Figures folder: ", normalizePath(fig_dir, winslash = "\\"), "\n", sep = "")
cat("7) Verification CSV: ", normalizePath(verification_file, winslash = "\\"), "\n\n", sep = "")

cat("Open first:\n")
cat("01_recommended_reporting\n")
cat("02_clinical_source_chosen\n")
cat("04_clinical_mapping\n")
cat("05_clinical_availability\n")
cat("06_endotype_distributions\n")
cat("07_cross_SRS_CTS\n")
cat("10_endotype_clinical_tests\n")
cat("12_panel_clinical_correlations\n")
cat("13_clinical_AUC_results\n")
cat("15_key_results\n")
cat("131c_clinical_context_summary_EN_RU.txt\n\n")

cat("Key results preview:\n")
print(key_results)

cat("\nValidated blood CTS distribution:\n")
print(blood_cts_distribution)

cat("\nValidated corrected SRS distribution:\n")
print(blood_srs_distribution)

cat("\nClinical availability:\n")
print(clinical_availability)

cat("\nTop endotype-clinical associations:\n")
print(endotype_clinical_tests %>% dplyr::slice_head(n = 15), n = 15)

cat("\nTop panel-clinical correlations:\n")
print(panel_clinical_correlations %>% dplyr::slice_head(n = 15), n = 15)

cat("\nTop clinical AUC results:\n")
print(clinical_auc_results %>% dplyr::slice_head(n = 15), n = 15)

cat("\nRecommended figures, if generated:\n")
cat("- 131c_A_clinical_variables_by_blood_CTS.png/pdf/tiff\n")
cat("- 131c_B_clinical_variables_by_corrected_SRS.png/pdf/tiff\n")
cat("- 131c_C_clinical_event_rates_by_endotypes.png/pdf/tiff\n")
cat("- 131c_D_panel_score_correlations_with_clinical_variables.png/pdf/tiff\n")
cat("- 131c_E_exploratory_AUC_for_clinical_phenotypes.png/pdf/tiff\n\n")

cat("Done.\n")