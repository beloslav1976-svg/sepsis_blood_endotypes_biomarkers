############################################################
# Script 130: Corrected SRS + CTS biomarker panel endotype analysis
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Re-run biomarker-panel/endotype analysis using the corrected
#   SRS/SepstratifieR assignment source identified by Script 129b.
#
# Correct SRS source:
#   results/sepstratifier/sensitivity_without_mNN_outliers/
#   42_SRSq_sensitivity_without_mNN_outliers.xlsx
#
# Correct SRS sheet/columns:
#   sheet       = sepsis_all_samples
#   SRS column  = SRS
#   sample col  = barcode_id.x
#   patient col = patient_id
#
# Expected corrected SRS distribution:
#   SRS1 = 28
#   SRS2 = 7
#   SRS3 = 0
#
# Main questions:
#   1. How do final blood qPCR/ddPCR panels relate to corrected SRS?
#   2. How do final blood qPCR/ddPCR panels relate to CTS1/CTS2/CTS3?
#   3. How do SRS and CTS overlap?
#   4. Are urine AGMAT/CNTRL/CYBRD1 signatures related to blood SRS,
#      blood CTS, or urine CTS-like labels?
#
# Inputs:
#   1) Script 127b strict score/endotype tables:
#      results/biomarker_panels_vs_endotypes_127b_STRICT/tables/
#        127b_STRICT_blood_BP_scores_endotypes.csv
#        127b_STRICT_urine_UP_scores_endotypes.csv
#
#   2) Script 129b corrected SRS assignment:
#      results/SRS_label_audit_129b/tables/
#        129b_recommended_SRS_assignment_BP.csv
#
# Outputs:
#   results/corrected_SRS_CTS_biomarker_endotype_analysis_130/
#
############################################################

cat("Running Script 130: corrected SRS + CTS biomarker panel endotype analysis\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)

cat("Project directory:", getwd(), "\n\n")

# Main score/endotype inputs from 127b.
input_127b_dir <- file.path(
  "results",
  "biomarker_panels_vs_endotypes_127b_STRICT",
  "tables"
)

blood_scores_file <- file.path(
  input_127b_dir,
  "127b_STRICT_blood_BP_scores_endotypes.csv"
)

urine_scores_file <- file.path(
  input_127b_dir,
  "127b_STRICT_urine_UP_scores_endotypes.csv"
)

# Corrected SRS assignment from 129b.
srs_assignment_csv_manual <- file.path(
  "results",
  "SRS_label_audit_129b",
  "tables",
  "129b_recommended_SRS_assignment_BP.csv"
)

# Fallback direct SRS source if the 129b assignment CSV is absent.
srs_file_manual <- file.path(
  "results",
  "sepstratifier",
  "sensitivity_without_mNN_outliers",
  "42_SRSq_sensitivity_without_mNN_outliers.xlsx"
)

srs_sheet_manual       <- "sepsis_all_samples"
srs_label_col_manual   <- "SRS"
srs_sample_col_manual  <- "barcode_id.x"
srs_patient_col_manual <- "patient_id"

required_files <- c(
  blood_scores_file,
  urine_scores_file
)

missing_required <- required_files[!file.exists(required_files)]

if (length(missing_required) > 0) {
  stop(
    "Missing required input files from Script 127b:\n",
    paste(missing_required, collapse = "\n")
  )
}

out_dir <- file.path(
  "results",
  "corrected_SRS_CTS_biomarker_endotype_analysis_130"
)

table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
text_dir  <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

run_date <- Sys.time()

fig_dpi  <- 300
tiff_dpi <- 600

############################################################
# 1. Packages
############################################################

load_or_stop <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "Package not installed: ", pkg,
      "\nInstall it first: install.packages('", pkg, "')"
    )
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

load_or_stop("readxl")
load_or_stop("openxlsx")
load_or_stop("dplyr")
load_or_stop("tidyr")
load_or_stop("stringr")
load_or_stop("ggplot2")
load_or_stop("tibble")

cat("Packages loaded successfully.\n\n")

############################################################
# 2. Helper functions
############################################################

read_csv_safe <- function(path) {
  read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    na.strings = c("", "NA", "<NA>", "NaN")
  )
}

standardize_sample_names <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", "_", x)
  x <- gsub("-", "_", x)
  x <- gsub("\\.bam$", "", x, ignore.case = TRUE)
  x <- gsub("\\.bcmatrix$", "", x, ignore.case = TRUE)
  x <- gsub("\\.txt$", "", x, ignore.case = TRUE)
  x <- gsub("\\.csv$", "", x, ignore.case = TRUE)
  x <- gsub("\\.xlsx$", "", x, ignore.case = TRUE)
  x <- gsub("\\.xls$", "", x, ignore.case = TRUE)
  x
}

infer_patient_id <- function(sample_id) {
  sid <- toupper(as.character(sample_id))
  stringr::str_extract(sid, "[0-9]+")
}

normalize_srs_label <- function(x) {
  raw <- as.character(x)
  raw <- trimws(raw)
  raw_upper <- toupper(raw)

  out <- rep(NA_character_, length(raw_upper))

  hit <- stringr::str_extract(raw_upper, "SRS\\s*[-_ ]?\\s*[123]")
  hit <- gsub("\\s+|[-_]", "", hit)
  out[!is.na(hit)] <- hit[!is.na(hit)]

  digit <- stringr::str_extract(raw_upper, "^[123]$")
  idx <- is.na(out) & !is.na(digit)
  out[idx] <- paste0("SRS", digit[idx])

  out
}

safe_p_text <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(
      x < 0.001,
      format(x, scientific = TRUE, digits = 3),
      sprintf("%.3f", x)
    )
  )
}

safe_sheet_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[\\[\\]\\*\\?/\\\\:]", "_", x)
  substr(x, 1, 31)
}

as_plain_df <- function(x, object_name = "object") {
  if (is.null(x)) {
    return(data.frame(
      note = paste0(object_name, " is NULL"),
      stringsAsFactors = FALSE
    ))
  }

  if (is.data.frame(x)) {
    df <- as.data.frame(x, stringsAsFactors = FALSE)
  } else if (is.matrix(x)) {
    df <- as.data.frame(x, stringsAsFactors = FALSE)
    if (!is.null(rownames(x))) {
      df <- tibble::rownames_to_column(df, var = "rowname")
    }
  } else if (is.atomic(x)) {
    df <- data.frame(value = as.character(x), stringsAsFactors = FALSE)
  } else {
    df <- data.frame(
      text = capture.output(str(x, max.level = 2)),
      stringsAsFactors = FALSE
    )
  }

  if (ncol(df) == 0) {
    df <- data.frame(
      note = paste0(object_name, " has zero columns"),
      stringsAsFactors = FALSE
    )
  }

  if (nrow(df) == 0) {
    df <- data.frame(
      note = paste0(object_name, " has zero rows"),
      stringsAsFactors = FALSE
    )
  }

  for (j in seq_along(df)) {
    if (is.factor(df[[j]])) {
      df[[j]] <- as.character(df[[j]])
    }

    if (is.list(df[[j]]) && !is.data.frame(df[[j]])) {
      df[[j]] <- sapply(df[[j]], function(z) {
        if (length(z) == 0) {
          NA_character_
        } else {
          paste(as.character(z), collapse = ";")
        }
      })
    }
  }

  df
}

write_sheet <- function(wb, sheet_name, data_object) {
  sh <- safe_sheet_name(sheet_name)

  existing_sheets <- names(wb)

  if (sh %in% existing_sheets) {
    base <- substr(sh, 1, 27)
    k <- 1

    while (paste0(base, "_", k) %in% names(wb)) {
      k <- k + 1
    }

    sh <- paste0(base, "_", k)
  }

  openxlsx::addWorksheet(wb, sh)

  df <- as_plain_df(data_object, object_name = sheet_name)

  openxlsx::writeData(
    wb = wb,
    sheet = sh,
    x = df,
    rowNames = FALSE,
    colNames = TRUE,
    keepNA = TRUE
  )

  header_style <- openxlsx::createStyle(
    fgFill = "#1F4E79",
    fontColour = "#FFFFFF",
    textDecoration = "bold",
    halign = "center",
    valign = "center",
    border = "Bottom",
    borderColour = "#808080"
  )

  openxlsx::addStyle(
    wb = wb,
    sheet = sh,
    style = header_style,
    rows = 1,
    cols = seq_len(ncol(df)),
    gridExpand = TRUE,
    stack = TRUE
  )

  openxlsx::freezePane(wb, sh, firstRow = TRUE)

  try({
    if (nrow(df) > 1 && ncol(df) > 0) {
      openxlsx::addFilter(wb, sh, rows = 1, cols = seq_len(ncol(df)))
    }
  }, silent = TRUE)

  try({
    openxlsx::setColWidths(
      wb = wb,
      sheet = sh,
      cols = seq_len(ncol(df)),
      widths = 18
    )
  }, silent = TRUE)

  text_cols <- which(sapply(df, function(z) {
    is.character(z) && any(nchar(z) > 35, na.rm = TRUE)
  }))

  if (length(text_cols) > 0) {
    try({
      openxlsx::setColWidths(
        wb = wb,
        sheet = sh,
        cols = text_cols,
        widths = 45
      )
    }, silent = TRUE)
  }

  invisible(sh)
}

theme_clean <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(color = "grey25"),
      strip.background = element_rect(fill = "grey90", color = "grey35"),
      strip.text = element_text(face = "bold"),
      legend.position = "top",
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black")
    )
}

save_plot_all <- function(plot, base_filename, width, height, dpi = 300, tiff_res = 600) {
  png_file  <- file.path(fig_dir, paste0(base_filename, ".png"))
  pdf_file  <- file.path(fig_dir, paste0(base_filename, ".pdf"))
  tiff_file <- file.path(fig_dir, paste0(base_filename, ".tiff"))

  ggplot2::ggsave(
    filename = png_file,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi
  )

  ggplot2::ggsave(
    filename = pdf_file,
    plot = plot,
    width = width,
    height = height
  )

  ggplot2::ggsave(
    filename = tiff_file,
    plot = plot,
    width = width,
    height = height,
    dpi = tiff_res,
    compression = "lzw"
  )

  invisible(list(png = png_file, pdf = pdf_file, tiff = tiff_file))
}

zscore <- function(x) {
  s <- sd(x, na.rm = TRUE)

  if (is.na(s) || s == 0) {
    return(rep(0, length(x)))
  }

  (x - mean(x, na.rm = TRUE)) / s
}

collapse_counts <- function(group_vec) {
  tab <- table(group_vec, useNA = "no")
  if (length(tab) == 0) {
    return(NA_character_)
  }

  paste0(names(tab), "=", as.integer(tab), collapse = ";")
}

nice_variable_map <- c(
  Blood_primary_5gene_score = "Primary 5-gene panel",
  Blood_supporting_5gene_score = "Supporting 5-gene panel",
  Blood_myeloid_UP_axis = "Myeloid UP axis",
  Blood_adaptive_DOWN_axis = "Adaptive DOWN axis",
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

nice_variable <- function(x) {
  x <- as.character(x)
  out <- x
  hit <- x %in% names(nice_variable_map)
  out[hit] <- unname(nice_variable_map[x[hit]])
  out
}

interpret_feature <- function(variable, framework) {
  variable <- as.character(variable)
  framework <- as.character(framework)

  dplyr::case_when(
    framework == "CTS" &&
      variable %in% c(
        "Blood_primary_5gene_score",
        "Blood_supporting_5gene_score",
        "Blood_myeloid_UP_axis",
        "gene_CD177_log2RPM",
        "gene_HK3_log2RPM",
        "gene_IRAK3_log2RPM"
      ) ~ "CTS-linked myeloid/neutrophil inflammatory signal",

    framework == "CTS" &&
      variable %in% c(
        "Blood_adaptive_DOWN_axis",
        "Blood_DCAF17_anchor_score",
        "Blood_IKZF2_anchor_score",
        "gene_CARD11_log2RPM",
        "gene_DCAF17_log2RPM",
        "gene_IKZF2_log2RPM"
      ) ~ "CTS-linked adaptive/lymphoid-associated signal",

    framework == "corrected SRS" &&
      variable %in% c(
        "Blood_primary_5gene_score",
        "Blood_supporting_5gene_score",
        "Blood_myeloid_UP_axis",
        "gene_CD177_log2RPM",
        "gene_HK3_log2RPM",
        "gene_IRAK3_log2RPM"
      ) ~ "SRS-associated myeloid/neutrophil inflammatory signal",

    framework == "corrected SRS" &&
      variable %in% c(
        "Blood_adaptive_DOWN_axis",
        "Blood_DCAF17_anchor_score",
        "Blood_IKZF2_anchor_score",
        "gene_CARD11_log2RPM",
        "gene_DCAF17_log2RPM",
        "gene_IKZF2_log2RPM"
      ) ~ "SRS-associated adaptive/lymphoid-associated signal",

    stringr::str_detect(framework, "urine") ~ "Exploratory urine endotype-associated feature",

    TRUE ~ "Endotype-associated biomarker feature"
  )
}

############################################################
# 3. Read input tables
############################################################

cat("Reading Script 127b blood and urine score tables...\n")

blood_scores_raw <- read_csv_safe(blood_scores_file)
urine_scores_raw <- read_csv_safe(urine_scores_file)

cat("Blood score table:", nrow(blood_scores_raw), "rows x", ncol(blood_scores_raw), "cols\n")
cat("Urine score table:", nrow(urine_scores_raw), "rows x", ncol(urine_scores_raw), "cols\n\n")

if (!("sample_id" %in% colnames(blood_scores_raw))) {
  stop("blood_scores table does not contain sample_id.")
}

if (!("patient_id" %in% colnames(blood_scores_raw))) {
  blood_scores_raw$patient_id <- infer_patient_id(blood_scores_raw$sample_id)
}

if (!("sample_id" %in% colnames(urine_scores_raw))) {
  stop("urine_scores table does not contain sample_id.")
}

if (!("patient_id" %in% colnames(urine_scores_raw))) {
  urine_scores_raw$patient_id <- infer_patient_id(urine_scores_raw$sample_id)
}

blood_scores_raw$sample_id <- standardize_sample_names(blood_scores_raw$sample_id)
urine_scores_raw$sample_id <- standardize_sample_names(urine_scores_raw$sample_id)

blood_scores_raw$patient_id <- as.character(blood_scores_raw$patient_id)
urine_scores_raw$patient_id <- as.character(urine_scores_raw$patient_id)

############################################################
# 4. Read corrected SRS assignment
############################################################

cat("Reading corrected SRS assignment...\n")

read_corrected_srs_assignment <- function() {
  if (file.exists(srs_assignment_csv_manual)) {
    srs_df <- read_csv_safe(srs_assignment_csv_manual)

    if (!("sample_id" %in% colnames(srs_df))) {
      stop("129b SRS assignment CSV exists but does not contain sample_id.")
    }

    if (!("patient_id" %in% colnames(srs_df))) {
      srs_df$patient_id <- infer_patient_id(srs_df$sample_id)
    }

    label_col <- NULL

    if ("srs_label" %in% colnames(srs_df)) {
      label_col <- "srs_label"
    } else if ("SRS" %in% colnames(srs_df)) {
      label_col <- "SRS"
    } else if ("corrected_SRS_endotype" %in% colnames(srs_df)) {
      label_col <- "corrected_SRS_endotype"
    }

    if (is.null(label_col)) {
      stop("Could not find SRS label column in 129b SRS assignment CSV.")
    }

    out <- srs_df %>%
      dplyr::transmute(
        sample_id = standardize_sample_names(sample_id),
        patient_id = as.character(patient_id),
        corrected_SRS_endotype = normalize_srs_label(.data[[label_col]]),
        corrected_SRS_source = "129b_recommended_assignment_csv"
      ) %>%
      dplyr::filter(!is.na(corrected_SRS_endotype)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE)

    return(out)
  }

  if (!file.exists(srs_file_manual)) {
    stop(
      "Corrected SRS assignment CSV not found and fallback SRS xlsx not found:\n",
      srs_assignment_csv_manual,
      "\n",
      srs_file_manual
    )
  }

  srs_df <- readxl::read_excel(
    path = srs_file_manual,
    sheet = srs_sheet_manual
  ) %>%
    as.data.frame(check.names = FALSE, stringsAsFactors = FALSE)

  needed_cols <- c(
    srs_label_col_manual,
    srs_sample_col_manual,
    srs_patient_col_manual
  )

  missing_cols <- setdiff(needed_cols, colnames(srs_df))

  if (length(missing_cols) > 0) {
    stop(
      "Fallback SRS file is missing required columns:\n",
      paste(missing_cols, collapse = ", ")
    )
  }

  out <- srs_df %>%
    dplyr::transmute(
      sample_id = standardize_sample_names(.data[[srs_sample_col_manual]]),
      patient_id = as.character(.data[[srs_patient_col_manual]]),
      corrected_SRS_endotype = normalize_srs_label(.data[[srs_label_col_manual]]),
      corrected_SRS_source = "direct_42_SRSq_sensitivity_without_mNN_outliers"
    ) %>%
    dplyr::filter(!is.na(corrected_SRS_endotype)) %>%
    dplyr::distinct(sample_id, .keep_all = TRUE)

  out
}

corrected_srs_assignment <- read_corrected_srs_assignment()

corrected_srs_assignment$corrected_SRS_endotype <- factor(
  corrected_srs_assignment$corrected_SRS_endotype,
  levels = c("SRS1", "SRS2", "SRS3")
)

cat("Corrected SRS assignment rows:", nrow(corrected_srs_assignment), "\n")
cat("Corrected SRS distribution:\n")
print(table(corrected_srs_assignment$corrected_SRS_endotype, useNA = "ifany"))
cat("\n")

############################################################
# 5. Merge corrected SRS into blood and urine tables
############################################################

cat("Merging corrected SRS into blood and urine score tables...\n")

# Remove earlier/incorrect SRS columns if present.
drop_srs_cols <- c(
  "SRS_endotype",
  "blood_SRS_endotype_by_patient",
  "corrected_SRS_endotype",
  "corrected_SRS_source"
)

blood_scores <- blood_scores_raw %>%
  dplyr::select(-dplyr::any_of(drop_srs_cols)) %>%
  dplyr::left_join(
    corrected_srs_assignment %>%
      dplyr::select(
        sample_id,
        patient_id_srs = patient_id,
        corrected_SRS_endotype,
        corrected_SRS_source
      ),
    by = "sample_id"
  ) %>%
  dplyr::mutate(
    patient_id = dplyr::coalesce(as.character(patient_id), as.character(patient_id_srs))
  ) %>%
  dplyr::select(-dplyr::any_of("patient_id_srs"))

# If sample-level join missed anything, add patient-level fallback.
missing_srs_idx <- which(is.na(blood_scores$corrected_SRS_endotype))

if (length(missing_srs_idx) > 0) {
  srs_by_patient <- corrected_srs_assignment %>%
    dplyr::filter(!is.na(patient_id)) %>%
    dplyr::group_by(patient_id) %>%
    dplyr::summarise(
      corrected_SRS_endotype_patient = dplyr::first(as.character(corrected_SRS_endotype)),
      corrected_SRS_source_patient = dplyr::first(corrected_SRS_source),
      .groups = "drop"
    )

  blood_scores <- blood_scores %>%
    dplyr::left_join(srs_by_patient, by = "patient_id") %>%
    dplyr::mutate(
      corrected_SRS_endotype = dplyr::coalesce(
        as.character(corrected_SRS_endotype),
        corrected_SRS_endotype_patient
      ),
      corrected_SRS_source = dplyr::coalesce(
        corrected_SRS_source,
        corrected_SRS_source_patient
      )
    ) %>%
    dplyr::select(
      -dplyr::any_of(c(
        "corrected_SRS_endotype_patient",
        "corrected_SRS_source_patient"
      ))
    )
}

blood_scores$corrected_SRS_endotype <- factor(
  blood_scores$corrected_SRS_endotype,
  levels = c("SRS1", "SRS2", "SRS3")
)

if ("CTS_endotype" %in% colnames(blood_scores)) {
  blood_scores$CTS_endotype <- factor(
    blood_scores$CTS_endotype,
    levels = c("CTS1", "CTS2", "CTS3")
  )
} else {
  stop("blood_scores table does not contain CTS_endotype.")
}

# Urine gets blood-derived corrected SRS by patient_id.
srs_by_patient_for_urine <- corrected_srs_assignment %>%
  dplyr::filter(!is.na(patient_id)) %>%
  dplyr::group_by(patient_id) %>%
  dplyr::summarise(
    corrected_blood_SRS_by_patient = dplyr::first(as.character(corrected_SRS_endotype)),
    corrected_SRS_source = dplyr::first(corrected_SRS_source),
    .groups = "drop"
  )

urine_scores <- urine_scores_raw %>%
  dplyr::select(-dplyr::any_of(drop_srs_cols)) %>%
  dplyr::left_join(srs_by_patient_for_urine, by = "patient_id")

urine_scores$corrected_blood_SRS_by_patient <- factor(
  urine_scores$corrected_blood_SRS_by_patient,
  levels = c("SRS1", "SRS2", "SRS3")
)

if ("blood_CTS_endotype_by_patient" %in% colnames(urine_scores)) {
  urine_scores$blood_CTS_endotype_by_patient <- factor(
    urine_scores$blood_CTS_endotype_by_patient,
    levels = c("CTS1", "CTS2", "CTS3")
  )
}

if ("urine_CTS_like_endotype" %in% colnames(urine_scores)) {
  urine_scores$urine_CTS_like_endotype <- factor(
    urine_scores$urine_CTS_like_endotype,
    levels = c("CTS1", "CTS2", "CTS3")
  )
}

cat("Corrected blood SRS distribution after merge:\n")
print(table(blood_scores$corrected_SRS_endotype, useNA = "ifany"))

cat("\nBlood CTS distribution:\n")
print(table(blood_scores$CTS_endotype, useNA = "ifany"))

cat("\nUrine corrected blood SRS distribution:\n")
print(table(urine_scores$corrected_blood_SRS_by_patient, useNA = "ifany"))

if ("urine_CTS_like_endotype" %in% colnames(urine_scores)) {
  cat("\nUrine CTS-like distribution:\n")
  print(table(urine_scores$urine_CTS_like_endotype, useNA = "ifany"))
}

cat("\n")

############################################################
# 6. Feature sets
############################################################

blood_panel_vars <- c(
  "Blood_primary_5gene_score",
  "Blood_supporting_5gene_score",
  "Blood_myeloid_UP_axis",
  "Blood_adaptive_DOWN_axis",
  "Blood_DCAF17_anchor_score",
  "Blood_CARD11_anchor_score",
  "Blood_IKZF2_anchor_score"
)

blood_gene_vars <- c(
  "gene_CD177_log2RPM",
  "gene_HK3_log2RPM",
  "gene_IRAK3_log2RPM",
  "gene_CARD11_log2RPM",
  "gene_DCAF17_log2RPM",
  "gene_IKZF2_log2RPM"
)

blood_all_vars <- c(blood_panel_vars, blood_gene_vars)
blood_all_vars <- blood_all_vars[blood_all_vars %in% colnames(blood_scores)]

urine_panel_vars <- c(
  "Urine_exploratory_3gene_score",
  "Urine_UP_comarker_axis",
  "Urine_AGMAT_anchor_score",
  "Urine_CNTRL_score",
  "Urine_CYBRD1_score"
)

urine_gene_vars <- c(
  "gene_AGMAT_log2RPM",
  "gene_CNTRL_log2RPM",
  "gene_CYBRD1_log2RPM"
)

urine_all_vars <- c(urine_panel_vars, urine_gene_vars)
urine_all_vars <- urine_all_vars[urine_all_vars %in% colnames(urine_scores)]

cat("Blood biomarker variables detected:", length(blood_all_vars), "\n")
cat("Urine biomarker variables detected:", length(urine_all_vars), "\n\n")

############################################################
# 7. Association functions
############################################################

test_one_feature <- function(data, group_col, variable, dataset, framework) {
  if (!(group_col %in% colnames(data))) {
    return(data.frame())
  }

  if (!(variable %in% colnames(data))) {
    return(data.frame())
  }

  d <- data.frame(
    group = data[[group_col]],
    value = suppressWarnings(as.numeric(data[[variable]])),
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(!is.na(group), !is.na(value))

  d$group <- as.character(d$group)

  if (nrow(d) < 3) {
    return(data.frame())
  }

  group_counts <- table(d$group)
  group_counts <- group_counts[group_counts > 0]

  n_groups <- length(group_counts)

  if (n_groups < 2) {
    return(data.frame())
  }

  p_value <- NA_real_
  test_name <- NA_character_

  if (n_groups == 2) {
    test_name <- "Wilcoxon rank-sum"

    p_value <- tryCatch(
      wilcox.test(value ~ group, data = d, exact = FALSE)$p.value,
      error = function(e) NA_real_
    )
  } else {
    test_name <- "Kruskal-Wallis"

    p_value <- tryCatch(
      kruskal.test(value ~ group, data = d)$p.value,
      error = function(e) NA_real_
    )
  }

  group_stats <- d %>%
    dplyr::group_by(group) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean = mean(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::arrange(group)

  highest <- group_stats %>%
    dplyr::arrange(dplyr::desc(mean)) %>%
    dplyr::slice(1)

  lowest <- group_stats %>%
    dplyr::arrange(mean) %>%
    dplyr::slice(1)

  group_means_text <- paste0(
    group_stats$group,
    "=",
    sprintf("%.3f", group_stats$mean),
    collapse = ";"
  )

  group_medians_text <- paste0(
    group_stats$group,
    "=",
    sprintf("%.3f", group_stats$median),
    collapse = ";"
  )

  effect_summary <- paste0(
    "highest mean: ",
    highest$group,
    " = ",
    sprintf("%.3f", highest$mean),
    "; lowest mean: ",
    lowest$group,
    " = ",
    sprintf("%.3f", lowest$mean)
  )

  if (n_groups == 2) {
    g1 <- group_stats$group[1]
    g2 <- group_stats$group[2]

    mean_diff <- group_stats$mean[group_stats$group == g2] -
      group_stats$mean[group_stats$group == g1]

    median_diff <- group_stats$median[group_stats$group == g2] -
      group_stats$median[group_stats$group == g1]
  } else {
    mean_diff <- NA_real_
    median_diff <- NA_real_
  }

  data.frame(
    dataset = dataset,
    framework = framework,
    group_col = group_col,
    variable = variable,
    variable_label = nice_variable(variable),
    n_samples = nrow(d),
    n_groups = n_groups,
    group_sizes = paste0(names(group_counts), "=", as.integer(group_counts), collapse = ";"),
    test = test_name,
    p_value = p_value,
    mean_diff_group2_minus_group1 = mean_diff,
    median_diff_group2_minus_group1 = median_diff,
    group_means = group_means_text,
    group_medians = group_medians_text,
    effect_summary = effect_summary,
    interpretation_short = interpret_feature(variable, framework),
    stringsAsFactors = FALSE
  )
}

run_associations <- function(data, group_col, variables, dataset, framework) {
  variables <- variables[variables %in% colnames(data)]

  if (length(variables) == 0) {
    return(data.frame())
  }

  dplyr::bind_rows(lapply(variables, function(v) {
    test_one_feature(
      data = data,
      group_col = group_col,
      variable = v,
      dataset = dataset,
      framework = framework
    )
  }))
}

run_pairwise <- function(data, group_col, variables, dataset, framework) {
  variables <- variables[variables %in% colnames(data)]

  if (length(variables) == 0 || !(group_col %in% colnames(data))) {
    return(data.frame())
  }

  out <- list()

  for (v in variables) {
    d <- data.frame(
      group = as.character(data[[group_col]]),
      value = suppressWarnings(as.numeric(data[[v]])),
      stringsAsFactors = FALSE
    ) %>%
      dplyr::filter(!is.na(group), !is.na(value))

    groups <- sort(unique(d$group))

    if (length(groups) < 2) {
      next
    }

    pairs <- utils::combn(groups, 2, simplify = FALSE)

    for (pr in pairs) {
      d2 <- d %>%
        dplyr::filter(group %in% pr)

      if (length(unique(d2$group)) < 2) {
        next
      }

      p <- tryCatch(
        wilcox.test(value ~ group, data = d2, exact = FALSE)$p.value,
        error = function(e) NA_real_
      )

      stats <- d2 %>%
        dplyr::group_by(group) %>%
        dplyr::summarise(
          n = dplyr::n(),
          mean = mean(value, na.rm = TRUE),
          median = median(value, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        dplyr::arrange(group)

      out[[length(out) + 1]] <- data.frame(
        dataset = dataset,
        framework = framework,
        group_col = group_col,
        variable = v,
        variable_label = nice_variable(v),
        contrast = paste(pr, collapse = "_vs_"),
        group1 = pr[1],
        group2 = pr[2],
        n_group1 = stats$n[stats$group == pr[1]],
        n_group2 = stats$n[stats$group == pr[2]],
        mean_group1 = stats$mean[stats$group == pr[1]],
        mean_group2 = stats$mean[stats$group == pr[2]],
        median_group1 = stats$median[stats$group == pr[1]],
        median_group2 = stats$median[stats$group == pr[2]],
        mean_diff_group2_minus_group1 =
          stats$mean[stats$group == pr[2]] - stats$mean[stats$group == pr[1]],
        median_diff_group2_minus_group1 =
          stats$median[stats$group == pr[2]] - stats$median[stats$group == pr[1]],
        p_value = p,
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(out) == 0) {
    return(data.frame())
  }

  dplyr::bind_rows(out)
}

make_group_summary <- function(data, group_col, variables, dataset, framework) {
  variables <- variables[variables %in% colnames(data)]

  if (length(variables) == 0 || !(group_col %in% colnames(data))) {
    return(data.frame())
  }

  d <- data[, c(group_col, variables), drop = FALSE]
  colnames(d)[1] <- "group"

  d %>%
    dplyr::filter(!is.na(group)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(variables),
      names_to = "variable",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      value = suppressWarnings(as.numeric(value))
    ) %>%
    dplyr::filter(!is.na(value)) %>%
    dplyr::group_by(group, variable) %>%
    dplyr::summarise(
      n = dplyr::n(),
      mean = mean(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      q1 = quantile(value, 0.25, na.rm = TRUE),
      q3 = quantile(value, 0.75, na.rm = TRUE),
      min = min(value, na.rm = TRUE),
      max = max(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      dataset = dataset,
      framework = framework,
      group_col = group_col,
      variable_label = nice_variable(variable)
    ) %>%
    dplyr::select(
      dataset,
      framework,
      group_col,
      group,
      variable,
      variable_label,
      dplyr::everything()
    )
}

############################################################
# 8. Run corrected SRS and CTS associations
############################################################

cat("Running associations...\n")

blood_srs_assoc <- run_associations(
  data = blood_scores,
  group_col = "corrected_SRS_endotype",
  variables = blood_all_vars,
  dataset = "Blood BP",
  framework = "corrected SRS"
)

blood_cts_assoc <- run_associations(
  data = blood_scores,
  group_col = "CTS_endotype",
  variables = blood_all_vars,
  dataset = "Blood BP",
  framework = "CTS"
)

urine_by_srs_assoc <- run_associations(
  data = urine_scores,
  group_col = "corrected_blood_SRS_by_patient",
  variables = urine_all_vars,
  dataset = "Urine UP",
  framework = "urine by corrected blood SRS"
)

urine_by_blood_cts_assoc <- run_associations(
  data = urine_scores,
  group_col = "blood_CTS_endotype_by_patient",
  variables = urine_all_vars,
  dataset = "Urine UP",
  framework = "urine by blood CTS"
)

urine_by_urine_cts_like_assoc <- run_associations(
  data = urine_scores,
  group_col = "urine_CTS_like_endotype",
  variables = urine_all_vars,
  dataset = "Urine UP",
  framework = "urine CTS-like"
)

all_associations <- dplyr::bind_rows(
  blood_srs_assoc,
  blood_cts_assoc,
  urine_by_srs_assoc,
  urine_by_blood_cts_assoc,
  urine_by_urine_cts_like_assoc
) %>%
  dplyr::mutate(
    p_value_global_BH = p.adjust(p_value, method = "BH"),
    significance_flag = dplyr::case_when(
      is.na(p_value) ~ "not_tested",
      p_value_global_BH < 0.05 ~ "BH_global_lt_0.05",
      p_value < 0.05 ~ "nominal_p_lt_0.05",
      p_value < 0.10 ~ "trend_p_lt_0.10",
      TRUE ~ "not_significant"
    ),
    p_text = safe_p_text(p_value),
    p_BH_text = safe_p_text(p_value_global_BH)
  ) %>%
  dplyr::arrange(p_value_global_BH, p_value)

blood_srs_assoc <- all_associations %>%
  dplyr::filter(dataset == "Blood BP", framework == "corrected SRS")

blood_cts_assoc <- all_associations %>%
  dplyr::filter(dataset == "Blood BP", framework == "CTS")

urine_by_srs_assoc <- all_associations %>%
  dplyr::filter(dataset == "Urine UP", framework == "urine by corrected blood SRS")

urine_by_blood_cts_assoc <- all_associations %>%
  dplyr::filter(dataset == "Urine UP", framework == "urine by blood CTS")

urine_by_urine_cts_like_assoc <- all_associations %>%
  dplyr::filter(dataset == "Urine UP", framework == "urine CTS-like")

cat("All association rows:", nrow(all_associations), "\n\n")

############################################################
# 9. Pairwise tests
############################################################

cat("Running pairwise tests...\n")

pairwise_all <- dplyr::bind_rows(
  run_pairwise(
    blood_scores,
    "corrected_SRS_endotype",
    blood_all_vars,
    "Blood BP",
    "corrected SRS"
  ),
  run_pairwise(
    blood_scores,
    "CTS_endotype",
    blood_all_vars,
    "Blood BP",
    "CTS"
  ),
  run_pairwise(
    urine_scores,
    "corrected_blood_SRS_by_patient",
    urine_all_vars,
    "Urine UP",
    "urine by corrected blood SRS"
  ),
  run_pairwise(
    urine_scores,
    "blood_CTS_endotype_by_patient",
    urine_all_vars,
    "Urine UP",
    "urine by blood CTS"
  ),
  run_pairwise(
    urine_scores,
    "urine_CTS_like_endotype",
    urine_all_vars,
    "Urine UP",
    "urine CTS-like"
  )
)

if (nrow(pairwise_all) > 0) {
  pairwise_all <- pairwise_all %>%
    dplyr::mutate(
      p_value_global_BH = p.adjust(p_value, method = "BH"),
      significance_flag = dplyr::case_when(
        is.na(p_value) ~ "not_tested",
        p_value_global_BH < 0.05 ~ "BH_global_lt_0.05",
        p_value < 0.05 ~ "nominal_p_lt_0.05",
        p_value < 0.10 ~ "trend_p_lt_0.10",
        TRUE ~ "not_significant"
      ),
      p_text = safe_p_text(p_value),
      p_BH_text = safe_p_text(p_value_global_BH)
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value)
}

cat("Pairwise rows:", nrow(pairwise_all), "\n\n")

############################################################
# 10. Group summaries
############################################################

blood_srs_group_summary <- make_group_summary(
  blood_scores,
  "corrected_SRS_endotype",
  blood_all_vars,
  "Blood BP",
  "corrected SRS"
)

blood_cts_group_summary <- make_group_summary(
  blood_scores,
  "CTS_endotype",
  blood_all_vars,
  "Blood BP",
  "CTS"
)

urine_by_srs_group_summary <- make_group_summary(
  urine_scores,
  "corrected_blood_SRS_by_patient",
  urine_all_vars,
  "Urine UP",
  "urine by corrected blood SRS"
)

urine_by_blood_cts_group_summary <- make_group_summary(
  urine_scores,
  "blood_CTS_endotype_by_patient",
  urine_all_vars,
  "Urine UP",
  "urine by blood CTS"
)

urine_by_urine_cts_like_group_summary <- make_group_summary(
  urine_scores,
  "urine_CTS_like_endotype",
  urine_all_vars,
  "Urine UP",
  "urine CTS-like"
)

all_group_summaries <- dplyr::bind_rows(
  blood_srs_group_summary,
  blood_cts_group_summary,
  urine_by_srs_group_summary,
  urine_by_blood_cts_group_summary,
  urine_by_urine_cts_like_group_summary
)

############################################################
# 11. Cross-tables
############################################################

cat("Creating cross-tables...\n")

blood_srs_cts_cross <- blood_scores %>%
  dplyr::filter(!is.na(corrected_SRS_endotype), !is.na(CTS_endotype)) %>%
  dplyr::count(corrected_SRS_endotype, CTS_endotype, name = "n") %>%
  dplyr::group_by(corrected_SRS_endotype) %>%
  dplyr::mutate(row_fraction = n / sum(n, na.rm = TRUE)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(cross_table = "Blood corrected SRS vs CTS") %>%
  dplyr::rename(
    row_endotype = corrected_SRS_endotype,
    col_endotype = CTS_endotype
  )

urine_blood_srs_urine_cts_cross <- data.frame()

if ("urine_CTS_like_endotype" %in% colnames(urine_scores)) {
  urine_blood_srs_urine_cts_cross <- urine_scores %>%
    dplyr::filter(!is.na(corrected_blood_SRS_by_patient), !is.na(urine_CTS_like_endotype)) %>%
    dplyr::count(corrected_blood_SRS_by_patient, urine_CTS_like_endotype, name = "n") %>%
    dplyr::group_by(corrected_blood_SRS_by_patient) %>%
    dplyr::mutate(row_fraction = n / sum(n, na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(cross_table = "Urine blood SRS vs urine CTS-like") %>%
    dplyr::rename(
      row_endotype = corrected_blood_SRS_by_patient,
      col_endotype = urine_CTS_like_endotype
    )
}

urine_blood_cts_urine_cts_cross <- data.frame()

if (
  "blood_CTS_endotype_by_patient" %in% colnames(urine_scores) &&
  "urine_CTS_like_endotype" %in% colnames(urine_scores)
) {
  urine_blood_cts_urine_cts_cross <- urine_scores %>%
    dplyr::filter(!is.na(blood_CTS_endotype_by_patient), !is.na(urine_CTS_like_endotype)) %>%
    dplyr::count(blood_CTS_endotype_by_patient, urine_CTS_like_endotype, name = "n") %>%
    dplyr::group_by(blood_CTS_endotype_by_patient) %>%
    dplyr::mutate(row_fraction = n / sum(n, na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(cross_table = "Urine blood CTS vs urine CTS-like") %>%
    dplyr::rename(
      row_endotype = blood_CTS_endotype_by_patient,
      col_endotype = urine_CTS_like_endotype
    )
}

all_cross_tables <- dplyr::bind_rows(
  blood_srs_cts_cross,
  urine_blood_srs_urine_cts_cross,
  urine_blood_cts_urine_cts_cross
)

############################################################
# 12. Key summary tables
############################################################

corrected_srs_distribution <- blood_scores %>%
  dplyr::count(corrected_SRS_endotype, name = "n", .drop = FALSE) %>%
  dplyr::mutate(
    fraction = n / sum(n, na.rm = TRUE),
    framework = "corrected SRS"
  ) %>%
  dplyr::rename(endotype = corrected_SRS_endotype) %>%
  dplyr::select(framework, endotype, n, fraction)

blood_cts_distribution <- blood_scores %>%
  dplyr::count(CTS_endotype, name = "n", .drop = FALSE) %>%
  dplyr::mutate(
    fraction = n / sum(n, na.rm = TRUE),
    framework = "CTS"
  ) %>%
  dplyr::rename(endotype = CTS_endotype) %>%
  dplyr::select(framework, endotype, n, fraction)

urine_cts_like_distribution <- data.frame()

if ("urine_CTS_like_endotype" %in% colnames(urine_scores)) {
  urine_cts_like_distribution <- urine_scores %>%
    dplyr::count(urine_CTS_like_endotype, name = "n", .drop = FALSE) %>%
    dplyr::mutate(
      fraction = n / sum(n, na.rm = TRUE),
      framework = "urine CTS-like"
    ) %>%
    dplyr::rename(endotype = urine_CTS_like_endotype) %>%
    dplyr::select(framework, endotype, n, fraction)
}

endotype_distribution_summary <- dplyr::bind_rows(
  corrected_srs_distribution,
  blood_cts_distribution,
  urine_cts_like_distribution
)

key_results <- all_associations %>%
  dplyr::filter(
    significance_flag %in% c(
      "BH_global_lt_0.05",
      "nominal_p_lt_0.05",
      "trend_p_lt_0.10"
    )
  ) %>%
  dplyr::arrange(
    factor(
      significance_flag,
      levels = c("BH_global_lt_0.05", "nominal_p_lt_0.05", "trend_p_lt_0.10")
    ),
    p_value
  )

if (nrow(key_results) == 0) {
  key_results <- all_associations %>%
    dplyr::arrange(p_value) %>%
    dplyr::slice_head(n = min(20, nrow(all_associations)))
}

reporting_recommendations <- data.frame(
  item = c(
    "Corrected SRS source",
    "Corrected SRS distribution",
    "Blood CTS distribution",
    "Main blood SRS question",
    "Main blood CTS result",
    "Urine interpretation",
    "Recommended use"
  ),
  recommendation = c(
    paste0(
      srs_file_manual,
      " | sheet=",
      srs_sheet_manual,
      " | columns: ",
      srs_label_col_manual,
      ", ",
      srs_sample_col_manual,
      ", ",
      srs_patient_col_manual
    ),
    paste0(
      corrected_srs_distribution$endotype,
      "=",
      corrected_srs_distribution$n,
      collapse = "; "
    ),
    paste0(
      blood_cts_distribution$endotype,
      "=",
      blood_cts_distribution$n,
      collapse = "; "
    ),
    "Assess whether SRS1/SRS2 captures the same myeloid/adaptive axes as CTS or an orthogonal layer of heterogeneity.",
    "CTS remains the strongest blood endotype framework for myeloid/neutrophil qPCR/ddPCR panels.",
    "Urine AGMAT/CNTRL/CYBRD1 panel should remain exploratory unless corrected SRS/CTS associations are strong after this run.",
    "Use this Script 130 output as the corrected endotype-biomarker analysis package."
  ),
  stringsAsFactors = FALSE
)

############################################################
# 13. Figures
############################################################

cat("Creating figures...\n")

plot_box_features <- function(
    data,
    group_col,
    variables,
    title,
    subtitle,
    y_label,
    base_filename,
    ncol = 2,
    width = 10,
    height = 6
) {
  variables <- variables[variables %in% colnames(data)]

  if (length(variables) == 0 || !(group_col %in% colnames(data))) {
    return(NULL)
  }

  plot_df <- data[, c(group_col, variables), drop = FALSE]
  colnames(plot_df)[1] <- "group"

  plot_df <- plot_df %>%
    dplyr::filter(!is.na(group)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(variables),
      names_to = "variable",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      value = suppressWarnings(as.numeric(value)),
      variable_label = factor(
        nice_variable(variable),
        levels = nice_variable(variables)
      ),
      group = factor(as.character(group), levels = unique(as.character(group[!is.na(group)])))
    ) %>%
    dplyr::filter(!is.na(value))

  if (nrow(plot_df) == 0) {
    return(NULL)
  }

  p <- ggplot(plot_df, aes(x = group, y = value, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.70) +
    geom_jitter(width = 0.10, size = 1.8, alpha = 0.85) +
    facet_wrap(~ variable_label, scales = "free_y", ncol = ncol) +
    theme_clean(base_size = 11) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = y_label,
      fill = NULL
    )

  save_plot_all(
    p,
    base_filename = base_filename,
    width = width,
    height = height,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )

  p
}

plot_group_heatmap <- function(
    data,
    group_col,
    variables,
    title,
    subtitle,
    base_filename,
    width = 8,
    height = 5
) {
  variables <- variables[variables %in% colnames(data)]

  if (length(variables) == 0 || !(group_col %in% colnames(data))) {
    return(NULL)
  }

  d <- data[, c(group_col, variables), drop = FALSE]
  colnames(d)[1] <- "group"

  d <- d %>%
    dplyr::filter(!is.na(group))

  if (nrow(d) == 0) {
    return(NULL)
  }

  for (v in variables) {
    d[[v]] <- suppressWarnings(as.numeric(d[[v]]))
    d[[v]] <- zscore(d[[v]])
  }

  heat_df <- d %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(variables),
      names_to = "variable",
      values_to = "z_value"
    ) %>%
    dplyr::group_by(group, variable) %>%
    dplyr::summarise(
      mean_z = mean(z_value, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      variable_label = nice_variable(variable),
      variable_label = factor(variable_label, levels = rev(nice_variable(variables))),
      group = factor(as.character(group), levels = unique(as.character(group)))
    )

  p <- ggplot(heat_df, aes(x = group, y = variable_label, fill = mean_z)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", mean_z)), size = 3.5) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0
    ) +
    theme_clean(base_size = 11) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL,
      fill = "Mean z"
    )

  save_plot_all(
    p,
    base_filename = base_filename,
    width = width,
    height = height,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )

  p
}

# 130A: Blood panels by corrected SRS
fig130A <- plot_box_features(
  data = blood_scores,
  group_col = "corrected_SRS_endotype",
  variables = c(
    "Blood_primary_5gene_score",
    "Blood_supporting_5gene_score",
    "Blood_myeloid_UP_axis",
    "Blood_adaptive_DOWN_axis",
    "Blood_DCAF17_anchor_score",
    "Blood_IKZF2_anchor_score"
  ),
  title = "Blood biomarker panel scores by corrected SRS endotype",
  subtitle = "Corrected SepstratifieR source: SRS1=28, SRS2=7, SRS3=0",
  y_label = "Panel score",
  base_filename = "130A_blood_panels_by_corrected_SRS",
  ncol = 3,
  width = 12,
  height = 6.5
)

# 130B: Blood panels by CTS
fig130B <- plot_box_features(
  data = blood_scores,
  group_col = "CTS_endotype",
  variables = c(
    "Blood_primary_5gene_score",
    "Blood_supporting_5gene_score",
    "Blood_myeloid_UP_axis",
    "Blood_adaptive_DOWN_axis",
    "Blood_DCAF17_anchor_score",
    "Blood_IKZF2_anchor_score"
  ),
  title = "Blood biomarker panel scores by CTS endotype",
  subtitle = "CTS1/CTS2/CTS3 framework in BP sepsis samples",
  y_label = "Panel score",
  base_filename = "130B_blood_panels_by_CTS",
  ncol = 3,
  width = 12,
  height = 6.5
)

# 130C: Blood candidate genes by corrected SRS
fig130C <- plot_group_heatmap(
  data = blood_scores,
  group_col = "corrected_SRS_endotype",
  variables = blood_gene_vars,
  title = "Blood qPCR/ddPCR candidate genes across corrected SRS endotypes",
  subtitle = "Mean z-scored log2RPM expression in BP samples",
  base_filename = "130C_blood_gene_heatmap_corrected_SRS",
  width = 8,
  height = 4.8
)

# 130D: Blood candidate genes by CTS
fig130D <- plot_group_heatmap(
  data = blood_scores,
  group_col = "CTS_endotype",
  variables = blood_gene_vars,
  title = "Blood qPCR/ddPCR candidate genes across CTS endotypes",
  subtitle = "Mean z-scored log2RPM expression in BP samples",
  base_filename = "130D_blood_gene_heatmap_CTS",
  width = 8.5,
  height = 5.2
)

# 130E: corrected SRS vs CTS cross-table
if (nrow(blood_srs_cts_cross) > 0) {
  fig130E <- ggplot(
    blood_srs_cts_cross,
    aes(x = col_endotype, y = row_endotype, fill = n)
  ) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = paste0(n, "\n", sprintf("%.0f%%", 100 * row_fraction))), size = 4) +
    scale_fill_gradient(low = "white", high = "#2166AC") +
    theme_clean(base_size = 12) +
    labs(
      title = "Corrected SRS vs CTS cross-table",
      subtitle = "Counts and row percentages in BP sepsis samples",
      x = "CTS endotype",
      y = "Corrected SRS endotype",
      fill = "n"
    )

  save_plot_all(
    fig130E,
    "130E_corrected_SRS_vs_CTS_cross_table",
    width = 7.2,
    height = 4.8,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )
}

# 130F: association strength for blood features
blood_assoc_for_plot <- all_associations %>%
  dplyr::filter(dataset == "Blood BP") %>%
  dplyr::filter(!is.na(p_value_global_BH)) %>%
  dplyr::mutate(
    plot_label = paste0(variable_label, " | ", framework),
    neg_log10_BH = -log10(p_value_global_BH),
    plot_label = factor(plot_label, levels = rev(plot_label))
  ) %>%
  dplyr::arrange(framework, p_value_global_BH)

if (nrow(blood_assoc_for_plot) > 0) {
  fig130F <- ggplot(
    blood_assoc_for_plot,
    aes(x = neg_log10_BH, y = plot_label, fill = framework)
  ) +
    geom_col(width = 0.65, alpha = 0.85) +
    geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey35") +
    theme_clean(base_size = 9) +
    labs(
      title = "Corrected SRS and CTS association strength for blood biomarker features",
      subtitle = "Dashed line indicates global BH-adjusted p = 0.05",
      x = "-log10(global BH-adjusted p-value)",
      y = NULL,
      fill = "Framework"
    )

  save_plot_all(
    fig130F,
    "130F_blood_SRS_CTS_association_strength",
    width = 10.5,
    height = 8.2,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )
}

# 130G: Urine features by corrected blood SRS
fig130G <- plot_box_features(
  data = urine_scores,
  group_col = "corrected_blood_SRS_by_patient",
  variables = urine_all_vars,
  title = "Urine AGMAT/CNTRL/CYBRD1 panel by corrected blood SRS",
  subtitle = "UP samples stratified by blood-derived corrected SRS label",
  y_label = "Score / log2RPM",
  base_filename = "130G_urine_features_by_corrected_blood_SRS",
  ncol = 3,
  width = 11.5,
  height = 6.5
)

# 130H: Urine features by blood CTS
if ("blood_CTS_endotype_by_patient" %in% colnames(urine_scores)) {
  fig130H <- plot_box_features(
    data = urine_scores,
    group_col = "blood_CTS_endotype_by_patient",
    variables = urine_all_vars,
    title = "Urine AGMAT/CNTRL/CYBRD1 panel by blood CTS",
    subtitle = "UP samples stratified by paired blood-derived CTS label",
    y_label = "Score / log2RPM",
    base_filename = "130H_urine_features_by_blood_CTS",
    ncol = 3,
    width = 11.5,
    height = 6.5
  )
}

# 130I: Urine features by urine CTS-like
if ("urine_CTS_like_endotype" %in% colnames(urine_scores)) {
  fig130I <- plot_box_features(
    data = urine_scores,
    group_col = "urine_CTS_like_endotype",
    variables = urine_all_vars,
    title = "Urine AGMAT/CNTRL/CYBRD1 panel by urine CTS-like group",
    subtitle = "UP samples stratified by urine CTS-like projection",
    y_label = "Score / log2RPM",
    base_filename = "130I_urine_features_by_urine_CTS_like",
    ncol = 3,
    width = 11.5,
    height = 6.5
  )
}

# 130J: all cross-tables
if (nrow(all_cross_tables) > 0) {
  fig130J <- ggplot(
    all_cross_tables,
    aes(x = col_endotype, y = row_endotype, fill = n)
  ) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = paste0(n, "\n", sprintf("%.0f%%", 100 * row_fraction))), size = 3.7) +
    facet_wrap(~ cross_table, scales = "free") +
    scale_fill_gradient(low = "white", high = "#2166AC") +
    theme_clean(base_size = 10) +
    labs(
      title = "Corrected endotype cross-tables",
      subtitle = "Counts and row percentages",
      x = NULL,
      y = NULL,
      fill = "n"
    )

  save_plot_all(
    fig130J,
    "130J_corrected_endotype_cross_tables_all",
    width = 11.5,
    height = 5.8,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )
}

############################################################
# 14. Text report
############################################################

get_top_lines <- function(df, n = 8) {
  if (nrow(df) == 0) {
    return("No tested associations available.")
  }

  d <- df %>%
    dplyr::arrange(p_value_global_BH, p_value) %>%
    dplyr::slice_head(n = min(n, nrow(.)))

  paste0(
    "- ",
    d$variable_label,
    ": ",
    d$test,
    ", p=",
    safe_p_text(d$p_value),
    ", BH=",
    safe_p_text(d$p_value_global_BH),
    "; ",
    d$effect_summary,
    collapse = "\n"
  )
}

blood_srs_top_text <- get_top_lines(blood_srs_assoc, n = 8)
blood_cts_top_text <- get_top_lines(blood_cts_assoc, n = 8)
urine_srs_top_text <- get_top_lines(urine_by_srs_assoc, n = 5)
urine_cts_top_text <- get_top_lines(urine_by_urine_cts_like_assoc, n = 5)

srs_dist_text <- paste0(
  corrected_srs_distribution$endotype,
  "=",
  corrected_srs_distribution$n,
  collapse = "; "
)

cts_dist_text <- paste0(
  blood_cts_distribution$endotype,
  "=",
  blood_cts_distribution$n,
  collapse = "; "
)

summary_en <- paste0(
  "Script 130 completed successfully.\n\n",
  "Corrected SRS source:\n",
  srs_file_manual,
  " | sheet: ",
  srs_sheet_manual,
  " | SRS column: ",
  srs_label_col_manual,
  " | sample column: ",
  srs_sample_col_manual,
  " | patient column: ",
  srs_patient_col_manual,
  "\n\n",
  "Endotype distributions:\n",
  "- Corrected blood SRS: ",
  srs_dist_text,
  "\n",
  "- Blood CTS: ",
  cts_dist_text,
  "\n\n",
  "Blood panel associations with corrected SRS:\n",
  blood_srs_top_text,
  "\n\n",
  "Blood panel associations with CTS:\n",
  blood_cts_top_text,
  "\n\n",
  "Urine panel associations by corrected blood SRS:\n",
  urine_srs_top_text,
  "\n\n",
  "Urine panel associations by urine CTS-like groups:\n",
  urine_cts_top_text,
  "\n\n",
  "Interpretation guide:\n",
  "Corrected SRS should now be used for all SRS-aware biomarker/endotype interpretations. ",
  "CTS remains the main framework for robust blood myeloid/neutrophil panel stratification. ",
  "If corrected SRS associations are weaker than CTS associations, this supports the interpretation that CTS captures the biomarker-panel biology more directly, while SRS may represent a related but non-identical host-response layer.\n"
)

summary_ru <- paste0(
  "Script 130 completed successfully.\n\n",
  "Корректный SRS source:\n",
  srs_file_manual,
  " | sheet: ",
  srs_sheet_manual,
  " | SRS column: ",
  srs_label_col_manual,
  " | sample column: ",
  srs_sample_col_manual,
  " | patient column: ",
  srs_patient_col_manual,
  "\n\n",
  "Распределение эндотипов:\n",
  "- Corrected blood SRS: ",
  srs_dist_text,
  "\n",
  "- Blood CTS: ",
  cts_dist_text,
  "\n\n",
  "Ассоциации blood panels с corrected SRS:\n",
  blood_srs_top_text,
  "\n\n",
  "Ассоциации blood panels с CTS:\n",
  blood_cts_top_text,
  "\n\n",
  "Ассоциации urine panels по corrected blood SRS:\n",
  urine_srs_top_text,
  "\n\n",
  "Ассоциации urine panels по urine CTS-like groups:\n",
  urine_cts_top_text,
  "\n\n",
  "Интерпретационная логика:\n",
  "Теперь corrected SRS нужно использовать для всех SRS-aware biomarker/endotype interpretations. ",
  "CTS остается основной системой для robust blood myeloid/neutrophil panel stratification. ",
  "Если corrected SRS associations окажутся слабее CTS associations, это будет означать, что CTS более прямо отражает биологию наших biomarker panels, а SRS является связанным, но не полностью идентичным host-response layer.\n"
)

writeLines(summary_en, file.path(text_dir, "130_corrected_SRS_CTS_biomarker_endotype_summary_EN.txt"))
writeLines(summary_ru, file.path(text_dir, "130_corrected_SRS_CTS_biomarker_endotype_summary_RU.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "130_corrected_SRS_CTS_biomarker_endotype_summary_EN_RU.txt")
)

caption_en <- paste0(
  "Corrected SRS and CTS analysis of qPCR/ddPCR candidate biomarker panels. ",
  "Corrected SRS labels were taken from the SepstratifieR sensitivity analysis without mNN outliers, yielding SRS1=28 and SRS2=7 among 35 BP sepsis samples. ",
  "Blood panel scores and candidate gene expression were evaluated across corrected SRS and CTS endotypes, and urine AGMAT/CNTRL/CYBRD1 signatures were analyzed according to blood-derived SRS, blood-derived CTS and urine CTS-like labels."
)

caption_ru <- paste0(
  "Анализ qPCR/ddPCR candidate biomarker panels с исправленной SRS- и CTS-разметкой. ",
  "Corrected SRS labels были взяты из SepstratifieR sensitivity analysis without mNN outliers, что дало SRS1=28 и SRS2=7 среди 35 BP sepsis samples. ",
  "Blood panel scores и экспрессия кандидатных генов были оценены по corrected SRS и CTS эндотипам, а urine AGMAT/CNTRL/CYBRD1 signatures были проанализированы относительно blood-derived SRS, blood-derived CTS и urine CTS-like labels."
)

writeLines(
  paste0("EN:\n", caption_en, "\n\nRU:\n", caption_ru),
  file.path(text_dir, "130_figure_captions_EN_RU.txt")
)

############################################################
# 15. Export tables
############################################################

cat("Exporting tables...\n")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "blood_scores_file",
    "urine_scores_file",
    "srs_assignment_csv_manual",
    "srs_file_manual",
    "srs_sheet_manual",
    "srs_label_col_manual",
    "srs_sample_col_manual",
    "srs_patient_col_manual",
    "output_dir"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    blood_scores_file,
    urine_scores_file,
    srs_assignment_csv_manual,
    srs_file_manual,
    srs_sheet_manual,
    srs_label_col_manual,
    srs_sample_col_manual,
    srs_patient_col_manual,
    out_dir
  ),
  stringsAsFactors = FALSE
)

sheets <- list(
  "00_run_info" = run_info,
  "01_reporting_recommendations" = reporting_recommendations,
  "02_endotype_distributions" = endotype_distribution_summary,
  "03_corrected_SRS_assignment" = corrected_srs_assignment,
  "04_blood_scores_corrected" = blood_scores,
  "05_urine_scores_corrected" = urine_scores,
  "06_all_associations" = all_associations,
  "07_blood_corrected_SRS_assoc" = blood_srs_assoc,
  "08_blood_CTS_assoc" = blood_cts_assoc,
  "09_urine_by_blood_SRS_assoc" = urine_by_srs_assoc,
  "10_urine_by_blood_CTS_assoc" = urine_by_blood_cts_assoc,
  "11_urine_by_urine_CTS_assoc" = urine_by_urine_cts_like_assoc,
  "12_pairwise_tests" = pairwise_all,
  "13_all_group_summaries" = all_group_summaries,
  "14_blood_SRS_group_summary" = blood_srs_group_summary,
  "15_blood_CTS_group_summary" = blood_cts_group_summary,
  "16_urine_SRS_group_summary" = urine_by_srs_group_summary,
  "17_urine_blood_CTS_summary" = urine_by_blood_cts_group_summary,
  "18_urine_CTS_like_summary" = urine_by_urine_cts_like_group_summary,
  "19_cross_tables" = all_cross_tables,
  "20_key_results" = key_results
)

main_xlsx <- file.path(
  table_dir,
  "130_corrected_SRS_CTS_biomarker_endotype_analysis.xlsx"
)

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

write.csv(
  blood_scores,
  file.path(table_dir, "130_blood_scores_with_corrected_SRS_CTS.csv"),
  row.names = FALSE
)

write.csv(
  urine_scores,
  file.path(table_dir, "130_urine_scores_with_corrected_SRS_CTS.csv"),
  row.names = FALSE
)

write.csv(
  all_associations,
  file.path(table_dir, "130_all_corrected_SRS_CTS_associations.csv"),
  row.names = FALSE
)

write.csv(
  blood_srs_assoc,
  file.path(table_dir, "130_blood_corrected_SRS_associations.csv"),
  row.names = FALSE
)

write.csv(
  blood_cts_assoc,
  file.path(table_dir, "130_blood_CTS_associations.csv"),
  row.names = FALSE
)

write.csv(
  all_cross_tables,
  file.path(table_dir, "130_corrected_endotype_cross_tables.csv"),
  row.names = FALSE
)

write.csv(
  key_results,
  file.path(table_dir, "130_key_results.csv"),
  row.names = FALSE
)

############################################################
# 16. Verification
############################################################

verification <- lapply(openxlsx::getSheetNames(main_xlsx), function(sh) {
  df <- tryCatch(
    openxlsx::read.xlsx(main_xlsx, sheet = sh),
    error = function(e) data.frame(error = as.character(e))
  )

  data.frame(
    sheet = sh,
    n_rows = nrow(df),
    n_cols = ncol(df),
    stringsAsFactors = FALSE
  )
}) %>%
  dplyr::bind_rows()

verification_file <- file.path(
  table_dir,
  "130_export_verification_sheet_dimensions.csv"
)

write.csv(
  verification,
  verification_file,
  row.names = FALSE
)

############################################################
# 17. Final console message
############################################################

cat("\nScript 130 completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "130_all_corrected_SRS_CTS_associations.csv")), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "130_blood_corrected_SRS_associations.csv")), "\n", sep = "")
cat("4) ", normalizePath(file.path(table_dir, "130_blood_CTS_associations.csv")), "\n", sep = "")
cat("5) ", normalizePath(file.path(table_dir, "130_corrected_endotype_cross_tables.csv")), "\n", sep = "")
cat("6) ", normalizePath(file.path(text_dir, "130_corrected_SRS_CTS_biomarker_endotype_summary_RU.txt")), "\n", sep = "")
cat("7) ", normalizePath(file.path(text_dir, "130_corrected_SRS_CTS_biomarker_endotype_summary_EN.txt")), "\n", sep = "")
cat("8) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("9) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nOpen first:\n")
cat("01_reporting_recommendations\n")
cat("02_endotype_distributions\n")
cat("06_all_associations\n")
cat("07_blood_corrected_SRS_assoc\n")
cat("08_blood_CTS_assoc\n")
cat("19_cross_tables\n")
cat("20_key_results\n")
cat("130_corrected_SRS_CTS_biomarker_endotype_summary_EN_RU.txt\n\n")

cat("Corrected SRS distribution:\n")
print(corrected_srs_distribution)

cat("\nBlood CTS distribution:\n")
print(blood_cts_distribution)

cat("\nCorrected SRS vs CTS cross-table:\n")
print(blood_srs_cts_cross)

cat("\nTop corrected SRS associations:\n")
print(
  blood_srs_assoc %>%
    dplyr::select(
      variable_label,
      n_samples,
      group_sizes,
      test,
      p_value,
      p_value_global_BH,
      significance_flag,
      effect_summary,
      interpretation_short
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value) %>%
    head(12)
)

cat("\nTop CTS associations:\n")
print(
  blood_cts_assoc %>%
    dplyr::select(
      variable_label,
      n_samples,
      group_sizes,
      test,
      p_value,
      p_value_global_BH,
      significance_flag,
      effect_summary,
      interpretation_short
    ) %>%
    dplyr::arrange(p_value_global_BH, p_value) %>%
    head(12)
)

cat("\nRecommended figures:\n")
cat("- 130A_blood_panels_by_corrected_SRS.png/pdf/tiff\n")
cat("- 130B_blood_panels_by_CTS.png/pdf/tiff\n")
cat("- 130C_blood_gene_heatmap_corrected_SRS.png/pdf/tiff\n")
cat("- 130D_blood_gene_heatmap_CTS.png/pdf/tiff\n")
cat("- 130E_corrected_SRS_vs_CTS_cross_table.png/pdf/tiff\n")
cat("- 130F_blood_SRS_CTS_association_strength.png/pdf/tiff\n")
cat("- 130G_urine_features_by_corrected_blood_SRS.png/pdf/tiff\n")
cat("- 130H_urine_features_by_blood_CTS.png/pdf/tiff\n")
cat("- 130I_urine_features_by_urine_CTS_like.png/pdf/tiff\n")
cat("- 130J_corrected_endotype_cross_tables_all.png/pdf/tiff\n")

cat("\nDone.\n")