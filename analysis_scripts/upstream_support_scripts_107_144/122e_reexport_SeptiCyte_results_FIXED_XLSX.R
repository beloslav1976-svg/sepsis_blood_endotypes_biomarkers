############################################################
# Script 122e: Re-export SeptiCyte/custom biomarker results
# FIXED XLSX EXPORT
#
# Purpose:
#   Re-export already calculated objects from Script 122d
#   into a correct multi-sheet Excel workbook.
#
# Important:
#   This script does NOT rerun LOOCV.
#   It expects that Script 122d has already been run in the
#   current RStudio session and objects still exist in Environment.
############################################################

cat("Running Script 122e: fixed re-export of SeptiCyte/custom biomarker results\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

out_dir <- file.path("results", "septicyte_custom_panel_122e_reexport")
table_dir <- file.path(out_dir, "tables")
text_dir <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

run_date <- Sys.time()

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

load_or_stop("openxlsx")
load_or_stop("dplyr")
load_or_stop("tibble")

cat("Packages loaded successfully.\n\n")

############################################################
# 2. Check required objects from Script 122d
############################################################

required_objects <- c(
  "sept_presence",
  "blood_sept_stats",
  "urine_sept_stats",
  "sept_score_summary",
  "blood_sept_score",
  "urine_sept_score",
  "blood_panel",
  "urine_panel",
  "blood_nested",
  "urine_nested",
  "paired_summary",
  "paired_blood_panel_expr",
  "paired_urine_panel_expr",
  "blood_candidate",
  "urine_candidate",
  "blood_expr_sub",
  "urine_expr_sub",
  "blood_meta",
  "urine_meta",
  "blood_auc_obj",
  "urine_auc_obj"
)

missing_objects <- required_objects[!sapply(required_objects, exists, envir = .GlobalEnv)]

if (length(missing_objects) > 0) {
  stop(
    "Some required objects are missing from the current R session:\n",
    paste(missing_objects, collapse = ", "),
    "\n\nPlease run Script 122d first, then run Script 122e without restarting R."
  )
}

cat("All required objects found in current R session.\n\n")

############################################################
# 3. Helper functions for safe Excel export
############################################################

safe_sheet_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[\\[\\]\\*\\?/\\\\:]", "_", x)
  x <- substr(x, 1, 31)
  x
}

is_default_rownames <- function(df) {
  identical(rownames(df), as.character(seq_len(nrow(df))))
}

flatten_cell <- function(x) {
  if (length(x) == 0) {
    return(NA_character_)
  }

  if (is.null(x)) {
    return(NA_character_)
  }

  if (length(x) == 1) {
    return(as.character(x))
  }

  paste(as.character(x), collapse = ";")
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

    if (nrow(df) > 0 && !is_default_rownames(df)) {
      df <- tibble::rownames_to_column(df, var = "rowname")
    }

  } else if (is.matrix(x)) {
    df <- as.data.frame(x, stringsAsFactors = FALSE)

    if (nrow(df) > 0 && !is.null(rownames(x))) {
      df <- tibble::rownames_to_column(df, var = "rowname")
    }

  } else if (is.atomic(x)) {
    df <- data.frame(
      value = as.character(x),
      stringsAsFactors = FALSE
    )

  } else if (is.list(x)) {
    # For nested list objects, make a compact structure table.
    nms <- names(x)
    if (is.null(nms)) {
      nms <- paste0("item_", seq_along(x))
    }

    df <- data.frame(
      item = nms,
      class = sapply(x, function(z) paste(class(z), collapse = ";")),
      summary = sapply(x, function(z) {
        if (is.data.frame(z)) {
          paste0("data.frame: ", nrow(z), " rows x ", ncol(z), " cols")
        } else if (is.matrix(z)) {
          paste0("matrix: ", nrow(z), " rows x ", ncol(z), " cols")
        } else if (is.atomic(z)) {
          paste(head(as.character(z), 20), collapse = ";")
        } else {
          paste(capture.output(str(z, max.level = 1)), collapse = " | ")
        }
      }),
      stringsAsFactors = FALSE
    )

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

  # Flatten list columns, because Excel writers often fail silently
  # or produce corrupted workbooks with list columns.
  for (j in seq_along(df)) {
    if (is.list(df[[j]]) && !is.data.frame(df[[j]])) {
      df[[j]] <- sapply(df[[j]], flatten_cell)
    }
  }

  # Convert unsupported types to character
  for (j in seq_along(df)) {
    if (inherits(df[[j]], "AsIs")) {
      df[[j]] <- as.character(df[[j]])
    }

    if (is.factor(df[[j]])) {
      df[[j]] <- as.character(df[[j]])
    }
  }

  df
}

write_one_sheet <- function(wb, sheet_name, data_object) {
  sh <- safe_sheet_name(sheet_name)

  if (sh %in% names(wb)) {
    # Ensure uniqueness if truncated names collide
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
    startRow = 1,
    startCol = 1,
    colNames = TRUE,
    rowNames = FALSE,
    keepNA = TRUE
  )

  # Header style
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

  # Freeze first row
  openxlsx::freezePane(wb, sheet = sh, firstRow = TRUE)

  # Auto filter
  if (ncol(df) > 0 && nrow(df) > 1) {
    try({
      openxlsx::addFilter(
        wb = wb,
        sheet = sh,
        rows = 1,
        cols = seq_len(ncol(df))
      )
    }, silent = TRUE)
  }

  # Column widths
  widths <- rep("auto", ncol(df))
  try({
    openxlsx::setColWidths(
      wb = wb,
      sheet = sh,
      cols = seq_len(ncol(df)),
      widths = widths
    )
  }, silent = TRUE)

  # Keep widths reasonable
  try({
    for (cc in seq_len(ncol(df))) {
      openxlsx::setColWidths(
        wb = wb,
        sheet = sh,
        cols = cc,
        widths = 18
      )
    }
  }, silent = TRUE)

  # Larger width for text columns
  text_cols <- which(sapply(df, function(z) is.character(z) && any(nchar(z) > 30, na.rm = TRUE)))
  if (length(text_cols) > 0) {
    try({
      openxlsx::setColWidths(
        wb = wb,
        sheet = sh,
        cols = text_cols,
        widths = 35
      )
    }, silent = TRUE)
  }

  # Number formatting for numeric columns
  numeric_cols <- which(sapply(df, is.numeric))
  if (length(numeric_cols) > 0 && nrow(df) > 1) {
    num_style <- openxlsx::createStyle(numFmt = "0.000")
    try({
      openxlsx::addStyle(
        wb = wb,
        sheet = sh,
        style = num_style,
        rows = 2:(nrow(df) + 1),
        cols = numeric_cols,
        gridExpand = TRUE,
        stack = TRUE
      )
    }, silent = TRUE)
  }

  invisible(sh)
}

############################################################
# 4. Prepare run info and summary sheets
############################################################

blood_selected_file <- tryCatch(blood_candidate$file[1], error = function(e) NA_character_)
blood_selected_sheet <- tryCatch(blood_candidate$sheet[1], error = function(e) NA_character_)

urine_selected_file <- tryCatch(urine_candidate$file[1], error = function(e) NA_character_)
urine_selected_sheet <- tryCatch(urine_candidate$sheet[1], error = function(e) NA_character_)

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "source_script",
    "reexport_script",
    "blood_selected_file",
    "blood_selected_sheet",
    "urine_selected_file",
    "urine_selected_sheet",
    "blood_n_genes",
    "blood_n_samples_BP_BC",
    "urine_n_genes",
    "urine_n_samples_UP_UC",
    "blood_BP_n",
    "blood_BC_n",
    "urine_UP_n",
    "urine_UC_n",
    "septicyte_like_blood_auc",
    "septicyte_like_urine_auc",
    "custom_blood_panel_genes",
    "custom_blood_apparent_auc",
    "custom_blood_nested_loocv_auc",
    "custom_urine_panel_genes",
    "custom_urine_apparent_auc",
    "custom_urine_nested_loocv_auc"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    "122d_SeptiCyte_custom_sepsis_panel_NO_RDS.R",
    "122e_reexport_SeptiCyte_results_FIXED_XLSX.R",
    blood_selected_file,
    blood_selected_sheet,
    urine_selected_file,
    urine_selected_sheet,
    nrow(blood_expr_sub),
    ncol(blood_expr_sub),
    nrow(urine_expr_sub),
    ncol(urine_expr_sub),
    sum(blood_meta$group == "BP"),
    sum(blood_meta$group == "BC"),
    sum(urine_meta$group == "UP"),
    sum(urine_meta$group == "UC"),
    round(blood_auc_obj$auc, 6),
    round(urine_auc_obj$auc, 6),
    paste(blood_panel$selected_genes, collapse = ";"),
    round(blood_panel$auc, 6),
    round(blood_nested$auc, 6),
    paste(urine_panel$selected_genes, collapse = ";"),
    round(urine_panel$auc, 6),
    round(urine_nested$auc, 6)
  ),
  stringsAsFactors = FALSE
)

key_results <- data.frame(
  analysis = c(
    "SeptiCyte-like score",
    "SeptiCyte-like score",
    "Custom panel",
    "Custom panel"
  ),
  matrix = c(
    "Blood BP_vs_BC",
    "Urine UP_vs_UC",
    "Blood BP_vs_BC",
    "Urine UP_vs_UC"
  ),
  genes = c(
    "CEACAM4; LAMP1; PLAC8; PLA2G7",
    "CEACAM4; LAMP1; PLAC8; PLA2G7",
    paste(blood_panel$selected_genes, collapse = ";"),
    paste(urine_panel$selected_genes, collapse = ";")
  ),
  apparent_auc = c(
    NA,
    NA,
    blood_panel$auc,
    urine_panel$auc
  ),
  nested_loocv_auc = c(
    NA,
    NA,
    blood_nested$auc,
    urine_nested$auc
  ),
  septicyte_like_auc = c(
    blood_auc_obj$auc,
    urine_auc_obj$auc,
    NA,
    NA
  ),
  interpretation = c(
    "Moderate blood benchmark performance",
    "Moderate urine/off-label benchmark performance",
    "Exploratory candidate blood biomarker panel; requires robustness checks",
    "Exploratory candidate urine biomarker panel; requires robustness checks"
  ),
  stringsAsFactors = FALSE
)

############################################################
# 5. Build workbook sheet list
############################################################

sheets_to_write <- list(
  "00_run_info" = run_info,
  "00_key_results" = key_results,
  "01_SeptiCyte_presence" = sept_presence,
  "02_SeptiCyte_blood_gene_stats" = blood_sept_stats,
  "03_SeptiCyte_urine_gene_stats" = urine_sept_stats,
  "04_SeptiCyte_score_summary" = sept_score_summary,
  "05_SeptiCyte_blood_scores" = blood_sept_score,
  "06_SeptiCyte_urine_scores" = urine_sept_score,
  "07_blood_panel_candidates" = blood_panel$candidates,
  "08_blood_panel_selection" = blood_panel$selection_history,
  "09_blood_panel_final_genes" = blood_panel$final_gene_stats,
  "10_blood_panel_scores" = blood_panel$score_df,
  "11_blood_nested_LOOCV" = blood_nested$predictions,
  "12_blood_gene_frequency_LOOCV" = blood_nested$gene_frequency,
  "13_urine_panel_candidates" = urine_panel$candidates,
  "14_urine_panel_selection" = urine_panel$selection_history,
  "15_urine_panel_final_genes" = urine_panel$final_gene_stats,
  "16_urine_panel_scores" = urine_panel$score_df,
  "17_urine_nested_LOOCV" = urine_nested$predictions,
  "18_urine_gene_frequency_LOOCV" = urine_nested$gene_frequency,
  "19_paired_summary" = paired_summary,
  "20_paired_blood_panel_expr" = paired_blood_panel_expr,
  "21_paired_urine_panel_expr" = paired_urine_panel_expr
)

############################################################
# 6. Export workbook
############################################################

cat("Creating Excel workbook...\n")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets_to_write)) {
  cat("Writing sheet:", nm, "\n")
  write_one_sheet(wb, nm, sheets_to_write[[nm]])
}

main_xlsx <- file.path(table_dir, "122e_SeptiCyte_and_custom_biomarker_panel_results_REEXPORTED.xlsx")

openxlsx::saveWorkbook(
  wb = wb,
  file = main_xlsx,
  overwrite = TRUE
)

cat("\nWorkbook saved:\n")
cat(normalizePath(main_xlsx), "\n\n")

############################################################
# 7. Verification
############################################################

cat("Verifying exported workbook...\n")

sheet_names <- openxlsx::getSheetNames(main_xlsx)

verification <- lapply(sheet_names, function(sh) {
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

verification_file <- file.path(table_dir, "122e_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

cat("Verification table:\n")
print(verification)

cat("\nVerification file:\n")
cat(normalizePath(verification_file), "\n\n")

bad_sheets <- verification %>%
  dplyr::filter(n_rows <= 1 & !sheet %in% c("19_paired_summary"))

if (nrow(bad_sheets) > 0) {
  warning(
    "Some sheets still have <=1 rows. Check these sheets:\n",
    paste(bad_sheets$sheet, collapse = ", ")
  )
} else {
  cat("All main sheets contain exported data.\n\n")
}

############################################################
# 8. Export text summary
############################################################

summary_text <- paste0(
  "Script 122e completed successfully.\n\n",
  "This script re-exported objects calculated by Script 122d into a corrected Excel workbook.\n\n",
  "Main workbook:\n",
  normalizePath(main_xlsx), "\n\n",
  "Key results:\n",
  "- SeptiCyte-like blood AUC: ", round(blood_auc_obj$auc, 3), "\n",
  "- SeptiCyte-like urine AUC: ", round(urine_auc_obj$auc, 3), "\n",
  "- Custom blood panel genes: ", paste(blood_panel$selected_genes, collapse = ", "), "\n",
  "- Custom blood apparent AUC: ", round(blood_panel$auc, 3), "\n",
  "- Custom blood nested LOOCV AUC: ", round(blood_nested$auc, 3), "\n",
  "- Custom urine panel genes: ", paste(urine_panel$selected_genes, collapse = ", "), "\n",
  "- Custom urine apparent AUC: ", round(urine_panel$auc, 3), "\n",
  "- Custom urine nested LOOCV AUC: ", round(urine_nested$auc, 3), "\n\n",
  "Important interpretation:\n",
  "DCAF17 and AGMAT are exploratory single-gene candidates. Because apparent AUC equals 1.0, both require robustness checks for batch effects, low-count artifacts, and independent validation.\n"
)

summary_file <- file.path(text_dir, "122e_reexport_summary.txt")
writeLines(summary_text, summary_file)

############################################################
# 9. Final console message
############################################################

cat("\nScript 122e completed successfully.\n")
cat("Main corrected Excel workbook:\n")
cat(normalizePath(main_xlsx), "\n\n")

cat("Verification CSV:\n")
cat(normalizePath(verification_file), "\n\n")

cat("Summary:\n")
cat(normalizePath(summary_file), "\n\n")

cat("Open this corrected workbook instead of the old 122d workbook:\n")
cat(normalizePath(main_xlsx), "\n")