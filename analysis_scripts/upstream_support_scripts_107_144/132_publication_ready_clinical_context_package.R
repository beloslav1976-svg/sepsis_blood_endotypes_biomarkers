###############################################################################
# Script 132: Publication-ready clinical-context package
#             for corrected SRS / CTS / qPCR-ddPCR biomarker panels
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Create a clean, publication-oriented package based on validated Script 131c.
#
# Uses only validated clinical variables from Script 131c:
#   - Creatinine
#   - Creatinine_gt110
#   - Outcome
#   - Culture_status
#   - Pathogen_group
#
# Main input:
#   results/clinical_context_STRICT_fixed_131c/tables/
#     131c_clinical_context_STRICT_fixed_results.xlsx
#
# Main output:
#   results/publication_ready_clinical_context_132
#
# Figures:
#   132A Blood creatinine by CTS and corrected SRS
#   132B Urine creatinine by urine/blood endotype strata
#   132C Clinical event rates across molecular endotypes
#   132D Biomarker-panel correlations with creatinine
#   132E Exploratory AUC for Creatinine >110
#   132F Corrected SRS vs CTS cross-table
###############################################################################

cat("\nRunning Script 132: publication-ready clinical-context package\n\n")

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

in_dir <- file.path(project_dir, "results", "clinical_context_STRICT_fixed_131c", "tables")

in_xlsx <- file.path(
  in_dir,
  "131c_clinical_context_STRICT_fixed_results.xlsx"
)

if (!file.exists(in_xlsx)) {
  stop(
    "Input workbook from Script 131c not found:\n",
    in_xlsx,
    "\nRun Script 131c first."
  )
}

out_dir <- file.path(project_dir, "results", "publication_ready_clinical_context_132")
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
  x <- stringr::str_trim(x)
  x
}

fmt_p <- function(p) {
  ifelse(
    is.na(p),
    "NA",
    ifelse(
      p < 0.001,
      formatC(p, format = "e", digits = 2),
      formatC(p, format = "f", digits = 3)
    )
  )
}

fmt_num <- function(x, digits = 3) {
  ifelse(is.na(x), "NA", formatC(x, format = "f", digits = digits))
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

save_plot_all <- function(plot_obj, filename_base, width = 12, height = 8, dpi = 300) {
  if (is.null(plot_obj)) {
    return(invisible(FALSE))
  }

  png_file <- file.path(fig_dir, paste0(filename_base, ".png"))
  pdf_file <- file.path(fig_dir, paste0(filename_base, ".pdf"))
  tiff_file <- file.path(fig_dir, paste0(filename_base, ".tiff"))

  ggplot2::ggsave(png_file, plot_obj, width = width, height = height, dpi = dpi)
  ggplot2::ggsave(pdf_file, plot_obj, width = width, height = height)
  ggplot2::ggsave(tiff_file, plot_obj, width = width, height = height, dpi = dpi, compression = "lzw")

  invisible(TRUE)
}

theme_pub <- function(base_size = 12) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 4),
      plot.subtitle = ggplot2::element_text(size = base_size + 1),
      strip.text = ggplot2::element_text(face = "bold"),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      legend.position = "top",
      panel.grid.minor = ggplot2::element_blank()
    )
}

###############################################################################
# 3. Read Script 131c outputs
###############################################################################

cat("Reading Script 131c workbook:\n", in_xlsx, "\n\n", sep = "")

recommended_reporting <- safe_read_sheet(in_xlsx, "01_recommended_reporting")
clinical_source_chosen <- safe_read_sheet(in_xlsx, "02_clinical_source_chosen")
clinical_mapping <- safe_read_sheet(in_xlsx, "04_clinical_mapping")
clinical_availability <- safe_read_sheet(in_xlsx, "05_clinical_availability")
endotype_distributions <- safe_read_sheet(in_xlsx, "06_endotype_distributions")
cross_srs_cts <- safe_read_sheet(in_xlsx, "07_cross_SRS_CTS")
blood_df <- safe_read_sheet(in_xlsx, "08_blood_scores_clinical")
urine_df <- safe_read_sheet(in_xlsx, "09_urine_scores_clinical")
endotype_clinical_tests <- safe_read_sheet(in_xlsx, "10_endotype_clinical_tests")
panel_categorical_tests <- safe_read_sheet(in_xlsx, "11_panel_categorical_tests")
panel_correlations <- safe_read_sheet(in_xlsx, "12_panel_clinical_correlations")
clinical_auc <- safe_read_sheet(in_xlsx, "13_clinical_AUC_results")
event_rates <- safe_read_sheet(in_xlsx, "14_event_rates")
key_results_131c <- safe_read_sheet(in_xlsx, "15_key_results")

if (nrow(blood_df) == 0) {
  stop("Sheet 08_blood_scores_clinical is empty or missing.")
}

if (nrow(urine_df) == 0) {
  stop("Sheet 09_urine_scores_clinical is empty or missing.")
}

cat("Blood rows:", nrow(blood_df), "\n")
cat("Urine rows:", nrow(urine_df), "\n\n")

###############################################################################
# 4. Validate expected variables and endotypes
###############################################################################

required_blood_cols <- c(
  "patient_id",
  "sample_id",
  "corrected_SRS_endotype",
  "CTS_endotype",
  "Creatinine",
  "Creatinine_gt110"
)

missing_blood <- setdiff(required_blood_cols, names(blood_df))

if (length(missing_blood) > 0) {
  stop(
    "Blood table is missing required columns:\n",
    paste(missing_blood, collapse = ", ")
  )
}

blood_df <- blood_df %>%
  dplyr::mutate(
    Creatinine = safe_num(Creatinine),
    corrected_SRS_endotype = factor(
      as.character(corrected_SRS_endotype),
      levels = c("SRS1", "SRS2", "SRS3")
    ),
    CTS_endotype = factor(
      as.character(CTS_endotype),
      levels = c("CTS1", "CTS2", "CTS3")
    ),
    Creatinine_gt110 = as.character(Creatinine_gt110),
    Outcome = if ("Outcome" %in% names(.)) as.character(Outcome) else NA_character_,
    Culture_status = if ("Culture_status" %in% names(.)) as.character(Culture_status) else NA_character_,
    Pathogen_group = if ("Pathogen_group" %in% names(.)) as.character(Pathogen_group) else NA_character_
  )

urine_df <- urine_df %>%
  dplyr::mutate(
    Creatinine = if ("Creatinine" %in% names(.)) safe_num(Creatinine) else NA_real_,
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
    },
    Creatinine_gt110 = if ("Creatinine_gt110" %in% names(.)) as.character(Creatinine_gt110) else NA_character_,
    Outcome = if ("Outcome" %in% names(.)) as.character(Outcome) else NA_character_,
    Culture_status = if ("Culture_status" %in% names(.)) as.character(Culture_status) else NA_character_,
    Pathogen_group = if ("Pathogen_group" %in% names(.)) as.character(Pathogen_group) else NA_character_
  )

blood_srs_distribution <- blood_df %>%
  dplyr::filter(!is.na(corrected_SRS_endotype)) %>%
  dplyr::count(endotype = corrected_SRS_endotype, name = "n") %>%
  dplyr::mutate(framework = "corrected SRS") %>%
  dplyr::select(framework, endotype, n)

blood_cts_distribution <- blood_df %>%
  dplyr::filter(!is.na(CTS_endotype)) %>%
  dplyr::count(endotype = CTS_endotype, name = "n") %>%
  dplyr::mutate(framework = "blood CTS") %>%
  dplyr::select(framework, endotype, n)

cat("Validated corrected SRS distribution:\n")
print(blood_srs_distribution)

cat("\nValidated blood CTS distribution:\n")
print(blood_cts_distribution)
cat("\n")

###############################################################################
# 5. Summary statistics
###############################################################################

summary_by_group <- function(df, dataset, framework, group_col) {
  if (!group_col %in% names(df)) {
    return(tibble::tibble())
  }

  df %>%
    dplyr::filter(!is.na(.data[[group_col]]), !is.na(Creatinine)) %>%
    dplyr::group_by(group = .data[[group_col]]) %>%
    dplyr::summarise(
      dataset = dataset,
      framework = framework,
      n = dplyr::n(),
      creatinine_median = median(Creatinine, na.rm = TRUE),
      creatinine_mean = mean(Creatinine, na.rm = TRUE),
      creatinine_q1 = as.numeric(stats::quantile(Creatinine, 0.25, na.rm = TRUE)),
      creatinine_q3 = as.numeric(stats::quantile(Creatinine, 0.75, na.rm = TRUE)),
      creatinine_min = min(Creatinine, na.rm = TRUE),
      creatinine_max = max(Creatinine, na.rm = TRUE),
      creatinine_gt110_n = sum(Creatinine_gt110 == "Creatinine_high_gt110", na.rm = TRUE),
      creatinine_gt110_rate = creatinine_gt110_n / n,
      .groups = "drop"
    ) %>%
    dplyr::select(
      dataset,
      framework,
      group,
      n,
      creatinine_median,
      creatinine_mean,
      creatinine_q1,
      creatinine_q3,
      creatinine_min,
      creatinine_max,
      creatinine_gt110_n,
      creatinine_gt110_rate
    )
}

creatinine_summary_by_endotype <- dplyr::bind_rows(
  summary_by_group(blood_df, "Blood BP", "blood CTS", "CTS_endotype"),
  summary_by_group(blood_df, "Blood BP", "corrected SRS", "corrected_SRS_endotype"),
  summary_by_group(urine_df, "Urine UP", "blood CTS", "blood_CTS_endotype_by_patient"),
  summary_by_group(urine_df, "Urine UP", "corrected blood SRS", "corrected_blood_SRS_by_patient"),
  summary_by_group(urine_df, "Urine UP", "urine CTS-like", "urine_CTS_like_endotype")
)

compact_event_rates <- event_rates %>%
  dplyr::filter(
    clinical_variable %in% c("Creatinine_gt110", "Outcome", "Culture_status")
  ) %>%
  dplyr::mutate(
    clinical_label = dplyr::case_when(
      clinical_variable == "Creatinine_gt110" ~ "Creatinine >110",
      clinical_variable == "Outcome" ~ "Outcome",
      clinical_variable == "Culture_status" ~ "Culture status",
      TRUE ~ clinical_label
    )
  )

creatinine_correlations <- panel_correlations %>%
  dplyr::filter(
    clinical_variable == "Creatinine" |
      clinical_label == "Creatinine"
  ) %>%
  dplyr::mutate(
    rho = safe_num(rho),
    p_value = safe_num(p_value),
    p_value_global_BH = safe_num(p_value_global_BH)
  ) %>%
  dplyr::arrange(p_value_global_BH, p_value, dplyr::desc(abs(rho)))

auc_creatinine_gt110 <- clinical_auc %>%
  dplyr::filter(
    clinical_variable == "Creatinine_gt110" |
      clinical_label == "Creatinine >110"
  ) %>%
  dplyr::mutate(
    auc_oriented = safe_num(auc_oriented)
  ) %>%
  dplyr::arrange(dplyr::desc(auc_oriented))

endotype_creatinine_tests <- endotype_clinical_tests %>%
  dplyr::filter(
    variable %in% c("Creatinine", "Creatinine_gt110") |
      variable_label %in% c("Creatinine", "Creatinine >110")
  ) %>%
  dplyr::mutate(
    p_value = safe_num(p_value),
    p_value_global_BH = safe_num(p_value_global_BH)
  ) %>%
  dplyr::arrange(p_value_global_BH, p_value)

###############################################################################
# 6. Dynamic key numbers
###############################################################################

get_rate <- function(df, dataset_value, framework_value, group_value, clinical_value) {
  x <- df %>%
    dplyr::filter(
      dataset == dataset_value,
      framework == framework_value,
      as.character(group) == group_value,
      clinical_variable == clinical_value
    )

  if (nrow(x) == 0) {
    return(NA_character_)
  }

  paste0(x$n_event[1], "/", x$n_total[1], " (", round(100 * x$rate[1]), "%)")
}

get_summary_value <- function(df, dataset_value, framework_value, group_value, field) {
  x <- df %>%
    dplyr::filter(
      dataset == dataset_value,
      framework == framework_value,
      as.character(group) == group_value
    )

  if (nrow(x) == 0 || !field %in% names(x)) {
    return(NA_real_)
  }

  as.numeric(x[[field]][1])
}

top_blood_corr <- creatinine_correlations %>%
  dplyr::filter(material == "blood") %>%
  dplyr::slice_head(n = 1)

top_urine_corr <- creatinine_correlations %>%
  dplyr::filter(material == "urine") %>%
  dplyr::slice_head(n = 1)

top_blood_auc <- auc_creatinine_gt110 %>%
  dplyr::filter(material == "blood") %>%
  dplyr::slice_head(n = 1)

top_urine_auc <- auc_creatinine_gt110 %>%
  dplyr::filter(material == "urine") %>%
  dplyr::slice_head(n = 1)

key_numbers <- tibble::tibble(
  item = c(
    "Corrected SRS distribution",
    "Blood CTS distribution",
    "Blood CTS1 creatinine >110",
    "Blood CTS2 creatinine >110",
    "Blood CTS3 creatinine >110",
    "Corrected SRS1 creatinine >110",
    "Corrected SRS2 creatinine >110",
    "Urine CTS-like CTS1 creatinine >110",
    "Urine CTS-like CTS3 creatinine >110",
    "Top blood creatinine correlation",
    "Top urine creatinine correlation",
    "Top blood AUC for Creatinine >110",
    "Top urine AUC for Creatinine >110"
  ),
  value = c(
    blood_srs_distribution %>%
      dplyr::mutate(txt = paste0(endotype, "=", n)) %>%
      dplyr::pull(txt) %>%
      paste(collapse = "; "),
    blood_cts_distribution %>%
      dplyr::mutate(txt = paste0(endotype, "=", n)) %>%
      dplyr::pull(txt) %>%
      paste(collapse = "; "),
    get_rate(compact_event_rates, "Blood BP", "blood CTS", "CTS1", "Creatinine_gt110"),
    get_rate(compact_event_rates, "Blood BP", "blood CTS", "CTS2", "Creatinine_gt110"),
    get_rate(compact_event_rates, "Blood BP", "blood CTS", "CTS3", "Creatinine_gt110"),
    get_rate(compact_event_rates, "Blood BP", "corrected SRS", "SRS1", "Creatinine_gt110"),
    get_rate(compact_event_rates, "Blood BP", "corrected SRS", "SRS2", "Creatinine_gt110"),
    get_rate(compact_event_rates, "Urine UP", "urine CTS-like", "CTS1", "Creatinine_gt110"),
    get_rate(compact_event_rates, "Urine UP", "urine CTS-like", "CTS3", "Creatinine_gt110"),
    if (nrow(top_blood_corr) > 0) {
      paste0(
        top_blood_corr$score_label[1],
        ": rho=",
        round(top_blood_corr$rho[1], 3),
        ", BH=",
        signif(top_blood_corr$p_value_global_BH[1], 3)
      )
    } else {
      "not_available"
    },
    if (nrow(top_urine_corr) > 0) {
      paste0(
        top_urine_corr$score_label[1],
        ": rho=",
        round(top_urine_corr$rho[1], 3),
        ", BH=",
        signif(top_urine_corr$p_value_global_BH[1], 3)
      )
    } else {
      "not_available"
    },
    if (nrow(top_blood_auc) > 0) {
      paste0(
        top_blood_auc$score_label[1],
        ": AUC=",
        round(top_blood_auc$auc_oriented[1], 3)
      )
    } else {
      "not_available"
    },
    if (nrow(top_urine_auc) > 0) {
      paste0(
        top_urine_auc$score_label[1],
        ": AUC=",
        round(top_urine_auc$auc_oriented[1], 3)
      )
    } else {
      "not_available"
    }
  )
)

interpretation_summary <- tibble::tibble(
  result_block = c(
    "Primary clinical variable",
    "CTS clinical enrichment",
    "Corrected SRS clinical enrichment",
    "Blood panel correlation",
    "Blood panel AUC",
    "Urine transcriptomic stratification",
    "Urine marker panel",
    "Reporting caution"
  ),
  interpretation = c(
    "Creatinine is the only robustly mapped continuous clinical variable in the validated clinical metadata.",
    "Blood CTS1 is enriched for elevated creatinine, supporting a renal-dysfunction-associated myeloid/neutrophil host-response state.",
    "Corrected SRS shows a weaker creatinine-related separation than CTS in this cohort.",
    "The blood primary 5-gene panel and myeloid UP axis show the strongest positive correlations with creatinine.",
    "The blood primary 5-gene panel shows the highest internal oriented AUC for Creatinine >110 among candidate blood features.",
    "Urine CTS-like grouping shows enrichment for Creatinine >110, suggesting that urinary transcriptomic structure captures renal-dysfunction biology.",
    "The exploratory AGMAT/CNTRL/CYBRD1 urine marker panel is weaker for creatinine association than blood myeloid features.",
    "All clinical associations are exploratory and should be described as discovery-cohort findings, not clinical validation."
  )
)

###############################################################################
# 7. Figure 132A: Blood creatinine by CTS and corrected SRS
###############################################################################

blood_plot_df <- dplyr::bind_rows(
  blood_df %>%
    dplyr::select(patient_id, Creatinine, group = CTS_endotype) %>%
    dplyr::mutate(framework = "Blood CTS"),
  blood_df %>%
    dplyr::select(patient_id, Creatinine, group = corrected_SRS_endotype) %>%
    dplyr::mutate(framework = "Corrected SRS")
) %>%
  dplyr::filter(!is.na(group), !is.na(Creatinine)) %>%
  dplyr::mutate(
    framework = factor(framework, levels = c("Blood CTS", "Corrected SRS")),
    group = as.factor(group)
  )

p132A <- ggplot2::ggplot(
  blood_plot_df,
  ggplot2::aes(x = group, y = Creatinine, fill = group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.75) +
  ggplot2::geom_jitter(width = 0.13, size = 2.0, alpha = 0.8) +
  ggplot2::facet_wrap(~framework, scales = "free_x", nrow = 1) +
  ggplot2::labs(
    title = "Blood creatinine across CTS and corrected SRS endotypes",
    subtitle = "BP sepsis samples; validated Script 130 endotype labels",
    x = NULL,
    y = "Creatinine, µmol/L",
    fill = "Endotype"
  ) +
  theme_pub(base_size = 13)

save_plot_all(p132A, "132A_blood_creatinine_by_CTS_and_corrected_SRS", width = 13, height = 6)

###############################################################################
# 8. Figure 132B: Urine creatinine by transcriptomic strata
###############################################################################

urine_plot_df <- dplyr::bind_rows(
  urine_df %>%
    dplyr::select(patient_id, Creatinine, group = urine_CTS_like_endotype) %>%
    dplyr::mutate(framework = "Urine CTS-like"),
  urine_df %>%
    dplyr::select(patient_id, Creatinine, group = blood_CTS_endotype_by_patient) %>%
    dplyr::mutate(framework = "Urine by blood CTS"),
  urine_df %>%
    dplyr::select(patient_id, Creatinine, group = corrected_blood_SRS_by_patient) %>%
    dplyr::mutate(framework = "Urine by corrected blood SRS")
) %>%
  dplyr::filter(!is.na(group), !is.na(Creatinine)) %>%
  dplyr::mutate(
    framework = factor(
      framework,
      levels = c("Urine CTS-like", "Urine by blood CTS", "Urine by corrected blood SRS")
    ),
    group = as.factor(group)
  )

p132B <- NULL

if (nrow(urine_plot_df) > 0) {
  p132B <- ggplot2::ggplot(
    urine_plot_df,
    ggplot2::aes(x = group, y = Creatinine, fill = group)
  ) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.75) +
    ggplot2::geom_jitter(width = 0.13, size = 2.0, alpha = 0.8) +
    ggplot2::facet_wrap(~framework, scales = "free_x", nrow = 1) +
    ggplot2::labs(
      title = "Creatinine across urine and paired blood transcriptomic strata",
      subtitle = "UP sepsis samples; exploratory urine CTS-like and paired blood endotypes",
      x = NULL,
      y = "Creatinine, µmol/L",
      fill = "Endotype"
    ) +
    theme_pub(base_size = 13)

  save_plot_all(p132B, "132B_urine_creatinine_by_transcriptomic_strata", width = 14, height = 6)
}

###############################################################################
# 9. Figure 132C: Compact clinical event rates
###############################################################################

event_plot_df <- compact_event_rates %>%
  dplyr::filter(!is.na(rate), !is.na(group)) %>%
  dplyr::mutate(
    clinical_label = factor(
      clinical_label,
      levels = c("Outcome", "Culture status", "Creatinine >110")
    ),
    panel = paste(dataset, framework, sep = " | "),
    group = as.factor(group),
    label = paste0(n_event, "/", n_total, "\n", round(100 * rate), "%")
  )

p132C <- NULL

if (nrow(event_plot_df) > 0) {
  p132C <- ggplot2::ggplot(
    event_plot_df,
    ggplot2::aes(x = group, y = clinical_label, fill = rate)
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 3.3) +
    ggplot2::facet_wrap(~panel, scales = "free_x", ncol = 2) +
    ggplot2::scale_fill_gradient(
      low = "white",
      high = "firebrick",
      limits = c(0, 1),
      na.value = "grey90"
    ) +
    ggplot2::labs(
      title = "Clinical event rates across molecular endotypes",
      subtitle = "Exploratory rates based on validated clinical metadata",
      x = NULL,
      y = NULL,
      fill = "Rate"
    ) +
    theme_pub(base_size = 12)

  save_plot_all(p132C, "132C_clinical_event_rates_across_endotypes", width = 14, height = 9)
}

###############################################################################
# 10. Figure 132D: Biomarker-panel correlations with creatinine
###############################################################################

corr_plot_df <- creatinine_correlations %>%
  dplyr::filter(!is.na(rho)) %>%
  dplyr::mutate(
    score_label = as.character(score_label),
    material = factor(material, levels = c("blood", "urine")),
    sig_label = dplyr::case_when(
      !is.na(p_value_global_BH) & p_value_global_BH < 0.05 ~ "**",
      !is.na(p_value) & p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    label = paste0(round(rho, 2), sig_label)
  ) %>%
  dplyr::group_by(material) %>%
  dplyr::arrange(rho, .by_group = TRUE) %>%
  dplyr::ungroup()

p132D <- NULL

if (nrow(corr_plot_df) > 0) {
  corr_plot_df <- corr_plot_df %>%
    dplyr::mutate(
      score_label_ordered = factor(score_label, levels = unique(score_label[order(rho)]))
    )

  p132D <- ggplot2::ggplot(
    corr_plot_df,
    ggplot2::aes(x = score_label_ordered, y = rho, fill = material)
  ) +
    ggplot2::geom_col(alpha = 0.85) +
    ggplot2::geom_text(
      ggplot2::aes(label = label),
      vjust = ifelse(corr_plot_df$rho >= 0, -0.25, 1.25),
      size = 3.2
    ) +
    ggplot2::geom_hline(yintercept = 0, linetype = "solid", linewidth = 0.3) +
    ggplot2::facet_wrap(~material, scales = "free_x", ncol = 1) +
    ggplot2::coord_cartesian(ylim = c(-0.7, 0.8)) +
    ggplot2::labs(
      title = "Biomarker-panel correlations with creatinine",
      subtitle = "Spearman correlations; * nominal p<0.05, ** BH-adjusted p<0.05",
      x = NULL,
      y = "Spearman rho",
      fill = "Material"
    ) +
    theme_pub(base_size = 11)

  save_plot_all(p132D, "132D_biomarker_correlations_with_creatinine", width = 15, height = 8)
}

###############################################################################
# 11. Figure 132E: Exploratory AUC for Creatinine >110
###############################################################################

auc_plot_df <- auc_creatinine_gt110 %>%
  dplyr::filter(!is.na(auc_oriented)) %>%
  dplyr::mutate(
    score_label = as.character(score_label),
    material = factor(material, levels = c("blood", "urine"))
  ) %>%
  dplyr::group_by(material) %>%
  dplyr::slice_max(order_by = auc_oriented, n = 12, with_ties = FALSE) %>%
  dplyr::ungroup()

p132E <- NULL

if (nrow(auc_plot_df) > 0) {
  auc_plot_df <- auc_plot_df %>%
    dplyr::mutate(
      score_label_ordered = factor(score_label, levels = unique(score_label[order(auc_oriented)]))
    )

  p132E <- ggplot2::ggplot(
    auc_plot_df,
    ggplot2::aes(x = score_label_ordered, y = auc_oriented, fill = material)
  ) +
    ggplot2::geom_col(alpha = 0.85) +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.3f", auc_oriented)),
      vjust = -0.25,
      size = 3.2
    ) +
    ggplot2::geom_hline(yintercept = 0.80, linetype = "dotted") +
    ggplot2::facet_wrap(~material, scales = "free_x", ncol = 1) +
    ggplot2::coord_cartesian(ylim = c(0.4, 1.05)) +
    ggplot2::labs(
      title = "Exploratory biomarker AUC for Creatinine >110",
      subtitle = "Internal oriented rank-based AUC; not a validated clinical prediction model",
      x = NULL,
      y = "Oriented AUC",
      fill = "Material"
    ) +
    theme_pub(base_size = 11)

  save_plot_all(p132E, "132E_exploratory_AUC_for_creatinine_gt110", width = 15, height = 8)
}

###############################################################################
# 12. Figure 132F: Corrected SRS vs CTS cross-table
###############################################################################

p132F <- NULL

if (nrow(cross_srs_cts) > 0) {
  cross_plot_df <- cross_srs_cts %>%
    dplyr::mutate(
      corrected_SRS_endotype = factor(
        as.character(corrected_SRS_endotype),
        levels = c("SRS1", "SRS2", "SRS3")
      ),
      CTS_endotype = factor(
        as.character(CTS_endotype),
        levels = c("CTS1", "CTS2", "CTS3")
      ),
      n = safe_num(n),
      row_fraction = safe_num(row_fraction),
      label = paste0(n, "\n", round(100 * row_fraction), "%")
    )

  p132F <- ggplot2::ggplot(
    cross_plot_df,
    ggplot2::aes(x = CTS_endotype, y = corrected_SRS_endotype, fill = n)
  ) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::geom_text(ggplot2::aes(label = label), size = 4.2) +
    ggplot2::scale_fill_gradient(low = "white", high = "steelblue", na.value = "grey90") +
    ggplot2::labs(
      title = "Corrected SRS vs blood CTS endotype cross-table",
      subtitle = "Counts and row percentages in BP sepsis samples",
      x = "Blood CTS",
      y = "Corrected SRS",
      fill = "n"
    ) +
    theme_pub(base_size = 13)

  save_plot_all(p132F, "132F_corrected_SRS_vs_blood_CTS_cross_table", width = 8, height = 6)
}

###############################################################################
# 13. Publication-ready text blocks
###############################################################################

results_paragraph_en <- c(
  "Clinical context of molecular endotypes and candidate biomarker panels",
  "",
  paste0(
    "Using the corrected SRS assignment and validated CTS labels, the blood cohort was stratified into ",
    key_numbers$value[key_numbers$item == "Corrected SRS distribution"],
    " and ",
    key_numbers$value[key_numbers$item == "Blood CTS distribution"],
    ". Among available continuous clinical variables, creatinine was the only robustly mapped parameter."
  ),
  paste0(
    "Blood CTS1 showed the clearest enrichment for elevated creatinine, with Creatinine >110 µmol/L observed in ",
    key_numbers$value[key_numbers$item == "Blood CTS1 creatinine >110"],
    ", compared with ",
    key_numbers$value[key_numbers$item == "Blood CTS2 creatinine >110"],
    " in CTS2 and ",
    key_numbers$value[key_numbers$item == "Blood CTS3 creatinine >110"],
    " in CTS3. Corrected SRS showed a more modest separation: ",
    key_numbers$value[key_numbers$item == "Corrected SRS1 creatinine >110"],
    " in SRS1 and ",
    key_numbers$value[key_numbers$item == "Corrected SRS2 creatinine >110"],
    " in SRS2."
  ),
  paste0(
    "The strongest blood biomarker association with creatinine was observed for ",
    key_numbers$value[key_numbers$item == "Top blood creatinine correlation"],
    ". For the binary clinical phenotype Creatinine >110 µmol/L, the top internal discovery-cohort performance was ",
    key_numbers$value[key_numbers$item == "Top blood AUC for Creatinine >110"],
    "."
  ),
  paste0(
    "In urine, transcriptomic stratification rather than the exploratory three-gene urine marker panel showed the clearest renal-dysfunction enrichment: urine CTS-like CTS1 had Creatinine >110 µmol/L in ",
    key_numbers$value[key_numbers$item == "Urine CTS-like CTS1 creatinine >110"],
    ", compared with ",
    key_numbers$value[key_numbers$item == "Urine CTS-like CTS3 creatinine >110"],
    " in urine CTS-like CTS3."
  ),
  "These findings support a model in which the blood myeloid/neutrophil biomarker panel captures a clinically relevant renal-dysfunction-associated host-response state, while urine transcriptomic endotype structure may capture renal biology beyond the selected exploratory urine marker panel."
)

results_paragraph_ru <- c(
  "Клинический контекст молекулярных эндотипов и кандидатных biomarker panels",
  "",
  paste0(
    "После использования corrected SRS assignment и validated CTS labels кровяная когорта была стратифицирована как ",
    key_numbers$value[key_numbers$item == "Corrected SRS distribution"],
    " и ",
    key_numbers$value[key_numbers$item == "Blood CTS distribution"],
    ". Среди доступных непрерывных клинических переменных надежно был сопоставлен только креатинин."
  ),
  paste0(
    "Наиболее выраженное обогащение по повышенному креатинину наблюдалось в CTS1: Creatinine >110 мкмоль/л выявлялся у ",
    key_numbers$value[key_numbers$item == "Blood CTS1 creatinine >110"],
    ", по сравнению с ",
    key_numbers$value[key_numbers$item == "Blood CTS2 creatinine >110"],
    " в CTS2 и ",
    key_numbers$value[key_numbers$item == "Blood CTS3 creatinine >110"],
    " в CTS3. Для corrected SRS разделение было менее выраженным: ",
    key_numbers$value[key_numbers$item == "Corrected SRS1 creatinine >110"],
    " в SRS1 и ",
    key_numbers$value[key_numbers$item == "Corrected SRS2 creatinine >110"],
    " в SRS2."
  ),
  paste0(
    "Самая сильная связь blood biomarker features с креатинином наблюдалась для ",
    key_numbers$value[key_numbers$item == "Top blood creatinine correlation"],
    ". Для бинарного клинического фенотипа Creatinine >110 мкмоль/л лучший внутренний discovery-cohort показатель составил ",
    key_numbers$value[key_numbers$item == "Top blood AUC for Creatinine >110"],
    "."
  ),
  paste0(
    "В моче наиболее заметный renal-dysfunction signal был связан не с отдельной exploratory three-gene urine panel, а с urine CTS-like stratification: в urine CTS-like CTS1 Creatinine >110 мкмоль/л наблюдался у ",
    key_numbers$value[key_numbers$item == "Urine CTS-like CTS1 creatinine >110"],
    ", тогда как в urine CTS-like CTS3 — у ",
    key_numbers$value[key_numbers$item == "Urine CTS-like CTS3 creatinine >110"],
    "."
  ),
  "Эти результаты поддерживают модель, согласно которой blood myeloid/neutrophil biomarker panel отражает clinically relevant renal-dysfunction-associated host-response state, тогда как структура urine transcriptomic endotypes может улавливать почечную биологию шире, чем выбранная exploratory urine marker panel."
)

writeLines(results_paragraph_en, file.path(text_dir, "132_results_paragraph_EN.txt"))
writeLines(results_paragraph_ru, file.path(text_dir, "132_results_paragraph_RU.txt"))
writeLines(
  c(results_paragraph_en, "", "---------------- RU ----------------", "", results_paragraph_ru),
  file.path(text_dir, "132_results_paragraph_EN_RU.txt")
)

###############################################################################
# 14. Figure captions
###############################################################################

figure_captions <- tibble::tibble(
  figure = c(
    "132A",
    "132B",
    "132C",
    "132D",
    "132E",
    "132F"
  ),
  file_base = c(
    "132A_blood_creatinine_by_CTS_and_corrected_SRS",
    "132B_urine_creatinine_by_transcriptomic_strata",
    "132C_clinical_event_rates_across_endotypes",
    "132D_biomarker_correlations_with_creatinine",
    "132E_exploratory_AUC_for_creatinine_gt110",
    "132F_corrected_SRS_vs_blood_CTS_cross_table"
  ),
  caption_en = c(
    "Blood creatinine levels across validated blood CTS and corrected SRS endotypes in BP sepsis samples.",
    "Creatinine levels in UP samples stratified by urine CTS-like groups and paired blood-derived endotypes.",
    "Exploratory clinical event rates across molecular endotypes, including outcome, culture status, and Creatinine >110 µmol/L.",
    "Spearman correlations between biomarker-panel scores/candidate genes and creatinine. Asterisks indicate nominal or BH-adjusted significance.",
    "Exploratory internal oriented AUC values for biomarker-panel scores predicting Creatinine >110 µmol/L.",
    "Cross-table between corrected SRS and blood CTS endotypes, showing counts and row percentages."
  ),
  caption_ru = c(
    "Уровни креатинина в крови пациентов BP в зависимости от validated blood CTS и corrected SRS эндотипов.",
    "Уровни креатинина в UP samples при стратификации по urine CTS-like группам и paired blood-derived endotypes.",
    "Exploratory rates клинических событий по молекулярным эндотипам, включая исход, статус посева и Creatinine >110 мкмоль/л.",
    "Корреляции Spearman между biomarker-panel scores/candidate genes и креатинином. Звездочки обозначают nominal или BH-adjusted significance.",
    "Exploratory internal oriented AUC для biomarker-panel scores в отношении Creatinine >110 мкмоль/л.",
    "Cross-table между corrected SRS и blood CTS эндотипами с количеством образцов и row percentages."
  )
)

###############################################################################
# 15. Export workbook
###############################################################################

cat("Exporting workbook and CSV files...\n")

wb <- openxlsx::createWorkbook()

run_info <- tibble::tibble(
  parameter = c(
    "script",
    "run_time",
    "project_dir",
    "input_workbook",
    "output_dir",
    "main_valid_continuous_variable",
    "valid_categorical_variables"
  ),
  value = c(
    "132_publication_ready_clinical_context_package.R",
    as.character(run_time),
    normalizePath(project_dir, winslash = "/"),
    normalizePath(in_xlsx, winslash = "/"),
    normalizePath(out_dir, winslash = "/"),
    "Creatinine",
    "Outcome; Culture_status; Creatinine_gt110; Pathogen_group"
  )
)

write_sheet_safe(wb, "00_run_info", run_info)
write_sheet_safe(wb, "01_interpretation_summary", interpretation_summary)
write_sheet_safe(wb, "02_key_numbers", key_numbers)
write_sheet_safe(wb, "03_figure_captions", figure_captions)
write_sheet_safe(wb, "04_endotype_distributions", endotype_distributions)
write_sheet_safe(wb, "05_clinical_availability", clinical_availability)
write_sheet_safe(wb, "06_creatinine_by_endotype", creatinine_summary_by_endotype)
write_sheet_safe(wb, "07_event_rates_compact", compact_event_rates)
write_sheet_safe(wb, "08_creatinine_correlations", creatinine_correlations)
write_sheet_safe(wb, "09_AUC_creatinine_gt110", auc_creatinine_gt110)
write_sheet_safe(wb, "10_endotype_creatinine_tests", endotype_creatinine_tests)
write_sheet_safe(wb, "11_cross_SRS_CTS", cross_srs_cts)
write_sheet_safe(wb, "12_clinical_source_chosen", clinical_source_chosen)
write_sheet_safe(wb, "13_clinical_mapping", clinical_mapping)
write_sheet_safe(wb, "14_key_results_131c", key_results_131c)

xlsx_file <- file.path(table_dir, "132_publication_ready_clinical_context_package.xlsx")

openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)

write.csv(key_numbers, file.path(table_dir, "132_key_numbers.csv"), row.names = FALSE)
write.csv(interpretation_summary, file.path(table_dir, "132_interpretation_summary.csv"), row.names = FALSE)
write.csv(creatinine_summary_by_endotype, file.path(table_dir, "132_creatinine_by_endotype.csv"), row.names = FALSE)
write.csv(compact_event_rates, file.path(table_dir, "132_event_rates_compact.csv"), row.names = FALSE)
write.csv(creatinine_correlations, file.path(table_dir, "132_creatinine_correlations.csv"), row.names = FALSE)
write.csv(auc_creatinine_gt110, file.path(table_dir, "132_AUC_creatinine_gt110.csv"), row.names = FALSE)
write.csv(figure_captions, file.path(table_dir, "132_figure_captions.csv"), row.names = FALSE)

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

verification_file <- file.path(table_dir, "132_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

###############################################################################
# 17. Console summary
###############################################################################

cat("\nScript 132 completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir, winslash = "\\"), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(xlsx_file, winslash = "\\"), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "132_key_numbers.csv"), winslash = "\\"), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "132_interpretation_summary.csv"), winslash = "\\"), "\n", sep = "")
cat("4) ", normalizePath(file.path(text_dir, "132_results_paragraph_EN_RU.txt"), winslash = "\\"), "\n", sep = "")
cat("5) Figures folder: ", normalizePath(fig_dir, winslash = "\\"), "\n", sep = "")
cat("6) Verification CSV: ", normalizePath(verification_file, winslash = "\\"), "\n\n", sep = "")

cat("Open first:\n")
cat("01_interpretation_summary\n")
cat("02_key_numbers\n")
cat("03_figure_captions\n")
cat("06_creatinine_by_endotype\n")
cat("07_event_rates_compact\n")
cat("08_creatinine_correlations\n")
cat("09_AUC_creatinine_gt110\n")
cat("132_results_paragraph_EN_RU.txt\n\n")

cat("Key numbers:\n")
print(key_numbers, n = nrow(key_numbers))

cat("\nInterpretation summary:\n")
print(interpretation_summary, n = nrow(interpretation_summary))

cat("\nRecommended figures:\n")
cat("- 132A_blood_creatinine_by_CTS_and_corrected_SRS.png/pdf/tiff\n")
cat("- 132B_urine_creatinine_by_transcriptomic_strata.png/pdf/tiff\n")
cat("- 132C_clinical_event_rates_across_endotypes.png/pdf/tiff\n")
cat("- 132D_biomarker_correlations_with_creatinine.png/pdf/tiff\n")
cat("- 132E_exploratory_AUC_for_creatinine_gt110.png/pdf/tiff\n")
cat("- 132F_corrected_SRS_vs_blood_CTS_cross_table.png/pdf/tiff\n\n")

cat("Done.\n")