###############################################################################
# Script 132b: Polished publication-ready clinical-context figures
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Improve final clinical-context figures generated after Script 132.
#
# Uses:
#   - Script 131c workbook for raw blood/urine analytic tables
#   - Script 132 workbook for key summary tables
#
# Main improvements:
#   1) Cleaner figure titles/subtitles.
#   2) Shorter axis labels.
#   3) Reduced legend clutter.
#   4) Separate polished blood/urine panels.
#   5) Better SRS-vs-CTS cross-table without confusing colorbar.
#   6) Compact manuscript-ready figure captions.
#
# Output:
#   results/publication_ready_clinical_context_132b_polished
###############################################################################

cat("\nRunning Script 132b: polished publication-ready clinical-context figures\n\n")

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

if (!file.exists(in_131c_xlsx)) {
  stop("Script 131c workbook not found:\n", in_131c_xlsx)
}

if (!file.exists(in_132_xlsx)) {
  stop("Script 132 workbook not found:\n", in_132_xlsx)
}

out_dir <- file.path(project_dir, "results", "publication_ready_clinical_context_132b_polished")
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
  stringr::str_trim(x)
}

fmt_p <- function(p) {
  p <- safe_num(p)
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

fmt_rho <- function(x) {
  x <- safe_num(x)
  ifelse(is.na(x), "NA", formatC(x, format = "f", digits = 2))
}

fmt_auc <- function(x) {
  x <- safe_num(x)
  ifelse(is.na(x), "NA", formatC(x, format = "f", digits = 3))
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

theme_polished <- function(base_size = 12) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = base_size + 4),
      plot.subtitle = ggplot2::element_text(size = base_size + 1),
      strip.text = ggplot2::element_text(face = "bold", size = base_size),
      axis.title = ggplot2::element_text(size = base_size),
      axis.text = ggplot2::element_text(size = base_size - 1),
      axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
      legend.position = "top",
      legend.title = ggplot2::element_text(face = "bold"),
      panel.grid.minor = ggplot2::element_blank(),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

theme_polished_no_legend <- function(base_size = 12) {
  theme_polished(base_size = base_size) +
    ggplot2::theme(legend.position = "none")
}

short_score_label <- function(x) {
  dplyr::case_when(
    x == "Blood primary 5-gene panel" ~ "Primary\n5-gene",
    x == "Blood supporting 5-gene panel" ~ "Supporting\n5-gene",
    x == "Blood myeloid UP axis" ~ "Myeloid\naxis",
    x == "Blood adaptive DOWN axis" ~ "Adaptive\naxis",
    x == "DCAF17 anchor score" ~ "DCAF17\nanchor",
    x == "CARD11 anchor score" ~ "CARD11\nanchor",
    x == "IKZF2 anchor score" ~ "IKZF2\nanchor",
    x == "Urine exploratory 3-gene panel" ~ "Urine\n3-gene",
    x == "Urine CNTRL/CYBRD1 axis" ~ "CNTRL/\nCYBRD1",
    x == "AGMAT anchor score" ~ "AGMAT\nanchor",
    x == "CNTRL score" ~ "CNTRL\nscore",
    x == "CYBRD1 score" ~ "CYBRD1\nscore",
    TRUE ~ as.character(x)
  )
}

sig_label_from_p <- function(p, p_bh = NA_real_) {
  p <- safe_num(p)
  p_bh <- safe_num(p_bh)

  dplyr::case_when(
    !is.na(p_bh) & p_bh < 0.05 ~ "**",
    !is.na(p) & p < 0.05 ~ "*",
    TRUE ~ ""
  )
}

###############################################################################
# 3. Read inputs
###############################################################################

cat("Reading Script 131c workbook:\n", in_131c_xlsx, "\n\n", sep = "")
cat("Reading Script 132 workbook:\n", in_132_xlsx, "\n\n", sep = "")

blood_df <- safe_read_sheet(in_131c_xlsx, "08_blood_scores_clinical")
urine_df <- safe_read_sheet(in_131c_xlsx, "09_urine_scores_clinical")

key_numbers <- safe_read_sheet(in_132_xlsx, "02_key_numbers")
interpretation_summary <- safe_read_sheet(in_132_xlsx, "01_interpretation_summary")
creatinine_by_endotype <- safe_read_sheet(in_132_xlsx, "06_creatinine_by_endotype")
event_rates <- safe_read_sheet(in_132_xlsx, "07_event_rates_compact")
creatinine_correlations <- safe_read_sheet(in_132_xlsx, "08_creatinine_correlations")
auc_creatinine <- safe_read_sheet(in_132_xlsx, "09_AUC_creatinine_gt110")
cross_srs_cts <- safe_read_sheet(in_132_xlsx, "11_cross_SRS_CTS")

if (nrow(blood_df) == 0) {
  stop("Blood analytic table from Script 131c is empty.")
}

if (nrow(urine_df) == 0) {
  stop("Urine analytic table from Script 131c is empty.")
}

cat("Blood rows:", nrow(blood_df), "\n")
cat("Urine rows:", nrow(urine_df), "\n\n")

###############################################################################
# 4. Standardize input columns
###############################################################################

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
    Creatinine_gt110 = if ("Creatinine_gt110" %in% names(.)) as.character(Creatinine_gt110) else NA_character_,
    Outcome = if ("Outcome" %in% names(.)) as.character(Outcome) else NA_character_,
    Culture_status = if ("Culture_status" %in% names(.)) as.character(Culture_status) else NA_character_,
    Pathogen_group = if ("Pathogen_group" %in% names(.)) as.character(Pathogen_group) else NA_character_
  )

urine_df <- urine_df %>%
  dplyr::mutate(
    Creatinine = safe_num(Creatinine),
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

event_rates <- event_rates %>%
  dplyr::mutate(
    n_event = safe_num(n_event),
    n_total = safe_num(n_total),
    rate = safe_num(rate),
    group = as.character(group),
    clinical_variable = as.character(clinical_variable),
    clinical_label = as.character(clinical_label),
    dataset = as.character(dataset),
    framework = as.character(framework)
  )

creatinine_correlations <- creatinine_correlations %>%
  dplyr::mutate(
    rho = safe_num(rho),
    p_value = safe_num(p_value),
    p_value_global_BH = safe_num(p_value_global_BH),
    score_label = as.character(score_label),
    material = as.character(material)
  )

auc_creatinine <- auc_creatinine %>%
  dplyr::mutate(
    auc_oriented = safe_num(auc_oriented),
    score_label = as.character(score_label),
    material = as.character(material)
  )

###############################################################################
# 5. Derived tables for polished figures
###############################################################################

blood_distribution <- dplyr::bind_rows(
  blood_df %>%
    dplyr::filter(!is.na(CTS_endotype)) %>%
    dplyr::count(framework = "Blood CTS", group = as.character(CTS_endotype), name = "n"),
  blood_df %>%
    dplyr::filter(!is.na(corrected_SRS_endotype)) %>%
    dplyr::count(framework = "Corrected SRS", group = as.character(corrected_SRS_endotype), name = "n")
)

urine_distribution <- dplyr::bind_rows(
  urine_df %>%
    dplyr::filter(!is.na(urine_CTS_like_endotype)) %>%
    dplyr::count(framework = "Urine CTS-like", group = as.character(urine_CTS_like_endotype), name = "n"),
  urine_df %>%
    dplyr::filter(!is.na(blood_CTS_endotype_by_patient)) %>%
    dplyr::count(framework = "Urine by blood CTS", group = as.character(blood_CTS_endotype_by_patient), name = "n"),
  urine_df %>%
    dplyr::filter(!is.na(corrected_blood_SRS_by_patient)) %>%
    dplyr::count(framework = "Urine by corrected blood SRS", group = as.character(corrected_blood_SRS_by_patient), name = "n")
)

blood_creatinine_long <- dplyr::bind_rows(
  blood_df %>%
    dplyr::select(patient_id, sample_id, Creatinine, group = CTS_endotype) %>%
    dplyr::mutate(framework = "Blood CTS"),
  blood_df %>%
    dplyr::select(patient_id, sample_id, Creatinine, group = corrected_SRS_endotype) %>%
    dplyr::mutate(framework = "Corrected SRS")
) %>%
  dplyr::filter(!is.na(Creatinine), !is.na(group)) %>%
  dplyr::mutate(
    group = as.character(group),
    framework = factor(framework, levels = c("Blood CTS", "Corrected SRS"))
  ) %>%
  dplyr::left_join(blood_distribution, by = c("framework", "group")) %>%
  dplyr::mutate(group_n = paste0(group, "\n(n=", n, ")"))

blood_group_order <- c(
  "CTS1\n(n=18)",
  "CTS2\n(n=5)",
  "CTS3\n(n=12)",
  "SRS1\n(n=28)",
  "SRS2\n(n=7)"
)

blood_creatinine_long <- blood_creatinine_long %>%
  dplyr::mutate(group_n = factor(group_n, levels = blood_group_order))

urine_creatinine_long <- dplyr::bind_rows(
  urine_df %>%
    dplyr::select(patient_id, sample_id, Creatinine, group = urine_CTS_like_endotype) %>%
    dplyr::mutate(framework = "Urine CTS-like"),
  urine_df %>%
    dplyr::select(patient_id, sample_id, Creatinine, group = blood_CTS_endotype_by_patient) %>%
    dplyr::mutate(framework = "Urine by blood CTS"),
  urine_df %>%
    dplyr::select(patient_id, sample_id, Creatinine, group = corrected_blood_SRS_by_patient) %>%
    dplyr::mutate(framework = "Urine by corrected blood SRS")
) %>%
  dplyr::filter(!is.na(Creatinine), !is.na(group)) %>%
  dplyr::mutate(
    group = as.character(group),
    framework = factor(
      framework,
      levels = c("Urine CTS-like", "Urine by blood CTS", "Urine by corrected blood SRS")
    )
  ) %>%
  dplyr::left_join(urine_distribution, by = c("framework", "group")) %>%
  dplyr::mutate(group_n = paste0(group, "\n(n=", n, ")"))

###############################################################################
# 6. Figure 132bA: polished blood creatinine
###############################################################################

p132bA <- ggplot2::ggplot(
  blood_creatinine_long,
  ggplot2::aes(x = group_n, y = Creatinine, fill = group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.78, linewidth = 0.45) +
  ggplot2::geom_jitter(width = 0.12, size = 1.9, alpha = 0.78, color = "black") +
  ggplot2::facet_wrap(~framework, scales = "free_x", nrow = 1) +
  ggplot2::coord_cartesian(ylim = c(0, 1200)) +
  ggplot2::labs(
    title = "Creatinine across blood molecular endotypes",
    subtitle = "BP sepsis samples; corrected SRS and validated CTS labels",
    x = NULL,
    y = "Creatinine, µmol/L"
  ) +
  theme_polished_no_legend(base_size = 13)

save_plot_all(
  p132bA,
  "132bA_polished_blood_creatinine_by_CTS_and_SRS",
  width = 12,
  height = 5.8
)

###############################################################################
# 7. Figure 132bB: polished urine creatinine
###############################################################################

p132bB <- ggplot2::ggplot(
  urine_creatinine_long,
  ggplot2::aes(x = group_n, y = Creatinine, fill = group)
) +
  ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.78, linewidth = 0.45) +
  ggplot2::geom_jitter(width = 0.12, size = 1.9, alpha = 0.78, color = "black") +
  ggplot2::facet_wrap(~framework, scales = "free_x", nrow = 1) +
  ggplot2::coord_cartesian(ylim = c(0, 1200)) +
  ggplot2::labs(
    title = "Creatinine across urine and paired blood transcriptomic strata",
    subtitle = "UP sepsis samples; urine CTS-like and paired blood-derived endotypes",
    x = NULL,
    y = "Creatinine, µmol/L"
  ) +
  theme_polished_no_legend(base_size = 13)

save_plot_all(
  p132bB,
  "132bB_polished_urine_creatinine_by_transcriptomic_strata",
  width = 13.5,
  height = 5.8
)

###############################################################################
# 8. Figure 132bC: compact event rates
###############################################################################

event_plot_df <- event_rates %>%
  dplyr::filter(
    clinical_variable %in% c("Creatinine_gt110", "Outcome", "Culture_status"),
    !is.na(rate),
    !is.na(group)
  ) %>%
  dplyr::mutate(
    clinical_label_clean = dplyr::case_when(
      clinical_variable == "Creatinine_gt110" ~ "Creatinine >110",
      clinical_variable == "Outcome" ~ "Mortality",
      clinical_variable == "Culture_status" ~ "Culture-positive",
      TRUE ~ clinical_label
    ),
    clinical_label_clean = factor(
      clinical_label_clean,
      levels = c("Creatinine >110", "Culture-positive", "Mortality")
    ),
    panel = dplyr::case_when(
      dataset == "Blood BP" & framework == "blood CTS" ~ "Blood CTS",
      dataset == "Blood BP" & framework == "corrected SRS" ~ "Corrected SRS",
      dataset == "Urine UP" & framework == "urine CTS-like" ~ "Urine CTS-like",
      dataset == "Urine UP" & framework == "blood CTS" ~ "Urine by blood CTS",
      dataset == "Urine UP" & framework == "blood corrected SRS" ~ "Urine by blood SRS",
      TRUE ~ paste(dataset, framework, sep = " | ")
    ),
    panel = factor(
      panel,
      levels = c(
        "Blood CTS",
        "Corrected SRS",
        "Urine CTS-like",
        "Urine by blood CTS",
        "Urine by blood SRS"
      )
    ),
    label = paste0(n_event, "/", n_total, "\n", round(100 * rate), "%")
  )

p132bC <- ggplot2::ggplot(
  event_plot_df,
  ggplot2::aes(x = group, y = clinical_label_clean, fill = rate)
) +
  ggplot2::geom_tile(color = "white", linewidth = 0.7) +
  ggplot2::geom_text(ggplot2::aes(label = label), size = 3.5, lineheight = 0.9) +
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
  theme_polished(base_size = 12) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
    panel.spacing = grid::unit(1.2, "lines")
  )

save_plot_all(
  p132bC,
  "132bC_polished_clinical_event_rates",
  width = 12,
  height = 8.2
)

###############################################################################
# 9. Figure 132bD: blood correlations with creatinine
###############################################################################

blood_corr_plot_df <- creatinine_correlations %>%
  dplyr::filter(material == "blood", !is.na(rho)) %>%
  dplyr::mutate(
    score_short = short_score_label(score_label),
    sig = sig_label_from_p(p_value, p_value_global_BH),
    label = paste0(fmt_rho(rho), sig)
  ) %>%
  dplyr::arrange(rho) %>%
  dplyr::mutate(
    score_short = factor(score_short, levels = score_short),
    vjust_label = ifelse(rho >= 0, -0.25, 1.25)
  )

p132bD <- ggplot2::ggplot(
  blood_corr_plot_df,
  ggplot2::aes(x = score_short, y = rho)
) +
  ggplot2::geom_col(alpha = 0.86, fill = "grey55") +
  ggplot2::geom_text(
    ggplot2::aes(label = label, vjust = vjust_label),
    size = 3.6
  ) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.35) +
  ggplot2::coord_cartesian(ylim = c(-0.65, 0.75)) +
  ggplot2::labs(
    title = "Blood biomarker correlations with creatinine",
    subtitle = "Spearman correlations; * nominal p<0.05, ** BH-adjusted p<0.05",
    x = NULL,
    y = "Spearman rho"
  ) +
  theme_polished_no_legend(base_size = 12)

save_plot_all(
  p132bD,
  "132bD_polished_blood_correlations_with_creatinine",
  width = 11.5,
  height = 5.8
)

###############################################################################
# 10. Figure 132bE: urine correlations with creatinine
###############################################################################

urine_corr_plot_df <- creatinine_correlations %>%
  dplyr::filter(material == "urine", !is.na(rho)) %>%
  dplyr::mutate(
    score_short = short_score_label(score_label),
    sig = sig_label_from_p(p_value, p_value_global_BH),
    label = paste0(fmt_rho(rho), sig)
  ) %>%
  dplyr::arrange(rho) %>%
  dplyr::mutate(
    score_short = factor(score_short, levels = score_short),
    vjust_label = ifelse(rho >= 0, -0.25, 1.25)
  )

p132bE <- ggplot2::ggplot(
  urine_corr_plot_df,
  ggplot2::aes(x = score_short, y = rho)
) +
  ggplot2::geom_col(alpha = 0.86, fill = "grey55") +
  ggplot2::geom_text(
    ggplot2::aes(label = label, vjust = vjust_label),
    size = 3.6
  ) +
  ggplot2::geom_hline(yintercept = 0, linewidth = 0.35) +
  ggplot2::coord_cartesian(ylim = c(-0.65, 0.75)) +
  ggplot2::labs(
    title = "Urine biomarker correlations with creatinine",
    subtitle = "Spearman correlations; exploratory urine marker panel",
    x = NULL,
    y = "Spearman rho"
  ) +
  theme_polished_no_legend(base_size = 12)

save_plot_all(
  p132bE,
  "132bE_polished_urine_correlations_with_creatinine",
  width = 9.5,
  height = 5.6
)

###############################################################################
# 11. Figure 132bF: blood AUC for creatinine >110
###############################################################################

blood_auc_plot_df <- auc_creatinine %>%
  dplyr::filter(material == "blood", !is.na(auc_oriented)) %>%
  dplyr::mutate(
    score_short = short_score_label(score_label)
  ) %>%
  dplyr::arrange(auc_oriented) %>%
  dplyr::mutate(
    score_short = factor(score_short, levels = score_short)
  )

p132bF <- ggplot2::ggplot(
  blood_auc_plot_df,
  ggplot2::aes(x = score_short, y = auc_oriented)
) +
  ggplot2::geom_col(alpha = 0.86, fill = "grey55") +
  ggplot2::geom_text(
    ggplot2::aes(label = fmt_auc(auc_oriented)),
    vjust = -0.25,
    size = 3.5
  ) +
  ggplot2::geom_hline(yintercept = 0.80, linetype = "dotted", linewidth = 0.45) +
  ggplot2::coord_cartesian(ylim = c(0.50, 0.95)) +
  ggplot2::labs(
    title = "Blood biomarker AUC for elevated creatinine",
    subtitle = "Internal oriented rank-based AUC for Creatinine >110 µmol/L",
    x = NULL,
    y = "Oriented AUC"
  ) +
  theme_polished_no_legend(base_size = 12)

save_plot_all(
  p132bF,
  "132bF_polished_blood_AUC_creatinine_gt110",
  width = 11.5,
  height = 5.8
)

###############################################################################
# 12. Figure 132bG: urine AUC for creatinine >110
###############################################################################

urine_auc_plot_df <- auc_creatinine %>%
  dplyr::filter(material == "urine", !is.na(auc_oriented)) %>%
  dplyr::mutate(
    score_short = short_score_label(score_label)
  ) %>%
  dplyr::arrange(auc_oriented) %>%
  dplyr::mutate(
    score_short = factor(score_short, levels = score_short)
  )

p132bG <- ggplot2::ggplot(
  urine_auc_plot_df,
  ggplot2::aes(x = score_short, y = auc_oriented)
) +
  ggplot2::geom_col(alpha = 0.86, fill = "grey55") +
  ggplot2::geom_text(
    ggplot2::aes(label = fmt_auc(auc_oriented)),
    vjust = -0.25,
    size = 3.5
  ) +
  ggplot2::geom_hline(yintercept = 0.80, linetype = "dotted", linewidth = 0.45) +
  ggplot2::coord_cartesian(ylim = c(0.50, 0.95)) +
  ggplot2::labs(
    title = "Urine biomarker AUC for elevated creatinine",
    subtitle = "Internal oriented rank-based AUC for Creatinine >110 µmol/L",
    x = NULL,
    y = "Oriented AUC"
  ) +
  theme_polished_no_legend(base_size = 12)

save_plot_all(
  p132bG,
  "132bG_polished_urine_AUC_creatinine_gt110",
  width = 9.5,
  height = 5.6
)

###############################################################################
# 13. Figure 132bH: corrected SRS vs blood CTS cross-table
###############################################################################

cross_plot_df <- cross_srs_cts %>%
  dplyr::mutate(
    corrected_SRS_endotype = as.character(corrected_SRS_endotype),
    CTS_endotype = as.character(CTS_endotype),
    n = safe_num(n)
  ) %>%
  dplyr::select(corrected_SRS_endotype, CTS_endotype, n)

cross_plot_df <- cross_plot_df %>%
  tidyr::complete(
    corrected_SRS_endotype = c("SRS1", "SRS2"),
    CTS_endotype = c("CTS1", "CTS2", "CTS3"),
    fill = list(n = 0)
  ) %>%
  dplyr::group_by(corrected_SRS_endotype) %>%
  dplyr::mutate(
    row_total = sum(n, na.rm = TRUE),
    row_fraction = ifelse(row_total > 0, n / row_total, NA_real_),
    label = paste0(n, "\n", round(100 * row_fraction), "%")
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    corrected_SRS_endotype = factor(corrected_SRS_endotype, levels = c("SRS2", "SRS1")),
    CTS_endotype = factor(CTS_endotype, levels = c("CTS1", "CTS2", "CTS3"))
  )

p132bH <- ggplot2::ggplot(
  cross_plot_df,
  ggplot2::aes(x = CTS_endotype, y = corrected_SRS_endotype, fill = n)
) +
  ggplot2::geom_tile(color = "white", linewidth = 0.8) +
  ggplot2::geom_text(ggplot2::aes(label = label), size = 5.0, lineheight = 0.9) +
  ggplot2::scale_fill_gradient(low = "grey95", high = "steelblue", na.value = "grey95") +
  ggplot2::labs(
    title = "Corrected SRS vs blood CTS",
    subtitle = "Counts and row percentages in BP sepsis samples",
    x = "Blood CTS",
    y = "Corrected SRS"
  ) +
  theme_polished_no_legend(base_size = 14) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5),
    panel.grid = ggplot2::element_blank()
  )

save_plot_all(
  p132bH,
  "132bH_polished_corrected_SRS_vs_blood_CTS_cross_table",
  width = 7.2,
  height = 5.2
)

###############################################################################
# 14. Create manuscript figure recommendation table
###############################################################################

figure_recommendation <- tibble::tibble(
  recommended_position = c(
    "Main Figure",
    "Main Figure",
    "Main Figure",
    "Main Figure",
    "Supplementary",
    "Supplementary",
    "Supplementary",
    "Supplementary"
  ),
  figure_id = c(
    "132bA",
    "132bC",
    "132bD",
    "132bF",
    "132bB",
    "132bE",
    "132bG",
    "132bH"
  ),
  file_base = c(
    "132bA_polished_blood_creatinine_by_CTS_and_SRS",
    "132bC_polished_clinical_event_rates",
    "132bD_polished_blood_correlations_with_creatinine",
    "132bF_polished_blood_AUC_creatinine_gt110",
    "132bB_polished_urine_creatinine_by_transcriptomic_strata",
    "132bE_polished_urine_correlations_with_creatinine",
    "132bG_polished_urine_AUC_creatinine_gt110",
    "132bH_polished_corrected_SRS_vs_blood_CTS_cross_table"
  ),
  rationale = c(
    "Shows that CTS1 is creatinine-enriched and SRS separation is weaker.",
    "Summarizes clinical rates across endotype frameworks.",
    "Shows strongest creatinine association for blood primary 5-gene panel and myeloid axis.",
    "Shows internal discovery-cohort performance for Creatinine >110.",
    "Supports urine CTS-like renal-dysfunction signal.",
    "Shows weak urine marker-level creatinine correlations.",
    "Shows limited urine marker-level AUC for Creatinine >110.",
    "Documents corrected SRS-to-CTS overlap."
  )
)

figure_captions <- tibble::tibble(
  figure_id = c(
    "132bA",
    "132bB",
    "132bC",
    "132bD",
    "132bE",
    "132bF",
    "132bG",
    "132bH"
  ),
  caption_en = c(
    "Creatinine levels across blood CTS and corrected SRS endotypes in BP sepsis samples. CTS1 shows enrichment for elevated creatinine compared with CTS2 and CTS3.",
    "Creatinine levels in UP sepsis samples stratified by urine CTS-like groups and paired blood-derived endotypes.",
    "Clinical event rates across molecular endotypes, including Creatinine >110 µmol/L, culture positivity, and mortality.",
    "Spearman correlations between blood biomarker-panel scores/candidate genes and creatinine. Asterisks indicate nominal or BH-adjusted significance.",
    "Spearman correlations between urine biomarker-panel scores/candidate genes and creatinine.",
    "Internal oriented rank-based AUC of blood biomarker features for Creatinine >110 µmol/L. The dotted line marks AUC=0.80.",
    "Internal oriented rank-based AUC of urine biomarker features for Creatinine >110 µmol/L. The dotted line marks AUC=0.80.",
    "Cross-table between corrected SRS and blood CTS endotypes, showing counts and row percentages."
  ),
  caption_ru = c(
    "Уровни креатинина по blood CTS и corrected SRS эндотипам в BP sepsis samples. CTS1 обогащен пациентами с повышенным креатинином.",
    "Уровни креатинина в UP sepsis samples при стратификации по urine CTS-like группам и paired blood-derived endotypes.",
    "Частоты клинических событий по молекулярным эндотипам, включая Creatinine >110 мкмоль/л, положительный посев и летальность.",
    "Корреляции Spearman между blood biomarker-panel scores/candidate genes и креатинином. Звездочки обозначают nominal или BH-adjusted significance.",
    "Корреляции Spearman между urine biomarker-panel scores/candidate genes и креатинином.",
    "Internal oriented rank-based AUC blood biomarker features для Creatinine >110 мкмоль/л. Пунктирная линия соответствует AUC=0.80.",
    "Internal oriented rank-based AUC urine biomarker features для Creatinine >110 мкмоль/л. Пунктирная линия соответствует AUC=0.80.",
    "Cross-table между corrected SRS и blood CTS эндотипами с количеством образцов и row percentages."
  )
)

###############################################################################
# 15. Updated concise results text
###############################################################################

top_blood_corr <- creatinine_correlations %>%
  dplyr::filter(material == "blood") %>%
  dplyr::arrange(p_value_global_BH, p_value, dplyr::desc(abs(rho))) %>%
  dplyr::slice_head(n = 1)

top_blood_auc <- auc_creatinine %>%
  dplyr::filter(material == "blood") %>%
  dplyr::arrange(dplyr::desc(auc_oriented)) %>%
  dplyr::slice_head(n = 1)

top_urine_auc <- auc_creatinine %>%
  dplyr::filter(material == "urine") %>%
  dplyr::arrange(dplyr::desc(auc_oriented)) %>%
  dplyr::slice_head(n = 1)

get_key <- function(item_name) {
  x <- key_numbers %>%
    dplyr::filter(item == item_name) %>%
    dplyr::pull(value)

  if (length(x) == 0) {
    return("NA")
  }

  as.character(x[1])
}

results_text_en <- c(
  "Polished clinical-context interpretation",
  "",
  paste0(
    "The corrected SRS distribution was ",
    get_key("Corrected SRS distribution"),
    ", while blood CTS stratification yielded ",
    get_key("Blood CTS distribution"),
    "."
  ),
  paste0(
    "CTS1 was enriched for elevated creatinine, with Creatinine >110 µmol/L observed in ",
    get_key("Blood CTS1 creatinine >110"),
    ", compared with ",
    get_key("Blood CTS2 creatinine >110"),
    " in CTS2 and ",
    get_key("Blood CTS3 creatinine >110"),
    " in CTS3."
  ),
  paste0(
    "The corrected SRS framework showed a weaker separation, with elevated creatinine in ",
    get_key("Corrected SRS1 creatinine >110"),
    " in SRS1 and ",
    get_key("Corrected SRS2 creatinine >110"),
    " in SRS2."
  ),
  paste0(
    "Among blood biomarker features, the strongest association with creatinine was observed for ",
    ifelse(nrow(top_blood_corr) > 0, top_blood_corr$score_label[1], "NA"),
    " (rho=",
    ifelse(nrow(top_blood_corr) > 0, fmt_rho(top_blood_corr$rho[1]), "NA"),
    ")."
  ),
  paste0(
    "For Creatinine >110 µmol/L, the top internal discovery-cohort AUC was observed for ",
    ifelse(nrow(top_blood_auc) > 0, top_blood_auc$score_label[1], "NA"),
    " (AUC=",
    ifelse(nrow(top_blood_auc) > 0, fmt_auc(top_blood_auc$auc_oriented[1]), "NA"),
    ")."
  ),
  paste0(
    "In urine, CTS-like stratification showed stronger renal-dysfunction enrichment than the selected urine marker panel: urine CTS-like CTS1 had Creatinine >110 µmol/L in ",
    get_key("Urine CTS-like CTS1 creatinine >110"),
    ", compared with ",
    get_key("Urine CTS-like CTS3 creatinine >110"),
    " in urine CTS-like CTS3."
  )
)

results_text_ru <- c(
  "Polished clinical-context interpretation",
  "",
  paste0(
    "Corrected SRS distribution составила ",
    get_key("Corrected SRS distribution"),
    ", а blood CTS stratification — ",
    get_key("Blood CTS distribution"),
    "."
  ),
  paste0(
    "CTS1 был обогащен пациентами с повышенным креатинином: Creatinine >110 мкмоль/л наблюдался у ",
    get_key("Blood CTS1 creatinine >110"),
    ", по сравнению с ",
    get_key("Blood CTS2 creatinine >110"),
    " в CTS2 и ",
    get_key("Blood CTS3 creatinine >110"),
    " в CTS3."
  ),
  paste0(
    "Corrected SRS показывал более слабое разделение: повышенный креатинин отмечался у ",
    get_key("Corrected SRS1 creatinine >110"),
    " в SRS1 и ",
    get_key("Corrected SRS2 creatinine >110"),
    " в SRS2."
  ),
  paste0(
    "Среди blood biomarker features наиболее сильная связь с креатинином наблюдалась для ",
    ifelse(nrow(top_blood_corr) > 0, top_blood_corr$score_label[1], "NA"),
    " (rho=",
    ifelse(nrow(top_blood_corr) > 0, fmt_rho(top_blood_corr$rho[1]), "NA"),
    ")."
  ),
  paste0(
    "Для Creatinine >110 мкмоль/л лучший internal discovery-cohort AUC был получен для ",
    ifelse(nrow(top_blood_auc) > 0, top_blood_auc$score_label[1], "NA"),
    " (AUC=",
    ifelse(nrow(top_blood_auc) > 0, fmt_auc(top_blood_auc$auc_oriented[1]), "NA"),
    ")."
  ),
  paste0(
    "В моче urine CTS-like stratification показывала более выраженное обогащение по renal-dysfunction signal, чем выбранная urine marker panel: в urine CTS-like CTS1 Creatinine >110 мкмоль/л наблюдался у ",
    get_key("Urine CTS-like CTS1 creatinine >110"),
    ", тогда как в urine CTS-like CTS3 — у ",
    get_key("Urine CTS-like CTS3 creatinine >110"),
    "."
  )
)

writeLines(results_text_en, file.path(text_dir, "132b_polished_results_text_EN.txt"))
writeLines(results_text_ru, file.path(text_dir, "132b_polished_results_text_RU.txt"))
writeLines(
  c(results_text_en, "", "---------------- RU ----------------", "", results_text_ru),
  file.path(text_dir, "132b_polished_results_text_EN_RU.txt")
)

###############################################################################
# 16. Export workbook and CSV tables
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
    "output_dir"
  ),
  value = c(
    "132b_polish_publication_clinical_context_figures.R",
    as.character(run_time),
    normalizePath(project_dir, winslash = "/"),
    normalizePath(in_131c_xlsx, winslash = "/"),
    normalizePath(in_132_xlsx, winslash = "/"),
    normalizePath(out_dir, winslash = "/")
  )
)

write_sheet_safe(wb, "00_run_info", run_info)
write_sheet_safe(wb, "01_figure_recommendation", figure_recommendation)
write_sheet_safe(wb, "02_figure_captions", figure_captions)
write_sheet_safe(wb, "03_key_numbers", key_numbers)
write_sheet_safe(wb, "04_interpretation_summary", interpretation_summary)
write_sheet_safe(wb, "05_blood_distribution", blood_distribution)
write_sheet_safe(wb, "06_urine_distribution", urine_distribution)
write_sheet_safe(wb, "07_blood_creatinine_plot_data", blood_creatinine_long)
write_sheet_safe(wb, "08_urine_creatinine_plot_data", urine_creatinine_long)
write_sheet_safe(wb, "09_event_rates_plot_data", event_plot_df)
write_sheet_safe(wb, "10_blood_corr_plot_data", blood_corr_plot_df)
write_sheet_safe(wb, "11_urine_corr_plot_data", urine_corr_plot_df)
write_sheet_safe(wb, "12_blood_auc_plot_data", blood_auc_plot_df)
write_sheet_safe(wb, "13_urine_auc_plot_data", urine_auc_plot_df)
write_sheet_safe(wb, "14_cross_table_plot_data", cross_plot_df)

xlsx_file <- file.path(table_dir, "132b_polished_clinical_context_figures_package.xlsx")

openxlsx::saveWorkbook(wb, xlsx_file, overwrite = TRUE)

write.csv(figure_recommendation, file.path(table_dir, "132b_figure_recommendation.csv"), row.names = FALSE)
write.csv(figure_captions, file.path(table_dir, "132b_figure_captions.csv"), row.names = FALSE)
write.csv(blood_corr_plot_df, file.path(table_dir, "132b_blood_creatinine_correlations_polished.csv"), row.names = FALSE)
write.csv(blood_auc_plot_df, file.path(table_dir, "132b_blood_AUC_creatinine_gt110_polished.csv"), row.names = FALSE)
write.csv(cross_plot_df, file.path(table_dir, "132b_cross_SRS_CTS_polished.csv"), row.names = FALSE)

###############################################################################
# 17. Export verification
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

verification_file <- file.path(table_dir, "132b_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

###############################################################################
# 18. Console summary
###############################################################################

cat("\nScript 132b completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir, winslash = "\\"), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(xlsx_file, winslash = "\\"), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "132b_figure_recommendation.csv"), winslash = "\\"), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "132b_figure_captions.csv"), winslash = "\\"), "\n", sep = "")
cat("4) ", normalizePath(file.path(text_dir, "132b_polished_results_text_EN_RU.txt"), winslash = "\\"), "\n", sep = "")
cat("5) Figures folder: ", normalizePath(fig_dir, winslash = "\\"), "\n", sep = "")
cat("6) Verification CSV: ", normalizePath(verification_file, winslash = "\\"), "\n\n", sep = "")

cat("Open first:\n")
cat("01_figure_recommendation\n")
cat("02_figure_captions\n")
cat("03_key_numbers\n")
cat("10_blood_corr_plot_data\n")
cat("12_blood_auc_plot_data\n")
cat("132b_polished_results_text_EN_RU.txt\n\n")

cat("Generated polished figures:\n")
cat("- 132bA_polished_blood_creatinine_by_CTS_and_SRS.png/pdf/tiff\n")
cat("- 132bB_polished_urine_creatinine_by_transcriptomic_strata.png/pdf/tiff\n")
cat("- 132bC_polished_clinical_event_rates.png/pdf/tiff\n")
cat("- 132bD_polished_blood_correlations_with_creatinine.png/pdf/tiff\n")
cat("- 132bE_polished_urine_correlations_with_creatinine.png/pdf/tiff\n")
cat("- 132bF_polished_blood_AUC_creatinine_gt110.png/pdf/tiff\n")
cat("- 132bG_polished_urine_AUC_creatinine_gt110.png/pdf/tiff\n")
cat("- 132bH_polished_corrected_SRS_vs_blood_CTS_cross_table.png/pdf/tiff\n\n")

cat("Recommended main figures:\n")
print(
  figure_recommendation %>%
    dplyr::filter(recommended_position == "Main Figure"),
  n = Inf
)

cat("\nDone.\n")