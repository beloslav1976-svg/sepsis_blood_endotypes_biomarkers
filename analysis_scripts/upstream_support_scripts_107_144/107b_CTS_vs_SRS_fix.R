################################################################################
# Script 107b: Fix CTS labels and join CTS with SepstratifieR SRS results
# Project: Sepsis_DESeq2
# Date: 2026-07-08
#
# Purpose:
#   - Convert CTS numeric labels 1/2/3 to CTS1/CTS2/CTS3
#   - Join CTS predictions with SRS/SRSq results
#   - Build CTS x SRS cross-table
#   - Test simple clinical associations where metadata are available
#
# Input:
#   results/cts_consensus/tables/107_CTS_predictions_BP_with_metadata.xlsx
#   results/sepstratifier/publication_summary/43_SRS_by_each_sample.csv/xlsx
#
# Output:
#   results/cts_consensus/tables/107b_CTS_SRS_merged_by_sample.xlsx
#   results/cts_consensus/tables/107b_CTS_vs_SRS_cross_table.xlsx
#   results/cts_consensus/tables/107b_CTS_clinical_associations_fixed.xlsx
#   results/cts_consensus/figures/107b_CTS_vs_SRS_stacked_bar.png
#   results/cts_consensus/text/107b_CTS_SRS_results_text_EN.txt
################################################################################

cat("Running Script 107b: CTS vs SRS fix and integration\n")

# -----------------------------
# 0. Project and output folders
# -----------------------------
project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  project_dir <- getwd()
  message("Default project directory not found. Using current working directory: ", project_dir)
}

setwd(project_dir)

out_dir <- file.path("results", "cts_consensus")
out_tables <- file.path(out_dir, "tables")
out_figures <- file.path(out_dir, "figures")
out_text <- file.path(out_dir, "text")
out_logs <- file.path(out_dir, "logs")

for (d in c(out_dir, out_tables, out_figures, out_text, out_logs)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

log_file <- file.path(out_logs, "107b_CTS_vs_SRS_fix_log.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

cat("Project directory:", project_dir, "\n")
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

cat("Packages loaded.\n\n")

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

normalize_sample_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("\\s+", "", x)
  x
}

find_first_existing <- function(paths) {
  paths <- paths[file.exists(paths)]
  if (length(paths) == 0) return(NA_character_)
  paths[[1]]
}

clean_names_simple <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x
}

detect_sample_col <- function(df) {
  candidates <- c(
    "sample_id", "SampleID", "Sample_ID", "sample", "Sample",
    "id", "ID", "barcode", "Barcode", "sample_name", "Sample_name"
  )

  hit <- intersect(candidates, names(df))
  if (length(hit) > 0) return(hit[[1]])

  # fallback: first column with BP/BC-like sample values
  for (nm in names(df)) {
    vals <- as.character(df[[nm]])
    vals <- vals[!is.na(vals)]
    if (length(vals) == 0) next
    score <- mean(grepl("^(BP|BC|UP|UC)[0-9]+", vals))
    if (!is.na(score) && score > 0.5) return(nm)
  }

  stop("Could not detect sample ID column.", call. = FALSE)
}

detect_srs_col <- function(df) {
  nms <- names(df)

  exact_candidates <- c(
    "SRS", "srs",
    "SRS_class", "srs_class",
    "SRS_group", "srs_group",
    "SRS_label", "srs_label",
    "SepstratifieR_class",
    "predicted_SRS",
    "predicted_srs"
  )

  hit <- intersect(exact_candidates, nms)
  if (length(hit) > 0) return(hit[[1]])

  # Avoid SRSq columns.
  possible <- nms[
    grepl("SRS|srs|class|Class|prediction|Prediction|subtype|Subtype", nms) &
      !grepl("SRSq|srsq|score|Score|prob|Prob|coordinate|Coordinate|gene|Gene|presence|Presence", nms)
  ]

  if (length(possible) > 0) {
    # Prefer columns whose values contain SRS1/SRS2/SRS3.
    for (nm in possible) {
      vals <- as.character(df[[nm]])
      vals <- vals[!is.na(vals)]
      if (length(vals) == 0) next
      if (any(grepl("SRS", vals, ignore.case = TRUE))) return(nm)
    }

    return(possible[[1]])
  }

  stop("Could not detect SRS class column.", call. = FALSE)
}

detect_srsq_col <- function(df) {
  nms <- names(df)
  hit <- nms[grepl("^SRSq$|SRSq|srsq", nms)]
  if (length(hit) > 0) return(hit[[1]])
  return(NA_character_)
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

make_count_percent_table <- function(tab) {
  tab_df <- as.data.frame.matrix(tab)
  tab_df <- cbind(CTS = rownames(tab_df), tab_df)
  rownames(tab_df) <- NULL

  tab_prop <- prop.table(tab, margin = 1)
  tab_prop_df <- round(100 * as.data.frame.matrix(tab_prop), 1)
  tab_prop_df <- cbind(CTS = rownames(tab_prop_df), tab_prop_df)
  rownames(tab_prop_df) <- NULL

  list(counts = tab_df, row_percent = tab_prop_df)
}

# -----------------------------
# 3. Read CTS predictions
# -----------------------------
cts_file <- file.path(out_tables, "107_CTS_predictions_BP_with_metadata.xlsx")

if (!file.exists(cts_file)) {
  stop(
    "CTS file not found: ", cts_file, "\n",
    "Run Script 107 first.",
    call. = FALSE
  )
}

cts_df <- read_any_table(cts_file)
names(cts_df) <- clean_names_simple(names(cts_df))

cts_sample_col <- detect_sample_col(cts_df)

if (!"CTS" %in% names(cts_df)) {
  cts_col_candidates <- names(cts_df)[grepl("CTS|class|prediction|subtype", names(cts_df), ignore.case = TRUE)]
  cts_col_candidates <- setdiff(cts_col_candidates, cts_sample_col)

  if (length(cts_col_candidates) == 0) {
    stop("Could not detect CTS column in CTS predictions file.", call. = FALSE)
  }

  names(cts_df)[names(cts_df) == cts_col_candidates[[1]]] <- "CTS"
}

cts_df <- cts_df %>%
  dplyr::mutate(
    sample_id = normalize_sample_id(.data[[cts_sample_col]]),
    CTS_raw = as.character(CTS),
    CTS = fix_cts_label(CTS)
  )

cat("CTS table loaded:\n")
cat("Rows:", nrow(cts_df), "\n")
cat("CTS summary:\n")
print(table(cts_df$CTS, useNA = "ifany"))
cat("\n")

# -----------------------------
# 4. Read SRS results
# -----------------------------
srs_candidates <- c(
  file.path("results", "sepstratifier", "publication_summary", "43_SRS_by_each_sample.csv"),
  file.path("results", "sepstratifier", "publication_summary", "43_SRS_by_each_sample.xlsx"),
  file.path("results", "sepstratifier", "SRS_by_each_sample.xlsx"),
  file.path("results", "sepstratifier", "clinical_associations", "41_SRS_clinical_merged_table.csv"),
  file.path("results", "sepstratifier", "clinical_associations", "41_SRS_clinical_merged_table.xlsx"),
  file.path("results", "sepstratifier", "40_SepstratifieR_predictions_davenport.csv"),
  file.path("results", "sepstratifier", "40_SepstratifieR_predictions_davenport.xlsx")
)

srs_file <- find_first_existing(srs_candidates)

if (is.na(srs_file)) {
  stop(
    "No suitable SRS file found. Expected one of:\n",
    paste(srs_candidates, collapse = "\n"),
    call. = FALSE
  )
}

srs_df <- read_any_table(srs_file)
names(srs_df) <- clean_names_simple(names(srs_df))

cat("SRS file selected:\n")
cat(srs_file, "\n")
cat("SRS columns:\n")
print(names(srs_df))
cat("\n")

srs_sample_col <- detect_sample_col(srs_df)
srs_col <- detect_srs_col(srs_df)
srsq_col <- detect_srsq_col(srs_df)

cat("Detected SRS sample column:", srs_sample_col, "\n")
cat("Detected SRS class column:", srs_col, "\n")
cat("Detected SRSq column:", ifelse(is.na(srsq_col), "not found", srsq_col), "\n\n")

srs_small <- srs_df %>%
  dplyr::mutate(
    sample_id = normalize_sample_id(.data[[srs_sample_col]]),
    SRS_raw = as.character(.data[[srs_col]]),
    SRS = fix_srs_label(.data[[srs_col]])
  ) %>%
  dplyr::select(sample_id, SRS, SRS_raw, dplyr::everything())

if (!is.na(srsq_col)) {
  srs_small$SRSq <- suppressWarnings(as.numeric(srs_small[[srsq_col]]))
}

cat("SRS summary:\n")
print(table(srs_small$SRS, useNA = "ifany"))
cat("\n")

# -----------------------------
# 5. Join CTS and SRS
# -----------------------------
merged <- cts_df %>%
  dplyr::left_join(
    srs_small %>%
      dplyr::select(sample_id, SRS, SRS_raw, dplyr::any_of("SRSq")),
    by = "sample_id"
  )

cat("Merged CTS + SRS table:\n")
cat("Rows:", nrow(merged), "\n")
cat("Samples with SRS:", sum(!is.na(merged$SRS)), "\n")
cat("Samples without SRS:", sum(is.na(merged$SRS)), "\n\n")

openxlsx::write.xlsx(
  merged,
  file.path(out_tables, "107b_CTS_SRS_merged_by_sample.xlsx"),
  overwrite = TRUE
)

# -----------------------------
# 6. CTS x SRS cross-table
# -----------------------------
cts_srs_data <- merged %>%
  dplyr::filter(!is.na(CTS), !is.na(SRS))

if (nrow(cts_srs_data) > 0) {
  cts_srs_tab <- table(cts_srs_data$CTS, cts_srs_data$SRS)
  cts_srs_tables <- make_count_percent_table(cts_srs_tab)

  wb <- openxlsx::createWorkbook()

  openxlsx::addWorksheet(wb, "CTS_vs_SRS_counts")
  openxlsx::writeData(wb, "CTS_vs_SRS_counts", cts_srs_tables$counts)

  openxlsx::addWorksheet(wb, "CTS_vs_SRS_row_percent")
  openxlsx::writeData(wb, "CTS_vs_SRS_row_percent", cts_srs_tables$row_percent)

  openxlsx::addWorksheet(wb, "Merged_by_sample")
  openxlsx::writeData(wb, "Merged_by_sample", merged)

  openxlsx::saveWorkbook(
    wb,
    file.path(out_tables, "107b_CTS_vs_SRS_cross_table.xlsx"),
    overwrite = TRUE
  )

  cat("CTS x SRS count table:\n")
  print(cts_srs_tab)
  cat("\n")

  # Plot CTS vs SRS.
  p_cts_srs <- ggplot2::ggplot(
    cts_srs_data,
    ggplot2::aes(x = CTS, fill = SRS)
  ) +
    ggplot2::geom_bar(position = "fill") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = "Consensus Transcriptomic Subtypes vs SepstratifieR SRS classes",
      x = "Consensus Transcriptomic Subtype",
      y = "Proportion",
      fill = "SRS"
    )

  ggplot2::ggsave(
    file.path(out_figures, "107b_CTS_vs_SRS_stacked_bar.png"),
    p_cts_srs,
    width = 7,
    height = 5,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(out_figures, "107b_CTS_vs_SRS_stacked_bar.pdf"),
    p_cts_srs,
    width = 7,
    height = 5
  )
} else {
  cat("No overlapping CTS/SRS samples. CTS x SRS table was not created.\n\n")
}

# -----------------------------
# 7. Clinical associations
# -----------------------------
# We use all available metadata columns already present in CTS file.
# The exact clinical column names may vary, so this section is defensive.

clinical_cat_candidates <- c(
  "clinical_outcome",
  "Clinical_outcome",
  "outcome",
  "Outcome",
  "mortality_28d",
  "Mortality_28d",
  "death",
  "Death",
  "died",
  "Died",
  "discharged",
  "Discharged",
  "ivl_status",
  "IVL_status",
  "IVL",
  "ivl",
  "mechanical_ventilation",
  "Mechanical_ventilation",
  "culture_status",
  "Culture_status",
  "culture",
  "Culture",
  "blood_culture",
  "Blood_culture",
  "creatinine_group",
  "Creatinine_group",
  "aki",
  "AKI"
)

clinical_num_candidates <- c(
  "SRSq",
  "SOFA",
  "sofa",
  "APACHE",
  "APACHEII",
  "APACHE_II",
  "creatinine",
  "Creatinine",
  "creatinine_value",
  "Creatinine_value",
  "lactate",
  "Lactate",
  "lactate_mmol_l",
  "Lactate_mmol_l",
  "crp",
  "CRP",
  "crp_mg_l",
  "procalcitonin",
  "Procalcitonin",
  "procalcitonin_ng_ml",
  "wbc",
  "WBC",
  "wbc_10e9_l",
  "platelets",
  "Platelets",
  "platelets_10e9_l",
  "albumin",
  "Albumin",
  "albumin_g_l",
  "alt",
  "ALT",
  "alt_u_l",
  "ast",
  "AST",
  "ast_u_l"
)

cat_vars <- intersect(clinical_cat_candidates, names(merged))
num_vars <- intersect(clinical_num_candidates, names(merged))

assoc_rows <- list()
clinical_tables <- list()

# Categorical tests: Fisher exact test.
for (v in cat_vars) {
  tmp <- merged %>%
    dplyr::filter(!is.na(CTS)) %>%
    dplyr::mutate(var_value = as.character(.data[[v]])) %>%
    dplyr::filter(!is.na(var_value), var_value != "")

  if (nrow(tmp) == 0) next
  if (length(unique(tmp$CTS)) < 2) next
  if (length(unique(tmp$var_value)) < 2) next

  tab <- table(tmp$CTS, tmp$var_value)
  p <- tryCatch(stats::fisher.test(tab)$p.value, error = function(e) NA_real_)

  assoc_rows[[length(assoc_rows) + 1]] <- data.frame(
    variable = v,
    variable_type = "categorical",
    test = "Fisher exact test",
    p_value = p,
    n = nrow(tmp),
    stringsAsFactors = FALSE
  )

  clinical_tables[[paste0(v, "_counts")]] <- as.data.frame.matrix(tab) %>%
    tibble_like_add_rownames("CTS")
}

# Numeric tests: Kruskal-Wallis.
for (v in num_vars) {
  tmp <- merged %>%
    dplyr::filter(!is.na(CTS)) %>%
    dplyr::mutate(var_value = suppressWarnings(as.numeric(.data[[v]]))) %>%
    dplyr::filter(!is.na(var_value))

  if (nrow(tmp) == 0) next
  if (length(unique(tmp$CTS)) < 2) next

  p <- tryCatch(stats::kruskal.test(var_value ~ CTS, data = tmp)$p.value, error = function(e) NA_real_)

  assoc_rows[[length(assoc_rows) + 1]] <- data.frame(
    variable = v,
    variable_type = "numeric",
    test = "Kruskal-Wallis test",
    p_value = p,
    n = nrow(tmp),
    stringsAsFactors = FALSE
  )
}

# Helper replacement because tibble is not required.
if (exists("tibble_like_add_rownames")) {
  rm(tibble_like_add_rownames)
}

tibble_like_add_rownames <- function(df, rowname_col = "rowname") {
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  df <- cbind(setNames(data.frame(rownames(df), stringsAsFactors = FALSE), rowname_col), df)
  rownames(df) <- NULL
  df
}

assoc_df <- if (length(assoc_rows) > 0) {
  dplyr::bind_rows(assoc_rows) %>%
    dplyr::mutate(p_adj_BH = p.adjust(p_value, method = "BH")) %>%
    dplyr::arrange(p_value)
} else {
  data.frame(
    variable = character(),
    variable_type = character(),
    test = character(),
    p_value = numeric(),
    p_adj_BH = numeric(),
    n = integer(),
    stringsAsFactors = FALSE
  )
}

openxlsx::write.xlsx(
  assoc_df,
  file.path(out_tables, "107b_CTS_clinical_associations_fixed.xlsx"),
  overwrite = TRUE
)

cat("Clinical association tests completed.\n")
cat("Number of tested variables:", nrow(assoc_df), "\n")
if (nrow(assoc_df) > 0) print(assoc_df)
cat("\n")

# -----------------------------
# 8. Additional plots for major clinical variables, if present
# -----------------------------
plot_categorical_by_cts <- function(df, variable, filename_prefix) {
  if (!variable %in% names(df)) return(NULL)

  tmp <- df %>%
    dplyr::filter(!is.na(CTS)) %>%
    dplyr::mutate(var_value = as.character(.data[[variable]])) %>%
    dplyr::filter(!is.na(var_value), var_value != "")

  if (nrow(tmp) == 0) return(NULL)
  if (length(unique(tmp$var_value)) < 2) return(NULL)

  p <- ggplot2::ggplot(tmp, ggplot2::aes(x = CTS, fill = var_value)) +
    ggplot2::geom_bar(position = "fill") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = paste0("CTS distribution by ", variable),
      x = "CTS",
      y = "Proportion",
      fill = variable
    )

  ggplot2::ggsave(
    file.path(out_figures, paste0(filename_prefix, ".png")),
    p,
    width = 7,
    height = 5,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(out_figures, paste0(filename_prefix, ".pdf")),
    p,
    width = 7,
    height = 5
  )
}

plot_numeric_by_cts <- function(df, variable, filename_prefix) {
  if (!variable %in% names(df)) return(NULL)

  tmp <- df %>%
    dplyr::filter(!is.na(CTS)) %>%
    dplyr::mutate(var_value = suppressWarnings(as.numeric(.data[[variable]]))) %>%
    dplyr::filter(!is.na(var_value))

  if (nrow(tmp) == 0) return(NULL)

  p <- ggplot2::ggplot(tmp, ggplot2::aes(x = CTS, y = var_value)) +
    ggplot2::geom_boxplot(outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.15, alpha = 0.7) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = paste0(variable, " by CTS"),
      x = "CTS",
      y = variable
    )

  ggplot2::ggsave(
    file.path(out_figures, paste0(filename_prefix, ".png")),
    p,
    width = 7,
    height = 5,
    dpi = 300
  )

  ggplot2::ggsave(
    file.path(out_figures, paste0(filename_prefix, ".pdf")),
    p,
    width = 7,
    height = 5
  )
}

for (v in c("clinical_outcome", "Outcome", "mortality_28d", "IVL", "ivl_status", "culture_status", "creatinine_group")) {
  if (v %in% names(merged)) {
    plot_categorical_by_cts(
      merged,
      v,
      paste0("107b_CTS_by_", make.names(v))
    )
  }
}

for (v in c("SRSq", "SOFA", "creatinine_value", "creatinine", "lactate_mmol_l", "crp_mg_l", "procalcitonin_ng_ml", "platelets_10e9_l")) {
  if (v %in% names(merged)) {
    plot_numeric_by_cts(
      merged,
      v,
      paste0("107b_", make.names(v), "_by_CTS")
    )
  }
}

# -----------------------------
# 9. Manuscript text
# -----------------------------
cts_counts <- as.data.frame(table(merged$CTS, useNA = "ifany"))
names(cts_counts) <- c("CTS", "n")
cts_counts$percent <- round(100 * cts_counts$n / sum(cts_counts$n), 1)

cts_counts_text <- paste0(
  cts_counts$CTS, "=", cts_counts$n, " (", cts_counts$percent, "%)",
  collapse = "; "
)

srs_counts <- as.data.frame(table(merged$SRS, useNA = "ifany"))
names(srs_counts) <- c("SRS", "n")
srs_counts <- srs_counts[!is.na(srs_counts$SRS), , drop = FALSE]

if (nrow(srs_counts) > 0) {
  srs_counts$percent <- round(100 * srs_counts$n / sum(srs_counts$n), 1)
  srs_counts_text <- paste0(
    srs_counts$SRS, "=", srs_counts$n, " (", srs_counts$percent, "%)",
    collapse = "; "
  )
} else {
  srs_counts_text <- "SRS assignments were not available for overlapping samples"
}

if (exists("cts_srs_tab")) {
  cts_srs_text <- paste(capture.output(print(cts_srs_tab)), collapse = "\n")
} else {
  cts_srs_text <- "CTS x SRS cross-table was not available."
}

results_text <- paste0(
  "As an additional post hoc blood transcriptomic endotyping analysis, sepsis blood samples were classified ",
  "using the ConsensusTranscriptomicSubtype package. CTS labels were harmonized as CTS1, CTS2 and CTS3. ",
  "Among the analyzed blood sepsis samples, the CTS distribution was: ", cts_counts_text, ". ",
  "CTS assignments were then compared with SepstratifieR SRS classes. The SRS distribution among overlapping samples was: ",
  srs_counts_text, ". ",
  "The CTS x SRS cross-table was saved as Supplementary Table 107b. ",
  "This analysis was restricted to blood transcriptomes and was not extended to urine samples because both CTS and SRS frameworks were developed for blood-based transcriptomic stratification.\n\n",
  "CTS x SRS cross-table:\n",
  cts_srs_text,
  "\n"
)

writeLines(
  results_text,
  file.path(out_text, "107b_CTS_SRS_results_text_EN.txt")
)

# -----------------------------
# 10. Final output
# -----------------------------
cat("Script 107b completed successfully.\n\n")
cat("Main outputs:\n")
cat("1) ", file.path(out_tables, "107b_CTS_SRS_merged_by_sample.xlsx"), "\n", sep = "")
cat("2) ", file.path(out_tables, "107b_CTS_vs_SRS_cross_table.xlsx"), "\n", sep = "")
cat("3) ", file.path(out_tables, "107b_CTS_clinical_associations_fixed.xlsx"), "\n", sep = "")
cat("4) ", file.path(out_figures, "107b_CTS_vs_SRS_stacked_bar.png"), "\n", sep = "")
cat("5) ", file.path(out_text, "107b_CTS_SRS_results_text_EN.txt"), "\n", sep = "")