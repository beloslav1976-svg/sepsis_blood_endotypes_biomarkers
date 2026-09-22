############################################################
# Script 128: CTS-focused biomarker/endotype interpretation package
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Build a clean interpretation package from Script 127b outputs.
#
# Focus:
#   1) Valid CTS-focused interpretation of blood qPCR/ddPCR panels
#   2) Blood candidate genes across CTS1 / CTS2 / CTS3
#   3) Urine AGMAT-anchored panel trends across urine CTS-like groups
#   4) SRS QC warning table, without biological over-interpretation
#
# Input:
#   results/biomarker_panels_vs_endotypes_127b_STRICT/tables/
#
# Main output:
#   results/CTS_focused_biomarker_interpretation_128/
#
# Important:
#   This script does NOT treat current SRS output as final biological
#   interpretation because Script 127b showed an imbalanced SRS
#   distribution: SRS2=1, SRS3=34, SRS1=0.
############################################################

cat("Running Script 128: CTS-focused biomarker/endotype interpretation package\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)

cat("Project directory:", getwd(), "\n\n")

input_dir <- file.path("results", "biomarker_panels_vs_endotypes_127b_STRICT")
input_table_dir <- file.path(input_dir, "tables")

blood_scores_file <- file.path(input_table_dir, "127b_STRICT_blood_BP_scores_endotypes.csv")
urine_scores_file <- file.path(input_table_dir, "127b_STRICT_urine_UP_scores_endotypes.csv")
association_file  <- file.path(input_table_dir, "127b_STRICT_association_summary.csv")
coverage_file     <- file.path(input_table_dir, "127b_STRICT_coverage_check.csv")

required_files <- c(
  blood_scores_file,
  urine_scores_file,
  association_file,
  coverage_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing required 127b output files:\n",
    paste(missing_files, collapse = "\n")
  )
}

out_dir   <- file.path("results", "CTS_focused_biomarker_interpretation_128")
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

  if (sh %in% names(wb)) {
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

safe_p_text <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(x < 0.001, format(x, scientific = TRUE, digits = 3), sprintf("%.3f", x))
  )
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

############################################################
# 3. Read Script 127b outputs
############################################################

cat("Reading Script 127b outputs...\n")

blood_scores <- read_csv_safe(blood_scores_file)
urine_scores <- read_csv_safe(urine_scores_file)
association_summary <- read_csv_safe(association_file)
coverage_check <- read_csv_safe(coverage_file)

cat("Blood score table:", nrow(blood_scores), "rows x", ncol(blood_scores), "cols\n")
cat("Urine score table:", nrow(urine_scores), "rows x", ncol(urine_scores), "cols\n")
cat("Association table:", nrow(association_summary), "rows x", ncol(association_summary), "cols\n\n")

# Factor ordering
if ("CTS_endotype" %in% colnames(blood_scores)) {
  blood_scores$CTS_endotype <- factor(
    blood_scores$CTS_endotype,
    levels = c("CTS1", "CTS2", "CTS3")
  )
}

if ("SRS_endotype" %in% colnames(blood_scores)) {
  blood_scores$SRS_endotype <- factor(
    blood_scores$SRS_endotype,
    levels = c("SRS1", "SRS2", "SRS3")
  )
}

if ("urine_CTS_like_endotype" %in% colnames(urine_scores)) {
  urine_scores$urine_CTS_like_endotype <- factor(
    urine_scores$urine_CTS_like_endotype,
    levels = c("CTS1", "CTS2", "CTS3")
  )
}

if ("blood_CTS_endotype_by_patient" %in% colnames(urine_scores)) {
  urine_scores$blood_CTS_endotype_by_patient <- factor(
    urine_scores$blood_CTS_endotype_by_patient,
    levels = c("CTS1", "CTS2", "CTS3")
  )
}

if ("blood_SRS_endotype_by_patient" %in% colnames(urine_scores)) {
  urine_scores$blood_SRS_endotype_by_patient <- factor(
    urine_scores$blood_SRS_endotype_by_patient,
    levels = c("SRS1", "SRS2", "SRS3")
  )
}

############################################################
# 4. SRS QC table
############################################################

srs_distribution <- blood_scores %>%
  dplyr::count(SRS_endotype, name = "n", .drop = FALSE) %>%
  dplyr::mutate(
    endotype = as.character(SRS_endotype),
    framework = "SRS/SepstratifieR",
    fraction = n / sum(n, na.rm = TRUE)
  ) %>%
  dplyr::select(framework, endotype, n, fraction)

srs_n_total <- sum(srs_distribution$n, na.rm = TRUE)
srs_n_srs1 <- srs_distribution$n[srs_distribution$endotype == "SRS1"]
srs_n_srs2 <- srs_distribution$n[srs_distribution$endotype == "SRS2"]
srs_n_srs3 <- srs_distribution$n[srs_distribution$endotype == "SRS3"]

if (length(srs_n_srs1) == 0) srs_n_srs1 <- 0
if (length(srs_n_srs2) == 0) srs_n_srs2 <- 0
if (length(srs_n_srs3) == 0) srs_n_srs3 <- 0

srs_qc <- data.frame(
  qc_item = c(
    "SRS_total_assigned",
    "SRS1_count",
    "SRS2_count",
    "SRS3_count",
    "SRS_interpretation_status",
    "reason",
    "recommendation"
  ),
  value = c(
    as.character(srs_n_total),
    as.character(srs_n_srs1),
    as.character(srs_n_srs2),
    as.character(srs_n_srs3),
    "do_not_use_for_biological_interpretation_yet",
    paste0(
      "Current strict SRS distribution is SRS1=",
      srs_n_srs1,
      ", SRS2=",
      srs_n_srs2,
      ", SRS3=",
      srs_n_srs3,
      ". This does not match prior SepstratifieR result expected for this project."
    ),
    "Use CTS-focused interpretation now; verify SRS source/label mapping separately."
  ),
  stringsAsFactors = FALSE
)

############################################################
# 5. CTS-focused blood summaries
############################################################

blood_panel_vars <- c(
  "Blood_primary_5gene_score",
  "Blood_supporting_5gene_score",
  "Blood_myeloid_UP_axis",
  "Blood_adaptive_DOWN_axis",
  "Blood_DCAF17_anchor_score",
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

blood_cts_vars <- c(blood_panel_vars, blood_gene_vars)
blood_cts_vars <- blood_cts_vars[blood_cts_vars %in% colnames(blood_scores)]

blood_cts_group_summary <- blood_scores %>%
  dplyr::filter(!is.na(CTS_endotype)) %>%
  dplyr::select(
    sample_id,
    patient_id,
    CTS_endotype,
    dplyr::all_of(blood_cts_vars)
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(blood_cts_vars),
    names_to = "variable",
    values_to = "value"
  ) %>%
  dplyr::group_by(CTS_endotype, variable) %>%
  dplyr::summarise(
    n = sum(!is.na(value)),
    mean = mean(value, na.rm = TRUE),
    median = median(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    q1 = quantile(value, 0.25, na.rm = TRUE),
    q3 = quantile(value, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    variable_label = nice_variable(variable)
  ) %>%
  dplyr::arrange(variable, CTS_endotype)

blood_cts_associations <- association_summary %>%
  dplyr::filter(
    dataset == "Blood BP",
    framework == "CTS",
    group_col == "CTS_endotype",
    variable %in% blood_cts_vars
  ) %>%
  dplyr::mutate(
    variable_label = nice_variable(variable),
    p_text = safe_p_text(p_value),
    p_BH_text = safe_p_text(p_value_global_BH),
    interpretation_short = dplyr::case_when(
      variable %in% c(
        "Blood_primary_5gene_score",
        "Blood_supporting_5gene_score",
        "Blood_myeloid_UP_axis",
        "gene_CD177_log2RPM",
        "gene_HK3_log2RPM",
        "gene_IRAK3_log2RPM"
      ) ~ "CTS1-high myeloid/neutrophil inflammatory signal",
      variable %in% c(
        "Blood_adaptive_DOWN_axis",
        "Blood_DCAF17_anchor_score",
        "Blood_IKZF2_anchor_score",
        "gene_CARD11_log2RPM",
        "gene_DCAF17_log2RPM",
        "gene_IKZF2_log2RPM"
      ) ~ "CTS-related adaptive/lymphoid axis difference",
      TRUE ~ "CTS-associated biomarker feature"
    )
  ) %>%
  dplyr::arrange(p_value)

blood_cts_key_results <- blood_cts_associations %>%
  dplyr::select(
    variable,
    variable_label,
    n_samples,
    n_groups,
    group_sizes,
    test,
    p_value,
    p_value_global_BH,
    significance_flag,
    effect_summary,
    interpretation_short
  )

############################################################
# 6. Urine CTS-like trend summaries
############################################################

urine_vars <- c(
  "Urine_exploratory_3gene_score",
  "Urine_UP_comarker_axis",
  "Urine_AGMAT_anchor_score",
  "gene_AGMAT_log2RPM",
  "gene_CNTRL_log2RPM",
  "gene_CYBRD1_log2RPM"
)

urine_vars <- urine_vars[urine_vars %in% colnames(urine_scores)]

urine_cts_like_group_summary <- urine_scores %>%
  dplyr::filter(!is.na(urine_CTS_like_endotype)) %>%
  dplyr::select(
    sample_id,
    patient_id,
    urine_CTS_like_endotype,
    dplyr::all_of(urine_vars)
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(urine_vars),
    names_to = "variable",
    values_to = "value"
  ) %>%
  dplyr::group_by(urine_CTS_like_endotype, variable) %>%
  dplyr::summarise(
    n = sum(!is.na(value)),
    mean = mean(value, na.rm = TRUE),
    median = median(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    q1 = quantile(value, 0.25, na.rm = TRUE),
    q3 = quantile(value, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  dplyr::mutate(variable_label = nice_variable(variable)) %>%
  dplyr::arrange(variable, urine_CTS_like_endotype)

urine_cts_like_associations <- association_summary %>%
  dplyr::filter(
    dataset == "Urine UP by urine CTS-like",
    framework == "urine CTS-like",
    group_col == "urine_CTS_like_endotype",
    variable %in% urine_vars
  ) %>%
  dplyr::mutate(
    variable_label = nice_variable(variable),
    p_text = safe_p_text(p_value),
    p_BH_text = safe_p_text(p_value_global_BH),
    interpretation_short = dplyr::case_when(
      p_value < 0.05 ~ "nominal urine CTS-like association",
      p_value < 0.15 ~ "non-significant trend",
      TRUE ~ "no robust CTS-like association"
    )
  ) %>%
  dplyr::arrange(p_value)

urine_cts_like_key_results <- urine_cts_like_associations %>%
  dplyr::select(
    variable,
    variable_label,
    n_samples,
    n_groups,
    group_sizes,
    test,
    p_value,
    p_value_global_BH,
    significance_flag,
    effect_summary,
    interpretation_short
  )

############################################################
# 7. Endotype cross-tables
############################################################

cross_blood_SRS_CTS <- blood_scores %>%
  dplyr::filter(!is.na(SRS_endotype), !is.na(CTS_endotype)) %>%
  dplyr::count(SRS_endotype, CTS_endotype, name = "n") %>%
  dplyr::mutate(cross_table = "Blood SRS vs CTS") %>%
  dplyr::rename(row_endotype = SRS_endotype, col_endotype = CTS_endotype)

cross_urine_bloodCTS_urineCTS <- urine_scores %>%
  dplyr::filter(!is.na(blood_CTS_endotype_by_patient), !is.na(urine_CTS_like_endotype)) %>%
  dplyr::count(blood_CTS_endotype_by_patient, urine_CTS_like_endotype, name = "n") %>%
  dplyr::mutate(cross_table = "Urine blood CTS vs urine CTS-like") %>%
  dplyr::rename(
    row_endotype = blood_CTS_endotype_by_patient,
    col_endotype = urine_CTS_like_endotype
  )

cross_tables <- dplyr::bind_rows(
  cross_blood_SRS_CTS,
  cross_urine_bloodCTS_urineCTS
)

############################################################
# 8. Figures
############################################################

cat("Creating figures...\n")

# Figure 128A: compact blood panel scores by CTS
blood_panel_plot_vars <- c(
  "Blood_primary_5gene_score",
  "Blood_myeloid_UP_axis",
  "Blood_adaptive_DOWN_axis",
  "Blood_DCAF17_anchor_score"
)

blood_panel_plot_vars <- blood_panel_plot_vars[blood_panel_plot_vars %in% colnames(blood_scores)]

fig128A_data <- blood_scores %>%
  dplyr::filter(!is.na(CTS_endotype)) %>%
  dplyr::select(CTS_endotype, dplyr::all_of(blood_panel_plot_vars)) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(blood_panel_plot_vars),
    names_to = "variable",
    values_to = "value"
  ) %>%
  dplyr::mutate(variable_label = factor(
    nice_variable(variable),
    levels = nice_variable(blood_panel_plot_vars)
  ))

fig128A <- ggplot(fig128A_data, aes(x = CTS_endotype, y = value, fill = CTS_endotype)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.70) +
  geom_jitter(width = 0.10, size = 1.8, alpha = 0.85) +
  facet_wrap(~ variable_label, scales = "free_y", ncol = 2) +
  theme_clean(base_size = 11) +
  labs(
    title = "Blood biomarker panels across CTS endotypes",
    subtitle = "CTS1 shows the strongest myeloid/neutrophil panel activity",
    x = NULL,
    y = "Panel score",
    fill = "CTS"
  )

save_plot_all(
  fig128A,
  "128A_blood_CTS_compact_panel_scores",
  width = 10.5,
  height = 6.5,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

# Figure 128B: blood gene heatmap across CTS
blood_heatmap_genes <- c(
  "gene_CD177_log2RPM",
  "gene_HK3_log2RPM",
  "gene_IRAK3_log2RPM",
  "gene_CARD11_log2RPM",
  "gene_DCAF17_log2RPM",
  "gene_IKZF2_log2RPM"
)

blood_heatmap_genes <- blood_heatmap_genes[blood_heatmap_genes %in% colnames(blood_scores)]

zscore <- function(x) {
  s <- sd(x, na.rm = TRUE)
  if (is.na(s) || s == 0) {
    return(rep(0, length(x)))
  }
  (x - mean(x, na.rm = TRUE)) / s
}

blood_gene_z <- blood_scores %>%
  dplyr::filter(!is.na(CTS_endotype)) %>%
  dplyr::select(sample_id, CTS_endotype, dplyr::all_of(blood_heatmap_genes)) %>%
  dplyr::mutate(
    dplyr::across(
      dplyr::all_of(blood_heatmap_genes),
      zscore
    )
  ) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(blood_heatmap_genes),
    names_to = "variable",
    values_to = "z_expression"
  ) %>%
  dplyr::group_by(CTS_endotype, variable) %>%
  dplyr::summarise(
    mean_z = mean(z_expression, na.rm = TRUE),
    n = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    gene = nice_variable(variable),
    gene = factor(gene, levels = c("IRAK3", "IKZF2", "HK3", "DCAF17", "CD177", "CARD11"))
  )

fig128B <- ggplot(blood_gene_z, aes(x = CTS_endotype, y = gene, fill = mean_z)) +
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
    title = "Blood qPCR/ddPCR candidate genes across CTS endotypes",
    subtitle = "Mean z-scored log2RPM expression in BP samples",
    x = NULL,
    y = NULL,
    fill = "Mean z"
  )

save_plot_all(
  fig128B,
  "128B_blood_CTS_candidate_gene_heatmap",
  width = 8.5,
  height = 5.2,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

# Figure 128C: ranked CTS association p-values
fig128C_data <- blood_cts_key_results %>%
  dplyr::filter(!is.na(p_value_global_BH)) %>%
  dplyr::mutate(
    variable_label = factor(variable_label, levels = rev(variable_label)),
    neg_log10_BH = -log10(p_value_global_BH)
  )

fig128C <- ggplot(fig128C_data, aes(x = neg_log10_BH, y = variable_label)) +
  geom_col(width = 0.65) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "grey35") +
  theme_clean(base_size = 10) +
  labs(
    title = "CTS association strength for blood biomarker features",
    subtitle = "Dashed line indicates BH-adjusted p = 0.05",
    x = "-log10(BH-adjusted p-value)",
    y = NULL
  )

save_plot_all(
  fig128C,
  "128C_blood_CTS_association_strength",
  width = 8.5,
  height = 5.8,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

# Figure 128D: urine CTS-like trend
urine_plot_vars <- c(
  "Urine_exploratory_3gene_score",
  "Urine_UP_comarker_axis",
  "Urine_AGMAT_anchor_score",
  "gene_AGMAT_log2RPM",
  "gene_CNTRL_log2RPM",
  "gene_CYBRD1_log2RPM"
)

urine_plot_vars <- urine_plot_vars[urine_plot_vars %in% colnames(urine_scores)]

fig128D_data <- urine_scores %>%
  dplyr::filter(!is.na(urine_CTS_like_endotype)) %>%
  dplyr::select(urine_CTS_like_endotype, dplyr::all_of(urine_plot_vars)) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(urine_plot_vars),
    names_to = "variable",
    values_to = "value"
  ) %>%
  dplyr::mutate(
    variable_label = factor(
      nice_variable(variable),
      levels = nice_variable(urine_plot_vars)
    )
  )

fig128D <- ggplot(fig128D_data, aes(x = urine_CTS_like_endotype, y = value, fill = urine_CTS_like_endotype)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.70) +
  geom_jitter(width = 0.10, size = 1.8, alpha = 0.85) +
  facet_wrap(~ variable_label, scales = "free_y", ncol = 3) +
  theme_clean(base_size = 10) +
  labs(
    title = "Urine AGMAT-anchored panel across urine CTS-like groups",
    subtitle = "Exploratory trends only; no robust BH-significant urine CTS-like association",
    x = NULL,
    y = "Score / log2RPM",
    fill = "Urine CTS-like"
  )

save_plot_all(
  fig128D,
  "128D_urine_CTS_like_exploratory_trends",
  width = 11,
  height = 6.2,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

# Figure 128E: endotype cross-tables
if (nrow(cross_tables) > 0) {
  fig128E <- ggplot(cross_tables, aes(x = col_endotype, y = row_endotype, fill = n)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = n), size = 4) +
    facet_wrap(~ cross_table, scales = "free") +
    scale_fill_gradient(low = "white", high = "#2166AC") +
    theme_clean(base_size = 10) +
    labs(
      title = "Endotype cross-tables after strict source selection",
      subtitle = "Blood SRS is retained as QC only; CTS interpretation is prioritized",
      x = NULL,
      y = NULL,
      fill = "n"
    )

  save_plot_all(
    fig128E,
    "128E_strict_endotype_cross_tables_QC",
    width = 9.5,
    height = 4.8,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )
}

############################################################
# 9. Interpretation tables
############################################################

cts_interpretation_model <- data.frame(
  endotype = c("CTS1", "CTS2", "CTS3"),
  current_interpretation = c(
    "High myeloid/neutrophil inflammatory sepsis-panel state",
    "Intermediate or mixed CTS state; small group, interpret cautiously",
    "Lower myeloid panel activity with different adaptive/lymphoid pattern"
  ),
  evidence_from_script_127b = c(
    "Highest HK3, CD177, IRAK3, Blood_myeloid_UP_axis and primary/supporting panel scores",
    "Small n=5; mixed pattern across panel axes",
    "Lower CD177/HK3/IRAK3 and lower primary myeloid-oriented diagnostic panel signal"
  ),
  manuscript_use = c(
    "Main CTS-associated biomarker phenotype",
    "Describe cautiously as intermediate/small subgroup",
    "Contrasting CTS phenotype relative to CTS1"
  ),
  stringsAsFactors = FALSE
)

urine_interpretation_model <- data.frame(
  feature = c(
    "Urine exploratory 3-gene panel",
    "CNTRL/CYBRD1 co-marker axis",
    "AGMAT anchor"
  ),
  observation = c(
    "Trend toward lower score in urine CTS3 versus CTS1",
    "Trend toward lower CNTRL/CYBRD1 axis in urine CTS3",
    "No robust CTS-like association"
  ),
  statistical_status = c(
    "non-significant trend",
    "non-significant trend",
    "not significant"
  ),
  suggested_use = c(
    "Exploratory urine diagnostic panel, not CTS-defining",
    "Exploratory co-marker axis",
    "Urine single-gene anchor for diagnostic contrast, not endotype marker yet"
  ),
  stringsAsFactors = FALSE
)

recommended_reporting_table <- data.frame(
  item = c(
    "Primary conclusion",
    "Blood panel status",
    "Urine panel status",
    "SRS status",
    "Recommended figure for endotype section",
    "Recommended supplementary figure"
  ),
  recommendation = c(
    "Blood qPCR/ddPCR candidate panels are strongly CTS-endotype-informative.",
    "Use blood primary 5-gene panel and myeloid UP axis as CTS-linked host-response features.",
    "Keep AGMAT/CNTRL/CYBRD1 urine panel as exploratory; trends across urine CTS-like groups are not significant.",
    "Do not biologically interpret current SRS distribution until SRS mapping is verified.",
    "Use 128A and 128B as the core CTS biomarker interpretation figures.",
    "Use 128D and 128E as supplementary exploratory/QC figures."
  ),
  stringsAsFactors = FALSE
)

############################################################
# 10. Text report
############################################################

get_assoc_line <- function(df, variable_name) {
  row <- df %>% dplyr::filter(variable == variable_name) %>% dplyr::slice(1)

  if (nrow(row) == 0) {
    return(paste0(variable_name, ": not available"))
  }

  paste0(
    row$variable_label,
    ": p=",
    safe_p_text(row$p_value),
    ", BH=",
    safe_p_text(row$p_value_global_BH),
    "; ",
    row$effect_summary
  )
}

line_primary <- get_assoc_line(blood_cts_associations, "Blood_primary_5gene_score")
line_myeloid <- get_assoc_line(blood_cts_associations, "Blood_myeloid_UP_axis")
line_hk3     <- get_assoc_line(blood_cts_associations, "gene_HK3_log2RPM")
line_cd177   <- get_assoc_line(blood_cts_associations, "gene_CD177_log2RPM")
line_irak3   <- get_assoc_line(blood_cts_associations, "gene_IRAK3_log2RPM")

urine_line <- get_assoc_line(urine_cts_like_associations, "Urine_exploratory_3gene_score")

summary_en <- paste0(
  "Script 128 completed successfully.\n\n",
  "Main interpretation:\n",
  "The final blood qPCR/ddPCR candidate panels are strongly CTS-endotype-informative. ",
  "The strongest signal is observed for CTS1, which shows increased myeloid/neutrophil inflammatory activity and higher primary/supporting blood panel scores. ",
  "CTS3 shows lower myeloid-panel activity and a distinct adaptive/lymphoid pattern. CTS2 remains a smaller intermediate group and should be interpreted cautiously.\n\n",
  "Key CTS associations:\n",
  "- ", line_hk3, "\n",
  "- ", line_myeloid, "\n",
  "- ", line_primary, "\n",
  "- ", line_cd177, "\n",
  "- ", line_irak3, "\n\n",
  "Urine interpretation:\n",
  "The AGMAT-anchored urine panel shows exploratory, non-significant trends across urine CTS-like groups. ",
  "It should be retained as an exploratory urine diagnostic axis rather than a robust urine CTS-defining marker at this stage.\n",
  "- ", urine_line, "\n\n",
  "SRS QC:\n",
  "The current strict SRS table has complete coverage but an imbalanced distribution and does not match the earlier SepstratifieR result. ",
  "Therefore, SRS should be treated as a QC issue and not used for biological interpretation until the label source/mapping is verified.\n\n",
  "Recommended use:\n",
  "Use CTS-focused results as the main endotype-biomarker interpretation block. Keep SRS output separate as a technical QC warning."
)

summary_ru <- paste0(
  "Script 128 completed successfully.\n\n",
  "Главная интерпретация:\n",
  "Финальные blood qPCR/ddPCR candidate panels являются выраженно CTS-endotype-informative. ",
  "Наиболее сильный сигнал наблюдается для CTS1: этот эндотип характеризуется повышенной myeloid/neutrophil inflammatory activity и высокими primary/supporting blood panel scores. ",
  "CTS3 демонстрирует сниженный myeloid-panel signal и иной adaptive/lymphoid pattern. CTS2 остается малой промежуточной группой, поэтому его нужно трактовать осторожно.\n\n",
  "Ключевые CTS associations:\n",
  "- ", line_hk3, "\n",
  "- ", line_myeloid, "\n",
  "- ", line_primary, "\n",
  "- ", line_cd177, "\n",
  "- ", line_irak3, "\n\n",
  "Интерпретация мочи:\n",
  "AGMAT-anchored urine panel показывает exploratory, non-significant trends между urine CTS-like группами. ",
  "На данном этапе ее лучше сохранять как exploratory urine diagnostic axis, а не как надежный urine CTS-defining marker.\n",
  "- ", urine_line, "\n\n",
  "SRS QC:\n",
  "Текущая strict SRS таблица имеет полное покрытие, но распределение эндотипов несбалансировано и не совпадает с прежним SepstratifieR результатом. ",
  "Поэтому SRS сейчас нужно рассматривать как технический QC-вопрос, а не как основу для биологической интерпретации, пока не будет проверен источник/маппинг SRS labels.\n\n",
  "Рекомендованное использование:\n",
  "Основной endotype-biomarker interpretation block строить на CTS-focused results. SRS оставить отдельно как technical QC warning."
)

writeLines(summary_en, file.path(text_dir, "128_CTS_focused_interpretation_EN.txt"))
writeLines(summary_ru, file.path(text_dir, "128_CTS_focused_interpretation_RU.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "128_CTS_focused_interpretation_EN_RU.txt")
)

figure_caption_en <- paste0(
  "Figure. CTS-focused analysis of candidate qPCR/ddPCR biomarker panels. ",
  "Blood panel scores and candidate gene expression were compared across CTS1, CTS2 and CTS3 endotypes in BP sepsis samples. ",
  "The primary blood five-gene panel and myeloid/neutrophil axis showed the strongest activity in CTS1, whereas CTS3 showed reduced myeloid-panel activity and a distinct adaptive/lymphoid pattern. ",
  "Urine AGMAT-anchored signatures were evaluated across urine CTS-like groups and showed exploratory non-significant trends."
)

figure_caption_ru <- paste0(
  "Рисунок. CTS-focused анализ кандидатных qPCR/ddPCR biomarker panels. ",
  "Blood panel scores и экспрессия кандидатных генов сравнивались между CTS1, CTS2 и CTS3 эндотипами в BP sepsis samples. ",
  "Primary blood five-gene panel и myeloid/neutrophil axis имели максимальную активность в CTS1, тогда как CTS3 характеризовался снижением myeloid-panel activity и отличающимся adaptive/lymphoid pattern. ",
  "Urine AGMAT-anchored signatures были оценены между urine CTS-like группами и показали exploratory non-significant trends."
)

writeLines(
  paste0(
    "EN:\n",
    figure_caption_en,
    "\n\nRU:\n",
    figure_caption_ru
  ),
  file.path(text_dir, "128_figure_captions_EN_RU.txt")
)

############################################################
# 11. Export tables
############################################################

cat("Exporting tables...\n")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "input_dir",
    "output_dir",
    "blood_scores_file",
    "urine_scores_file",
    "association_file",
    "analysis_focus",
    "SRS_handling"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    input_dir,
    out_dir,
    blood_scores_file,
    urine_scores_file,
    association_file,
    "CTS-focused biomarker/endotype interpretation",
    "QC only; not used for biological interpretation in this package"
  ),
  stringsAsFactors = FALSE
)

sheets <- list(
  "00_run_info" = run_info,
  "01_recommended_reporting" = recommended_reporting_table,
  "02_CTS_interpretation_model" = cts_interpretation_model,
  "03_blood_CTS_key_results" = blood_cts_key_results,
  "04_blood_CTS_group_summary" = blood_cts_group_summary,
  "05_urine_CTS_like_key_results" = urine_cts_like_key_results,
  "06_urine_CTS_like_group_summary" = urine_cts_like_group_summary,
  "07_urine_interpretation_model" = urine_interpretation_model,
  "08_SRS_QC_warning" = srs_qc,
  "09_SRS_distribution_QC" = srs_distribution,
  "10_coverage_check_127b" = coverage_check,
  "11_endotype_cross_tables" = cross_tables,
  "12_blood_scores_input" = blood_scores,
  "13_urine_scores_input" = urine_scores,
  "14_association_summary_input" = association_summary
)

main_xlsx <- file.path(table_dir, "128_CTS_focused_biomarker_interpretation_package.xlsx")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

write.csv(
  blood_cts_key_results,
  file.path(table_dir, "128_blood_CTS_key_results.csv"),
  row.names = FALSE
)

write.csv(
  blood_cts_group_summary,
  file.path(table_dir, "128_blood_CTS_group_summary.csv"),
  row.names = FALSE
)

write.csv(
  urine_cts_like_key_results,
  file.path(table_dir, "128_urine_CTS_like_key_results.csv"),
  row.names = FALSE
)

write.csv(
  srs_qc,
  file.path(table_dir, "128_SRS_QC_warning.csv"),
  row.names = FALSE
)

write.csv(
  recommended_reporting_table,
  file.path(table_dir, "128_recommended_reporting_table.csv"),
  row.names = FALSE
)

############################################################
# 12. Verification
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

verification_file <- file.path(table_dir, "128_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

############################################################
# 13. Final console message
############################################################

cat("\nScript 128 completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "128_blood_CTS_key_results.csv")), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "128_urine_CTS_like_key_results.csv")), "\n", sep = "")
cat("4) ", normalizePath(file.path(table_dir, "128_SRS_QC_warning.csv")), "\n", sep = "")
cat("5) ", normalizePath(file.path(text_dir, "128_CTS_focused_interpretation_RU.txt")), "\n", sep = "")
cat("6) ", normalizePath(file.path(text_dir, "128_CTS_focused_interpretation_EN.txt")), "\n", sep = "")
cat("7) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("8) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nRecommended figures:\n")
cat("- 128A_blood_CTS_compact_panel_scores.png/pdf/tiff\n")
cat("- 128B_blood_CTS_candidate_gene_heatmap.png/pdf/tiff\n")
cat("- 128C_blood_CTS_association_strength.png/pdf/tiff\n")
cat("- 128D_urine_CTS_like_exploratory_trends.png/pdf/tiff\n")
cat("- 128E_strict_endotype_cross_tables_QC.png/pdf/tiff\n")

cat("\nOpen first:\n")
cat("01_recommended_reporting\n")
cat("02_CTS_interpretation_model\n")
cat("03_blood_CTS_key_results\n")
cat("05_urine_CTS_like_key_results\n")
cat("08_SRS_QC_warning\n")
cat("128_CTS_focused_interpretation_EN_RU.txt\n")

cat("\nKey interpretation:\n")
cat("Blood qPCR/ddPCR panels are CTS-endotype-informative.\n")
cat("CTS1 shows strongest myeloid/neutrophil panel activity.\n")
cat("Urine AGMAT-anchored panel remains exploratory across urine CTS-like groups.\n")
cat("SRS is retained as QC only until label mapping is verified.\n\n")

cat("Top blood CTS results:\n")
print(
  blood_cts_key_results %>%
    dplyr::select(
      variable_label,
      n_samples,
      group_sizes,
      p_value,
      p_value_global_BH,
      significance_flag,
      effect_summary,
      interpretation_short
    ) %>%
    head(12)
)

cat("\nDone.\n")