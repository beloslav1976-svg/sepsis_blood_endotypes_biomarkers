############################################################
# Script 123b: Robustness validation of DCAF17 and AGMAT
# FIXED VERSION
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Validate candidate single-gene sepsis biomarkers discovered
#   in Script 122d/122e:
#
#     Blood candidate: DCAF17
#     Urine candidate:  AGMAT
#
# Main checks:
#   1) Raw counts
#   2) log2(count + 1)
#   3) RPM and log2(RPM + 1)
#   4) Zero / low-count artifact check
#   5) AUC on several expression scales
#   6) Library-size correlation
#   7) Logistic model AUC with and without library-size adjustment
#   8) LOOCV gene-selection frequency from Script 122e workbook
#   9) Optional DEG/result search, disabled by default
#  10) Optional batch/manual metadata check, disabled by default
#
# Important fixes in 123b:
#   - run_deg_result_search <- FALSE by default
#   - safe DEG scan functions
#   - no automatic metadata/batch search by default
#   - many-to-many metadata joins prevented by distinct(sample_id)
############################################################

cat("Running Script 123b: Robustness validation of DCAF17 and AGMAT\n")
cat("Fixed version: safe DEG search, no automatic metadata search by default\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

out_dir   <- file.path("results", "candidate_marker_robustness_123b")
table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
text_dir  <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

run_date <- Sys.time()

# Main count matrix
counts_file <- "data/counts_all.csv"

# Corrected workbook from Script 122e
previous_results_file <- file.path(
  "results",
  "septicyte_custom_panel_122e_reexport",
  "tables",
  "122e_SeptiCyte_and_custom_biomarker_panel_results_REEXPORTED.xlsx"
)

# Candidate genes
blood_candidate_gene <- "DCAF17"
urine_candidate_gene  <- "AGMAT"

# SeptiCyte genes for comparison
septicyte_genes <- c("CEACAM4", "LAMP1", "PLAC8", "PLA2G7")

# IMPORTANT:
# Keep FALSE for the main run.
# DEG/result search can be run later separately if needed.
run_deg_result_search <- FALSE

# IMPORTANT:
# Automatic metadata search is disabled by default because previous run
# found duplicated sample IDs and caused many-to-many warnings.
# If you have a clean metadata file, set run_manual_metadata_batch_check <- TRUE
# and provide the file path below.
run_manual_metadata_batch_check <- FALSE

metadata_file_manual  <- NA_character_
metadata_sheet_manual <- NA_character_
metadata_sample_col   <- NA_character_

# Optional batch columns in manual metadata file.
# Example: metadata_batch_cols <- c("batch", "run", "chip")
metadata_batch_cols <- character(0)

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
load_or_stop("purrr")

cat("Packages loaded successfully.\n\n")

############################################################
# 2. Helper functions
############################################################

clean_gene_symbol <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- toupper(x)
  x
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

infer_sample_group <- function(sample_id) {
  sid <- toupper(as.character(sample_id))

  dplyr::case_when(
    stringr::str_detect(sid, "^BP") ~ "BP",
    stringr::str_detect(sid, "^BC") ~ "BC",
    stringr::str_detect(sid, "^UP") ~ "UP",
    stringr::str_detect(sid, "^UC") ~ "UC",
    TRUE ~ NA_character_
  )
}

infer_patient_id <- function(sample_id) {
  sid <- toupper(as.character(sample_id))
  stringr::str_extract(sid, "[0-9]+")
}

get_ext <- function(path) {
  tolower(tools::file_ext(path))
}

is_numeric_like <- function(x) {
  suppressWarnings(mean(!is.na(as.numeric(x))) > 0.8)
}

safe_read_table <- function(path, sheet = NA_character_, n_max = Inf) {
  ext <- get_ext(path)

  out <- NULL

  if (ext %in% c("xlsx", "xls")) {
    out <- tryCatch({
      if (!is.na(sheet) && sheet != "") {
        readxl::read_excel(path, sheet = sheet, n_max = n_max)
      } else {
        readxl::read_excel(path, n_max = n_max)
      }
    }, error = function(e) NULL)

    if (is.null(out)) {
      out <- tryCatch({
        read.delim(
          path,
          check.names = FALSE,
          nrows = ifelse(is.infinite(n_max), -1, n_max)
        )
      }, error = function(e) NULL)
    }
  }

  if (ext == "csv") {
    out <- tryCatch({
      read.csv(
        path,
        check.names = FALSE,
        nrows = ifelse(is.infinite(n_max), -1, n_max)
      )
    }, error = function(e) NULL)
  }

  if (ext %in% c("tsv", "txt")) {
    out <- tryCatch({
      read.delim(
        path,
        check.names = FALSE,
        nrows = ifelse(is.infinite(n_max), -1, n_max)
      )
    }, error = function(e) NULL)
  }

  if (is.null(out)) {
    return(NULL)
  }

  as.data.frame(out, check.names = FALSE)
}

detect_gene_column <- function(dat) {
  dat <- as.data.frame(dat, check.names = FALSE)

  if (ncol(dat) == 0) {
    return(NA_character_)
  }

  cn <- colnames(dat)

  possible_gene_cols <- c(
    "gene", "genes", "gene_symbol", "symbol", "Gene", "GeneSymbol",
    "gene_name", "Gene.name", "external_gene_name", "hgnc_symbol",
    "Geneid", "gene_id", "ID", "id", "Target.Name", "Target Name",
    "target", "Target", "Name", "name"
  )

  hit <- intersect(possible_gene_cols, cn)

  if (length(hit) > 0) {
    return(hit[1])
  }

  # Safe fallback: choose the first column only if it is non-empty
  first_col <- cn[1]

  if (length(first_col) == 0 || is.na(first_col)) {
    return(NA_character_)
  }

  first_col
}

safe_auc <- function(y_true, score, positive_label) {
  df <- data.frame(
    y = y_true,
    score = as.numeric(score)
  )

  df <- df[complete.cases(df), , drop = FALSE]

  if (nrow(df) < 3) {
    return(NA_real_)
  }

  y_bin <- ifelse(df$y == positive_label, 1, 0)

  if (length(unique(y_bin)) < 2) {
    return(NA_real_)
  }

  n_pos <- sum(y_bin == 1)
  n_neg <- sum(y_bin == 0)

  if (n_pos == 0 || n_neg == 0) {
    return(NA_real_)
  }

  ranks <- rank(df$score, ties.method = "average")

  auc <- (sum(ranks[y_bin == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)

  as.numeric(auc)
}

safe_auc_oriented <- function(y_true, score, positive_label) {
  auc_raw <- safe_auc(y_true, score, positive_label)

  if (is.na(auc_raw)) {
    return(list(
      auc_raw = NA_real_,
      auc_oriented = NA_real_,
      direction = "NA",
      score_oriented = score
    ))
  }

  if (auc_raw < 0.5) {
    return(list(
      auc_raw = auc_raw,
      auc_oriented = 1 - auc_raw,
      direction = "inverted",
      score_oriented = -score
    ))
  }

  list(
    auc_raw = auc_raw,
    auc_oriented = auc_raw,
    direction = "original",
    score_oriented = score
  )
}

safe_wilcox <- function(x, g, case_label, ctrl_label) {
  df <- data.frame(
    x = as.numeric(x),
    g = g
  )

  df <- df[complete.cases(df), , drop = FALSE]

  if (length(unique(df$g)) < 2) {
    return(NA_real_)
  }

  x_case <- df$x[df$g == case_label]
  x_ctrl <- df$x[df$g == ctrl_label]

  if (length(x_case) < 1 || length(x_ctrl) < 1) {
    return(NA_real_)
  }

  suppressWarnings(
    tryCatch(
      wilcox.test(x_case, x_ctrl)$p.value,
      error = function(e) NA_real_
    )
  )
}

safe_ttest <- function(x, g, case_label, ctrl_label) {
  df <- data.frame(
    x = as.numeric(x),
    g = g
  )

  df <- df[complete.cases(df), , drop = FALSE]

  if (length(unique(df$g)) < 2) {
    return(NA_real_)
  }

  x_case <- df$x[df$g == case_label]
  x_ctrl <- df$x[df$g == ctrl_label]

  if (length(x_case) < 2 || length(x_ctrl) < 2) {
    return(NA_real_)
  }

  suppressWarnings(
    tryCatch(
      t.test(x_case, x_ctrl)$p.value,
      error = function(e) NA_real_
    )
  )
}

safe_spearman <- function(x, y) {
  df <- data.frame(
    x = as.numeric(x),
    y = as.numeric(y)
  )

  df <- df[complete.cases(df), , drop = FALSE]

  if (nrow(df) < 4) {
    return(data.frame(rho = NA_real_, p_value = NA_real_))
  }

  out <- suppressWarnings(
    tryCatch(
      cor.test(df$x, df$y, method = "spearman"),
      error = function(e) NULL
    )
  )

  if (is.null(out)) {
    return(data.frame(rho = NA_real_, p_value = NA_real_))
  }

  data.frame(
    rho = as.numeric(out$estimate),
    p_value = out$p.value
  )
}

safe_glm_auc <- function(df, score_col, positive_label, adjust_library = FALSE) {
  df <- as.data.frame(df)

  df$y_bin <- ifelse(df$group == positive_label, 1, 0)
  df$score_x <- as.numeric(df[[score_col]])
  df$log10_library_total <- log10(as.numeric(df$library_total) + 1)

  needed_cols <- c("y_bin", "score_x", "log10_library_total")
  df <- df[complete.cases(df[, needed_cols]), , drop = FALSE]

  if (nrow(df) < 6 || length(unique(df$y_bin)) < 2) {
    return(data.frame(
      model = ifelse(adjust_library, "marker_plus_library", "marker_only"),
      auc = NA_real_,
      n = nrow(df),
      stringsAsFactors = FALSE
    ))
  }

  fit <- suppressWarnings(
    tryCatch({
      if (adjust_library) {
        glm(y_bin ~ score_x + log10_library_total, data = df, family = binomial())
      } else {
        glm(y_bin ~ score_x, data = df, family = binomial())
      }
    }, error = function(e) NULL)
  )

  if (is.null(fit)) {
    return(data.frame(
      model = ifelse(adjust_library, "marker_plus_library", "marker_only"),
      auc = NA_real_,
      n = nrow(df),
      stringsAsFactors = FALSE
    ))
  }

  prob <- suppressWarnings(
    tryCatch(
      as.numeric(fitted(fit)),
      error = function(e) rep(NA_real_, nrow(df))
    )
  )

  auc <- safe_auc(df$y_bin, prob, positive_label = 1)

  data.frame(
    model = ifelse(adjust_library, "marker_plus_library", "marker_only"),
    auc = auc,
    n = nrow(df),
    stringsAsFactors = FALSE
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
    df <- data.frame(
      value = as.character(x),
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

  for (j in seq_along(df)) {
    if (is.list(df[[j]]) && !is.data.frame(df[[j]])) {
      df[[j]] <- sapply(df[[j]], function(z) {
        if (length(z) == 0) {
          NA_character_
        } else {
          paste(as.character(z), collapse = ";")
        }
      })
    }

    if (is.factor(df[[j]])) {
      df[[j]] <- as.character(df[[j]])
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
    valign = "center"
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
    openxlsx::setColWidths(wb, sh, cols = seq_len(ncol(df)), widths = 18)
  }, silent = TRUE)

  text_cols <- which(sapply(df, function(z) {
    is.character(z) && any(nchar(z) > 30, na.rm = TRUE)
  }))

  if (length(text_cols) > 0) {
    try({
      openxlsx::setColWidths(wb, sh, cols = text_cols, widths = 35)
    }, silent = TRUE)
  }

  invisible(sh)
}

############################################################
# 3. Read and prepare count matrix
############################################################

cat("Reading count matrix:\n")
cat(counts_file, "\n\n")

if (!file.exists(counts_file)) {
  stop("Counts file not found: ", counts_file)
}

counts_raw_df <- safe_read_table(counts_file)

if (is.null(counts_raw_df)) {
  stop("Could not read counts file: ", counts_file)
}

gene_col <- detect_gene_column(counts_raw_df)

if (is.na(gene_col) || !(gene_col %in% colnames(counts_raw_df))) {
  stop("Could not detect gene column in counts file.")
}

cat("Detected gene column:", gene_col, "\n")

genes <- clean_gene_symbol(counts_raw_df[[gene_col]])

expr_df <- counts_raw_df[, setdiff(colnames(counts_raw_df), gene_col), drop = FALSE]

numeric_ok <- sapply(expr_df, is_numeric_like)
expr_df <- expr_df[, numeric_ok, drop = FALSE]

expr_df <- as.data.frame(
  lapply(expr_df, function(x) suppressWarnings(as.numeric(x))),
  check.names = FALSE
)

keep <- !is.na(genes) & genes != ""
genes <- genes[keep]
expr_df <- expr_df[keep, , drop = FALSE]

rownames(expr_df) <- genes

colnames(expr_df) <- standardize_sample_names(colnames(expr_df))
colnames(expr_df) <- make.unique(colnames(expr_df))

expr_df$gene_symbol_internal <- rownames(expr_df)

counts_mat_df <- expr_df %>%
  dplyr::group_by(gene_symbol_internal) %>%
  dplyr::summarise(
    dplyr::across(where(is.numeric), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )

rn <- counts_mat_df$gene_symbol_internal

counts_mat_df <- as.data.frame(
  counts_mat_df[, setdiff(colnames(counts_mat_df), "gene_symbol_internal"), drop = FALSE],
  check.names = FALSE
)

rownames(counts_mat_df) <- rn

counts_mat <- as.matrix(counts_mat_df)

cat("Count matrix prepared:", nrow(counts_mat), "genes x", ncol(counts_mat), "samples\n\n")

sample_meta <- data.frame(
  sample_id = colnames(counts_mat),
  group = infer_sample_group(colnames(counts_mat)),
  patient_id = infer_patient_id(colnames(counts_mat)),
  library_total = as.numeric(colSums(counts_mat, na.rm = TRUE)),
  stringsAsFactors = FALSE
)

sample_meta <- sample_meta %>%
  dplyr::filter(!is.na(group))

cat("Detected sample groups:\n")
print(table(sample_meta$group))
cat("\n")

############################################################
# 4. Optional manual metadata / batch check
############################################################

metadata_df <- data.frame()
batch_columns_used <- character(0)
batch_check_tables <- list()

if (
  isTRUE(run_manual_metadata_batch_check) &&
  !is.na(metadata_file_manual) &&
  file.exists(metadata_file_manual)
) {

  cat("Reading manual metadata file:\n")
  cat(metadata_file_manual, "\n\n")

  metadata_df <- safe_read_table(metadata_file_manual, metadata_sheet_manual)

  if (!is.null(metadata_df) && nrow(metadata_df) > 0) {

    if (is.na(metadata_sample_col) || !(metadata_sample_col %in% colnames(metadata_df))) {
      # Try to find sample column by overlap
      col_scores <- sapply(colnames(metadata_df), function(cc) {
        vals <- standardize_sample_names(metadata_df[[cc]])
        sum(vals %in% sample_meta$sample_id)
      })

      metadata_sample_col <- colnames(metadata_df)[which.max(col_scores)]
    }

    metadata_df$sample_id <- standardize_sample_names(metadata_df[[metadata_sample_col]])

    batch_columns_used <- intersect(metadata_batch_cols, colnames(metadata_df))

    if (length(batch_columns_used) > 0) {
      meta_keep <- metadata_df[, c("sample_id", batch_columns_used), drop = FALSE] %>%
        dplyr::distinct(sample_id, .keep_all = TRUE)

      sample_meta <- sample_meta %>%
        dplyr::left_join(meta_keep, by = "sample_id")

      cat("Manual metadata batch columns used:\n")
      print(batch_columns_used)
      cat("\n")
    } else {
      cat("No valid batch columns found in manual metadata.\n\n")
    }
  }

} else {
  cat("Manual metadata/batch check skipped.\n\n")
}

############################################################
# 5. Build marker expression tables
############################################################

make_marker_long <- function(counts_mat, sample_meta, genes) {
  genes <- clean_gene_symbol(genes)
  genes_present <- intersect(genes, rownames(counts_mat))

  if (length(genes_present) == 0) {
    return(data.frame())
  }

  out <- lapply(genes_present, function(gene) {
    samples <- sample_meta$sample_id
    samples <- intersect(samples, colnames(counts_mat))

    meta_sub <- sample_meta %>%
      dplyr::filter(sample_id %in% samples)

    raw_count <- as.numeric(counts_mat[gene, meta_sub$sample_id])
    library_total <- as.numeric(meta_sub$library_total)
    rpm <- raw_count / library_total * 1e6

    data.frame(
      gene = gene,
      sample_id = meta_sub$sample_id,
      group = meta_sub$group,
      patient_id = meta_sub$patient_id,
      library_total = library_total,
      raw_count = raw_count,
      log2_count = log2(raw_count + 1),
      rpm = rpm,
      log2_rpm = log2(rpm + 1),
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(out)
}

blood_samples_meta <- sample_meta %>%
  dplyr::filter(group %in% c("BP", "BC"))

urine_samples_meta <- sample_meta %>%
  dplyr::filter(group %in% c("UP", "UC"))

blood_marker_genes <- unique(c(blood_candidate_gene, septicyte_genes))
urine_marker_genes  <- unique(c(urine_candidate_gene, septicyte_genes))

blood_marker_long_all <- make_marker_long(counts_mat, blood_samples_meta, blood_marker_genes)
urine_marker_long_all  <- make_marker_long(counts_mat, urine_samples_meta, urine_marker_genes)

blood_target_long <- blood_marker_long_all %>%
  dplyr::filter(gene == clean_gene_symbol(blood_candidate_gene))

urine_target_long <- urine_marker_long_all %>%
  dplyr::filter(gene == clean_gene_symbol(urine_candidate_gene))

cat("Blood target gene rows:", nrow(blood_target_long), "\n")
cat("Urine target gene rows:", nrow(urine_target_long), "\n\n")

if (nrow(blood_target_long) == 0) {
  warning("Blood target gene DCAF17 not found in matrix.")
}

if (nrow(urine_target_long) == 0) {
  warning("Urine target gene AGMAT not found in matrix.")
}

############################################################
# 6. Marker-level statistics
############################################################

marker_assay_stats <- function(marker_long, case_label, ctrl_label, dataset_name) {
  if (nrow(marker_long) == 0) {
    return(data.frame())
  }

  assays <- c("raw_count", "log2_count", "rpm", "log2_rpm")

  out <- lapply(unique(marker_long$gene), function(gene_i) {

    df_gene <- marker_long %>%
      dplyr::filter(gene == gene_i, group %in% c(case_label, ctrl_label))

    if (nrow(df_gene) == 0) {
      return(data.frame())
    }

    raw_case <- df_gene$raw_count[df_gene$group == case_label]
    raw_ctrl <- df_gene$raw_count[df_gene$group == ctrl_label]

    lapply(assays, function(assay) {
      x <- as.numeric(df_gene[[assay]])
      g <- df_gene$group

      auc_obj <- safe_auc_oriented(g, x, positive_label = case_label)

      case_values <- x[g == case_label]
      ctrl_values <- x[g == ctrl_label]

      data.frame(
        dataset = dataset_name,
        gene = gene_i,
        assay = assay,
        n_case = sum(g == case_label),
        n_control = sum(g == ctrl_label),
        mean_case = mean(case_values, na.rm = TRUE),
        median_case = median(case_values, na.rm = TRUE),
        mean_control = mean(ctrl_values, na.rm = TRUE),
        median_control = median(ctrl_values, na.rm = TRUE),
        diff_mean_case_minus_control = mean(case_values, na.rm = TRUE) - mean(ctrl_values, na.rm = TRUE),
        detection_rate_case_gt0 = mean(raw_case > 0, na.rm = TRUE),
        detection_rate_control_gt0 = mean(raw_ctrl > 0, na.rm = TRUE),
        detection_rate_case_gt5 = mean(raw_case > 5, na.rm = TRUE),
        detection_rate_control_gt5 = mean(raw_ctrl > 5, na.rm = TRUE),
        detection_rate_case_gt10 = mean(raw_case > 10, na.rm = TRUE),
        detection_rate_control_gt10 = mean(raw_ctrl > 10, na.rm = TRUE),
        auc_raw = auc_obj$auc_raw,
        auc_oriented = auc_obj$auc_oriented,
        auc_direction = auc_obj$direction,
        p_wilcox = safe_wilcox(x, g, case_label, ctrl_label),
        p_ttest = safe_ttest(x, g, case_label, ctrl_label),
        stringsAsFactors = FALSE
      )
    }) %>%
      dplyr::bind_rows()
  }) %>%
    dplyr::bind_rows()

  if (nrow(out) > 0) {
    out$p_wilcox_BH <- p.adjust(out$p_wilcox, method = "BH")
    out$p_ttest_BH <- p.adjust(out$p_ttest, method = "BH")
  }

  out
}

blood_marker_stats <- marker_assay_stats(
  marker_long = blood_marker_long_all,
  case_label = "BP",
  ctrl_label = "BC",
  dataset_name = "Blood BP_vs_BC"
)

urine_marker_stats <- marker_assay_stats(
  marker_long = urine_marker_long_all,
  case_label = "UP",
  ctrl_label = "UC",
  dataset_name = "Urine UP_vs_UC"
)

target_marker_stats <- dplyr::bind_rows(
  blood_marker_stats %>%
    dplyr::filter(gene == clean_gene_symbol(blood_candidate_gene)),
  urine_marker_stats %>%
    dplyr::filter(gene == clean_gene_symbol(urine_candidate_gene))
)

septicyte_marker_stats <- dplyr::bind_rows(
  blood_marker_stats %>%
    dplyr::filter(gene %in% clean_gene_symbol(septicyte_genes)),
  urine_marker_stats %>%
    dplyr::filter(gene %in% clean_gene_symbol(septicyte_genes))
)

cat("Target marker stats preview:\n")
print(target_marker_stats %>% dplyr::filter(assay %in% c("log2_count", "log2_rpm")))
cat("\n")

############################################################
# 7. Library-size correlation and adjusted models
############################################################

library_correlation_stats <- function(marker_long, dataset_name) {
  if (nrow(marker_long) == 0) {
    return(data.frame())
  }

  marker_long %>%
    dplyr::group_by(gene) %>%
    dplyr::group_modify(~ {
      cor_raw <- safe_spearman(.x$raw_count, .x$library_total)
      cor_log_count <- safe_spearman(.x$log2_count, .x$library_total)
      cor_log_rpm <- safe_spearman(.x$log2_rpm, .x$library_total)

      data.frame(
        dataset = dataset_name,
        raw_count_vs_library_rho = cor_raw$rho,
        raw_count_vs_library_p = cor_raw$p_value,
        log2_count_vs_library_rho = cor_log_count$rho,
        log2_count_vs_library_p = cor_log_count$p_value,
        log2_rpm_vs_library_rho = cor_log_rpm$rho,
        log2_rpm_vs_library_p = cor_log_rpm$p_value,
        stringsAsFactors = FALSE
      )
    }) %>%
    dplyr::ungroup()
}

blood_library_cor <- library_correlation_stats(
  blood_marker_long_all,
  "Blood BP_vs_BC"
)

urine_library_cor <- library_correlation_stats(
  urine_marker_long_all,
  "Urine UP_vs_UC"
)

library_correlation_all <- dplyr::bind_rows(
  blood_library_cor,
  urine_library_cor
)

glm_auc_stats <- function(marker_long, case_label, ctrl_label, dataset_name) {
  if (nrow(marker_long) == 0) {
    return(data.frame())
  }

  genes <- unique(marker_long$gene)

  out <- lapply(genes, function(gene_i) {
    df_gene <- marker_long %>%
      dplyr::filter(gene == gene_i, group %in% c(case_label, ctrl_label))

    marker_only <- safe_glm_auc(
      df_gene,
      score_col = "log2_rpm",
      positive_label = case_label,
      adjust_library = FALSE
    )

    marker_plus_library <- safe_glm_auc(
      df_gene,
      score_col = "log2_rpm",
      positive_label = case_label,
      adjust_library = TRUE
    )

    dplyr::bind_rows(marker_only, marker_plus_library) %>%
      dplyr::mutate(
        dataset = dataset_name,
        gene = gene_i,
        assay = "log2_rpm"
      )
  })

  dplyr::bind_rows(out)
}

blood_glm_auc <- glm_auc_stats(
  blood_marker_long_all,
  case_label = "BP",
  ctrl_label = "BC",
  dataset_name = "Blood BP_vs_BC"
)

urine_glm_auc <- glm_auc_stats(
  urine_marker_long_all,
  case_label = "UP",
  ctrl_label = "UC",
  dataset_name = "Urine UP_vs_UC"
)

glm_auc_all <- dplyr::bind_rows(
  blood_glm_auc,
  urine_glm_auc
)

############################################################
# 8. Manual batch checks if provided
############################################################

if (
  isTRUE(run_manual_metadata_batch_check) &&
  length(batch_columns_used) > 0
) {

  for (batch_col in batch_columns_used) {
    if (!(batch_col %in% colnames(sample_meta))) {
      next
    }

    meta_batch <- sample_meta %>%
      dplyr::select(sample_id, dplyr::all_of(batch_col)) %>%
      dplyr::distinct(sample_id, .keep_all = TRUE)

    colnames(meta_batch)[2] <- "batch_value"

    one_batch_summary <- dplyr::bind_rows(
      blood_target_long %>%
        dplyr::left_join(meta_batch, by = "sample_id") %>%
        dplyr::mutate(dataset = "Blood BP_vs_BC", batch_column = batch_col),
      urine_target_long %>%
        dplyr::left_join(meta_batch, by = "sample_id") %>%
        dplyr::mutate(dataset = "Urine UP_vs_UC", batch_column = batch_col)
    ) %>%
      dplyr::filter(!is.na(batch_value)) %>%
      dplyr::group_by(dataset, gene, batch_column, batch_value, group) %>%
      dplyr::summarise(
        n = dplyr::n(),
        mean_log2_rpm = mean(log2_rpm, na.rm = TRUE),
        median_log2_rpm = median(log2_rpm, na.rm = TRUE),
        mean_raw_count = mean(raw_count, na.rm = TRUE),
        .groups = "drop"
      )

    batch_check_tables[[paste0("batch_summary_", batch_col)]] <- one_batch_summary
  }

} else {
  batch_check_tables[["batch_check_note"]] <- data.frame(
    note = "Manual metadata/batch check was skipped. Set run_manual_metadata_batch_check <- TRUE and provide metadata_file_manual to enable it.",
    stringsAsFactors = FALSE
  )
}

############################################################
# 9. Read previous 122e workbook for LOOCV frequencies
############################################################

prev_key_results <- data.frame()
prev_blood_freq <- data.frame()
prev_urine_freq <- data.frame()
prev_blood_final <- data.frame()
prev_urine_final <- data.frame()

if (file.exists(previous_results_file)) {
  cat("Reading previous Script 122e workbook:\n")
  cat(previous_results_file, "\n\n")

  prev_key_results <- tryCatch(
    readxl::read_excel(previous_results_file, sheet = "00_key_results") %>%
      as.data.frame(),
    error = function(e) data.frame(note = paste("Could not read 00_key_results:", e$message))
  )

  prev_blood_freq <- tryCatch(
    readxl::read_excel(previous_results_file, sheet = "12_blood_gene_frequency_LOOCV") %>%
      as.data.frame(),
    error = function(e) data.frame(note = paste("Could not read blood frequency:", e$message))
  )

  prev_urine_freq <- tryCatch(
    readxl::read_excel(previous_results_file, sheet = "18_urine_gene_frequency_LOOCV") %>%
      as.data.frame(),
    error = function(e) data.frame(note = paste("Could not read urine frequency:", e$message))
  )

  prev_blood_final <- tryCatch(
    readxl::read_excel(previous_results_file, sheet = "09_blood_panel_final_genes") %>%
      as.data.frame(),
    error = function(e) data.frame(note = paste("Could not read blood final genes:", e$message))
  )

  prev_urine_final <- tryCatch(
    readxl::read_excel(previous_results_file, sheet = "15_urine_panel_final_genes") %>%
      as.data.frame(),
    error = function(e) data.frame(note = paste("Could not read urine final genes:", e$message))
  )

} else {
  cat("Previous Script 122e workbook not found. LOOCV frequency import skipped.\n\n")
}

target_frequency_summary <- data.frame(
  dataset = c("Blood BP_vs_BC", "Urine UP_vs_UC"),
  gene = clean_gene_symbol(c(blood_candidate_gene, urine_candidate_gene)),
  loocv_gene_frequency = NA_real_,
  max_possible_frequency = c(nrow(blood_samples_meta), nrow(urine_samples_meta)),
  stringsAsFactors = FALSE
)

if (nrow(prev_blood_freq) > 0 && "gene" %in% colnames(prev_blood_freq)) {
  hit <- prev_blood_freq %>%
    dplyr::mutate(gene = clean_gene_symbol(gene)) %>%
    dplyr::filter(gene == clean_gene_symbol(blood_candidate_gene))

  if (nrow(hit) > 0 && "selection_frequency" %in% colnames(hit)) {
    target_frequency_summary$loocv_gene_frequency[1] <- as.numeric(hit$selection_frequency[1])
  }
}

if (nrow(prev_urine_freq) > 0 && "gene" %in% colnames(prev_urine_freq)) {
  hit <- prev_urine_freq %>%
    dplyr::mutate(gene = clean_gene_symbol(gene)) %>%
    dplyr::filter(gene == clean_gene_symbol(urine_candidate_gene))

  if (nrow(hit) > 0 && "selection_frequency" %in% colnames(hit)) {
    target_frequency_summary$loocv_gene_frequency[2] <- as.numeric(hit$selection_frequency[1])
  }
}

target_frequency_summary <- target_frequency_summary %>%
  dplyr::mutate(
    loocv_frequency_fraction = loocv_gene_frequency / max_possible_frequency
  )

############################################################
# 10. Optional safe DEG/result search
############################################################

find_gene_column_in_table <- function(dat) {
  dat <- as.data.frame(dat, check.names = FALSE)

  if (nrow(dat) == 0 || ncol(dat) == 0) {
    return(NA_character_)
  }

  cn <- colnames(dat)

  possible_gene_cols <- c(
    "gene", "genes", "gene_symbol", "symbol", "Gene", "GeneSymbol",
    "gene_name", "Gene.name", "external_gene_name", "hgnc_symbol",
    "Geneid", "gene_id", "ID", "id", "Target.Name", "Target Name",
    "target", "Target", "Name", "name"
  )

  hit <- intersect(possible_gene_cols, cn)

  if (length(hit) > 0) {
    return(hit[1])
  }

  # Fallback: choose character-like column with gene-like values
  scores <- sapply(cn, function(cc) {
    vals <- as.character(dat[[cc]])
    vals <- vals[!is.na(vals)]

    if (length(vals) == 0) {
      return(0)
    }

    gene_like <- mean(grepl("^[A-Za-z0-9._-]+$", vals))
    short_like <- mean(nchar(vals) <= 35)

    gene_like + short_like
  })

  if (all(is.na(scores)) || max(scores, na.rm = TRUE) <= 0) {
    return(NA_character_)
  }

  cn[which.max(scores)]
}

find_lfc_col <- function(dat) {
  cn <- colnames(dat)
  hit <- grep("log2.*fold|log2fc|logfc|lfc", cn, ignore.case = TRUE, value = TRUE)

  if (length(hit) > 0) {
    hit[1]
  } else {
    NA_character_
  }
}

find_padj_col <- function(dat) {
  cn <- colnames(dat)
  hit <- grep("padj|fdr|adj.*p|p_adj|qval|q.value", cn, ignore.case = TRUE, value = TRUE)

  if (length(hit) > 0) {
    hit[1]
  } else {
    NA_character_
  }
}

find_p_col <- function(dat) {
  cn <- colnames(dat)
  hit <- grep("^p$|pvalue|p.value|p_val|p.val", cn, ignore.case = TRUE, value = TRUE)

  if (length(hit) > 0) {
    hit[1]
  } else {
    NA_character_
  }
}

scan_one_result_table <- function(path, sheet = NA_character_, genes_of_interest) {
  dat <- safe_read_table(path, sheet = sheet)

  if (is.null(dat) || nrow(dat) == 0 || ncol(dat) < 2) {
    return(data.frame())
  }

  dat <- as.data.frame(dat, check.names = FALSE)
  dat <- dat[, colSums(!is.na(dat)) > 0, drop = FALSE]

  if (nrow(dat) == 0 || ncol(dat) < 2) {
    return(data.frame())
  }

  gene_col <- tryCatch(
    find_gene_column_in_table(dat),
    error = function(e) NA_character_
  )

  if (
    length(gene_col) == 0 ||
    is.na(gene_col) ||
    !(gene_col %in% colnames(dat))
  ) {
    return(data.frame())
  }

  gene_vec <- dat[[gene_col]]

  if (is.null(gene_vec) || length(gene_vec) != nrow(dat)) {
    return(data.frame())
  }

  gene_vec <- clean_gene_symbol(gene_vec)

  if (length(gene_vec) != nrow(dat)) {
    return(data.frame())
  }

  dat$gene_search_internal <- gene_vec

  hit <- dat %>%
    dplyr::filter(gene_search_internal %in% clean_gene_symbol(genes_of_interest))

  if (nrow(hit) == 0) {
    return(data.frame())
  }

  lfc_col <- find_lfc_col(dat)
  padj_col <- find_padj_col(dat)
  p_col <- find_p_col(dat)

  out <- data.frame(
    file = path,
    sheet = ifelse(is.na(sheet), NA_character_, sheet),
    gene = hit$gene_search_internal,
    gene_column = gene_col,
    log2FC = if (!is.na(lfc_col) && lfc_col %in% colnames(hit)) {
      suppressWarnings(as.numeric(hit[[lfc_col]]))
    } else {
      NA_real_
    },
    padj = if (!is.na(padj_col) && padj_col %in% colnames(hit)) {
      suppressWarnings(as.numeric(hit[[padj_col]]))
    } else {
      NA_real_
    },
    pvalue = if (!is.na(p_col) && p_col %in% colnames(hit)) {
      suppressWarnings(as.numeric(hit[[p_col]]))
    } else {
      NA_real_
    },
    lfc_col = lfc_col,
    padj_col = padj_col,
    p_col = p_col,
    stringsAsFactors = FALSE
  )

  out
}

deg_result_hits <- data.frame(
  note = "DEG/result search was disabled in 123b. Set run_deg_result_search <- TRUE to enable safe scanning.",
  stringsAsFactors = FALSE
)

if (isTRUE(run_deg_result_search)) {
  cat("Scanning previous result tables for DCAF17 and AGMAT...\n")

  result_files <- list.files("results", recursive = TRUE, full.names = TRUE)
  result_files <- result_files[file.exists(result_files)]
  result_files <- result_files[get_ext(result_files) %in% c("xlsx", "xls", "csv", "tsv", "txt")]

  result_files <- result_files[!stringr::str_detect(tolower(result_files), "candidate_marker_robustness_123")]
  result_files <- result_files[!stringr::str_detect(tolower(result_files), "candidate_marker_robustness_123b")]
  result_files <- result_files[!stringr::str_detect(tolower(result_files), "septicyte_custom_panel_122d")]
  result_files <- result_files[!stringr::str_detect(tolower(result_files), "septicyte_custom_panel_122e")]
  result_files <- result_files[!stringr::str_detect(tolower(result_files), "/figures/")]
  result_files <- result_files[!stringr::str_detect(tolower(result_files), "\\\\figures\\\\")]

  priority <- stringr::str_detect(
    tolower(result_files),
    "deg|deseq|result|bp|bc|up|uc|blood|urine|core|strict|batch|creatinine"
  )

  result_files <- unique(result_files[priority])

  cat("Number of result files to scan:", length(result_files), "\n")

  genes_interest <- c(blood_candidate_gene, urine_candidate_gene)

  hits <- list()

  for (i in seq_along(result_files)) {
    f <- result_files[i]

    if (i %% 25 == 0) {
      cat("Scanned", i, "/", length(result_files), "files\n")
    }

    ext <- get_ext(f)

    if (ext %in% c("xlsx", "xls")) {
      sheets <- tryCatch(readxl::excel_sheets(f), error = function(e) NA_character_)

      if (length(sheets) == 0) {
        sheets <- NA_character_
      }

      for (sh in sheets) {
        one_hit <- scan_one_result_table(f, sh, genes_interest)

        if (nrow(one_hit) > 0) {
          hits[[length(hits) + 1]] <- one_hit
        }
      }

    } else {
      one_hit <- scan_one_result_table(f, NA_character_, genes_interest)

      if (nrow(one_hit) > 0) {
        hits[[length(hits) + 1]] <- one_hit
      }
    }
  }

  if (length(hits) > 0) {
    deg_result_hits <- dplyr::bind_rows(hits) %>%
      dplyr::arrange(gene, file, sheet)
  } else {
    deg_result_hits <- data.frame(
      note = "No DCAF17/AGMAT hits found in scanned result tables.",
      stringsAsFactors = FALSE
    )
  }
}

############################################################
# 11. Main target summary
############################################################

target_summary <- target_marker_stats %>%
  dplyr::filter(assay == "log2_rpm") %>%
  dplyr::select(
    dataset,
    gene,
    assay,
    n_case,
    n_control,
    mean_case,
    mean_control,
    diff_mean_case_minus_control,
    detection_rate_case_gt0,
    detection_rate_control_gt0,
    detection_rate_case_gt5,
    detection_rate_control_gt5,
    detection_rate_case_gt10,
    detection_rate_control_gt10,
    auc_raw,
    auc_oriented,
    auc_direction,
    p_wilcox,
    p_wilcox_BH,
    p_ttest,
    p_ttest_BH
  ) %>%
  dplyr::left_join(
    target_frequency_summary,
    by = c("dataset", "gene")
  ) %>%
  dplyr::left_join(
    library_correlation_all %>%
      dplyr::select(
        dataset,
        gene,
        log2_rpm_vs_library_rho,
        log2_rpm_vs_library_p
      ),
    by = c("dataset", "gene")
  )

if (nrow(target_summary) > 0) {
  target_summary <- target_summary %>%
    dplyr::mutate(
      low_count_warning = dplyr::case_when(
        detection_rate_case_gt10 < 0.5 & detection_rate_control_gt10 < 0.5 ~ "possible_low_count_marker",
        TRUE ~ "no_major_low_count_warning"
      ),
      library_size_warning = dplyr::case_when(
        !is.na(log2_rpm_vs_library_rho) &
          abs(log2_rpm_vs_library_rho) >= 0.6 &
          log2_rpm_vs_library_p < 0.05 ~ "possible_library_size_association",
        TRUE ~ "no_major_library_size_warning"
      ),
      loocv_stability_comment = dplyr::case_when(
        !is.na(loocv_frequency_fraction) & loocv_frequency_fraction >= 0.75 ~ "high_LOOCV_selection_stability",
        !is.na(loocv_frequency_fraction) & loocv_frequency_fraction >= 0.40 ~ "moderate_LOOCV_selection_stability",
        !is.na(loocv_frequency_fraction) ~ "low_LOOCV_selection_stability",
        TRUE ~ "LOOCV_frequency_not_available"
      ),
      overall_candidate_status = dplyr::case_when(
        auc_oriented >= 0.90 &
          low_count_warning == "no_major_low_count_warning" &
          library_size_warning == "no_major_library_size_warning" &
          loocv_stability_comment %in% c("high_LOOCV_selection_stability", "moderate_LOOCV_selection_stability") ~
          "strong_exploratory_candidate",
        auc_oriented >= 0.80 ~ "promising_candidate_requires_checks",
        TRUE ~ "moderate_or_uncertain_candidate"
      )
    )
}

############################################################
# 12. Figures
############################################################

plot_marker_box <- function(df, score_col, title, filename, ylab) {
  if (nrow(df) == 0) {
    return(NULL)
  }

  p <- ggplot(df, aes(x = group, y = .data[[score_col]])) +
    geom_boxplot(outlier.shape = NA, width = 0.55) +
    geom_jitter(width = 0.12, size = 2, alpha = 0.85) +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = NULL,
      y = ylab
    )

  ggsave(filename, p, width = 6.5, height = 4.5, dpi = 300)

  p
}

plot_marker_violin <- function(df, score_col, title, filename, ylab) {
  if (nrow(df) == 0) {
    return(NULL)
  }

  p <- ggplot(df, aes(x = group, y = .data[[score_col]])) +
    geom_violin(trim = FALSE, alpha = 0.4) +
    geom_boxplot(width = 0.18, outlier.shape = NA) +
    geom_jitter(width = 0.08, size = 2, alpha = 0.85) +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = NULL,
      y = ylab
    )

  ggsave(filename, p, width = 6.5, height = 4.5, dpi = 300)

  p
}

plot_library_scatter <- function(df, title, filename) {
  if (nrow(df) == 0) {
    return(NULL)
  }

  p <- ggplot(df, aes(x = log10(library_total + 1), y = log2_rpm, shape = group)) +
    geom_point(size = 2.5, alpha = 0.85) +
    geom_smooth(method = "lm", se = FALSE) +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = "log10(total library counts + 1)",
      y = "log2(RPM + 1)"
    )

  ggsave(filename, p, width = 6.5, height = 4.5, dpi = 300)

  p
}

plot_rank_distribution <- function(df, score_col, title, filename) {
  if (nrow(df) == 0) {
    return(NULL)
  }

  df2 <- df %>%
    dplyr::mutate(
      score = .data[[score_col]],
      rank_score = rank(score, ties.method = "average")
    ) %>%
    dplyr::arrange(score)

  p <- ggplot(df2, aes(x = rank_score, y = score, shape = group)) +
    geom_point(size = 2.5, alpha = 0.85) +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = "Ranked samples",
      y = score_col
    )

  ggsave(filename, p, width = 6.5, height = 4.5, dpi = 300)

  p
}

plot_septicyte_facet <- function(df, title, filename) {
  if (nrow(df) == 0) {
    return(NULL)
  }

  p <- ggplot(df, aes(x = group, y = log2_rpm)) +
    geom_boxplot(outlier.shape = NA, width = 0.55) +
    geom_jitter(width = 0.12, size = 1.8, alpha = 0.85) +
    facet_wrap(~ gene, scales = "free_y") +
    theme_bw(base_size = 11) +
    labs(
      title = title,
      x = NULL,
      y = "log2(RPM + 1)"
    )

  ggsave(filename, p, width = 8.5, height = 5.5, dpi = 300)

  p
}

# Blood DCAF17 figures
plot_marker_box(
  blood_target_long,
  "log2_rpm",
  "Blood candidate DCAF17: BP vs BC",
  file.path(fig_dir, "123b_blood_DCAF17_log2RPM_boxplot.png"),
  "log2(RPM + 1)"
)

plot_marker_violin(
  blood_target_long,
  "log2_rpm",
  "Blood candidate DCAF17: BP vs BC",
  file.path(fig_dir, "123b_blood_DCAF17_log2RPM_violin.png"),
  "log2(RPM + 1)"
)

plot_library_scatter(
  blood_target_long,
  "DCAF17 vs library size in blood",
  file.path(fig_dir, "123b_blood_DCAF17_library_size_scatter.png")
)

plot_rank_distribution(
  blood_target_long,
  "log2_rpm",
  "DCAF17 ranked expression: blood BP vs BC",
  file.path(fig_dir, "123b_blood_DCAF17_rank_distribution.png")
)

# Urine AGMAT figures
plot_marker_box(
  urine_target_long,
  "log2_rpm",
  "Urine candidate AGMAT: UP vs UC",
  file.path(fig_dir, "123b_urine_AGMAT_log2RPM_boxplot.png"),
  "log2(RPM + 1)"
)

plot_marker_violin(
  urine_target_long,
  "log2_rpm",
  "Urine candidate AGMAT: UP vs UC",
  file.path(fig_dir, "123b_urine_AGMAT_log2RPM_violin.png"),
  "log2(RPM + 1)"
)

plot_library_scatter(
  urine_target_long,
  "AGMAT vs library size in urine",
  file.path(fig_dir, "123b_urine_AGMAT_library_size_scatter.png")
)

plot_rank_distribution(
  urine_target_long,
  "log2_rpm",
  "AGMAT ranked expression: urine UP vs UC",
  file.path(fig_dir, "123b_urine_AGMAT_rank_distribution.png")
)

# SeptiCyte gene figures
plot_septicyte_facet(
  blood_marker_long_all %>%
    dplyr::filter(gene %in% clean_gene_symbol(septicyte_genes)),
  "SeptiCyte genes in blood: BP vs BC",
  file.path(fig_dir, "123b_SeptiCyte_genes_blood_log2RPM.png")
)

plot_septicyte_facet(
  urine_marker_long_all %>%
    dplyr::filter(gene %in% clean_gene_symbol(septicyte_genes)),
  "SeptiCyte genes in urine: UP vs UC",
  file.path(fig_dir, "123b_SeptiCyte_genes_urine_log2RPM.png")
)

############################################################
# 13. Export workbook
############################################################

cat("\nExporting results workbook...\n")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "counts_file",
    "previous_results_file",
    "blood_candidate_gene",
    "urine_candidate_gene",
    "run_deg_result_search",
    "run_manual_metadata_batch_check",
    "metadata_file_manual",
    "metadata_sheet_manual",
    "metadata_sample_col",
    "metadata_batch_cols",
    "batch_columns_used"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    counts_file,
    previous_results_file,
    blood_candidate_gene,
    urine_candidate_gene,
    run_deg_result_search,
    run_manual_metadata_batch_check,
    metadata_file_manual,
    metadata_sheet_manual,
    metadata_sample_col,
    paste(metadata_batch_cols, collapse = ";"),
    paste(batch_columns_used, collapse = ";")
  ),
  stringsAsFactors = FALSE
)

sheets <- list(
  "00_run_info" = run_info,
  "01_target_summary" = target_summary,
  "02_target_marker_stats" = target_marker_stats,
  "03_septicyte_marker_stats" = septicyte_marker_stats,
  "04_blood_DCAF17_values" = blood_target_long,
  "05_urine_AGMAT_values" = urine_target_long,
  "06_blood_all_marker_values" = blood_marker_long_all,
  "07_urine_all_marker_values" = urine_marker_long_all,
  "08_library_correlation" = library_correlation_all,
  "09_glm_auc_library_adjusted" = glm_auc_all,
  "10_LOOCV_frequency_summary" = target_frequency_summary,
  "11_prev_key_results_122e" = prev_key_results,
  "12_prev_blood_LOOCV_freq" = prev_blood_freq,
  "13_prev_urine_LOOCV_freq" = prev_urine_freq,
  "14_prev_blood_final_gene" = prev_blood_final,
  "15_prev_urine_final_gene" = prev_urine_final,
  "16_DEG_result_hits" = deg_result_hits
)

if (length(batch_check_tables) > 0) {
  sheets <- c(sheets, batch_check_tables)
}

main_xlsx <- file.path(table_dir, "123b_DCAF17_AGMAT_robustness_validation_FIXED.xlsx")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

cat("Workbook exported:\n")
cat(normalizePath(main_xlsx), "\n\n")

############################################################
# 14. Verification
############################################################

cat("Verifying workbook...\n")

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

verification_file <- file.path(table_dir, "123b_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

cat("Verification table:\n")
print(verification)
cat("\n")

############################################################
# 15. Export text summaries
############################################################

target_summary_short <- target_summary %>%
  dplyr::select(
    dataset,
    gene,
    auc_oriented,
    p_wilcox,
    p_wilcox_BH,
    detection_rate_case_gt10,
    detection_rate_control_gt10,
    loocv_gene_frequency,
    max_possible_frequency,
    loocv_frequency_fraction,
    low_count_warning,
    library_size_warning,
    loocv_stability_comment,
    overall_candidate_status
  )

summary_ru <- paste0(
  "Script 123b completed successfully.\n\n",
  "Цель:\n",
  "Проверка кандидатных single-gene biomarkers DCAF17 в крови и AGMAT в моче после Script 122d/122e.\n\n",
  "Главные проверки:\n",
  "- raw counts и log2(count + 1);\n",
  "- RPM и log2(RPM + 1);\n",
  "- zero/low-count artifact;\n",
  "- AUC;\n",
  "- корреляция с library size;\n",
  "- AUC модели с поправкой на library size;\n",
  "- частота выбора гена в LOOCV;\n",
  "- DEG/result search отключен по умолчанию, чтобы не падать на старых таблицах;\n",
  "- manual batch check отключен по умолчанию.\n\n",
  "Главный файл:\n",
  normalizePath(main_xlsx), "\n\n",
  "Главная таблица для интерпретации: sheet 01_target_summary.\n\n",
  "Как трактовать:\n",
  "Если в 01_target_summary для DCAF17 и AGMAT указано no_major_low_count_warning, ",
  "no_major_library_size_warning, high или moderate LOOCV selection stability, ",
  "то эти гены можно оставить как exploratory candidate biomarkers. ",
  "Но для рукописи обязательно указать, что требуется внешняя валидация.\n"
)

summary_en <- paste0(
  "Script 123b completed successfully.\n\n",
  "Aim:\n",
  "Robustness validation of candidate single-gene biomarkers DCAF17 in blood and AGMAT in urine discovered in Script 122d/122e.\n\n",
  "Main checks:\n",
  "- raw counts and log2(count + 1);\n",
  "- RPM and log2(RPM + 1);\n",
  "- zero/low-count artifact;\n",
  "- AUC;\n",
  "- correlation with library size;\n",
  "- library-size-adjusted model AUC;\n",
  "- LOOCV gene-selection frequency;\n",
  "- DEG/result search disabled by default to avoid failures on heterogeneous old result tables;\n",
  "- manual batch check disabled by default.\n\n",
  "Main workbook:\n",
  normalizePath(main_xlsx), "\n\n",
  "Primary interpretation sheet: 01_target_summary.\n\n",
  "Interpretation:\n",
  "If 01_target_summary shows no major low-count warning, no major library-size warning, ",
  "and high or moderate LOOCV selection stability for DCAF17 and AGMAT, ",
  "these genes can be reported as exploratory candidate biomarkers, ",
  "with an explicit note that external validation is required.\n"
)

writeLines(summary_ru, file.path(text_dir, "123b_summary_RU.txt"))
writeLines(summary_en, file.path(text_dir, "123b_summary_EN.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "123b_summary_EN_RU.txt")
)

############################################################
# 16. Final console message
############################################################

cat("\nScript 123b completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(text_dir, "123b_summary_RU.txt")), "\n", sep = "")
cat("3) ", normalizePath(file.path(text_dir, "123b_summary_EN.txt")), "\n", sep = "")
cat("4) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("5) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nOpen the workbook and check first:\n")
cat("01_target_summary\n")
cat("02_target_marker_stats\n")
cat("08_library_correlation\n")
cat("09_glm_auc_library_adjusted\n")
cat("10_LOOCV_frequency_summary\n")

cat("\nTarget summary preview:\n")
print(target_summary_short)

cat("\nDone.\n")