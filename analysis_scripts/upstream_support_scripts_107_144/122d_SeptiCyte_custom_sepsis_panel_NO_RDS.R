############################################################
# Script 122d: SeptiCyte genes + custom sepsis biomarker panel
# NO_RDS version
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   1) Check SeptiCyte genes in BP/BC and UP/UC transcriptomes
#   2) Compute SeptiCyte-like score
#   3) Build compact study-specific blood and urine biomarker panels
#   4) Export tables, scores, candidate genes, LOOCV results and plots
#
# Important fix in 122d:
#   .rds files are fully excluded from automatic input search.
#   This prevents errors when RDS contains S4 objects:
#   DESeqDataSet / DESeqTransform / SummarizedExperiment.
#
# SeptiCyte genes:
#   CEACAM4, LAMP1, PLAC8, PLA2G7
#
# Main comparisons:
#   Blood: BP vs BC
#   Urine: UP vs UC
############################################################

cat("Running Script 122d: SeptiCyte genes + custom sepsis biomarker panel\n")
cat("NO_RDS version: .rds files are excluded from input search\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

out_dir   <- file.path("results", "septicyte_custom_panel_122d")
table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
text_dir  <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

run_date <- Sys.time()

# ==========================================================
# MANUAL INPUT OVERRIDE
# ==========================================================
# Usually keep as NA.
# If automatic detection chooses the wrong file, paste exact
# expression matrix paths here.
#
# Expected matrix format:
#   first column = gene symbol / gene id
#   other columns = samples, e.g. BP1, BP2, BC1, UP1, UC1
#
# Example:
# blood_expr_file_manual <- "results/xxx/blood_normalized_counts.xlsx"
# blood_expr_sheet_manual <- "Sheet1"
#
# urine_expr_file_manual <- "results/xxx/urine_normalized_counts.xlsx"
# urine_expr_sheet_manual <- "Sheet1"
# ==========================================================

blood_expr_file_manual  <- NA_character_
blood_expr_sheet_manual <- NA_character_

urine_expr_file_manual  <- NA_character_
urine_expr_sheet_manual <- NA_character_

# TRUE = better for manuscript, but slower.
# FALSE = faster exploratory run.
run_nested_loocv <- TRUE

# Panel size
max_panel_genes <- 8

# Candidate thresholds
candidate_min_abs_log2fc <- 0.5
candidate_min_auc        <- 0.70
candidate_top_n_final    <- 150
candidate_top_n_loocv    <- 80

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
# 2. Helper functions: names and sample metadata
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

count_group_columns <- function(cols, wanted_groups = c("BP", "BC")) {
  cols2 <- standardize_sample_names(cols)
  groups <- infer_sample_group(cols2)
  sum(!is.na(groups) & groups %in% wanted_groups)
}

############################################################
# 3. Robust table reading
############################################################

get_ext <- function(path) {
  tolower(tools::file_ext(path))
}

safe_read_table <- function(path, sheet = NA_character_) {
  ext <- get_ext(path)

  # IMPORTANT:
  # No RDS support here.
  # RDS may contain S4 objects from DESeq2/SummarizedExperiment.

  out <- NULL

  if (ext %in% c("xlsx", "xls")) {
    out <- tryCatch({
      if (!is.na(sheet) && sheet != "") {
        readxl::read_excel(path, sheet = sheet)
      } else {
        readxl::read_excel(path)
      }
    }, error = function(e) NULL)

    # Some Ion/Torrent *.xls files may be tab-delimited text.
    if (is.null(out)) {
      out <- tryCatch({
        read.delim(path, check.names = FALSE)
      }, error = function(e) NULL)
    }
  }

  if (ext == "csv") {
    out <- tryCatch({
      read.csv(path, check.names = FALSE)
    }, error = function(e) NULL)
  }

  if (ext %in% c("tsv", "txt")) {
    out <- tryCatch({
      read.delim(path, check.names = FALSE)
    }, error = function(e) NULL)
  }

  if (is.null(out)) {
    return(NULL)
  }

  out <- as.data.frame(out, check.names = FALSE)
  out
}

detect_gene_column <- function(dat) {
  dat <- as.data.frame(dat, check.names = FALSE)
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

  cn[1]
}

is_numeric_like <- function(x) {
  suppressWarnings(mean(!is.na(as.numeric(x))) > 0.8)
}

score_candidate_matrix <- function(dat, wanted_groups = c("BP", "BC")) {
  if (is.null(dat)) {
    return(data.frame(
      valid = FALSE,
      n_rows = 0,
      n_cols = 0,
      gene_col = NA_character_,
      numeric_cols = 0,
      wanted_group_cols = 0,
      result_like_cols = 0,
      score = -999,
      stringsAsFactors = FALSE
    ))
  }

  dat <- as.data.frame(dat, check.names = FALSE)

  dat <- dat[, colSums(!is.na(dat)) > 0, drop = FALSE]
  dat <- dat[rowSums(!is.na(dat)) > 0, , drop = FALSE]

  if (nrow(dat) < 50 || ncol(dat) < 3) {
    return(data.frame(
      valid = FALSE,
      n_rows = nrow(dat),
      n_cols = ncol(dat),
      gene_col = NA_character_,
      numeric_cols = 0,
      wanted_group_cols = 0,
      result_like_cols = 0,
      score = -100,
      stringsAsFactors = FALSE
    ))
  }

  gene_col <- detect_gene_column(dat)
  expr_cols <- setdiff(colnames(dat), gene_col)

  numeric_cols <- sum(sapply(dat[, expr_cols, drop = FALSE], is_numeric_like))
  wanted_group_cols <- count_group_columns(expr_cols, wanted_groups)

  result_like_terms <- tolower(c(
    "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
    "logFC", "FDR", "P.Value", "adj.P.Val", "AUC", "rho", "p_adj",
    "NES", "ES", "rank", "pathway", "term"
  ))

  result_like_cols <- sum(tolower(colnames(dat)) %in% result_like_terms)

  score <-
    wanted_group_cols * 20 +
    numeric_cols * 2 +
    min(nrow(dat), 30000) / 1000 -
    result_like_cols * 30

  valid <- nrow(dat) >= 100 &&
    numeric_cols >= 2 &&
    wanted_group_cols >= 2 &&
    result_like_cols < 4

  data.frame(
    valid = valid,
    n_rows = nrow(dat),
    n_cols = ncol(dat),
    gene_col = gene_col,
    numeric_cols = numeric_cols,
    wanted_group_cols = wanted_group_cols,
    result_like_cols = result_like_cols,
    score = score,
    stringsAsFactors = FALSE
  )
}

list_candidate_files <- function() {
  roots <- c("results", "data", "tables")
  roots <- roots[dir.exists(roots)]

  if (length(roots) == 0) {
    roots <- "."
  }

  files <- unlist(lapply(roots, function(r) {
    list.files(r, recursive = TRUE, full.names = TRUE)
  }))

  files <- unique(files[file.exists(files)])

  # IMPORTANT:
  # Do NOT include .rds here.
  # RDS files may contain S4 objects such as DESeqDataSet,
  # DESeqTransform, SummarizedExperiment, etc.
  keep_ext <- get_ext(files) %in% c("xlsx", "xls", "csv", "tsv", "txt")
  files <- files[keep_ext]

  files <- files[!stringr::str_detect(tolower(files), "septicyte_custom_panel_122")]
  files <- files[!stringr::str_detect(tolower(files), "/figures/")]
  files <- files[!stringr::str_detect(tolower(files), "\\\\figures\\\\")]

  files
}

evaluate_one_file <- function(path, wanted_groups = c("BP", "BC")) {
  ext <- get_ext(path)

  if (ext %in% c("xlsx", "xls")) {
    sheets <- tryCatch(readxl::excel_sheets(path), error = function(e) character(0))

    if (length(sheets) == 0) {
      dat <- safe_read_table(path, sheet = NA_character_)
      sc <- score_candidate_matrix(dat, wanted_groups = wanted_groups)
      return(cbind(file = path, sheet = NA_character_, sc, stringsAsFactors = FALSE))
    }

    out <- lapply(sheets, function(sh) {
      dat <- safe_read_table(path, sheet = sh)
      sc <- score_candidate_matrix(dat, wanted_groups = wanted_groups)
      cbind(file = path, sheet = sh, sc, stringsAsFactors = FALSE)
    })

    dplyr::bind_rows(out)

  } else {
    dat <- safe_read_table(path, sheet = NA_character_)
    sc <- score_candidate_matrix(dat, wanted_groups = wanted_groups)
    cbind(file = path, sheet = NA_character_, sc, stringsAsFactors = FALSE)
  }
}

find_expression_matrix <- function(label, wanted_groups = c("BP", "BC")) {
  cat("Searching expression matrix for", label, "...\n")

  files <- list_candidate_files()

  if (length(files) == 0) {
    stop("No candidate files found in results/data/tables.")
  }

  all_eval <- lapply(files, function(f) {
    evaluate_one_file(f, wanted_groups = wanted_groups)
  }) %>%
    dplyr::bind_rows() %>%
    dplyr::arrange(dplyr::desc(valid), dplyr::desc(score), dplyr::desc(wanted_group_cols))

  diag_file <- file.path(table_dir, paste0("122d_input_candidates_", label, ".xlsx"))
  openxlsx::write.xlsx(all_eval, diag_file, overwrite = TRUE)

  cat("Candidate diagnostics exported:\n")
  cat(diag_file, "\n")

  valid_eval <- all_eval %>%
    dplyr::filter(valid == TRUE)

  if (nrow(valid_eval) == 0) {
    cat("\nTop candidate files:\n")
    print(head(all_eval, 10))
    stop(
      "No valid expression matrix found for ", label, ".\n",
      "Open the candidate diagnostics file and set manual file path at the top of the script."
    )
  }

  best <- valid_eval[1, , drop = FALSE]

  cat("Selected file:", best$file, "\n")
  cat("Selected sheet:", best$sheet, "\n")
  cat("Rows:", best$n_rows, "Cols:", best$n_cols, "\n")
  cat("Gene column:", best$gene_col, "\n")
  cat("Wanted group columns:", best$wanted_group_cols, "\n\n")

  best
}

make_expression_matrix <- function(dat) {
  dat <- as.data.frame(dat, check.names = FALSE)

  dat <- dat[, colSums(!is.na(dat)) > 0, drop = FALSE]
  dat <- dat[rowSums(!is.na(dat)) > 0, , drop = FALSE]

  colnames(dat) <- make.unique(colnames(dat))

  gene_col <- detect_gene_column(dat)
  genes <- dat[[gene_col]]

  genes <- clean_gene_symbol(genes)

  expr <- dat[, setdiff(colnames(dat), gene_col), drop = FALSE]

  numeric_ok <- sapply(expr, is_numeric_like)
  expr <- expr[, numeric_ok, drop = FALSE]

  if (ncol(expr) < 2) {
    stop(
      "Expression matrix has fewer than 2 numeric columns.\n",
      "Detected gene column: ", gene_col, "\n",
      "Available columns: ", paste(colnames(dat)[1:min(30, ncol(dat))], collapse = ", ")
    )
  }

  expr <- as.data.frame(
    lapply(expr, function(x) suppressWarnings(as.numeric(x))),
    check.names = FALSE
  )

  if (length(genes) != nrow(expr)) {
    stop(
      "Gene vector length does not match expression matrix rows.\n",
      "Gene vector length: ", length(genes), "\n",
      "Expression rows: ", nrow(expr), "\n",
      "Detected gene column: ", gene_col
    )
  }

  keep <- !is.na(genes) & genes != ""
  genes <- genes[keep]
  expr <- expr[keep, , drop = FALSE]

  rownames(expr) <- genes

  colnames(expr) <- standardize_sample_names(colnames(expr))
  colnames(expr) <- make.unique(colnames(expr))

  expr$gene_symbol_internal <- rownames(expr)

  expr2 <- expr %>%
    dplyr::group_by(gene_symbol_internal) %>%
    dplyr::summarise(
      dplyr::across(where(is.numeric), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    )

  rn <- expr2$gene_symbol_internal

  expr2 <- as.data.frame(
    expr2[, setdiff(colnames(expr2), "gene_symbol_internal"), drop = FALSE],
    check.names = FALSE
  )

  rownames(expr2) <- rn

  as.matrix(expr2)
}

auto_log2_transform <- function(mat) {
  mat <- as.matrix(mat)
  q95 <- suppressWarnings(quantile(mat, 0.95, na.rm = TRUE))

  if (is.finite(q95) && q95 > 50) {
    cat("Values look like counts/RPM. Applying log2(x + 1).\n")
    return(log2(mat + 1))
  }

  cat("Values look already log-scale. Keeping values as is.\n")
  mat
}

subset_dataset <- function(expr_mat, groups_keep) {
  samples <- colnames(expr_mat)

  meta <- data.frame(
    sample_id = samples,
    group = infer_sample_group(samples),
    patient_id = infer_patient_id(samples),
    stringsAsFactors = FALSE
  )

  keep <- !is.na(meta$group) & meta$group %in% groups_keep

  list(
    expr = expr_mat[, keep, drop = FALSE],
    meta = meta[keep, , drop = FALSE]
  )
}

############################################################
# 4. Statistical functions
############################################################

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
  auc <- safe_auc(y_true, score, positive_label)

  if (is.na(auc)) {
    return(list(
      auc = NA_real_,
      direction = "NA",
      score_oriented = score
    ))
  }

  if (auc < 0.5) {
    return(list(
      auc = 1 - auc,
      direction = "inverted",
      score_oriented = -score
    ))
  }

  list(
    auc = auc,
    direction = "original",
    score_oriented = score
  )
}

row_auc_vector <- function(expr, y_true, positive_label) {
  apply(expr, 1, function(x) safe_auc(y_true, x, positive_label))
}

safe_t_p <- function(x, g, case_label, ctrl_label) {
  df <- data.frame(x = as.numeric(x), g = g)
  df <- df[complete.cases(df), , drop = FALSE]

  if (length(unique(df$g)) < 2) return(NA_real_)

  x_case <- df$x[df$g == case_label]
  x_ctrl <- df$x[df$g == ctrl_label]

  if (length(x_case) < 2 || length(x_ctrl) < 2) return(NA_real_)

  tryCatch(t.test(x_case, x_ctrl)$p.value, error = function(e) NA_real_)
}

safe_wilcox_p <- function(x, g, case_label, ctrl_label) {
  df <- data.frame(x = as.numeric(x), g = g)
  df <- df[complete.cases(df), , drop = FALSE]

  if (length(unique(df$g)) < 2) return(NA_real_)

  x_case <- df$x[df$g == case_label]
  x_ctrl <- df$x[df$g == ctrl_label]

  if (length(x_case) < 1 || length(x_ctrl) < 1) return(NA_real_)

  tryCatch(wilcox.test(x_case, x_ctrl)$p.value, error = function(e) NA_real_)
}

gene_level_stats <- function(expr, meta, case_label, ctrl_label) {
  expr <- as.matrix(expr)

  if (nrow(expr) == 0 || ncol(expr) == 0) {
    return(data.frame())
  }

  g <- meta$group

  case_idx <- which(g == case_label)
  ctrl_idx <- which(g == ctrl_label)

  mean_case <- rowMeans(expr[, case_idx, drop = FALSE], na.rm = TRUE)
  mean_ctrl <- rowMeans(expr[, ctrl_idx, drop = FALSE], na.rm = TRUE)
  log2fc_like <- mean_case - mean_ctrl

  auc_raw <- row_auc_vector(expr, g, case_label)
  auc_oriented <- ifelse(is.na(auc_raw), NA_real_, pmax(auc_raw, 1 - auc_raw))

  direction <- ifelse(log2fc_like >= 0, "UP_in_case", "DOWN_in_case")

  p_ttest <- apply(expr, 1, safe_t_p, g = g, case_label = case_label, ctrl_label = ctrl_label)
  p_wilcox <- apply(expr, 1, safe_wilcox_p, g = g, case_label = case_label, ctrl_label = ctrl_label)

  res <- data.frame(
    gene = rownames(expr),
    mean_case = mean_case,
    mean_ctrl = mean_ctrl,
    log2FC_like = log2fc_like,
    direction = direction,
    auc_raw = auc_raw,
    auc_oriented = auc_oriented,
    p_ttest = p_ttest,
    p_wilcox = p_wilcox,
    stringsAsFactors = FALSE
  )

  res$p_ttest_BH <- p.adjust(res$p_ttest, method = "BH")
  res$p_wilcox_BH <- p.adjust(res$p_wilcox, method = "BH")

  res %>%
    dplyr::arrange(dplyr::desc(auc_oriented), p_wilcox, dplyr::desc(abs(log2FC_like)))
}

calc_confusion_at_median <- function(y_true, score, positive_label) {
  df <- data.frame(y = y_true, score = as.numeric(score))
  df <- df[complete.cases(df), , drop = FALSE]

  if (nrow(df) == 0 || length(unique(df$y)) < 2) {
    return(data.frame(
      threshold = NA_real_,
      sensitivity = NA_real_,
      specificity = NA_real_,
      accuracy = NA_real_
    ))
  }

  threshold <- median(df$score, na.rm = TRUE)

  pred <- ifelse(df$score >= threshold, 1, 0)
  truth <- ifelse(df$y == positive_label, 1, 0)

  tp <- sum(truth == 1 & pred == 1)
  tn <- sum(truth == 0 & pred == 0)
  fp <- sum(truth == 0 & pred == 1)
  fn <- sum(truth == 1 & pred == 0)

  data.frame(
    threshold = threshold,
    sensitivity = ifelse((tp + fn) > 0, tp / (tp + fn), NA_real_),
    specificity = ifelse((tn + fp) > 0, tn / (tn + fp), NA_real_),
    accuracy = ifelse((tp + tn + fp + fn) > 0, (tp + tn) / (tp + tn + fp + fn), NA_real_)
  )
}

############################################################
# 5. Signature and panel functions
############################################################

z_transform_by_gene <- function(mat) {
  mat <- as.matrix(mat)
  z <- t(scale(t(mat)))
  z[is.na(z)] <- 0
  z
}

compute_signature_score <- function(expr, genes_up, genes_down, score_name = "signature") {
  expr <- as.matrix(expr)

  genes_up <- clean_gene_symbol(genes_up)
  genes_down <- clean_gene_symbol(genes_down)

  present_up <- intersect(genes_up, rownames(expr))
  present_down <- intersect(genes_down, rownames(expr))

  z <- z_transform_by_gene(expr)

  up_score <- if (length(present_up) > 0) {
    colMeans(z[present_up, , drop = FALSE], na.rm = TRUE)
  } else {
    rep(0, ncol(expr))
  }

  down_score <- if (length(present_down) > 0) {
    colMeans(z[present_down, , drop = FALSE], na.rm = TRUE)
  } else {
    rep(0, ncol(expr))
  }

  score <- up_score - down_score

  if ((length(present_up) + length(present_down)) == 0) {
    score <- rep(NA_real_, ncol(expr))
  }

  data.frame(
    sample_id = colnames(expr),
    score_name = score_name,
    score = as.numeric(score),
    n_up_present = length(present_up),
    n_down_present = length(present_down),
    up_genes_present = paste(present_up, collapse = ";"),
    down_genes_present = paste(present_down, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

rank_candidate_genes <- function(expr, meta, case_label, ctrl_label,
                                 min_abs_log2fc = 0.5,
                                 min_auc = 0.70,
                                 top_n = 150) {

  stats <- gene_level_stats(expr, meta, case_label, ctrl_label)

  stats2 <- stats %>%
    dplyr::filter(
      !is.na(auc_oriented),
      !is.na(log2FC_like),
      abs(log2FC_like) >= min_abs_log2fc,
      auc_oriented >= min_auc
    ) %>%
    dplyr::arrange(
      dplyr::desc(auc_oriented),
      p_wilcox,
      dplyr::desc(abs(log2FC_like))
    )

  if (nrow(stats2) == 0) {
    warning("No genes passed thresholds. Relaxing candidate thresholds.")

    stats2 <- stats %>%
      dplyr::filter(!is.na(auc_oriented), !is.na(log2FC_like)) %>%
      dplyr::arrange(
        dplyr::desc(auc_oriented),
        p_wilcox,
        dplyr::desc(abs(log2FC_like))
      )
  }

  head(stats2, top_n)
}

score_panel_from_training <- function(train_expr, train_meta, test_expr,
                                      genes, case_label, ctrl_label) {

  train_expr <- as.matrix(train_expr)
  test_expr <- as.matrix(test_expr)

  genes <- unique(genes)
  genes <- intersect(genes, rownames(train_expr))
  genes <- intersect(genes, rownames(test_expr))

  if (length(genes) == 0) {
    return(rep(NA_real_, ncol(test_expr)))
  }

  g <- train_meta$group

  train_means <- rowMeans(train_expr[genes, , drop = FALSE], na.rm = TRUE)
  train_sds <- apply(train_expr[genes, , drop = FALSE], 1, sd, na.rm = TRUE)
  train_sds[is.na(train_sds) | train_sds == 0] <- 1

  case_mean <- rowMeans(train_expr[genes, g == case_label, drop = FALSE], na.rm = TRUE)
  ctrl_mean <- rowMeans(train_expr[genes, g == ctrl_label, drop = FALSE], na.rm = TRUE)

  gene_direction <- ifelse(case_mean >= ctrl_mean, 1, -1)

  test_scaled <- sweep(test_expr[genes, , drop = FALSE], 1, train_means, "-")
  test_scaled <- sweep(test_scaled, 1, train_sds, "/")

  score <- colMeans(test_scaled * gene_direction, na.rm = TRUE)
  as.numeric(score)
}

greedy_select_panel <- function(expr, meta, candidate_genes,
                                case_label, ctrl_label,
                                max_genes = 8) {

  expr <- as.matrix(expr)

  selected <- character(0)
  remaining <- unique(candidate_genes)

  if (length(remaining) == 0) {
    stop("No candidate genes available for panel selection.")
  }

  history <- list()

  for (k in seq_len(max_genes)) {
    evals <- lapply(remaining, function(gene) {
      genes_try <- c(selected, gene)

      score_try <- score_panel_from_training(
        train_expr = expr,
        train_meta = meta,
        test_expr = expr,
        genes = genes_try,
        case_label = case_label,
        ctrl_label = ctrl_label
      )

      auc_try <- safe_auc_oriented(meta$group, score_try, positive_label = case_label)$auc

      data.frame(
        step = k,
        added_gene = gene,
        n_genes = length(genes_try),
        auc = auc_try,
        genes = paste(genes_try, collapse = ";"),
        stringsAsFactors = FALSE
      )
    }) %>%
      dplyr::bind_rows() %>%
      dplyr::arrange(dplyr::desc(auc), added_gene)

    best <- evals[1, , drop = FALSE]

    selected <- unlist(strsplit(best$genes, ";", fixed = TRUE))
    remaining <- setdiff(remaining, best$added_gene)

    history[[k]] <- best

    if (length(remaining) == 0) {
      break
    }
  }

  history_df <- dplyr::bind_rows(history)

  best_row <- history_df %>%
    dplyr::arrange(dplyr::desc(auc), n_genes) %>%
    dplyr::slice(1)

  best_genes <- unlist(strsplit(best_row$genes, ";", fixed = TRUE))

  list(
    selected_genes = best_genes,
    selection_history = history_df
  )
}

build_final_panel <- function(expr, meta, case_label, ctrl_label,
                              top_n_candidates = 150,
                              max_genes = 8,
                              min_abs_log2fc = 0.5,
                              min_auc = 0.70) {

  expr <- as.matrix(expr)

  candidates <- rank_candidate_genes(
    expr = expr,
    meta = meta,
    case_label = case_label,
    ctrl_label = ctrl_label,
    min_abs_log2fc = min_abs_log2fc,
    min_auc = min_auc,
    top_n = top_n_candidates
  )

  selected <- greedy_select_panel(
    expr = expr,
    meta = meta,
    candidate_genes = candidates$gene,
    case_label = case_label,
    ctrl_label = ctrl_label,
    max_genes = max_genes
  )

  final_genes <- selected$selected_genes

  score <- score_panel_from_training(
    train_expr = expr,
    train_meta = meta,
    test_expr = expr,
    genes = final_genes,
    case_label = case_label,
    ctrl_label = ctrl_label
  )

  auc_obj <- safe_auc_oriented(meta$group, score, positive_label = case_label)

  score_df <- data.frame(
    sample_id = colnames(expr),
    group = meta$group,
    score = score,
    score_oriented = auc_obj$score_oriented,
    stringsAsFactors = FALSE
  )

  final_gene_stats <- gene_level_stats(
    expr = expr[final_genes, , drop = FALSE],
    meta = meta,
    case_label = case_label,
    ctrl_label = ctrl_label
  )

  list(
    candidates = candidates,
    selected_genes = final_genes,
    selection_history = selected$selection_history,
    final_gene_stats = final_gene_stats,
    score_df = score_df,
    auc = auc_obj$auc,
    direction = auc_obj$direction
  )
}

nested_loocv_panel <- function(expr, meta, case_label, ctrl_label,
                               top_n_candidates = 80,
                               max_genes = 8,
                               min_abs_log2fc = 0.5,
                               min_auc = 0.70) {

  expr <- as.matrix(expr)
  n <- ncol(expr)

  pred <- data.frame(
    sample_id = colnames(expr),
    group = meta$group,
    loocv_score = NA_real_,
    selected_genes = NA_character_,
    stringsAsFactors = FALSE
  )

  for (i in seq_len(n)) {
    train_idx <- setdiff(seq_len(n), i)
    test_idx <- i

    train_expr <- expr[, train_idx, drop = FALSE]
    test_expr  <- expr[, test_idx, drop = FALSE]
    train_meta <- meta[train_idx, , drop = FALSE]

    if (length(unique(train_meta$group)) < 2) {
      next
    }

    candidates_i <- rank_candidate_genes(
      expr = train_expr,
      meta = train_meta,
      case_label = case_label,
      ctrl_label = ctrl_label,
      min_abs_log2fc = min_abs_log2fc,
      min_auc = min_auc,
      top_n = top_n_candidates
    )

    selected_i <- greedy_select_panel(
      expr = train_expr,
      meta = train_meta,
      candidate_genes = candidates_i$gene,
      case_label = case_label,
      ctrl_label = ctrl_label,
      max_genes = max_genes
    )

    genes_i <- selected_i$selected_genes

    pred$loocv_score[i] <- score_panel_from_training(
      train_expr = train_expr,
      train_meta = train_meta,
      test_expr = test_expr,
      genes = genes_i,
      case_label = case_label,
      ctrl_label = ctrl_label
    )

    pred$selected_genes[i] <- paste(genes_i, collapse = ";")

    cat("LOOCV", i, "/", n, "done\n")
  }

  auc_obj <- safe_auc_oriented(pred$group, pred$loocv_score, positive_label = case_label)
  pred$loocv_score_oriented <- auc_obj$score_oriented

  gene_vector <- unlist(strsplit(pred$selected_genes, ";", fixed = TRUE))
  gene_vector <- gene_vector[!is.na(gene_vector) & gene_vector != ""]

  if (length(gene_vector) > 0) {
    gene_frequency <- as.data.frame(table(gene_vector), stringsAsFactors = FALSE)
    colnames(gene_frequency) <- c("gene", "selection_frequency")

    gene_frequency <- gene_frequency %>%
      dplyr::arrange(dplyr::desc(selection_frequency), gene)
  } else {
    gene_frequency <- data.frame(
      gene = character(0),
      selection_frequency = integer(0),
      stringsAsFactors = FALSE
    )
  }

  list(
    predictions = pred,
    auc = auc_obj$auc,
    direction = auc_obj$direction,
    gene_frequency = gene_frequency
  )
}

############################################################
# 6. Plot functions
############################################################

plot_score_box <- function(score_df, title, filename) {
  score_df <- as.data.frame(score_df)

  p <- ggplot(score_df, aes(x = group, y = score)) +
    geom_boxplot(outlier.shape = NA, width = 0.55) +
    geom_jitter(width = 0.12, size = 2, alpha = 0.85) +
    theme_bw(base_size = 12) +
    labs(
      title = title,
      x = NULL,
      y = "Score"
    )

  ggsave(filename, p, width = 6.5, height = 4.5, dpi = 300)
  p
}

plot_gene_box <- function(long_df, title, filename) {
  long_df <- as.data.frame(long_df)

  if (nrow(long_df) == 0) {
    warning("No data available for plot: ", title)
    return(NULL)
  }

  p <- ggplot(long_df, aes(x = group, y = expression)) +
    geom_boxplot(outlier.shape = NA, width = 0.55) +
    geom_jitter(width = 0.12, size = 1.8, alpha = 0.85) +
    facet_wrap(~ gene, scales = "free_y") +
    theme_bw(base_size = 11) +
    labs(
      title = title,
      x = NULL,
      y = "log2 expression"
    )

  ggsave(filename, p, width = 8.5, height = 5.5, dpi = 300)
  p
}

############################################################
# 7. Read blood and urine expression matrices
############################################################

cat("Reading blood expression matrix...\n")

if (!is.na(blood_expr_file_manual) && file.exists(blood_expr_file_manual)) {
  blood_candidate <- data.frame(
    file = blood_expr_file_manual,
    sheet = blood_expr_sheet_manual,
    stringsAsFactors = FALSE
  )
  blood_raw <- safe_read_table(blood_expr_file_manual, blood_expr_sheet_manual)
} else {
  blood_candidate <- find_expression_matrix(
    label = "blood_BP_BC",
    wanted_groups = c("BP", "BC")
  )
  blood_raw <- safe_read_table(blood_candidate$file[1], blood_candidate$sheet[1])
}

if (is.null(blood_raw)) {
  stop("Blood expression table could not be read.")
}

blood_expr <- make_expression_matrix(blood_raw)
blood_expr <- auto_log2_transform(blood_expr)

cat("Blood full matrix:", nrow(blood_expr), "genes x", ncol(blood_expr), "columns\n\n")

cat("Reading urine expression matrix...\n")

if (!is.na(urine_expr_file_manual) && file.exists(urine_expr_file_manual)) {
  urine_candidate <- data.frame(
    file = urine_expr_file_manual,
    sheet = urine_expr_sheet_manual,
    stringsAsFactors = FALSE
  )
  urine_raw <- safe_read_table(urine_expr_file_manual, urine_expr_sheet_manual)
} else {
  urine_candidate <- find_expression_matrix(
    label = "urine_UP_UC",
    wanted_groups = c("UP", "UC")
  )
  urine_raw <- safe_read_table(urine_candidate$file[1], urine_candidate$sheet[1])
}

if (is.null(urine_raw)) {
  stop("Urine expression table could not be read.")
}

urine_expr <- make_expression_matrix(urine_raw)
urine_expr <- auto_log2_transform(urine_expr)

cat("Urine full matrix:", nrow(urine_expr), "genes x", ncol(urine_expr), "columns\n\n")

############################################################
# 8. Subset BP/BC and UP/UC
############################################################

blood_ds <- subset_dataset(blood_expr, groups_keep = c("BP", "BC"))
urine_ds  <- subset_dataset(urine_expr, groups_keep = c("UP", "UC"))

blood_expr_sub <- blood_ds$expr
blood_meta <- blood_ds$meta

urine_expr_sub <- urine_ds$expr
urine_meta <- urine_ds$meta

cat("Blood groups:\n")
print(table(blood_meta$group))
cat("\n")

cat("Urine groups:\n")
print(table(urine_meta$group))
cat("\n")

if (!all(c("BP", "BC") %in% blood_meta$group)) {
  stop(
    "Blood matrix must contain BP and BC samples.\n",
    "Detected columns: ",
    paste(colnames(blood_expr)[1:min(50, ncol(blood_expr))], collapse = ", ")
  )
}

if (!all(c("UP", "UC") %in% urine_meta$group)) {
  stop(
    "Urine matrix must contain UP and UC samples.\n",
    "Detected columns: ",
    paste(colnames(urine_expr)[1:min(50, ncol(urine_expr))], collapse = ", ")
  )
}

############################################################
# 9. SeptiCyte gene analysis
############################################################

septicyte_genes <- clean_gene_symbol(c("CEACAM4", "LAMP1", "PLAC8", "PLA2G7"))

# Practical SeptiCyte-like score:
# increased arm: PLAC8 + LAMP1
# decreased arm: PLA2G7 + CEACAM4
septicyte_up_like <- clean_gene_symbol(c("PLAC8", "LAMP1"))
septicyte_down_like <- clean_gene_symbol(c("PLA2G7", "CEACAM4"))

sept_presence <- data.frame(
  gene = septicyte_genes,
  present_in_blood = septicyte_genes %in% rownames(blood_expr_sub),
  present_in_urine = septicyte_genes %in% rownames(urine_expr_sub),
  stringsAsFactors = FALSE
)

cat("SeptiCyte gene presence:\n")
print(sept_presence)
cat("\n")

blood_sept_genes_present <- intersect(septicyte_genes, rownames(blood_expr_sub))
urine_sept_genes_present <- intersect(septicyte_genes, rownames(urine_expr_sub))

blood_sept_stats <- gene_level_stats(
  expr = blood_expr_sub[blood_sept_genes_present, , drop = FALSE],
  meta = blood_meta,
  case_label = "BP",
  ctrl_label = "BC"
)

urine_sept_stats <- gene_level_stats(
  expr = urine_expr_sub[urine_sept_genes_present, , drop = FALSE],
  meta = urine_meta,
  case_label = "UP",
  ctrl_label = "UC"
)

blood_sept_score <- compute_signature_score(
  expr = blood_expr_sub,
  genes_up = septicyte_up_like,
  genes_down = septicyte_down_like,
  score_name = "SeptiCyte_like"
) %>%
  dplyr::left_join(blood_meta, by = "sample_id")

urine_sept_score <- compute_signature_score(
  expr = urine_expr_sub,
  genes_up = septicyte_up_like,
  genes_down = septicyte_down_like,
  score_name = "SeptiCyte_like"
) %>%
  dplyr::left_join(urine_meta, by = "sample_id")

blood_auc_obj <- safe_auc_oriented(
  y_true = blood_sept_score$group,
  score = blood_sept_score$score,
  positive_label = "BP"
)

urine_auc_obj <- safe_auc_oriented(
  y_true = urine_sept_score$group,
  score = urine_sept_score$score,
  positive_label = "UP"
)

blood_sept_score$score_oriented <- blood_auc_obj$score_oriented
urine_sept_score$score_oriented <- urine_auc_obj$score_oriented

blood_conf <- calc_confusion_at_median(
  y_true = blood_sept_score$group,
  score = blood_sept_score$score_oriented,
  positive_label = "BP"
)

urine_conf <- calc_confusion_at_median(
  y_true = urine_sept_score$group,
  score = urine_sept_score$score_oriented,
  positive_label = "UP"
)

sept_score_summary <- data.frame(
  dataset = c("Blood BP_vs_BC", "Urine UP_vs_UC"),
  n_samples = c(nrow(blood_sept_score), nrow(urine_sept_score)),
  n_cases = c(sum(blood_sept_score$group == "BP"), sum(urine_sept_score$group == "UP")),
  n_controls = c(sum(blood_sept_score$group == "BC"), sum(urine_sept_score$group == "UC")),
  auc_oriented = c(blood_auc_obj$auc, urine_auc_obj$auc),
  score_direction = c(blood_auc_obj$direction, urine_auc_obj$direction),
  sensitivity_at_median = c(blood_conf$sensitivity, urine_conf$sensitivity),
  specificity_at_median = c(blood_conf$specificity, urine_conf$specificity),
  accuracy_at_median = c(blood_conf$accuracy, urine_conf$accuracy),
  stringsAsFactors = FALSE
)

cat("SeptiCyte-like score summary:\n")
print(sept_score_summary)
cat("\n")

############################################################
# 10. SeptiCyte plots
############################################################

blood_sept_long <- blood_expr_sub[blood_sept_genes_present, , drop = FALSE] %>%
  as.data.frame(check.names = FALSE) %>%
  tibble::rownames_to_column("gene") %>%
  tidyr::pivot_longer(-gene, names_to = "sample_id", values_to = "expression") %>%
  dplyr::left_join(blood_meta, by = "sample_id")

urine_sept_long <- urine_expr_sub[urine_sept_genes_present, , drop = FALSE] %>%
  as.data.frame(check.names = FALSE) %>%
  tibble::rownames_to_column("gene") %>%
  tidyr::pivot_longer(-gene, names_to = "sample_id", values_to = "expression") %>%
  dplyr::left_join(urine_meta, by = "sample_id")

plot_gene_box(
  blood_sept_long,
  "SeptiCyte genes in blood: BP vs BC",
  file.path(fig_dir, "122d_SeptiCyte_genes_blood_BP_vs_BC.png")
)

plot_gene_box(
  urine_sept_long,
  "SeptiCyte genes in urine: UP vs UC",
  file.path(fig_dir, "122d_SeptiCyte_genes_urine_UP_vs_UC.png")
)

plot_score_box(
  blood_sept_score %>% dplyr::mutate(score = score_oriented),
  paste0("SeptiCyte-like score in blood, AUC=", round(blood_auc_obj$auc, 3)),
  file.path(fig_dir, "122d_SeptiCyte_like_score_blood_BP_vs_BC.png")
)

plot_score_box(
  urine_sept_score %>% dplyr::mutate(score = score_oriented),
  paste0("SeptiCyte-like score in urine, AUC=", round(urine_auc_obj$auc, 3)),
  file.path(fig_dir, "122d_SeptiCyte_like_score_urine_UP_vs_UC.png")
)

############################################################
# 11. Custom blood panel
############################################################

cat("\nBuilding custom blood diagnostic panel: BP vs BC\n")

blood_panel <- build_final_panel(
  expr = blood_expr_sub,
  meta = blood_meta,
  case_label = "BP",
  ctrl_label = "BC",
  top_n_candidates = candidate_top_n_final,
  max_genes = max_panel_genes,
  min_abs_log2fc = candidate_min_abs_log2fc,
  min_auc = candidate_min_auc
)

cat("Final blood panel genes:\n")
print(blood_panel$selected_genes)
cat("Blood apparent AUC:", blood_panel$auc, "\n\n")

if (run_nested_loocv) {
  cat("Running nested LOOCV for blood panel...\n")

  blood_nested <- nested_loocv_panel(
    expr = blood_expr_sub,
    meta = blood_meta,
    case_label = "BP",
    ctrl_label = "BC",
    top_n_candidates = candidate_top_n_loocv,
    max_genes = max_panel_genes,
    min_abs_log2fc = candidate_min_abs_log2fc,
    min_auc = candidate_min_auc
  )

} else {
  blood_nested <- list(
    predictions = data.frame(),
    auc = NA_real_,
    direction = NA_character_,
    gene_frequency = data.frame()
  )
}

cat("Blood nested LOOCV AUC:", blood_nested$auc, "\n\n")

plot_score_box(
  blood_panel$score_df %>% dplyr::mutate(score = score_oriented),
  paste0("Custom blood panel: apparent AUC=", round(blood_panel$auc, 3)),
  file.path(fig_dir, "122d_custom_blood_panel_score_BP_vs_BC.png")
)

if (run_nested_loocv && nrow(blood_nested$predictions) > 0) {
  plot_score_box(
    blood_nested$predictions %>% dplyr::mutate(score = loocv_score_oriented),
    paste0("Custom blood panel: nested LOOCV AUC=", round(blood_nested$auc, 3)),
    file.path(fig_dir, "122d_custom_blood_panel_nested_LOOCV_BP_vs_BC.png")
  )
}

############################################################
# 12. Custom urine panel
############################################################

cat("\nBuilding custom urine diagnostic panel: UP vs UC\n")

urine_panel <- build_final_panel(
  expr = urine_expr_sub,
  meta = urine_meta,
  case_label = "UP",
  ctrl_label = "UC",
  top_n_candidates = candidate_top_n_final,
  max_genes = max_panel_genes,
  min_abs_log2fc = candidate_min_abs_log2fc,
  min_auc = candidate_min_auc
)

cat("Final urine panel genes:\n")
print(urine_panel$selected_genes)
cat("Urine apparent AUC:", urine_panel$auc, "\n\n")

if (run_nested_loocv) {
  cat("Running nested LOOCV for urine panel...\n")

  urine_nested <- nested_loocv_panel(
    expr = urine_expr_sub,
    meta = urine_meta,
    case_label = "UP",
    ctrl_label = "UC",
    top_n_candidates = candidate_top_n_loocv,
    max_genes = max_panel_genes,
    min_abs_log2fc = candidate_min_abs_log2fc,
    min_auc = candidate_min_auc
  )

} else {
  urine_nested <- list(
    predictions = data.frame(),
    auc = NA_real_,
    direction = NA_character_,
    gene_frequency = data.frame()
  )
}

cat("Urine nested LOOCV AUC:", urine_nested$auc, "\n\n")

plot_score_box(
  urine_panel$score_df %>% dplyr::mutate(score = score_oriented),
  paste0("Custom urine panel: apparent AUC=", round(urine_panel$auc, 3)),
  file.path(fig_dir, "122d_custom_urine_panel_score_UP_vs_UC.png")
)

if (run_nested_loocv && nrow(urine_nested$predictions) > 0) {
  plot_score_box(
    urine_nested$predictions %>% dplyr::mutate(score = loocv_score_oriented),
    paste0("Custom urine panel: nested LOOCV AUC=", round(urine_nested$auc, 3)),
    file.path(fig_dir, "122d_custom_urine_panel_nested_LOOCV_UP_vs_UC.png")
  )
}

############################################################
# 13. Paired blood-urine export
############################################################

cat("\nPreparing paired blood-urine exploratory export...\n")

blood_bp_meta <- blood_meta %>%
  dplyr::filter(group == "BP", !is.na(patient_id))

urine_up_meta <- urine_meta %>%
  dplyr::filter(group == "UP", !is.na(patient_id))

paired_ids <- intersect(blood_bp_meta$patient_id, urine_up_meta$patient_id)

paired_summary <- data.frame(
  n_paired_sepsis_patients = length(paired_ids),
  paired_patient_ids = paste(paired_ids, collapse = ";"),
  stringsAsFactors = FALSE
)

cat("Paired sepsis patients detected:", length(paired_ids), "\n")

if (length(paired_ids) > 0) {
  paired_blood_samples <- blood_bp_meta$sample_id[match(paired_ids, blood_bp_meta$patient_id)]
  paired_urine_samples <- urine_up_meta$sample_id[match(paired_ids, urine_up_meta$patient_id)]

  paired_blood_panel_expr <- blood_expr_sub[
    intersect(blood_panel$selected_genes, rownames(blood_expr_sub)),
    paired_blood_samples,
    drop = FALSE
  ] %>%
    as.data.frame(check.names = FALSE) %>%
    tibble::rownames_to_column("gene") %>%
    tidyr::pivot_longer(-gene, names_to = "blood_sample_id", values_to = "blood_expression") %>%
    dplyr::mutate(patient_id = infer_patient_id(blood_sample_id))

  paired_urine_panel_expr <- urine_expr_sub[
    intersect(urine_panel$selected_genes, rownames(urine_expr_sub)),
    paired_urine_samples,
    drop = FALSE
  ] %>%
    as.data.frame(check.names = FALSE) %>%
    tibble::rownames_to_column("gene") %>%
    tidyr::pivot_longer(-gene, names_to = "urine_sample_id", values_to = "urine_expression") %>%
    dplyr::mutate(patient_id = infer_patient_id(urine_sample_id))

} else {
  paired_blood_panel_expr <- data.frame()
  paired_urine_panel_expr <- data.frame()
}

############################################################
# 14. Export tables
############################################################

cat("\nExporting tables...\n")

main_xlsx <- file.path(table_dir, "122d_SeptiCyte_and_custom_biomarker_panel_results.xlsx")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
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
    "run_nested_loocv",
    "max_panel_genes",
    "candidate_min_abs_log2fc",
    "candidate_min_auc",
    "rds_files_excluded"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    blood_candidate$file[1],
    blood_candidate$sheet[1],
    urine_candidate$file[1],
    urine_candidate$sheet[1],
    nrow(blood_expr_sub),
    ncol(blood_expr_sub),
    nrow(urine_expr_sub),
    ncol(urine_expr_sub),
    sum(blood_meta$group == "BP"),
    sum(blood_meta$group == "BC"),
    sum(urine_meta$group == "UP"),
    sum(urine_meta$group == "UC"),
    run_nested_loocv,
    max_panel_genes,
    candidate_min_abs_log2fc,
    candidate_min_auc,
    TRUE
  ),
  stringsAsFactors = FALSE
)

openxlsx::write.xlsx(
  list(
    "00_run_info" = run_info,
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
  ),
  file = main_xlsx,
  overwrite = TRUE
)

cat("Main Excel exported:\n")
cat(main_xlsx, "\n\n")

############################################################
# 15. Export text summaries
############################################################

summary_ru <- paste0(
  "Script 122d completed successfully.\n\n",
  "Цель анализа:\n",
  "1) Проверка 4 генов SeptiCyte: CEACAM4, LAMP1, PLAC8, PLA2G7.\n",
  "2) Расчет SeptiCyte-like score.\n",
  "3) Создание собственной компактной панели биомаркеров сепсиса для крови и мочи.\n\n",

  "Важное исправление:\n",
  ".rds файлы исключены из автоматического поиска, чтобы не читать S4-объекты DESeq2 как таблицы.\n\n",

  "Входные данные:\n",
  "- Blood file: ", blood_candidate$file[1], "\n",
  "- Blood sheet: ", blood_candidate$sheet[1], "\n",
  "- Urine file: ", urine_candidate$file[1], "\n",
  "- Urine sheet: ", urine_candidate$sheet[1], "\n\n",

  "Размеры данных:\n",
  "- Blood BP/BC: ", nrow(blood_expr_sub), " genes x ", ncol(blood_expr_sub), " samples\n",
  "- Urine UP/UC: ", nrow(urine_expr_sub), " genes x ", ncol(urine_expr_sub), " samples\n\n",

  "SeptiCyte-like score:\n",
  "- Blood BP vs BC AUC: ", round(blood_auc_obj$auc, 3), "\n",
  "- Urine UP vs UC AUC: ", round(urine_auc_obj$auc, 3), "\n\n",

  "Собственная blood panel:\n",
  "- Genes: ", paste(blood_panel$selected_genes, collapse = ", "), "\n",
  "- Apparent AUC: ", round(blood_panel$auc, 3), "\n",
  "- Nested LOOCV AUC: ", round(blood_nested$auc, 3), "\n\n",

  "Собственная urine panel:\n",
  "- Genes: ", paste(urine_panel$selected_genes, collapse = ", "), "\n",
  "- Apparent AUC: ", round(urine_panel$auc, 3), "\n",
  "- Nested LOOCV AUC: ", round(urine_nested$auc, 3), "\n\n",

  "Интерпретация:\n",
  "SeptiCyte-like score является внешним benchmark для blood host-response.\n",
  "Собственные blood/urine панели являются exploratory candidate biomarker panels.\n",
  "Nested LOOCV AUC является более осторожной оценкой, apparent AUC — оптимистичной внутренней характеристикой.\n",
  "Для клинического применения необходима независимая внешняя валидация.\n"
)

summary_en <- paste0(
  "Script 122d completed successfully.\n\n",
  "Analysis aim:\n",
  "1) Evaluation of the four SeptiCyte genes: CEACAM4, LAMP1, PLAC8, PLA2G7.\n",
  "2) Calculation of a SeptiCyte-like score.\n",
  "3) Development of compact study-specific sepsis biomarker panels for blood and urine.\n\n",

  "Important fix:\n",
  ".rds files were excluded from automatic input search to avoid treating DESeq2 S4 objects as ordinary tables.\n\n",

  "Input data:\n",
  "- Blood file: ", blood_candidate$file[1], "\n",
  "- Blood sheet: ", blood_candidate$sheet[1], "\n",
  "- Urine file: ", urine_candidate$file[1], "\n",
  "- Urine sheet: ", urine_candidate$sheet[1], "\n\n",

  "Data dimensions:\n",
  "- Blood BP/BC: ", nrow(blood_expr_sub), " genes x ", ncol(blood_expr_sub), " samples\n",
  "- Urine UP/UC: ", nrow(urine_expr_sub), " genes x ", ncol(urine_expr_sub), " samples\n\n",

  "SeptiCyte-like score:\n",
  "- Blood BP vs BC AUC: ", round(blood_auc_obj$auc, 3), "\n",
  "- Urine UP vs UC AUC: ", round(urine_auc_obj$auc, 3), "\n\n",

  "Custom blood panel:\n",
  "- Genes: ", paste(blood_panel$selected_genes, collapse = ", "), "\n",
  "- Apparent AUC: ", round(blood_panel$auc, 3), "\n",
  "- Nested LOOCV AUC: ", round(blood_nested$auc, 3), "\n\n",

  "Custom urine panel:\n",
  "- Genes: ", paste(urine_panel$selected_genes, collapse = ", "), "\n",
  "- Apparent AUC: ", round(urine_panel$auc, 3), "\n",
  "- Nested LOOCV AUC: ", round(urine_nested$auc, 3), "\n\n",

  "Interpretation:\n",
  "The SeptiCyte-like score is used as an external benchmark for blood host-response.\n",
  "The custom blood/urine panels are exploratory candidate biomarker panels.\n",
  "Nested LOOCV AUC is the more conservative estimate; apparent AUC is an optimistic internal characteristic.\n",
  "Independent external validation is required before clinical implementation.\n"
)

writeLines(summary_ru, file.path(text_dir, "122d_summary_RU.txt"))
writeLines(summary_en, file.path(text_dir, "122d_summary_EN.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "122d_summary_EN_RU.txt")
)

############################################################
# 16. Final console message
############################################################

cat("\nScript 122d completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(text_dir, "122d_summary_RU.txt")), "\n", sep = "")
cat("3) ", normalizePath(file.path(text_dir, "122d_summary_EN.txt")), "\n", sep = "")
cat("4) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")

cat("\nKey results:\n")
cat("- SeptiCyte-like blood AUC: ", round(blood_auc_obj$auc, 3), "\n", sep = "")
cat("- SeptiCyte-like urine AUC: ", round(urine_auc_obj$auc, 3), "\n", sep = "")
cat("- Custom blood panel genes: ", paste(blood_panel$selected_genes, collapse = ", "), "\n", sep = "")
cat("- Custom blood apparent AUC: ", round(blood_panel$auc, 3), "\n", sep = "")
cat("- Custom blood nested LOOCV AUC: ", round(blood_nested$auc, 3), "\n", sep = "")
cat("- Custom urine panel genes: ", paste(urine_panel$selected_genes, collapse = ", "), "\n", sep = "")
cat("- Custom urine apparent AUC: ", round(urine_panel$auc, 3), "\n", sep = "")
cat("- Custom urine nested LOOCV AUC: ", round(urine_nested$auc, 3), "\n", sep = "")

cat("\nCheck these Excel sheets first:\n")
cat("04_SeptiCyte_score_summary\n")
cat("09_blood_panel_final_genes\n")
cat("11_blood_nested_LOOCV\n")
cat("15_urine_panel_final_genes\n")
cat("17_urine_nested_LOOCV\n")

cat("\nIf input files were selected incorrectly, open:\n")
cat(file.path(table_dir, "122d_input_candidates_blood_BP_BC.xlsx"), "\n")
cat(file.path(table_dir, "122d_input_candidates_urine_UP_UC.xlsx"), "\n")
cat("Then set blood_expr_file_manual / urine_expr_file_manual at the top of the script.\n")