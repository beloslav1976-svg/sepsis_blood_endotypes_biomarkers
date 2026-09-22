############################################################
# Script 126b: Final clean qPCR/ddPCR validation panel package
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Create a publication-clean final package for candidate
#   qPCR/ddPCR validation panels.
#
# Main improvements over Script 126:
#   1) Exclude ERCC spike-ins from urine biomarker candidate selection.
#   2) Remove many-to-many duplicated rows in selected gene expression plots.
#   3) Create final qPCR/ddPCR validation panel table.
#   4) Separate diagnostic genes from reference genes and technical controls.
#   5) Export clean figures and EN/RU manuscript-ready text.
#
# Final candidate panels expected from Script 126:
#   Primary blood panel:
#     CD177, HK3, IRAK3, CARD11, DCAF17
#
#   Supporting blood panel:
#     CD177, HK3, IRAK3, CARD11, IKZF2
#
#   Exploratory urine panel:
#     CNTRL, CYBRD1, AGMAT
#
#   Single-gene anchors:
#     Blood: DCAF17
#     Urine: AGMAT
#
# Important:
#   These are discovery-cohort / internal LOOCV results.
#   Clinical use requires independent cohort validation and
#   orthogonal qPCR/ddPCR confirmation.
############################################################

cat("Running Script 126b: final clean qPCR/ddPCR validation panel package\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

out_dir   <- file.path("results", "final_qPCR_ddPCR_validation_panel_126b")
table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
text_dir  <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

run_date <- Sys.time()

counts_file <- "data/counts_all.csv"

if (!file.exists(counts_file)) {
  stop("Counts file not found: ", counts_file)
}

# Fixed final candidate panels based on Script 126 results
primary_blood_panel <- data.frame(
  gene = c("CD177", "HK3", "IRAK3", "CARD11", "DCAF17"),
  direction = c("up", "up", "up", "down", "down"),
  stringsAsFactors = FALSE
)

supporting_blood_panel <- data.frame(
  gene = c("CD177", "HK3", "IRAK3", "CARD11", "IKZF2"),
  direction = c("up", "up", "up", "down", "down"),
  stringsAsFactors = FALSE
)

exploratory_urine_panel <- data.frame(
  gene = c("CNTRL", "CYBRD1", "AGMAT"),
  direction = c("up", "up", "down"),
  stringsAsFactors = FALSE
)

blood_anchor <- data.frame(
  gene = "DCAF17",
  direction = "down",
  stringsAsFactors = FALSE
)

urine_anchor <- data.frame(
  gene = "AGMAT",
  direction = "down",
  stringsAsFactors = FALSE
)

# Settings for clean urine candidate re-screening
urine_min_candidate_auc <- 0.85
urine_min_detection_fraction <- 0.20
urine_top_up_n <- 20
urine_top_down_n <- 20

# Figure export
fig_dpi <- 300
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
load_or_stop("purrr")

cat("Packages loaded successfully.\n\n")

############################################################
# 2. Helper functions
############################################################

clean_gene_symbol <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  toupper(x)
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

to_num <- function(x) {
  x <- as.character(x)
  x <- gsub(",", ".", x)
  suppressWarnings(as.numeric(x))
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

  cn[1]
}

is_ercc_gene <- function(gene) {
  g <- toupper(as.character(gene))
  stringr::str_detect(g, "^ERCC") |
    stringr::str_detect(g, "ERCC-") |
    stringr::str_detect(g, "ERCC_")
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

safe_wilcox <- function(score, group, case_label, ctrl_label) {
  df <- data.frame(
    score = as.numeric(score),
    group = group
  )

  df <- df[complete.cases(df), , drop = FALSE]

  if (length(unique(df$group)) < 2) {
    return(NA_real_)
  }

  x_case <- df$score[df$group == case_label]
  x_ctrl <- df$score[df$group == ctrl_label]

  if (length(x_case) < 1 || length(x_ctrl) < 1) {
    return(NA_real_)
  }

  suppressWarnings(
    tryCatch(
      wilcox.test(x_case, x_ctrl, exact = FALSE)$p.value,
      error = function(e) NA_real_
    )
  )
}

accuracy_at_median <- function(y_true, score, positive_label) {
  df <- data.frame(
    y = y_true,
    score = as.numeric(score)
  )

  df <- df[complete.cases(df), , drop = FALSE]

  if (nrow(df) < 3 || length(unique(df$y)) < 2) {
    return(data.frame(
      threshold = NA_real_,
      sensitivity = NA_real_,
      specificity = NA_real_,
      accuracy = NA_real_
    ))
  }

  th <- median(df$score, na.rm = TRUE)

  pred_bin <- ifelse(df$score >= th, 1, 0)
  y_bin <- ifelse(df$y == positive_label, 1, 0)

  tp <- sum(y_bin == 1 & pred_bin == 1)
  fp <- sum(y_bin == 0 & pred_bin == 1)
  tn <- sum(y_bin == 0 & pred_bin == 0)
  fn <- sum(y_bin == 1 & pred_bin == 0)

  data.frame(
    threshold = th,
    sensitivity = ifelse((tp + fn) > 0, tp / (tp + fn), NA_real_),
    specificity = ifelse((tn + fp) > 0, tn / (tn + fp), NA_real_),
    accuracy = (tp + tn) / (tp + fp + tn + fn)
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
        widths = 40
      )
    }, silent = TRUE)
  }

  invisible(sh)
}

save_plot_png_pdf_tiff <- function(plot, base_filename, width, height, dpi = 300, tiff_res = 600) {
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

############################################################
# 3. Read counts and create expression matrices
############################################################

cat("Reading count matrix:\n")
cat(counts_file, "\n\n")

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

sample_meta <- data.frame(
  sample_id = colnames(counts_mat),
  group = infer_sample_group(colnames(counts_mat)),
  patient_id = infer_patient_id(colnames(counts_mat)),
  library_total = as.numeric(colSums(counts_mat, na.rm = TRUE)),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(!is.na(group))

rpm_mat <- sweep(counts_mat, 2, colSums(counts_mat, na.rm = TRUE), "/") * 1e6
log2rpm_mat <- log2(rpm_mat + 1)

cat("Count matrix:", nrow(counts_mat), "genes x", ncol(counts_mat), "samples\n")
cat("Detected groups:\n")
print(table(sample_meta$group))
cat("\n")

ercc_gene_table <- data.frame(
  gene = rownames(counts_mat),
  is_ercc = is_ercc_gene(rownames(counts_mat)),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(is_ercc)

cat("ERCC genes detected in matrix:", nrow(ercc_gene_table), "\n\n")

############################################################
# 4. Panel scoring functions
############################################################

score_panel_train_test <- function(expr_mat,
                                   train_samples,
                                   test_samples,
                                   up_genes,
                                   down_genes) {

  up_genes <- clean_gene_symbol(up_genes)
  down_genes <- clean_gene_symbol(down_genes)

  up_present <- intersect(up_genes, rownames(expr_mat))
  down_present <- intersect(down_genes, rownames(expr_mat))
  all_present <- unique(c(up_present, down_present))

  test_samples <- intersect(test_samples, colnames(expr_mat))
  train_samples <- intersect(train_samples, colnames(expr_mat))

  if (length(all_present) == 0 || length(test_samples) == 0 || length(train_samples) < 2) {
    out <- rep(NA_real_, length(test_samples))
    names(out) <- test_samples
    return(out)
  }

  train_mat <- expr_mat[all_present, train_samples, drop = FALSE]
  test_mat  <- expr_mat[all_present, test_samples, drop = FALSE]

  gene_means <- rowMeans(train_mat, na.rm = TRUE)
  gene_sds <- apply(train_mat, 1, sd, na.rm = TRUE)
  gene_sds[is.na(gene_sds) | gene_sds == 0] <- 1

  z_test <- sweep(test_mat, 1, gene_means, "-")
  z_test <- sweep(z_test, 1, gene_sds, "/")

  score <- rep(0, length(test_samples))
  names(score) <- test_samples

  if (length(up_present) > 0) {
    score <- score + colMeans(z_test[up_present, , drop = FALSE], na.rm = TRUE)
  }

  if (length(down_present) > 0) {
    score <- score - colMeans(z_test[down_present, , drop = FALSE], na.rm = TRUE)
  }

  score
}

evaluate_panel <- function(expr_mat,
                           raw_counts_mat,
                           meta,
                           panel_name,
                           panel_family,
                           panel_role,
                           gene_direction_df,
                           case_label,
                           control_label,
                           positive_label,
                           material) {

  gene_direction_df <- gene_direction_df %>%
    dplyr::mutate(
      gene = clean_gene_symbol(gene),
      direction = tolower(direction)
    ) %>%
    dplyr::distinct(gene, .keep_all = TRUE)

  up_genes <- gene_direction_df$gene[gene_direction_df$direction == "up"]
  down_genes <- gene_direction_df$gene[gene_direction_df$direction == "down"]

  up_present <- intersect(up_genes, rownames(expr_mat))
  down_present <- intersect(down_genes, rownames(expr_mat))

  meta_sub <- meta %>%
    dplyr::filter(group %in% c(case_label, control_label)) %>%
    dplyr::filter(sample_id %in% colnames(expr_mat)) %>%
    dplyr::arrange(group, sample_id)

  samples <- meta_sub$sample_id

  if (nrow(meta_sub) < 4 || length(unique(meta_sub$group)) < 2) {
    return(list(
      summary = data.frame(
        panel_name = panel_name,
        panel_family = panel_family,
        panel_role = panel_role,
        material = material,
        status = "skipped_insufficient_samples",
        stringsAsFactors = FALSE
      ),
      apparent_scores = data.frame(),
      loocv_scores = data.frame(),
      gene_presence = data.frame()
    ))
  }

  apparent_score <- score_panel_train_test(
    expr_mat = expr_mat,
    train_samples = samples,
    test_samples = samples,
    up_genes = up_genes,
    down_genes = down_genes
  )

  apparent_auc <- safe_auc_oriented(
    y_true = meta_sub$group,
    score = apparent_score,
    positive_label = positive_label
  )

  apparent_p <- safe_wilcox(
    score = apparent_auc$score_oriented,
    group = meta_sub$group,
    case_label = case_label,
    ctrl_label = control_label
  )

  apparent_acc <- accuracy_at_median(
    y_true = meta_sub$group,
    score = apparent_auc$score_oriented,
    positive_label = positive_label
  )

  loocv_score <- rep(NA_real_, length(samples))
  names(loocv_score) <- samples

  for (i in seq_along(samples)) {
    test_sample <- samples[i]
    train_samples <- setdiff(samples, test_sample)

    loocv_score[i] <- score_panel_train_test(
      expr_mat = expr_mat,
      train_samples = train_samples,
      test_samples = test_sample,
      up_genes = up_genes,
      down_genes = down_genes
    )
  }

  loocv_auc <- safe_auc_oriented(
    y_true = meta_sub$group,
    score = loocv_score,
    positive_label = positive_label
  )

  loocv_p <- safe_wilcox(
    score = loocv_auc$score_oriented,
    group = meta_sub$group,
    case_label = case_label,
    ctrl_label = control_label
  )

  loocv_acc <- accuracy_at_median(
    y_true = meta_sub$group,
    score = loocv_auc$score_oriented,
    positive_label = positive_label
  )

  gene_presence <- gene_direction_df %>%
    dplyr::mutate(
      panel_name = panel_name,
      panel_family = panel_family,
      panel_role = panel_role,
      material = material,
      present = gene %in% rownames(expr_mat),
      mean_raw_count = dplyr::case_when(
        gene %in% rownames(raw_counts_mat) ~ as.numeric(rowMeans(raw_counts_mat[gene, samples, drop = FALSE], na.rm = TRUE)),
        TRUE ~ NA_real_
      ),
      detection_raw_gt10 = dplyr::case_when(
        gene %in% rownames(raw_counts_mat) ~ as.numeric(rowMeans(raw_counts_mat[gene, samples, drop = FALSE] > 10, na.rm = TRUE)),
        TRUE ~ NA_real_
      )
    )

  summary <- data.frame(
    panel_name = panel_name,
    panel_family = panel_family,
    panel_role = panel_role,
    material = material,
    case_label = case_label,
    control_label = control_label,
    positive_label = positive_label,
    n_samples = nrow(meta_sub),
    n_case = sum(meta_sub$group == case_label),
    n_control = sum(meta_sub$group == control_label),
    n_genes_defined = nrow(gene_direction_df),
    n_up_defined = sum(gene_direction_df$direction == "up"),
    n_down_defined = sum(gene_direction_df$direction == "down"),
    n_up_present = length(up_present),
    n_down_present = length(down_present),
    n_total_present = length(unique(c(up_present, down_present))),
    up_genes = paste(up_genes, collapse = ";"),
    down_genes = paste(down_genes, collapse = ";"),
    all_genes = paste(gene_direction_df$gene, collapse = ";"),
    gene_directions = paste(paste0(gene_direction_df$gene, ":", gene_direction_df$direction), collapse = ";"),
    apparent_auc_raw = apparent_auc$auc_raw,
    apparent_auc_oriented = apparent_auc$auc_oriented,
    apparent_direction = apparent_auc$direction,
    apparent_p_wilcox = apparent_p,
    apparent_accuracy_at_median = apparent_acc$accuracy,
    apparent_sensitivity_at_median = apparent_acc$sensitivity,
    apparent_specificity_at_median = apparent_acc$specificity,
    loocv_auc_raw = loocv_auc$auc_raw,
    loocv_auc_oriented = loocv_auc$auc_oriented,
    loocv_direction = loocv_auc$direction,
    loocv_p_wilcox = loocv_p,
    loocv_accuracy_at_median = loocv_acc$accuracy,
    loocv_sensitivity_at_median = loocv_acc$sensitivity,
    loocv_specificity_at_median = loocv_acc$specificity,
    status = "completed",
    stringsAsFactors = FALSE
  )

  apparent_scores <- meta_sub %>%
    dplyr::mutate(
      panel_name = panel_name,
      panel_family = panel_family,
      panel_role = panel_role,
      material = material,
      score_raw = as.numeric(apparent_score),
      score_oriented = as.numeric(apparent_auc$score_oriented),
      score_source = "apparent"
    )

  loocv_scores <- meta_sub %>%
    dplyr::mutate(
      panel_name = panel_name,
      panel_family = panel_family,
      panel_role = panel_role,
      material = material,
      score_raw = as.numeric(loocv_score),
      score_oriented = as.numeric(loocv_auc$score_oriented),
      score_source = "LOOCV"
    )

  list(
    summary = summary,
    apparent_scores = apparent_scores,
    loocv_scores = loocv_scores,
    gene_presence = gene_presence
  )
}

single_gene_screen <- function(expr_mat,
                               raw_counts_mat,
                               meta,
                               case_label,
                               control_label,
                               positive_label,
                               dataset_name,
                               genes_to_screen = NULL,
                               exclude_ercc = TRUE,
                               verbose = TRUE) {

  meta_sub <- meta %>%
    dplyr::filter(group %in% c(case_label, control_label)) %>%
    dplyr::filter(sample_id %in% colnames(expr_mat)) %>%
    dplyr::arrange(group, sample_id)

  samples <- meta_sub$sample_id

  if (is.null(genes_to_screen)) {
    genes_to_screen <- rownames(expr_mat)
  } else {
    genes_to_screen <- clean_gene_symbol(genes_to_screen)
    genes_to_screen <- intersect(genes_to_screen, rownames(expr_mat))
  }

  if (exclude_ercc) {
    genes_to_screen <- genes_to_screen[!is_ercc_gene(genes_to_screen)]
  }

  out <- vector("list", length(genes_to_screen))

  for (i in seq_along(genes_to_screen)) {
    g <- genes_to_screen[i]

    x <- as.numeric(expr_mat[g, samples])
    raw_x <- as.numeric(raw_counts_mat[g, samples])
    group <- meta_sub$group

    case_x <- x[group == case_label]
    ctrl_x <- x[group == control_label]
    case_raw <- raw_x[group == case_label]
    ctrl_raw <- raw_x[group == control_label]

    diff_mean <- mean(case_x, na.rm = TRUE) - mean(ctrl_x, na.rm = TRUE)
    direction <- ifelse(diff_mean >= 0, "up", "down")

    auc_obj <- safe_auc_oriented(
      y_true = group,
      score = x,
      positive_label = positive_label
    )

    p_val <- safe_wilcox(
      score = auc_obj$score_oriented,
      group = group,
      case_label = case_label,
      ctrl_label = control_label
    )

    out[[i]] <- data.frame(
      dataset = dataset_name,
      gene = g,
      is_ercc = is_ercc_gene(g),
      direction_in_positive_class = direction,
      n_samples = length(samples),
      n_case = sum(group == case_label),
      n_control = sum(group == control_label),
      mean_case_log2rpm = mean(case_x, na.rm = TRUE),
      mean_control_log2rpm = mean(ctrl_x, na.rm = TRUE),
      median_case_log2rpm = median(case_x, na.rm = TRUE),
      median_control_log2rpm = median(ctrl_x, na.rm = TRUE),
      diff_mean_case_minus_control = diff_mean,
      detection_case_raw_gt10 = mean(case_raw > 10, na.rm = TRUE),
      detection_control_raw_gt10 = mean(ctrl_raw > 10, na.rm = TRUE),
      max_detection_raw_gt10 = max(
        mean(case_raw > 10, na.rm = TRUE),
        mean(ctrl_raw > 10, na.rm = TRUE)
      ),
      auc_raw = auc_obj$auc_raw,
      auc_oriented = auc_obj$auc_oriented,
      auc_direction = auc_obj$direction,
      p_wilcox = p_val,
      stringsAsFactors = FALSE
    )

    if (verbose && i %% 3000 == 0) {
      cat("  screened", i, "/", length(genes_to_screen), "genes for", dataset_name, "\n")
    }
  }

  res <- dplyr::bind_rows(out)
  res$p_wilcox_BH <- p.adjust(res$p_wilcox, method = "BH")

  res %>%
    dplyr::arrange(dplyr::desc(auc_oriented), p_wilcox)
}

############################################################
# 5. Clean urine candidate re-screening without ERCC
############################################################

cat("Running clean urine single-gene screen with ERCC excluded...\n")

urine_single_screen_clean <- single_gene_screen(
  expr_mat = log2rpm_mat,
  raw_counts_mat = counts_mat,
  meta = sample_meta,
  case_label = "UP",
  control_label = "UC",
  positive_label = "UP",
  dataset_name = "Urine UP_vs_UC ERCC-excluded",
  genes_to_screen = NULL,
  exclude_ercc = TRUE,
  verbose = TRUE
)

urine_candidate_screen_clean <- urine_single_screen_clean %>%
  dplyr::filter(
    !is_ercc,
    !is.na(auc_oriented),
    auc_oriented >= urine_min_candidate_auc,
    max_detection_raw_gt10 >= urine_min_detection_fraction
  )

urine_top_up_clean <- urine_candidate_screen_clean %>%
  dplyr::filter(direction_in_positive_class == "up") %>%
  dplyr::arrange(dplyr::desc(auc_oriented), p_wilcox) %>%
  dplyr::slice_head(n = urine_top_up_n)

urine_top_down_clean <- urine_candidate_screen_clean %>%
  dplyr::filter(direction_in_positive_class == "down") %>%
  dplyr::arrange(dplyr::desc(auc_oriented), p_wilcox) %>%
  dplyr::slice_head(n = urine_top_down_n)

urine_clean_candidate_pool <- dplyr::bind_rows(
  urine_top_up_clean %>%
    dplyr::transmute(
      gene,
      direction = direction_in_positive_class,
      source = "top_urine_UP_vs_UC_up_ERCC_excluded",
      auc_oriented,
      p_wilcox,
      p_wilcox_BH,
      max_detection_raw_gt10
    ),
  urine_top_down_clean %>%
    dplyr::transmute(
      gene,
      direction = direction_in_positive_class,
      source = "top_urine_UP_vs_UC_down_ERCC_excluded",
      auc_oriented,
      p_wilcox,
      p_wilcox_BH,
      max_detection_raw_gt10
    )
) %>%
  dplyr::distinct(gene, .keep_all = TRUE) %>%
  dplyr::arrange(direction, dplyr::desc(auc_oriented), p_wilcox)

cat("Clean urine candidate pool created. ERCC genes in pool:", sum(is_ercc_gene(urine_clean_candidate_pool$gene)), "\n\n")

############################################################
# 6. Evaluate final fixed panels
############################################################

cat("Evaluating final fixed panels...\n")

panel_objects <- list(
  Primary_blood_5gene_panel = list(
    material = "blood",
    panel_family = "final_qPCR_ddPCR_panel",
    panel_role = "primary_translational_blood_panel",
    gene_df = primary_blood_panel,
    case_label = "BP",
    control_label = "BC",
    positive_label = "BP"
  ),
  Supporting_blood_5gene_panel = list(
    material = "blood",
    panel_family = "final_qPCR_ddPCR_panel",
    panel_role = "supporting_blood_sensitivity_panel",
    gene_df = supporting_blood_panel,
    case_label = "BP",
    control_label = "BC",
    positive_label = "BP"
  ),
  Exploratory_urine_3gene_panel = list(
    material = "urine",
    panel_family = "final_qPCR_ddPCR_panel",
    panel_role = "exploratory_urine_AGMAT_anchored_panel",
    gene_df = exploratory_urine_panel,
    case_label = "UP",
    control_label = "UC",
    positive_label = "UP"
  ),
  Blood_DCAF17_single_anchor = list(
    material = "blood",
    panel_family = "single_gene_anchor",
    panel_role = "leading_blood_single_gene_candidate",
    gene_df = blood_anchor,
    case_label = "BP",
    control_label = "BC",
    positive_label = "BP"
  ),
  Urine_AGMAT_single_anchor = list(
    material = "urine",
    panel_family = "single_gene_anchor",
    panel_role = "leading_urine_single_gene_candidate",
    gene_df = urine_anchor,
    case_label = "UP",
    control_label = "UC",
    positive_label = "UP"
  )
)

panel_results <- list()

for (nm in names(panel_objects)) {
  p <- panel_objects[[nm]]

  cat("  Evaluating:", nm, "\n")

  panel_results[[nm]] <- evaluate_panel(
    expr_mat = log2rpm_mat,
    raw_counts_mat = counts_mat,
    meta = sample_meta,
    panel_name = nm,
    panel_family = p$panel_family,
    panel_role = p$panel_role,
    gene_direction_df = p$gene_df,
    case_label = p$case_label,
    control_label = p$control_label,
    positive_label = p$positive_label,
    material = p$material
  )
}

panel_performance <- dplyr::bind_rows(lapply(panel_results, `[[`, "summary")) %>%
  dplyr::mutate(
    loocv_p_wilcox_BH = p.adjust(loocv_p_wilcox, method = "BH"),
    apparent_p_wilcox_BH = p.adjust(apparent_p_wilcox, method = "BH"),
    manuscript_priority = dplyr::case_when(
      panel_role == "primary_translational_blood_panel" ~ 1,
      panel_role == "supporting_blood_sensitivity_panel" ~ 2,
      panel_role == "exploratory_urine_AGMAT_anchored_panel" ~ 3,
      panel_role == "leading_blood_single_gene_candidate" ~ 4,
      panel_role == "leading_urine_single_gene_candidate" ~ 5,
      TRUE ~ 99
    )
  ) %>%
  dplyr::arrange(manuscript_priority)

panel_apparent_scores <- dplyr::bind_rows(lapply(panel_results, `[[`, "apparent_scores"))
panel_loocv_scores <- dplyr::bind_rows(lapply(panel_results, `[[`, "loocv_scores"))
panel_gene_presence <- dplyr::bind_rows(lapply(panel_results, `[[`, "gene_presence"))

############################################################
# 7. Final qPCR/ddPCR validation panel table
############################################################

gene_annotation <- data.frame(
  gene = c(
    "CD177", "HK3", "IRAK3", "CARD11", "DCAF17",
    "IKZF2", "CNTRL", "CYBRD1", "AGMAT"
  ),
  expected_direction_in_sepsis = c(
    "up", "up", "up", "down", "down",
    "down", "up", "up", "down"
  ),
  biological_axis = c(
    "neutrophil/myeloid activation",
    "myeloid glycolysis / inflammatory metabolism",
    "innate immune regulation / endotoxin tolerance axis",
    "adaptive lymphocyte signaling",
    "leading blood single-gene classifier; reduced in sepsis",
    "lymphoid / T-cell-associated suppression marker",
    "urine exploratory co-marker; increased in sepsis urine",
    "urine exploratory co-marker; increased in sepsis urine",
    "leading urine single-gene classifier; reduced in sepsis urine"
  ),
  translational_comment = c(
    "Biologically interpretable positive blood marker.",
    "Biologically interpretable positive blood marker.",
    "Biologically interpretable positive blood marker.",
    "Negative adaptive/lymphoid blood axis marker.",
    "Anchor gene for preferred blood qPCR/ddPCR panel.",
    "Alternative negative lymphoid marker for supporting blood panel.",
    "Exploratory urine co-marker; requires independent validation.",
    "Exploratory urine co-marker; requires independent validation.",
    "Anchor gene for urine qPCR/ddPCR panel."
  ),
  stringsAsFactors = FALSE
)

final_validation_panel <- dplyr::bind_rows(
  primary_blood_panel %>%
    dplyr::mutate(
      material = "blood",
      panel_name = "Primary blood 5-gene panel",
      panel_role = "primary_translational_blood_panel",
      priority = "primary"
    ),
  supporting_blood_panel %>%
    dplyr::mutate(
      material = "blood",
      panel_name = "Supporting blood 5-gene panel",
      panel_role = "supporting_blood_sensitivity_panel",
      priority = "supporting"
    ),
  exploratory_urine_panel %>%
    dplyr::mutate(
      material = "urine",
      panel_name = "Exploratory urine 3-gene panel",
      panel_role = "exploratory_urine_AGMAT_anchored_panel",
      priority = "exploratory"
    )
) %>%
  dplyr::mutate(gene = clean_gene_symbol(gene)) %>%
  dplyr::left_join(gene_annotation, by = "gene") %>%
  dplyr::left_join(
    panel_gene_presence %>%
      dplyr::select(panel_role, material, gene, present, mean_raw_count, detection_raw_gt10) %>%
      dplyr::distinct(panel_role, material, gene, .keep_all = TRUE),
    by = c("panel_role", "material", "gene")
  ) %>%
  dplyr::mutate(
    assay_recommendation = dplyr::case_when(
      material == "blood" ~ "Validate in whole blood or leukocyte RNA by qPCR/ddPCR.",
      material == "urine" ~ "Validate in urine sediment / urinary cellular RNA; consider normalization to RNA input and stable reference genes.",
      TRUE ~ "Validate by qPCR/ddPCR."
    ),
    qPCR_ddPCR_status = dplyr::case_when(
      priority == "primary" ~ "recommended_for_primary_validation",
      priority == "supporting" ~ "recommended_as_sensitivity_validation",
      priority == "exploratory" ~ "exploratory_validation_only",
      TRUE ~ "candidate"
    )
  ) %>%
  dplyr::arrange(
    factor(priority, levels = c("primary", "supporting", "exploratory")),
    factor(direction, levels = c("up", "down")),
    gene
  )

single_anchor_table <- dplyr::bind_rows(
  blood_anchor %>%
    dplyr::mutate(
      material = "blood",
      anchor_role = "leading_blood_single_gene_candidate",
      panel_name = "Blood DCAF17 single anchor"
    ),
  urine_anchor %>%
    dplyr::mutate(
      material = "urine",
      anchor_role = "leading_urine_single_gene_candidate",
      panel_name = "Urine AGMAT single anchor"
    )
) %>%
  dplyr::mutate(gene = clean_gene_symbol(gene)) %>%
  dplyr::left_join(gene_annotation, by = "gene")

reference_gene_suggestions <- data.frame(
  material = c(
    "blood",
    "blood",
    "blood",
    "blood",
    "urine sediment",
    "urine sediment",
    "urine sediment",
    "urine sediment",
    "technical control",
    "technical control"
  ),
  candidate_reference_gene_or_control = c(
    "PPIB",
    "HPRT1",
    "TBP",
    "RPLP0",
    "PPIA",
    "HPRT1",
    "TBP",
    "RPLP0",
    "ERCC spike-in",
    "no-template / no-RT controls"
  ),
  use_type = c(
    "candidate endogenous normalizer",
    "candidate endogenous normalizer",
    "candidate endogenous normalizer",
    "candidate endogenous normalizer",
    "candidate endogenous normalizer",
    "candidate endogenous normalizer",
    "candidate endogenous normalizer",
    "candidate endogenous normalizer",
    "external technical control",
    "PCR contamination / genomic DNA control"
  ),
  note = c(
    "Must be empirically stability-tested in blood sepsis/control RNA.",
    "Must be empirically stability-tested in blood sepsis/control RNA.",
    "Often useful; must be stability-tested.",
    "Use carefully because ribosomal-related programs may shift in sepsis.",
    "Candidate for urine sediment; must be empirically stability-tested.",
    "Candidate for urine sediment; must be empirically stability-tested.",
    "Candidate for urine sediment; often useful but must be tested.",
    "Use carefully because urine cellular composition varies.",
    "Use as technical control only, not as biological biomarker.",
    "Required for qPCR/ddPCR assay quality control."
  ),
  stringsAsFactors = FALSE
)

############################################################
# 8. Clean expression table without many-to-many duplicates
############################################################

selected_gene_material_table <- final_validation_panel %>%
  dplyr::select(material, gene, direction, biological_axis) %>%
  dplyr::distinct(material, gene, .keep_all = TRUE)

selected_expr_long <- lapply(seq_len(nrow(selected_gene_material_table)), function(i) {
  g <- selected_gene_material_table$gene[i]
  mat <- selected_gene_material_table$material[i]

  if (!(g %in% rownames(log2rpm_mat))) {
    return(data.frame())
  }

  groups_keep <- if (mat == "blood") {
    c("BC", "BP")
  } else {
    c("UC", "UP")
  }

  sample_ids <- sample_meta %>%
    dplyr::filter(group %in% groups_keep) %>%
    dplyr::pull(sample_id)

  sample_ids <- intersect(sample_ids, colnames(log2rpm_mat))

  data.frame(
    material = mat,
    gene = g,
    direction = selected_gene_material_table$direction[i],
    biological_axis = selected_gene_material_table$biological_axis[i],
    sample_id = sample_ids,
    group = sample_meta$group[match(sample_ids, sample_meta$sample_id)],
    log2rpm = as.numeric(log2rpm_mat[g, sample_ids]),
    raw_count = as.numeric(counts_mat[g, sample_ids]),
    stringsAsFactors = FALSE
  )
}) %>%
  dplyr::bind_rows() %>%
  dplyr::mutate(
    panel_gene_label = paste0(gene, " (", material, ")"),
    group = factor(group, levels = c("BC", "BP", "UC", "UP")),
    material = factor(material, levels = c("blood", "urine"))
  )

duplicate_check_expression <- selected_expr_long %>%
  dplyr::count(material, gene, sample_id) %>%
  dplyr::filter(n > 1)

cat("Duplicate rows in selected expression table:", nrow(duplicate_check_expression), "\n\n")

############################################################
# 9. Figures
############################################################

cat("Creating clean figures...\n")

theme_clean <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey90", color = "grey35"),
      strip.text = element_text(face = "bold"),
      legend.position = "top",
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black")
    )
}

performance_plot_df <- panel_performance %>%
  dplyr::mutate(
    display_label = dplyr::case_when(
      panel_name == "Primary_blood_5gene_panel" ~ "Blood\nprimary\n5-gene",
      panel_name == "Supporting_blood_5gene_panel" ~ "Blood\nsupporting\n5-gene",
      panel_name == "Exploratory_urine_3gene_panel" ~ "Urine\nexploratory\n3-gene",
      panel_name == "Blood_DCAF17_single_anchor" ~ "Blood\nDCAF17\nsingle",
      panel_name == "Urine_AGMAT_single_anchor" ~ "Urine\nAGMAT\nsingle",
      TRUE ~ panel_name
    ),
    marker_type = dplyr::case_when(
      panel_family == "single_gene_anchor" ~ "Single-gene anchor",
      TRUE ~ "Multi-gene panel"
    ),
    material_label = dplyr::case_when(
      material == "blood" ~ "Blood",
      material == "urine" ~ "Urine",
      TRUE ~ material
    )
  )

fig_performance <- ggplot(
  performance_plot_df,
  aes(x = display_label, y = loocv_auc_oriented, fill = marker_type)
) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(
    aes(label = sprintf("%.3f", loocv_auc_oriented)),
    vjust = -0.35,
    size = 3.4
  ) +
  geom_hline(
    yintercept = 0.95,
    linetype = "dotted",
    color = "grey35"
  ) +
  facet_wrap(~ material_label, scales = "free_x") +
  coord_cartesian(ylim = c(0, 1.08), clip = "off") +
  scale_fill_manual(
    values = c(
      "Single-gene anchor" = "#00A6B2",
      "Multi-gene panel" = "#F8766D"
    )
  ) +
  theme_clean(base_size = 12) +
  labs(
    title = "Final qPCR/ddPCR candidate panels",
    subtitle = "Internal LOOCV performance in the discovery cohort",
    x = NULL,
    y = "LOOCV AUC",
    fill = NULL
  )

save_plot_png_pdf_tiff(
  fig_performance,
  "126b_final_qPCR_ddPCR_panel_LOOCV_AUC",
  width = 8.5,
  height = 5.2,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

score_plot_df <- panel_loocv_scores %>%
  dplyr::mutate(
    display_label = dplyr::case_when(
      panel_name == "Primary_blood_5gene_panel" ~ "Blood: primary 5-gene panel",
      panel_name == "Supporting_blood_5gene_panel" ~ "Blood: supporting 5-gene panel",
      panel_name == "Exploratory_urine_3gene_panel" ~ "Urine: exploratory 3-gene panel",
      panel_name == "Blood_DCAF17_single_anchor" ~ "Blood: DCAF17 single",
      panel_name == "Urine_AGMAT_single_anchor" ~ "Urine: AGMAT single",
      TRUE ~ panel_name
    )
  )

fig_scores <- ggplot(
  score_plot_df,
  aes(x = group, y = score_oriented, fill = group)
) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.72) +
  geom_jitter(width = 0.10, size = 1.7, alpha = 0.85) +
  facet_wrap(~ display_label, scales = "free_y", ncol = 3) +
  theme_clean(base_size = 11) +
  labs(
    title = "LOOCV score distributions for final candidate panels",
    x = NULL,
    y = "LOOCV oriented score",
    fill = NULL
  )

save_plot_png_pdf_tiff(
  fig_scores,
  "126b_final_qPCR_ddPCR_panel_LOOCV_score_distributions",
  width = 10.5,
  height = 6.2,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

fig_expr <- ggplot(
  selected_expr_long,
  aes(x = group, y = log2rpm, fill = group)
) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.72) +
  geom_jitter(width = 0.10, size = 1.35, alpha = 0.80) +
  facet_wrap(~ gene, scales = "free_y", ncol = 4) +
  theme_clean(base_size = 10) +
  labs(
    title = "Expression of final qPCR/ddPCR validation-panel genes",
    subtitle = "ERCC spike-ins excluded from biomarker candidate selection",
    x = NULL,
    y = "log2(RPM + 1)",
    fill = NULL
  )

save_plot_png_pdf_tiff(
  fig_expr,
  "126b_final_qPCR_ddPCR_panel_gene_expression_no_duplicates",
  width = 11,
  height = 7,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

# Separate blood expression figure
fig_expr_blood <- selected_expr_long %>%
  dplyr::filter(material == "blood") %>%
  ggplot(aes(x = group, y = log2rpm, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.72) +
  geom_jitter(width = 0.10, size = 1.5, alpha = 0.80) +
  facet_wrap(~ gene, scales = "free_y", ncol = 5) +
  theme_clean(base_size = 10) +
  labs(
    title = "Primary and supporting blood qPCR/ddPCR candidate genes",
    x = NULL,
    y = "log2(RPM + 1)",
    fill = NULL
  )

save_plot_png_pdf_tiff(
  fig_expr_blood,
  "126b_blood_qPCR_ddPCR_candidate_gene_expression",
  width = 11,
  height = 4.5,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

# Separate urine expression figure
fig_expr_urine <- selected_expr_long %>%
  dplyr::filter(material == "urine") %>%
  ggplot(aes(x = group, y = log2rpm, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.72) +
  geom_jitter(width = 0.10, size = 1.6, alpha = 0.80) +
  facet_wrap(~ gene, scales = "free_y", ncol = 3) +
  theme_clean(base_size = 10) +
  labs(
    title = "Exploratory urine qPCR/ddPCR candidate genes",
    subtitle = "AGMAT-anchored panel; requires independent validation",
    x = NULL,
    y = "log2(RPM + 1)",
    fill = NULL
  )

save_plot_png_pdf_tiff(
  fig_expr_urine,
  "126b_urine_qPCR_ddPCR_candidate_gene_expression",
  width = 8,
  height = 4.5,
  dpi = fig_dpi,
  tiff_res = tiff_dpi
)

############################################################
# 10. Manuscript-ready tables
############################################################

manuscript_panel_table <- panel_performance %>%
  dplyr::transmute(
    panel_name = dplyr::case_when(
      panel_name == "Primary_blood_5gene_panel" ~ "Primary blood 5-gene qPCR/ddPCR candidate panel",
      panel_name == "Supporting_blood_5gene_panel" ~ "Supporting blood 5-gene sensitivity panel",
      panel_name == "Exploratory_urine_3gene_panel" ~ "Exploratory urine 3-gene AGMAT-anchored panel",
      panel_name == "Blood_DCAF17_single_anchor" ~ "Blood single-gene anchor",
      panel_name == "Urine_AGMAT_single_anchor" ~ "Urine single-gene anchor",
      TRUE ~ panel_name
    ),
    material,
    role = panel_role,
    genes = all_genes,
    gene_directions,
    n_samples,
    n_case,
    n_control,
    apparent_auc = round(apparent_auc_oriented, 3),
    loocv_auc = round(loocv_auc_oriented, 3),
    loocv_p_wilcox = signif(loocv_p_wilcox, 3),
    loocv_p_wilcox_BH = signif(loocv_p_wilcox_BH, 3),
    interpretation = dplyr::case_when(
      panel_role == "primary_translational_blood_panel" ~ "Preferred compact blood validation panel combining myeloid activation, adaptive/lymphoid suppression and DCAF17 anchor.",
      panel_role == "supporting_blood_sensitivity_panel" ~ "Supporting blood panel showing robustness of the myeloid-up/adaptive-down axis.",
      panel_role == "exploratory_urine_AGMAT_anchored_panel" ~ "Exploratory urine panel anchored by AGMAT; requires independent validation due to small urine control group.",
      panel_role == "leading_blood_single_gene_candidate" ~ "Leading blood single-gene candidate; not sufficient alone as final clinical panel.",
      panel_role == "leading_urine_single_gene_candidate" ~ "Leading urine single-gene candidate and anchor for future urine validation.",
      TRUE ~ "Candidate panel."
    )
  )

############################################################
# 11. Text summaries and captions
############################################################

primary_row <- panel_performance %>%
  dplyr::filter(panel_name == "Primary_blood_5gene_panel") %>%
  dplyr::slice(1)

supporting_row <- panel_performance %>%
  dplyr::filter(panel_name == "Supporting_blood_5gene_panel") %>%
  dplyr::slice(1)

urine_row <- panel_performance %>%
  dplyr::filter(panel_name == "Exploratory_urine_3gene_panel") %>%
  dplyr::slice(1)

dcaf17_row <- panel_performance %>%
  dplyr::filter(panel_name == "Blood_DCAF17_single_anchor") %>%
  dplyr::slice(1)

agmat_row <- panel_performance %>%
  dplyr::filter(panel_name == "Urine_AGMAT_single_anchor") %>%
  dplyr::slice(1)

summary_en <- paste0(
  "Script 126b completed successfully.\n\n",
  "Final clean qPCR/ddPCR validation package:\n\n",
  "Primary blood panel:\n",
  "- Genes: CD177, HK3, IRAK3, CARD11, DCAF17\n",
  "- Biological structure: myeloid/neutrophil activation UP + adaptive/lymphoid suppression DOWN + DCAF17 anchor\n",
  "- LOOCV AUC: ", round(primary_row$loocv_auc_oriented, 3), "\n\n",
  "Supporting blood panel:\n",
  "- Genes: CD177, HK3, IRAK3, CARD11, IKZF2\n",
  "- LOOCV AUC: ", round(supporting_row$loocv_auc_oriented, 3), "\n\n",
  "Exploratory urine panel:\n",
  "- Genes: CNTRL, CYBRD1, AGMAT\n",
  "- LOOCV AUC: ", round(urine_row$loocv_auc_oriented, 3), "\n",
  "- Interpretation: AGMAT-anchored exploratory urine panel requiring independent validation.\n\n",
  "Single-gene anchors:\n",
  "- Blood DCAF17 LOOCV AUC: ", round(dcaf17_row$loocv_auc_oriented, 3), "\n",
  "- Urine AGMAT LOOCV AUC: ", round(agmat_row$loocv_auc_oriented, 3), "\n\n",
  "Important correction in Script 126b:\n",
  "ERCC spike-ins were excluded from urine biomarker candidate selection and are retained only as technical controls. ",
  "The selected expression table was rebuilt without many-to-many duplicated rows.\n\n",
  "Manuscript interpretation:\n",
  "The blood panel is the preferred translational qPCR/ddPCR candidate panel. ",
  "DCAF17 and AGMAT should be described as single-gene anchors. ",
  "The urine panel is exploratory because of the smaller urine control group and should be validated independently.\n"
)

summary_ru <- paste0(
  "Script 126b completed successfully.\n\n",
  "Финальный clean qPCR/ddPCR validation package:\n\n",
  "Основная blood panel:\n",
  "- Гены: CD177, HK3, IRAK3, CARD11, DCAF17\n",
  "- Биологическая структура: myeloid/neutrophil activation UP + adaptive/lymphoid suppression DOWN + DCAF17 anchor\n",
  "- LOOCV AUC: ", round(primary_row$loocv_auc_oriented, 3), "\n\n",
  "Supporting blood panel:\n",
  "- Гены: CD177, HK3, IRAK3, CARD11, IKZF2\n",
  "- LOOCV AUC: ", round(supporting_row$loocv_auc_oriented, 3), "\n\n",
  "Exploratory urine panel:\n",
  "- Гены: CNTRL, CYBRD1, AGMAT\n",
  "- LOOCV AUC: ", round(urine_row$loocv_auc_oriented, 3), "\n",
  "- Интерпретация: AGMAT-anchored exploratory urine panel, требующая независимой валидации.\n\n",
  "Single-gene anchors:\n",
  "- Blood DCAF17 LOOCV AUC: ", round(dcaf17_row$loocv_auc_oriented, 3), "\n",
  "- Urine AGMAT LOOCV AUC: ", round(agmat_row$loocv_auc_oriented, 3), "\n\n",
  "Важное исправление в Script 126b:\n",
  "ERCC spike-ins исключены из urine biomarker candidate selection и оставлены только как technical controls. ",
  "Таблица selected expression перестроена без many-to-many duplicated rows.\n\n",
  "Интерпретация для рукописи:\n",
  "Blood panel является предпочтительной translational qPCR/ddPCR candidate panel. ",
  "DCAF17 и AGMAT следует описывать как single-gene anchors. ",
  "Urine panel остается exploratory из-за меньшей группы urine controls и требует независимой валидации.\n"
)

writeLines(summary_en, file.path(text_dir, "126b_summary_EN.txt"))
writeLines(summary_ru, file.path(text_dir, "126b_summary_RU.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "126b_summary_EN_RU.txt")
)

results_text_en <- paste0(
  "A final clean qPCR/ddPCR validation package was generated after excluding ERCC spike-ins from urine biomarker candidate selection. ",
  "The preferred blood validation panel comprised CD177, HK3, IRAK3, CARD11 and DCAF17, combining upregulated myeloid/neutrophil inflammatory markers with downregulated adaptive/lymphoid and DCAF17 anchor components. ",
  "This five-gene panel achieved internal LOOCV AUC = ", round(primary_row$loocv_auc_oriented, 3), ". ",
  "A supporting blood panel replacing DCAF17 with IKZF2 achieved LOOCV AUC = ", round(supporting_row$loocv_auc_oriented, 3), ", supporting the robustness of the myeloid-up/adaptive-down blood signature. ",
  "In urine, the AGMAT-anchored exploratory panel comprising CNTRL, CYBRD1 and AGMAT achieved LOOCV AUC = ", round(urine_row$loocv_auc_oriented, 3), ", but should be interpreted cautiously because of the smaller urine control group and the need for independent validation. ",
  "DCAF17 and AGMAT remained leading single-gene anchors, with LOOCV AUC values of ", round(dcaf17_row$loocv_auc_oriented, 3), " and ", round(agmat_row$loocv_auc_oriented, 3), ", respectively."
)

results_text_ru <- paste0(
  "Был сформирован финальный clean qPCR/ddPCR validation package после исключения ERCC spike-ins из отбора urine biomarker candidates. ",
  "Предпочтительная blood validation panel включала CD177, HK3, IRAK3, CARD11 и DCAF17, объединяя повышенные myeloid/neutrophil inflammatory markers со сниженными adaptive/lymphoid и DCAF17 anchor components. ",
  "Эта пятигенная панель достигла внутреннего LOOCV AUC = ", round(primary_row$loocv_auc_oriented, 3), ". ",
  "Supporting blood panel, где DCAF17 заменен на IKZF2, достигла LOOCV AUC = ", round(supporting_row$loocv_auc_oriented, 3), ", что поддерживает устойчивость myeloid-up/adaptive-down blood signature. ",
  "В моче AGMAT-anchored exploratory panel, включающая CNTRL, CYBRD1 и AGMAT, достигла LOOCV AUC = ", round(urine_row$loocv_auc_oriented, 3), ", но должна трактоваться осторожно из-за меньшей группы urine controls и необходимости независимой валидации. ",
  "DCAF17 и AGMAT остались leading single-gene anchors с LOOCV AUC ", round(dcaf17_row$loocv_auc_oriented, 3), " и ", round(agmat_row$loocv_auc_oriented, 3), " соответственно."
)

writeLines(results_text_en, file.path(text_dir, "126b_results_text_EN.txt"))
writeLines(results_text_ru, file.path(text_dir, "126b_results_text_RU.txt"))
writeLines(
  paste(results_text_en, "\n\n", results_text_ru),
  file.path(text_dir, "126b_results_text_EN_RU.txt")
)

caption_en <- paste0(
  "Figure X. Final qPCR/ddPCR candidate biomarker panels for sepsis. ",
  "The primary blood panel combined upregulated myeloid/neutrophil inflammatory genes (CD177, HK3, IRAK3) with downregulated adaptive/lymphoid and anchor genes (CARD11, DCAF17). ",
  "The exploratory urine panel combined CNTRL and CYBRD1 with the AGMAT anchor. ",
  "ERCC spike-ins were excluded from biomarker candidate selection and retained only as technical controls. ",
  "All AUC values represent internal LOOCV discovery-cohort performance and require independent validation."
)

caption_ru <- paste0(
  "Рисунок X. Финальные qPCR/ddPCR candidate biomarker panels для сепсиса. ",
  "Основная blood panel объединяла повышенные myeloid/neutrophil inflammatory genes (CD177, HK3, IRAK3) со сниженными adaptive/lymphoid и anchor genes (CARD11, DCAF17). ",
  "Exploratory urine panel объединяла CNTRL и CYBRD1 с AGMAT anchor. ",
  "ERCC spike-ins были исключены из biomarker candidate selection и оставлены только как technical controls. ",
  "Все AUC отражают внутреннюю LOOCV-эффективность discovery-когорты и требуют независимой валидации."
)

writeLines(caption_en, file.path(text_dir, "126b_figure_caption_EN.txt"))
writeLines(caption_ru, file.path(text_dir, "126b_figure_caption_RU.txt"))
writeLines(
  paste(caption_en, "\n\n", caption_ru),
  file.path(text_dir, "126b_figure_caption_EN_RU.txt")
)

############################################################
# 12. Export workbook
############################################################

cat("Exporting Excel workbook...\n")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "counts_file",
    "output_folder",
    "main_correction_1",
    "main_correction_2",
    "primary_blood_panel",
    "supporting_blood_panel",
    "exploratory_urine_panel",
    "blood_anchor",
    "urine_anchor"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    counts_file,
    out_dir,
    "ERCC spike-ins excluded from urine biomarker candidate selection.",
    "Selected expression table rebuilt without many-to-many duplicated rows.",
    "CD177;HK3;IRAK3;CARD11;DCAF17",
    "CD177;HK3;IRAK3;CARD11;IKZF2",
    "CNTRL;CYBRD1;AGMAT",
    "DCAF17",
    "AGMAT"
  ),
  stringsAsFactors = FALSE
)

sheets <- list(
  "00_run_info" = run_info,
  "01_final_validation_panel" = final_validation_panel,
  "02_manuscript_panel_table" = manuscript_panel_table,
  "03_panel_performance" = panel_performance,
  "04_panel_gene_presence" = panel_gene_presence,
  "05_single_anchor_table" = single_anchor_table,
  "06_reference_controls" = reference_gene_suggestions,
  "07_urine_screen_clean_top500" = urine_single_screen_clean %>% dplyr::slice_head(n = 500),
  "08_urine_candidate_pool_no_ERCC" = urine_clean_candidate_pool,
  "09_ERCC_genes_detected" = ercc_gene_table,
  "10_panel_LOOCV_scores" = panel_loocv_scores,
  "11_panel_apparent_scores" = panel_apparent_scores,
  "12_selected_expression_no_dups" = selected_expr_long,
  "13_duplicate_check_expression" = duplicate_check_expression
)

main_xlsx <- file.path(table_dir, "126b_final_clean_qPCR_ddPCR_validation_panel.xlsx")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

############################################################
# 13. Export CSV key tables
############################################################

write.csv(
  final_validation_panel,
  file.path(table_dir, "126b_final_validation_panel.csv"),
  row.names = FALSE
)

write.csv(
  manuscript_panel_table,
  file.path(table_dir, "126b_manuscript_panel_table.csv"),
  row.names = FALSE
)

write.csv(
  panel_performance,
  file.path(table_dir, "126b_panel_performance.csv"),
  row.names = FALSE
)

write.csv(
  urine_clean_candidate_pool,
  file.path(table_dir, "126b_urine_candidate_pool_no_ERCC.csv"),
  row.names = FALSE
)

write.csv(
  reference_gene_suggestions,
  file.path(table_dir, "126b_reference_controls.csv"),
  row.names = FALSE
)

############################################################
# 14. Verification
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

verification_file <- file.path(table_dir, "126b_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

############################################################
# 15. Final console message
############################################################

cat("\nScript 126b completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "126b_final_validation_panel.csv")), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "126b_manuscript_panel_table.csv")), "\n", sep = "")
cat("4) ", normalizePath(file.path(table_dir, "126b_panel_performance.csv")), "\n", sep = "")
cat("5) ", normalizePath(file.path(text_dir, "126b_summary_RU.txt")), "\n", sep = "")
cat("6) ", normalizePath(file.path(text_dir, "126b_summary_EN.txt")), "\n", sep = "")
cat("7) ", normalizePath(file.path(text_dir, "126b_results_text_EN_RU.txt")), "\n", sep = "")
cat("8) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("9) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nClean final panels:\n")
cat("- Primary blood panel: CD177; HK3; IRAK3; CARD11; DCAF17\n")
cat("- Supporting blood panel: CD177; HK3; IRAK3; CARD11; IKZF2\n")
cat("- Exploratory urine panel: CNTRL; CYBRD1; AGMAT\n")
cat("- Blood anchor: DCAF17\n")
cat("- Urine anchor: AGMAT\n")

cat("\nKey correction checks:\n")
cat("- ERCC genes in clean urine candidate pool: ", sum(is_ercc_gene(urine_clean_candidate_pool$gene)), "\n", sep = "")
cat("- Duplicate rows in selected expression table: ", nrow(duplicate_check_expression), "\n", sep = "")

cat("\nOpen first:\n")
cat("01_final_validation_panel\n")
cat("02_manuscript_panel_table\n")
cat("03_panel_performance\n")
cat("06_reference_controls\n")
cat("08_urine_candidate_pool_no_ERCC\n")
cat("126b_results_text_EN_RU.txt\n")

cat("\nPanel performance:\n")
print(
  panel_performance %>%
    dplyr::select(
      panel_name,
      material,
      panel_role,
      all_genes,
      loocv_auc_oriented,
      loocv_p_wilcox,
      loocv_p_wilcox_BH,
      status
    )
)

cat("\nDone.\n")