############################################################
# Script 125: Compare single markers vs multi-gene panels
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Compare leading single-gene biomarkers and multi-gene panels:
#
#   Blood diagnostic comparison:
#     - SeptiCyte-like benchmark
#     - DCAF17 alone
#     - Representative blood myeloid/lymphoid panel
#     - Hybrid blood panel: representative genes + DCAF17
#
#   Urine diagnostic comparison:
#     - SeptiCyte-like benchmark
#     - AGMAT alone
#
#   Urine renal/severity comparison:
#     - Creatinine-associated urine panel, High vs Low creatinine
#       within urine sepsis samples, if creatinine metadata is found
#
#   Paired blood+urine comparison:
#     - DCAF17 + AGMAT
#     - Blood representative panel + AGMAT
#     - Blood hybrid panel + AGMAT
#
# Key idea:
#   A single marker can be a strong candidate biomarker, but a
#   clinically robust panel is usually multi-gene. This script tests
#   whether multi-gene panels provide stable performance beyond the
#   leading single-gene markers.
#
# Output:
#   - Excel workbook with AUC, LOOCV, gene presence, predictions
#   - Figures
#   - EN/RU summary text
############################################################

cat("Running Script 125: compare single markers vs multi-gene panels\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

out_dir   <- file.path("results", "panel_comparison_125")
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

# Manual creatinine metadata settings.
# Keep NA for automatic search. If automatic search fails, set these manually.
manual_creatinine_file <- NA_character_
manual_creatinine_sheet <- NA_character_
manual_creatinine_sample_col <- NA_character_
manual_creatinine_patient_col <- NA_character_
manual_creatinine_value_col <- NA_character_

creatinine_threshold_umol_l <- 110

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
      wilcox.test(x_case, x_ctrl)$p.value,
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
  pred <- ifelse(df$score >= th, positive_label, paste0("not_", positive_label))
  y_bin <- ifelse(df$y == positive_label, 1, 0)
  pred_bin <- ifelse(pred == positive_label, 1, 0)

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

############################################################
# 3. Read count matrix and make log2 RPM matrix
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

# RPM and log2 RPM
rpm_mat <- sweep(counts_mat, 2, colSums(counts_mat, na.rm = TRUE), "/") * 1e6
log2rpm_mat <- log2(rpm_mat + 1)

cat("Count matrix:", nrow(counts_mat), "genes x", ncol(counts_mat), "samples\n")
cat("Detected sample groups:\n")
print(table(sample_meta$group))
cat("\n")

############################################################
# 4. Panel definitions
############################################################

septicyte_up <- c("PLAC8", "LAMP1")
septicyte_down <- c("PLA2G7", "CEACAM4")

blood_myeloid_up <- c(
  "CD177",
  "HK3",
  "IRAK3",
  "PFKFB3",
  "S100A12",
  "MMP9"
)

blood_adaptive_down <- c(
  "CARD11",
  "IKZF2",
  "NR1D2",
  "P2RY10",
  "RPS6",
  "ST6GAL1"
)

blood_dcaf17_down <- c("DCAF17")

urine_agmat_down <- c("AGMAT")

urine_creatinine_high_up <- c(
  "TAGAP",
  "PYGL",
  "DNAJB1",
  "KLF2",
  "BTG1",
  "CDA"
)

urine_creatinine_high_down <- c(
  "ZNF365",
  "C18ORF62",
  "LOC644554",
  "KANK2",
  "FLG2",
  "TDRD10"
)

panel_definitions <- list(
  Blood_SeptiCyte_like = list(
    matrix = "blood",
    comparison = "BP_vs_BC",
    positive_label = "BP",
    case_label = "BP",
    control_label = "BC",
    category = "benchmark",
    up_genes = septicyte_up,
    down_genes = septicyte_down,
    interpretation = "External SeptiCyte-like benchmark blood score."
  ),

  Blood_DCAF17_single = list(
    matrix = "blood",
    comparison = "BP_vs_BC",
    positive_label = "BP",
    case_label = "BP",
    control_label = "BC",
    category = "single_gene_candidate",
    up_genes = character(0),
    down_genes = blood_dcaf17_down,
    interpretation = "Leading single-gene blood candidate; reduced in sepsis."
  ),

  Blood_representative_myeloid_lymphoid_panel = list(
    matrix = "blood",
    comparison = "BP_vs_BC",
    positive_label = "BP",
    case_label = "BP",
    control_label = "BC",
    category = "biological_multigene_panel",
    up_genes = blood_myeloid_up,
    down_genes = blood_adaptive_down,
    interpretation = "Representative blood sepsis biology panel: myeloid/inflammatory UP and adaptive/lymphoid DOWN."
  ),

  Blood_hybrid_DCAF17_myeloid_lymphoid_panel = list(
    matrix = "blood",
    comparison = "BP_vs_BC",
    positive_label = "BP",
    case_label = "BP",
    control_label = "BC",
    category = "hybrid_multigene_panel",
    up_genes = blood_myeloid_up,
    down_genes = c(blood_adaptive_down, blood_dcaf17_down),
    interpretation = "Hybrid blood panel combining interpretable sepsis biology and leading DCAF17 classifier."
  ),

  Urine_SeptiCyte_like = list(
    matrix = "urine",
    comparison = "UP_vs_UC",
    positive_label = "UP",
    case_label = "UP",
    control_label = "UC",
    category = "benchmark_off_label",
    up_genes = septicyte_up,
    down_genes = septicyte_down,
    interpretation = "Off-label SeptiCyte-like benchmark score in urine."
  ),

  Urine_AGMAT_single = list(
    matrix = "urine",
    comparison = "UP_vs_UC",
    positive_label = "UP",
    case_label = "UP",
    control_label = "UC",
    category = "single_gene_candidate",
    up_genes = character(0),
    down_genes = urine_agmat_down,
    interpretation = "Leading single-gene urine candidate; reduced in sepsis urine."
  )
)

creatinine_panel_definition <- list(
  Urine_creatinine_renal_involvement_panel = list(
    matrix = "urine",
    comparison = "UP_high_creatinine_vs_UP_low_creatinine",
    positive_label = "High",
    case_label = "High",
    control_label = "Low",
    category = "renal_severity_multigene_panel",
    up_genes = urine_creatinine_high_up,
    down_genes = urine_creatinine_high_down,
    interpretation = "Urine renal/severity panel associated with high creatinine among sepsis urine samples."
  )
)

panel_definition_table <- dplyr::bind_rows(
  lapply(names(panel_definitions), function(nm) {
    p <- panel_definitions[[nm]]
    data.frame(
      panel_name = nm,
      matrix = p$matrix,
      comparison = p$comparison,
      category = p$category,
      positive_label = p$positive_label,
      up_genes = paste(clean_gene_symbol(p$up_genes), collapse = ";"),
      down_genes = paste(clean_gene_symbol(p$down_genes), collapse = ";"),
      n_up_defined = length(p$up_genes),
      n_down_defined = length(p$down_genes),
      interpretation = p$interpretation,
      stringsAsFactors = FALSE
    )
  }),
  lapply(names(creatinine_panel_definition), function(nm) {
    p <- creatinine_panel_definition[[nm]]
    data.frame(
      panel_name = nm,
      matrix = p$matrix,
      comparison = p$comparison,
      category = p$category,
      positive_label = p$positive_label,
      up_genes = paste(clean_gene_symbol(p$up_genes), collapse = ";"),
      down_genes = paste(clean_gene_symbol(p$down_genes), collapse = ";"),
      n_up_defined = length(p$up_genes),
      n_down_defined = length(p$down_genes),
      interpretation = p$interpretation,
      stringsAsFactors = FALSE
    )
  })
)

############################################################
# 5. Panel score functions
############################################################

panel_gene_presence <- function(expr_mat, panel_name, up_genes, down_genes) {
  up_genes <- clean_gene_symbol(up_genes)
  down_genes <- clean_gene_symbol(down_genes)

  genes <- unique(c(up_genes, down_genes))

  if (length(genes) == 0) {
    return(data.frame())
  }

  data.frame(
    panel_name = panel_name,
    gene = genes,
    direction_in_positive_class = dplyr::case_when(
      genes %in% up_genes & genes %in% down_genes ~ "both",
      genes %in% up_genes ~ "up",
      genes %in% down_genes ~ "down",
      TRUE ~ "unknown"
    ),
    present = genes %in% rownames(expr_mat),
    stringsAsFactors = FALSE
  )
}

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

  if (length(all_present) == 0) {
    return(rep(NA_real_, length(test_samples)))
  }

  train_samples <- intersect(train_samples, colnames(expr_mat))
  test_samples <- intersect(test_samples, colnames(expr_mat))

  if (length(train_samples) < 2 || length(test_samples) < 1) {
    return(rep(NA_real_, length(test_samples)))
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

  as.numeric(score)
}

evaluate_fixed_panel <- function(expr_mat,
                                 meta,
                                 panel_name,
                                 panel_def,
                                 verbose = TRUE) {

  case_label <- panel_def$case_label
  control_label <- panel_def$control_label
  positive_label <- panel_def$positive_label

  meta_sub <- meta %>%
    dplyr::filter(group %in% c(case_label, control_label)) %>%
    dplyr::filter(sample_id %in% colnames(expr_mat)) %>%
    dplyr::arrange(group, sample_id)

  if (nrow(meta_sub) < 4 || length(unique(meta_sub$group)) < 2) {
    return(list(
      summary = data.frame(
        panel_name = panel_name,
        comparison = panel_def$comparison,
        status = "skipped_insufficient_samples",
        stringsAsFactors = FALSE
      ),
      apparent_scores = data.frame(),
      loocv_predictions = data.frame(),
      gene_presence = panel_gene_presence(expr_mat, panel_name, panel_def$up_genes, panel_def$down_genes)
    ))
  }

  samples <- meta_sub$sample_id

  apparent_score <- score_panel_train_test(
    expr_mat = expr_mat,
    train_samples = samples,
    test_samples = samples,
    up_genes = panel_def$up_genes,
    down_genes = panel_def$down_genes
  )

  names(apparent_score) <- samples

  apparent_auc <- safe_auc_oriented(
    y_true = meta_sub$group,
    score = apparent_score,
    positive_label = positive_label
  )

  apparent_score_oriented <- apparent_auc$score_oriented

  apparent_p <- safe_wilcox(
    score = apparent_score_oriented,
    group = meta_sub$group,
    case_label = case_label,
    ctrl_label = control_label
  )

  apparent_acc <- accuracy_at_median(
    y_true = meta_sub$group,
    score = apparent_score_oriented,
    positive_label = positive_label
  )

  apparent_scores <- meta_sub %>%
    dplyr::mutate(
      panel_name = panel_name,
      score_raw = apparent_score,
      score_oriented = apparent_score_oriented,
      score_source = "apparent_all_samples"
    )

  loocv_score <- rep(NA_real_, length(samples))
  names(loocv_score) <- samples

  if (verbose) {
    cat("Running LOOCV:", panel_name, "\n")
  }

  for (i in seq_along(samples)) {
    test_sample <- samples[i]
    train_samples <- setdiff(samples, test_sample)

    loocv_score[i] <- score_panel_train_test(
      expr_mat = expr_mat,
      train_samples = train_samples,
      test_samples = test_sample,
      up_genes = panel_def$up_genes,
      down_genes = panel_def$down_genes
    )

    if (verbose && (i %% 10 == 0 || i == length(samples))) {
      cat("  LOOCV", i, "/", length(samples), "done\n")
    }
  }

  loocv_auc <- safe_auc_oriented(
    y_true = meta_sub$group,
    score = loocv_score,
    positive_label = positive_label
  )

  loocv_score_oriented <- loocv_auc$score_oriented

  loocv_p <- safe_wilcox(
    score = loocv_score_oriented,
    group = meta_sub$group,
    case_label = case_label,
    ctrl_label = control_label
  )

  loocv_acc <- accuracy_at_median(
    y_true = meta_sub$group,
    score = loocv_score_oriented,
    positive_label = positive_label
  )

  loocv_predictions <- meta_sub %>%
    dplyr::mutate(
      panel_name = panel_name,
      score_raw = loocv_score,
      score_oriented = loocv_score_oriented,
      score_source = "LOOCV"
    )

  gp <- panel_gene_presence(expr_mat, panel_name, panel_def$up_genes, panel_def$down_genes)

  n_up_present <- sum(gp$direction_in_positive_class == "up" & gp$present)
  n_down_present <- sum(gp$direction_in_positive_class == "down" & gp$present)
  n_total_present <- sum(gp$present)

  summary <- data.frame(
    panel_name = panel_name,
    matrix = panel_def$matrix,
    comparison = panel_def$comparison,
    category = panel_def$category,
    positive_label = positive_label,
    case_label = case_label,
    control_label = control_label,
    n_samples = nrow(meta_sub),
    n_case = sum(meta_sub$group == case_label),
    n_control = sum(meta_sub$group == control_label),
    n_up_defined = length(panel_def$up_genes),
    n_down_defined = length(panel_def$down_genes),
    n_up_present = n_up_present,
    n_down_present = n_down_present,
    n_total_present = n_total_present,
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
    interpretation = panel_def$interpretation,
    status = "completed",
    stringsAsFactors = FALSE
  )

  list(
    summary = summary,
    apparent_scores = apparent_scores,
    loocv_predictions = loocv_predictions,
    gene_presence = gp
  )
}

############################################################
# 6. Evaluate blood and urine diagnostic panels
############################################################

cat("Evaluating diagnostic panels...\n\n")

diagnostic_results <- list()

for (nm in names(panel_definitions)) {
  p <- panel_definitions[[nm]]

  res <- evaluate_fixed_panel(
    expr_mat = log2rpm_mat,
    meta = sample_meta,
    panel_name = nm,
    panel_def = p,
    verbose = TRUE
  )

  diagnostic_results[[nm]] <- res
}

diagnostic_summary <- dplyr::bind_rows(lapply(diagnostic_results, `[[`, "summary"))
diagnostic_apparent_scores <- dplyr::bind_rows(lapply(diagnostic_results, `[[`, "apparent_scores"))
diagnostic_loocv_predictions <- dplyr::bind_rows(lapply(diagnostic_results, `[[`, "loocv_predictions"))
diagnostic_gene_presence <- dplyr::bind_rows(lapply(diagnostic_results, `[[`, "gene_presence"))

diagnostic_summary$p_wilcox_loocv_BH <- p.adjust(diagnostic_summary$loocv_p_wilcox, method = "BH")
diagnostic_summary$p_wilcox_apparent_BH <- p.adjust(diagnostic_summary$apparent_p_wilcox, method = "BH")

############################################################
# 7. Creatinine metadata detection
############################################################

find_creatinine_metadata <- function(sample_meta) {
  candidate_roots <- c("data", "results", "tables")
  candidate_roots <- candidate_roots[dir.exists(candidate_roots)]

  if (length(candidate_roots) == 0) {
    return(NULL)
  }

  files <- unlist(lapply(candidate_roots, function(r) {
    list.files(r, recursive = TRUE, full.names = TRUE)
  }))

  files <- unique(files[file.exists(files)])
  files <- files[get_ext(files) %in% c("xlsx", "xls", "csv", "tsv", "txt")]

  name_like <- stringr::str_detect(
    tolower(files),
    "creatin|креат|clinical|metadata|meta|patient|пациент|sample|annotation|urine|up"
  )

  files <- files[name_like]

  files <- files[!stringr::str_detect(tolower(files), "panel_comparison_125")]
  files <- files[!stringr::str_detect(tolower(files), "/figures/")]
  files <- files[!stringr::str_detect(tolower(files), "\\\\figures\\\\")]

  if (length(files) == 0) {
    return(NULL)
  }

  sample_ids <- sample_meta$sample_id
  patient_ids <- unique(sample_meta$patient_id)
  patient_ids <- patient_ids[!is.na(patient_ids)]

  best <- NULL
  best_score <- -Inf
  diagnostics <- list()

  for (f in files) {
    ext <- get_ext(f)

    sheets <- NA_character_

    if (ext %in% c("xlsx", "xls")) {
      sheets <- tryCatch(readxl::excel_sheets(f), error = function(e) NA_character_)
    }

    for (sh in sheets) {
      dat <- safe_read_table(f, sheet = sh, n_max = 3000)

      if (is.null(dat) || nrow(dat) == 0 || ncol(dat) == 0) {
        next
      }

      cn <- colnames(dat)

      creat_cols <- grep("creat|креат", cn, ignore.case = TRUE, value = TRUE)

      if (length(creat_cols) == 0) {
        next
      }

      sample_scores <- sapply(cn, function(cc) {
        vals <- standardize_sample_names(dat[[cc]])
        sum(vals %in% sample_ids, na.rm = TRUE)
      })

      patient_scores <- sapply(cn, function(cc) {
        vals <- as.character(dat[[cc]])
        vals_digits <- stringr::str_extract(vals, "[0-9]+")
        sum(vals_digits %in% patient_ids, na.rm = TRUE)
      })

      best_sample_col <- cn[which.max(sample_scores)]
      best_patient_col <- cn[which.max(patient_scores)]

      sample_match <- max(sample_scores, na.rm = TRUE)
      patient_match <- max(patient_scores, na.rm = TRUE)

      for (creat_col in creat_cols) {
        creat_values <- to_num(dat[[creat_col]])
        nonmissing <- sum(!is.na(creat_values))

        score <- sample_match * 10 + patient_match * 5 + nonmissing

        diagnostics[[length(diagnostics) + 1]] <- data.frame(
          file = f,
          sheet = ifelse(is.na(sh), NA_character_, sh),
          creatinine_col = creat_col,
          sample_col = best_sample_col,
          patient_col = best_patient_col,
          sample_match = sample_match,
          patient_match = patient_match,
          creatinine_nonmissing = nonmissing,
          score = score,
          stringsAsFactors = FALSE
        )

        if (
          score > best_score &&
          nonmissing >= 5 &&
          (sample_match >= 5 || patient_match >= 5)
        ) {
          best_score <- score
          best <- list(
            file = f,
            sheet = sh,
            creatinine_col = creat_col,
            sample_col = best_sample_col,
            patient_col = best_patient_col,
            sample_match = sample_match,
            patient_match = patient_match,
            score = score,
            diagnostics = NULL
          )
        }
      }
    }
  }

  diagnostics_df <- if (length(diagnostics) > 0) {
    dplyr::bind_rows(diagnostics) %>%
      dplyr::arrange(dplyr::desc(score))
  } else {
    data.frame(
      note = "No creatinine metadata candidates found.",
      stringsAsFactors = FALSE
    )
  }

  if (!is.null(best)) {
    best$diagnostics <- diagnostics_df
  } else {
    best <- list(
      file = NA_character_,
      sheet = NA_character_,
      creatinine_col = NA_character_,
      sample_col = NA_character_,
      patient_col = NA_character_,
      sample_match = NA_integer_,
      patient_match = NA_integer_,
      score = NA_real_,
      diagnostics = diagnostics_df
    )
  }

  best
}

build_creatinine_sample_table <- function(sample_meta,
                                          manual_file,
                                          manual_sheet,
                                          manual_sample_col,
                                          manual_patient_col,
                                          manual_value_col,
                                          threshold) {

  detection <- NULL

  if (!is.na(manual_file) && file.exists(manual_file)) {
    dat <- safe_read_table(manual_file, sheet = manual_sheet)

    if (is.null(dat)) {
      return(list(
        sample_table = data.frame(),
        detection = list(
          file = manual_file,
          sheet = manual_sheet,
          note = "Manual file could not be read.",
          diagnostics = data.frame()
        )
      ))
    }

    detection <- list(
      file = manual_file,
      sheet = manual_sheet,
      creatinine_col = manual_value_col,
      sample_col = manual_sample_col,
      patient_col = manual_patient_col,
      sample_match = NA_integer_,
      patient_match = NA_integer_,
      score = NA_real_,
      diagnostics = data.frame(
        file = manual_file,
        sheet = manual_sheet,
        creatinine_col = manual_value_col,
        sample_col = manual_sample_col,
        patient_col = manual_patient_col,
        source = "manual",
        stringsAsFactors = FALSE
      )
    )

  } else {
    detection <- find_creatinine_metadata(sample_meta)

    if (is.null(detection) || is.na(detection$file) || !file.exists(detection$file)) {
      return(list(
        sample_table = data.frame(),
        detection = detection
      ))
    }

    dat <- safe_read_table(detection$file, sheet = detection$sheet)

    if (is.null(dat)) {
      return(list(
        sample_table = data.frame(),
        detection = detection
      ))
    }
  }

  creat_col <- detection$creatinine_col
  sample_col <- detection$sample_col
  patient_col <- detection$patient_col

  if (
    is.na(creat_col) ||
    !(creat_col %in% colnames(dat))
  ) {
    return(list(
      sample_table = data.frame(),
      detection = detection
    ))
  }

  meta_creat <- dat %>%
    dplyr::mutate(
      creatinine_value = to_num(.data[[creat_col]])
    )

  if (!is.na(sample_col) && sample_col %in% colnames(meta_creat)) {
    meta_creat$sample_id_join <- standardize_sample_names(meta_creat[[sample_col]])
  } else {
    meta_creat$sample_id_join <- NA_character_
  }

  if (!is.na(patient_col) && patient_col %in% colnames(meta_creat)) {
    meta_creat$patient_id_join <- stringr::str_extract(as.character(meta_creat[[patient_col]]), "[0-9]+")
  } else {
    meta_creat$patient_id_join <- NA_character_
  }

  # Prefer sample-level join if possible
  join_by_sample <- meta_creat %>%
    dplyr::filter(!is.na(sample_id_join), sample_id_join != "", !is.na(creatinine_value)) %>%
    dplyr::group_by(sample_id_join) %>%
    dplyr::summarise(
      creatinine_value = mean(creatinine_value, na.rm = TRUE),
      .groups = "drop"
    )

  sample_table <- sample_meta

  if (nrow(join_by_sample) > 0) {
    sample_table <- sample_table %>%
      dplyr::left_join(
        join_by_sample,
        by = c("sample_id" = "sample_id_join")
      )
  } else {
    sample_table$creatinine_value <- NA_real_
  }

  # If sample-level join did not work, try patient-level join
  if (sum(!is.na(sample_table$creatinine_value)) < 5) {
    join_by_patient <- meta_creat %>%
      dplyr::filter(!is.na(patient_id_join), patient_id_join != "", !is.na(creatinine_value)) %>%
      dplyr::group_by(patient_id_join) %>%
      dplyr::summarise(
        creatinine_value = mean(creatinine_value, na.rm = TRUE),
        .groups = "drop"
      )

    if (nrow(join_by_patient) > 0) {
      sample_table <- sample_meta %>%
        dplyr::left_join(
          join_by_patient,
          by = c("patient_id" = "patient_id_join")
        )
    }
  }

  sample_table <- sample_table %>%
    dplyr::mutate(
      creatinine_group = dplyr::case_when(
        !is.na(creatinine_value) & creatinine_value > threshold ~ "High",
        !is.na(creatinine_value) & creatinine_value <= threshold ~ "Low",
        TRUE ~ NA_character_
      )
    )

  list(
    sample_table = sample_table,
    detection = detection
  )
}

cat("Detecting creatinine metadata...\n")

creatinine_info <- build_creatinine_sample_table(
  sample_meta = sample_meta,
  manual_file = manual_creatinine_file,
  manual_sheet = manual_creatinine_sheet,
  manual_sample_col = manual_creatinine_sample_col,
  manual_patient_col = manual_creatinine_patient_col,
  manual_value_col = manual_creatinine_value_col,
  threshold = creatinine_threshold_umol_l
)

creatinine_sample_table <- creatinine_info$sample_table
creatinine_detection <- creatinine_info$detection

if (nrow(creatinine_sample_table) > 0) {
  cat("Creatinine metadata joined. Non-missing creatinine values:", sum(!is.na(creatinine_sample_table$creatinine_value)), "\n")
  print(table(creatinine_sample_table$group, creatinine_sample_table$creatinine_group, useNA = "ifany"))
} else {
  cat("Creatinine metadata not found. Urine creatinine panel will be skipped.\n")
}

cat("\n")

############################################################
# 8. Evaluate urine creatinine-associated panel if possible
############################################################

creatinine_summary <- data.frame()
creatinine_apparent_scores <- data.frame()
creatinine_loocv_predictions <- data.frame()
creatinine_gene_presence <- data.frame()

if (
  nrow(creatinine_sample_table) > 0 &&
  "creatinine_group" %in% colnames(creatinine_sample_table) &&
  sum(creatinine_sample_table$group == "UP" & creatinine_sample_table$creatinine_group == "High", na.rm = TRUE) >= 3 &&
  sum(creatinine_sample_table$group == "UP" & creatinine_sample_table$creatinine_group == "Low", na.rm = TRUE) >= 3
) {

  cat("Evaluating urine creatinine-associated panel...\n")

  urine_creat_meta <- creatinine_sample_table %>%
    dplyr::filter(group == "UP") %>%
    dplyr::filter(creatinine_group %in% c("High", "Low")) %>%
    dplyr::mutate(group_original = group, group = creatinine_group)

  creat_panel <- creatinine_panel_definition[[1]]

  creat_res <- evaluate_fixed_panel(
    expr_mat = log2rpm_mat,
    meta = urine_creat_meta,
    panel_name = names(creatinine_panel_definition)[1],
    panel_def = creat_panel,
    verbose = TRUE
  )

  creatinine_summary <- creat_res$summary
  creatinine_apparent_scores <- creat_res$apparent_scores
  creatinine_loocv_predictions <- creat_res$loocv_predictions
  creatinine_gene_presence <- creat_res$gene_presence

} else {
  creatinine_summary <- data.frame(
    panel_name = "Urine_creatinine_renal_involvement_panel",
    comparison = "UP_high_creatinine_vs_UP_low_creatinine",
    status = "skipped_creatinine_metadata_missing_or_insufficient_groups",
    stringsAsFactors = FALSE
  )

  creatinine_gene_presence <- panel_gene_presence(
    expr_mat = log2rpm_mat,
    panel_name = "Urine_creatinine_renal_involvement_panel",
    up_genes = urine_creatinine_high_up,
    down_genes = urine_creatinine_high_down
  )
}

############################################################
# 9. Paired blood+urine combined panel functions
############################################################

make_paired_blood_urine_meta <- function(sample_meta) {
  blood_meta <- sample_meta %>%
    dplyr::filter(group %in% c("BP", "BC")) %>%
    dplyr::select(
      patient_id,
      blood_sample_id = sample_id,
      blood_group = group
    )

  urine_meta <- sample_meta %>%
    dplyr::filter(group %in% c("UP", "UC")) %>%
    dplyr::select(
      patient_id,
      urine_sample_id = sample_id,
      urine_group = group
    )

  paired <- blood_meta %>%
    dplyr::inner_join(urine_meta, by = "patient_id") %>%
    dplyr::filter(
      (blood_group == "BP" & urine_group == "UP") |
        (blood_group == "BC" & urine_group == "UC")
    ) %>%
    dplyr::mutate(
      group = dplyr::case_when(
        blood_group == "BP" & urine_group == "UP" ~ "Sepsis",
        blood_group == "BC" & urine_group == "UC" ~ "Control",
        TRUE ~ NA_character_
      )
    ) %>%
    dplyr::filter(!is.na(group)) %>%
    dplyr::arrange(group, patient_id)

  paired
}

score_panel_for_samples <- function(expr_mat,
                                    train_samples,
                                    test_samples,
                                    panel_def) {
  score_panel_train_test(
    expr_mat = expr_mat,
    train_samples = train_samples,
    test_samples = test_samples,
    up_genes = panel_def$up_genes,
    down_genes = panel_def$down_genes
  )
}

evaluate_combined_paired_panel <- function(expr_mat,
                                           paired_meta,
                                           combined_name,
                                           blood_panel_def,
                                           urine_panel_def,
                                           verbose = TRUE) {

  if (nrow(paired_meta) < 6 || length(unique(paired_meta$group)) < 2) {
    return(list(
      summary = data.frame(
        panel_name = combined_name,
        comparison = "paired_blood_urine_sepsis_vs_control",
        status = "skipped_insufficient_pairs",
        stringsAsFactors = FALSE
      ),
      apparent_scores = data.frame(),
      loocv_predictions = data.frame()
    ))
  }

  patient_ids <- paired_meta$patient_id

  all_blood_samples <- paired_meta$blood_sample_id
  all_urine_samples <- paired_meta$urine_sample_id

  # Apparent scores
  blood_app <- score_panel_for_samples(
    expr_mat = expr_mat,
    train_samples = all_blood_samples,
    test_samples = all_blood_samples,
    panel_def = blood_panel_def
  )

  urine_app <- score_panel_for_samples(
    expr_mat = expr_mat,
    train_samples = all_urine_samples,
    test_samples = all_urine_samples,
    panel_def = urine_panel_def
  )

  blood_app_z <- as.numeric(scale(blood_app))
  urine_app_z <- as.numeric(scale(urine_app))
  combined_app <- blood_app_z + urine_app_z

  app_auc <- safe_auc_oriented(
    y_true = paired_meta$group,
    score = combined_app,
    positive_label = "Sepsis"
  )

  app_score_oriented <- app_auc$score_oriented

  app_p <- safe_wilcox(
    score = app_score_oriented,
    group = paired_meta$group,
    case_label = "Sepsis",
    ctrl_label = "Control"
  )

  app_acc <- accuracy_at_median(
    y_true = paired_meta$group,
    score = app_score_oriented,
    positive_label = "Sepsis"
  )

  apparent_scores <- paired_meta %>%
    dplyr::mutate(
      panel_name = combined_name,
      blood_component_score = blood_app,
      urine_component_score = urine_app,
      blood_component_z = blood_app_z,
      urine_component_z = urine_app_z,
      score_raw = combined_app,
      score_oriented = app_score_oriented,
      score_source = "apparent_all_pairs"
    )

  # LOOCV patient-level
  loocv_score <- rep(NA_real_, nrow(paired_meta))

  if (verbose) {
    cat("Running paired LOOCV:", combined_name, "\n")
  }

  for (i in seq_len(nrow(paired_meta))) {
    test_patient <- paired_meta$patient_id[i]

    train_df <- paired_meta %>%
      dplyr::filter(patient_id != test_patient)

    test_df <- paired_meta %>%
      dplyr::filter(patient_id == test_patient)

    train_blood <- train_df$blood_sample_id
    train_urine <- train_df$urine_sample_id

    test_blood <- test_df$blood_sample_id
    test_urine <- test_df$urine_sample_id

    blood_train_component <- score_panel_for_samples(
      expr_mat = expr_mat,
      train_samples = train_blood,
      test_samples = train_blood,
      panel_def = blood_panel_def
    )

    urine_train_component <- score_panel_for_samples(
      expr_mat = expr_mat,
      train_samples = train_urine,
      test_samples = train_urine,
      panel_def = urine_panel_def
    )

    blood_test_component <- score_panel_for_samples(
      expr_mat = expr_mat,
      train_samples = train_blood,
      test_samples = test_blood,
      panel_def = blood_panel_def
    )

    urine_test_component <- score_panel_for_samples(
      expr_mat = expr_mat,
      train_samples = train_urine,
      test_samples = test_urine,
      panel_def = urine_panel_def
    )

    blood_mean <- mean(blood_train_component, na.rm = TRUE)
    blood_sd <- sd(blood_train_component, na.rm = TRUE)
    if (is.na(blood_sd) || blood_sd == 0) blood_sd <- 1

    urine_mean <- mean(urine_train_component, na.rm = TRUE)
    urine_sd <- sd(urine_train_component, na.rm = TRUE)
    if (is.na(urine_sd) || urine_sd == 0) urine_sd <- 1

    loocv_score[i] <-
      ((blood_test_component - blood_mean) / blood_sd) +
      ((urine_test_component - urine_mean) / urine_sd)

    if (verbose && (i %% 5 == 0 || i == nrow(paired_meta))) {
      cat("  paired LOOCV", i, "/", nrow(paired_meta), "done\n")
    }
  }

  loocv_auc <- safe_auc_oriented(
    y_true = paired_meta$group,
    score = loocv_score,
    positive_label = "Sepsis"
  )

  loocv_score_oriented <- loocv_auc$score_oriented

  loocv_p <- safe_wilcox(
    score = loocv_score_oriented,
    group = paired_meta$group,
    case_label = "Sepsis",
    ctrl_label = "Control"
  )

  loocv_acc <- accuracy_at_median(
    y_true = paired_meta$group,
    score = loocv_score_oriented,
    positive_label = "Sepsis"
  )

  loocv_predictions <- paired_meta %>%
    dplyr::mutate(
      panel_name = combined_name,
      score_raw = loocv_score,
      score_oriented = loocv_score_oriented,
      score_source = "paired_patient_LOOCV"
    )

  summary <- data.frame(
    panel_name = combined_name,
    matrix = "paired_blood_urine",
    comparison = "paired_blood_urine_sepsis_vs_control",
    category = "combined_multimatrix_panel",
    positive_label = "Sepsis",
    case_label = "Sepsis",
    control_label = "Control",
    n_samples = nrow(paired_meta),
    n_case = sum(paired_meta$group == "Sepsis"),
    n_control = sum(paired_meta$group == "Control"),
    blood_panel = blood_panel_def$interpretation,
    urine_panel = urine_panel_def$interpretation,
    apparent_auc_raw = app_auc$auc_raw,
    apparent_auc_oriented = app_auc$auc_oriented,
    apparent_direction = app_auc$direction,
    apparent_p_wilcox = app_p,
    apparent_accuracy_at_median = app_acc$accuracy,
    apparent_sensitivity_at_median = app_acc$sensitivity,
    apparent_specificity_at_median = app_acc$specificity,
    loocv_auc_raw = loocv_auc$auc_raw,
    loocv_auc_oriented = loocv_auc$auc_oriented,
    loocv_direction = loocv_auc$direction,
    loocv_p_wilcox = loocv_p,
    loocv_accuracy_at_median = loocv_acc$accuracy,
    loocv_sensitivity_at_median = loocv_acc$sensitivity,
    loocv_specificity_at_median = loocv_acc$specificity,
    interpretation = "Patient-level paired blood+urine combined panel.",
    status = "completed",
    stringsAsFactors = FALSE
  )

  list(
    summary = summary,
    apparent_scores = apparent_scores,
    loocv_predictions = loocv_predictions
  )
}

############################################################
# 10. Evaluate paired blood+urine combined panels
############################################################

paired_meta <- make_paired_blood_urine_meta(sample_meta)

cat("Paired blood-urine samples detected:\n")
print(table(paired_meta$group))
cat("Total paired:", nrow(paired_meta), "\n\n")

combined_definitions <- list(
  Paired_DCAF17_AGMAT = list(
    blood_panel = panel_definitions$Blood_DCAF17_single,
    urine_panel = panel_definitions$Urine_AGMAT_single
  ),

  Paired_BloodRepresentative_AGMAT = list(
    blood_panel = panel_definitions$Blood_representative_myeloid_lymphoid_panel,
    urine_panel = panel_definitions$Urine_AGMAT_single
  ),

  Paired_BloodHybrid_AGMAT = list(
    blood_panel = panel_definitions$Blood_hybrid_DCAF17_myeloid_lymphoid_panel,
    urine_panel = panel_definitions$Urine_AGMAT_single
  )
)

combined_results <- list()

for (nm in names(combined_definitions)) {
  cd <- combined_definitions[[nm]]

  combined_results[[nm]] <- evaluate_combined_paired_panel(
    expr_mat = log2rpm_mat,
    paired_meta = paired_meta,
    combined_name = nm,
    blood_panel_def = cd$blood_panel,
    urine_panel_def = cd$urine_panel,
    verbose = TRUE
  )
}

combined_summary <- dplyr::bind_rows(lapply(combined_results, `[[`, "summary"))
combined_apparent_scores <- dplyr::bind_rows(lapply(combined_results, `[[`, "apparent_scores"))
combined_loocv_predictions <- dplyr::bind_rows(lapply(combined_results, `[[`, "loocv_predictions"))

combined_summary$p_wilcox_loocv_BH <- p.adjust(combined_summary$loocv_p_wilcox, method = "BH")
combined_summary$p_wilcox_apparent_BH <- p.adjust(combined_summary$apparent_p_wilcox, method = "BH")

############################################################
# 11. Integrated summary and ranking
############################################################

all_performance_summary <- dplyr::bind_rows(
  diagnostic_summary,
  creatinine_summary,
  combined_summary
)

# Add BH across completed rows
if ("loocv_p_wilcox" %in% colnames(all_performance_summary)) {
  all_performance_summary$loocv_p_wilcox_global_BH <- p.adjust(
    all_performance_summary$loocv_p_wilcox,
    method = "BH"
  )
}

if ("apparent_p_wilcox" %in% colnames(all_performance_summary)) {
  all_performance_summary$apparent_p_wilcox_global_BH <- p.adjust(
    all_performance_summary$apparent_p_wilcox,
    method = "BH"
  )
}

panel_recommendation <- all_performance_summary %>%
  dplyr::filter(status == "completed") %>%
  dplyr::mutate(
    recommendation_class = dplyr::case_when(
      stringr::str_detect(category, "single_gene") ~ "single_gene_candidate",
      stringr::str_detect(category, "benchmark") ~ "benchmark_comparator",
      stringr::str_detect(category, "combined") ~ "combined_panel_candidate",
      stringr::str_detect(category, "renal") ~ "renal_severity_panel",
      TRUE ~ "multigene_panel_candidate"
    ),
    reviewer_risk = dplyr::case_when(
      recommendation_class == "single_gene_candidate" & loocv_auc_oriented >= 0.90 ~ "high_performance_but_single_gene_review_risk",
      recommendation_class == "multigene_panel_candidate" & loocv_auc_oriented >= 0.80 ~ "more_robust_as_panel",
      recommendation_class == "combined_panel_candidate" & loocv_auc_oriented >= 0.80 ~ "promising_but_requires_paired_validation",
      recommendation_class == "renal_severity_panel" ~ "not_diagnostic_for_sepsis_use_as_severity_panel",
      TRUE ~ "supporting_or_benchmark"
    ),
    suggested_manuscript_use = dplyr::case_when(
      panel_name == "Blood_DCAF17_single" ~ "Report as leading blood single-gene candidate, not as final clinical panel.",
      panel_name == "Urine_AGMAT_single" ~ "Report as leading urine single-gene candidate, not as final clinical panel.",
      panel_name == "Blood_representative_myeloid_lymphoid_panel" ~ "Use as interpretable blood sepsis biology panel.",
      panel_name == "Blood_hybrid_DCAF17_myeloid_lymphoid_panel" ~ "Consider as preferred blood multi-gene diagnostic candidate panel.",
      panel_name == "Urine_creatinine_renal_involvement_panel" ~ "Use as urine renal involvement / creatinine-associated severity panel.",
      panel_name == "Paired_BloodHybrid_AGMAT" ~ "Consider as exploratory paired blood+urine integrated panel.",
      TRUE ~ "Supporting comparison."
    )
  ) %>%
  dplyr::arrange(
    dplyr::desc(loocv_auc_oriented),
    dplyr::desc(apparent_auc_oriented)
  )

############################################################
# 12. Figures
############################################################

cat("Creating figures...\n")

plot_summary <- all_performance_summary %>%
  dplyr::filter(status == "completed") %>%
  dplyr::mutate(
    panel_display = dplyr::case_when(
      panel_name == "Blood_SeptiCyte_like" ~ "Blood\nSeptiCyte-like",
      panel_name == "Blood_DCAF17_single" ~ "Blood\nDCAF17",
      panel_name == "Blood_representative_myeloid_lymphoid_panel" ~ "Blood\nRep. panel",
      panel_name == "Blood_hybrid_DCAF17_myeloid_lymphoid_panel" ~ "Blood\nHybrid panel",
      panel_name == "Urine_SeptiCyte_like" ~ "Urine\nSeptiCyte-like",
      panel_name == "Urine_AGMAT_single" ~ "Urine\nAGMAT",
      panel_name == "Urine_creatinine_renal_involvement_panel" ~ "Urine\nCreatinine panel",
      panel_name == "Paired_DCAF17_AGMAT" ~ "Paired\nDCAF17+AGMAT",
      panel_name == "Paired_BloodRepresentative_AGMAT" ~ "Paired\nRep.+AGMAT",
      panel_name == "Paired_BloodHybrid_AGMAT" ~ "Paired\nHybrid+AGMAT",
      TRUE ~ panel_name
    ),
    plot_group = dplyr::case_when(
      matrix == "blood" ~ "Blood diagnostic",
      matrix == "urine" & comparison == "UP_vs_UC" ~ "Urine diagnostic",
      matrix == "urine" & stringr::str_detect(comparison, "creatinine") ~ "Urine renal severity",
      matrix == "paired_blood_urine" ~ "Paired blood+urine",
      TRUE ~ matrix
    )
  )

fig_auc <- ggplot(
  plot_summary,
  aes(x = panel_display, y = loocv_auc_oriented, fill = plot_group)
) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(
    aes(label = sprintf("%.3f", loocv_auc_oriented)),
    vjust = -0.35,
    size = 3.2
  ) +
  geom_hline(
    yintercept = 0.80,
    linetype = "dotted",
    color = "grey40"
  ) +
  coord_cartesian(ylim = c(0, 1.08), clip = "off") +
  theme_bw(base_size = 11) +
  labs(
    title = "LOOCV performance of single markers and multi-gene panels",
    x = NULL,
    y = "LOOCV AUC",
    fill = NULL
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top",
    plot.title = element_text(face = "bold")
  )

ggsave(
  file.path(fig_dir, "125_LOOCV_AUC_single_vs_multigene_panels.png"),
  fig_auc,
  width = 11,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(fig_dir, "125_LOOCV_AUC_single_vs_multigene_panels.pdf"),
  fig_auc,
  width = 11,
  height = 6
)

# Diagnostic panel score distributions
score_dist_df <- dplyr::bind_rows(
  diagnostic_loocv_predictions %>%
    dplyr::mutate(source_group = "diagnostic"),
  combined_loocv_predictions %>%
    dplyr::rename(sample_id = patient_id) %>%
    dplyr::mutate(source_group = "paired")
)

score_dist_df <- score_dist_df %>%
  dplyr::filter(panel_name %in% c(
    "Blood_DCAF17_single",
    "Blood_representative_myeloid_lymphoid_panel",
    "Blood_hybrid_DCAF17_myeloid_lymphoid_panel",
    "Urine_AGMAT_single",
    "Paired_DCAF17_AGMAT",
    "Paired_BloodHybrid_AGMAT"
  )) %>%
  dplyr::mutate(
    panel_display = dplyr::case_when(
      panel_name == "Blood_DCAF17_single" ~ "Blood: DCAF17",
      panel_name == "Blood_representative_myeloid_lymphoid_panel" ~ "Blood: representative panel",
      panel_name == "Blood_hybrid_DCAF17_myeloid_lymphoid_panel" ~ "Blood: hybrid panel",
      panel_name == "Urine_AGMAT_single" ~ "Urine: AGMAT",
      panel_name == "Paired_DCAF17_AGMAT" ~ "Paired: DCAF17 + AGMAT",
      panel_name == "Paired_BloodHybrid_AGMAT" ~ "Paired: hybrid + AGMAT",
      TRUE ~ panel_name
    )
  )

if (nrow(score_dist_df) > 0) {
  fig_scores <- ggplot(
    score_dist_df,
    aes(x = group, y = score_oriented, fill = group)
  ) +
    geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.7) +
    geom_jitter(width = 0.10, size = 1.6, alpha = 0.8) +
    facet_wrap(~ panel_display, scales = "free_y", ncol = 3) +
    theme_bw(base_size = 10) +
    labs(
      title = "LOOCV score distributions for selected candidate panels",
      x = NULL,
      y = "LOOCV oriented score",
      fill = NULL
    ) +
    theme(
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(fig_dir, "125_LOOCV_score_distributions_selected_panels.png"),
    fig_scores,
    width = 11,
    height = 7,
    dpi = 300
  )

  ggsave(
    file.path(fig_dir, "125_LOOCV_score_distributions_selected_panels.pdf"),
    fig_scores,
    width = 11,
    height = 7
  )
}

# Creatinine panel figure if available
if (nrow(creatinine_loocv_predictions) > 0) {
  fig_creat <- ggplot(
    creatinine_loocv_predictions,
    aes(x = group, y = score_oriented, fill = group)
  ) +
    geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.7) +
    geom_jitter(width = 0.10, size = 2, alpha = 0.8) +
    theme_bw(base_size = 11) +
    labs(
      title = "Urine creatinine-associated renal involvement panel",
      subtitle = paste0("High vs Low creatinine threshold: ", creatinine_threshold_umol_l, " µmol/L"),
      x = "Creatinine group",
      y = "LOOCV oriented panel score",
      fill = NULL
    ) +
    theme(
      legend.position = "top",
      plot.title = element_text(face = "bold")
    )

  ggsave(
    file.path(fig_dir, "125_urine_creatinine_panel_LOOCV_scores.png"),
    fig_creat,
    width = 6.5,
    height = 4.8,
    dpi = 300
  )

  ggsave(
    file.path(fig_dir, "125_urine_creatinine_panel_LOOCV_scores.pdf"),
    fig_creat,
    width = 6.5,
    height = 4.8
  )
}

############################################################
# 13. Text summaries
############################################################

best_blood <- panel_recommendation %>%
  dplyr::filter(matrix == "blood", comparison == "BP_vs_BC") %>%
  dplyr::arrange(dplyr::desc(loocv_auc_oriented)) %>%
  dplyr::slice(1)

best_urine <- panel_recommendation %>%
  dplyr::filter(matrix == "urine", comparison == "UP_vs_UC") %>%
  dplyr::arrange(dplyr::desc(loocv_auc_oriented)) %>%
  dplyr::slice(1)

best_paired <- panel_recommendation %>%
  dplyr::filter(matrix == "paired_blood_urine") %>%
  dplyr::arrange(dplyr::desc(loocv_auc_oriented)) %>%
  dplyr::slice(1)

creat_line_en <- if (nrow(creatinine_summary) > 0 && "status" %in% colnames(creatinine_summary) && creatinine_summary$status[1] == "completed") {
  paste0(
    "The urine creatinine-associated panel was evaluated among UP samples and achieved LOOCV AUC = ",
    round(creatinine_summary$loocv_auc_oriented[1], 3),
    ", supporting its interpretation as a renal involvement/severity panel rather than a primary sepsis diagnostic panel.\n\n"
  )
} else {
  "The urine creatinine-associated panel could not be evaluated because creatinine metadata were not detected or group sizes were insufficient. It remains a renal involvement/severity candidate panel requiring metadata-linked evaluation.\n\n"
}

creat_line_ru <- if (nrow(creatinine_summary) > 0 && "status" %in% colnames(creatinine_summary) && creatinine_summary$status[1] == "completed") {
  paste0(
    "Urine creatinine-associated panel был оценен среди UP samples и показал LOOCV AUC = ",
    round(creatinine_summary$loocv_auc_oriented[1], 3),
    ", что поддерживает его трактовку как панели почечного вовлечения/тяжести, а не как основной диагностической панели сепсиса.\n\n"
  )
} else {
  "Urine creatinine-associated panel не был оценен, потому что creatinine metadata не были найдены или размеры групп были недостаточными. Эта панель остается candidate panel для почечного вовлечения/тяжести и требует metadata-linked оценки.\n\n"
}

summary_en <- paste0(
  "Script 125 completed successfully.\n\n",
  "Main question:\n",
  "Is one marker enough for a sepsis panel?\n\n",
  "Answer:\n",
  "A single gene can be reported as a strong candidate biomarker, but a clinical or translational panel should preferably include several genes to reduce vulnerability to batch effects, RNA quality, cellular composition, and cohort-specific overfitting.\n\n",
  "Best blood diagnostic result in this run:\n",
  "- ", best_blood$panel_name[1], ": LOOCV AUC = ", round(best_blood$loocv_auc_oriented[1], 3), "\n\n",
  "Best urine diagnostic result in this run:\n",
  "- ", best_urine$panel_name[1], ": LOOCV AUC = ", round(best_urine$loocv_auc_oriented[1], 3), "\n\n",
  "Best paired blood+urine result in this run:\n",
  "- ", best_paired$panel_name[1], ": LOOCV AUC = ", round(best_paired$loocv_auc_oriented[1], 3), "\n\n",
  creat_line_en,
  "Recommended interpretation:\n",
  "DCAF17 and AGMAT should be described as leading single-gene candidates. The representative blood myeloid/lymphoid panel and the blood hybrid panel should be used to support biological interpretability and panel robustness. The urine creatinine-associated genes should be treated as a renal involvement/severity axis, not as a pure sepsis diagnostic signature.\n"
)

summary_ru <- paste0(
  "Script 125 completed successfully.\n\n",
  "Главный вопрос:\n",
  "Хватит ли одного маркера для панели сепсиса?\n\n",
  "Ответ:\n",
  "Один ген можно представить как сильный candidate biomarker, но для клинической или трансляционной панели лучше иметь несколько генов, чтобы снизить зависимость от batch effect, качества RNA, клеточного состава и cohort-specific overfitting.\n\n",
  "Лучший blood diagnostic результат в этом запуске:\n",
  "- ", best_blood$panel_name[1], ": LOOCV AUC = ", round(best_blood$loocv_auc_oriented[1], 3), "\n\n",
  "Лучший urine diagnostic результат в этом запуске:\n",
  "- ", best_urine$panel_name[1], ": LOOCV AUC = ", round(best_urine$loocv_auc_oriented[1], 3), "\n\n",
  "Лучший paired blood+urine результат в этом запуске:\n",
  "- ", best_paired$panel_name[1], ": LOOCV AUC = ", round(best_paired$loocv_auc_oriented[1], 3), "\n\n",
  creat_line_ru,
  "Рекомендуемая трактовка:\n",
  "DCAF17 и AGMAT следует описывать как leading single-gene candidates. Representative blood myeloid/lymphoid panel и blood hybrid panel нужны для биологической интерпретируемости и устойчивости панели. Urine creatinine-associated genes следует трактовать как ось почечного вовлечения/тяжести, а не как чистую диагностическую сигнатуру сепсиса.\n"
)

writeLines(summary_en, file.path(text_dir, "125_summary_EN.txt"))
writeLines(summary_ru, file.path(text_dir, "125_summary_RU.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "125_summary_EN_RU.txt")
)

############################################################
# 14. Export workbook
############################################################

cat("Exporting Excel workbook...\n")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "counts_file",
    "creatinine_threshold_umol_l",
    "manual_creatinine_file",
    "manual_creatinine_sheet",
    "manual_creatinine_sample_col",
    "manual_creatinine_patient_col",
    "manual_creatinine_value_col",
    "output_folder"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    counts_file,
    creatinine_threshold_umol_l,
    manual_creatinine_file,
    manual_creatinine_sheet,
    manual_creatinine_sample_col,
    manual_creatinine_patient_col,
    manual_creatinine_value_col,
    out_dir
  ),
  stringsAsFactors = FALSE
)

creatinine_detection_table <- if (!is.null(creatinine_detection)) {
  data.frame(
    item = c(
      "file",
      "sheet",
      "creatinine_col",
      "sample_col",
      "patient_col",
      "sample_match",
      "patient_match",
      "score"
    ),
    value = c(
      creatinine_detection$file,
      creatinine_detection$sheet,
      creatinine_detection$creatinine_col,
      creatinine_detection$sample_col,
      creatinine_detection$patient_col,
      creatinine_detection$sample_match,
      creatinine_detection$patient_match,
      creatinine_detection$score
    ),
    stringsAsFactors = FALSE
  )
} else {
  data.frame(note = "No creatinine detection object.", stringsAsFactors = FALSE)
}

creatinine_detection_diagnostics <- if (!is.null(creatinine_detection) && !is.null(creatinine_detection$diagnostics)) {
  creatinine_detection$diagnostics
} else {
  data.frame(note = "No creatinine detection diagnostics.", stringsAsFactors = FALSE)
}

sheets <- list(
  "00_run_info" = run_info,
  "01_panel_definitions" = panel_definition_table,
  "02_all_performance_summary" = all_performance_summary,
  "03_panel_recommendation" = panel_recommendation,
  "04_diagnostic_summary" = diagnostic_summary,
  "05_combined_summary" = combined_summary,
  "06_creatinine_summary" = creatinine_summary,
  "07_diagnostic_gene_presence" = diagnostic_gene_presence,
  "08_creatinine_gene_presence" = creatinine_gene_presence,
  "09_diagnostic_apparent_scores" = diagnostic_apparent_scores,
  "10_diagnostic_LOOCV_predictions" = diagnostic_loocv_predictions,
  "11_combined_apparent_scores" = combined_apparent_scores,
  "12_combined_LOOCV_predictions" = combined_loocv_predictions,
  "13_paired_blood_urine_meta" = paired_meta,
  "14_creatinine_sample_table" = creatinine_sample_table,
  "15_creatinine_detection" = creatinine_detection_table,
  "16_creatinine_detection_candidates" = creatinine_detection_diagnostics,
  "17_creatinine_apparent_scores" = creatinine_apparent_scores,
  "18_creatinine_LOOCV_predictions" = creatinine_loocv_predictions
)

main_xlsx <- file.path(table_dir, "125_single_marker_vs_multigene_panel_comparison.xlsx")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

############################################################
# 15. Export CSV key tables
############################################################

write.csv(
  all_performance_summary,
  file.path(table_dir, "125_all_performance_summary.csv"),
  row.names = FALSE
)

write.csv(
  panel_recommendation,
  file.path(table_dir, "125_panel_recommendation.csv"),
  row.names = FALSE
)

write.csv(
  panel_definition_table,
  file.path(table_dir, "125_panel_definitions.csv"),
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

verification_file <- file.path(table_dir, "125_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

############################################################
# 17. Final console message
############################################################

cat("\nScript 125 completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "125_all_performance_summary.csv")), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "125_panel_recommendation.csv")), "\n", sep = "")
cat("4) ", normalizePath(file.path(text_dir, "125_summary_RU.txt")), "\n", sep = "")
cat("5) ", normalizePath(file.path(text_dir, "125_summary_EN.txt")), "\n", sep = "")
cat("6) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("7) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nOpen first:\n")
cat("01_panel_definitions\n")
cat("02_all_performance_summary\n")
cat("03_panel_recommendation\n")
cat("15_creatinine_detection\n")
cat("16_creatinine_detection_candidates\n")

cat("\nBest-ranked panels:\n")
print(
  panel_recommendation %>%
    dplyr::select(
      panel_name,
      matrix,
      comparison,
      category,
      n_samples,
      n_case,
      n_control,
      apparent_auc_oriented,
      loocv_auc_oriented,
      loocv_p_wilcox,
      recommendation_class,
      reviewer_risk,
      suggested_manuscript_use
    ) %>%
    head(20)
)

cat("\nDone.\n")