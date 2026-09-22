################################################################################
# Script 107: Consensus Transcriptomic Subtype (CTS1/CTS2/CTS3) classification
# Project: Sepsis_DESeq2
# Author: Vyacheslav Beloussov / ChatGPT-assisted workflow
# Date: 2026-07-08
#
# Purpose:
#   Classify BLOOD transcriptomes into Consensus Transcriptomic Subtypes (CTS)
#   using the ConsensusTranscriptomicSubtype R package.
#
# Important:
#   - CTS is a blood-based sepsis transcriptomic framework.
#   - This script formally runs CTS only for blood samples.
#   - Urine samples are intentionally excluded from formal CTS classification.
#
# Main outputs:
#   results/cts_consensus/
#     tables/107_CTS_predictions_BP_only.xlsx
#     tables/107_CTS_predictions_BP_BC.xlsx
#     tables/107_CTS_vs_SRS_cross_table.xlsx
#     tables/107_CTS_clinical_associations.xlsx
#     figures/107_CTS_distribution_BP_only.png
#     figures/107_CTS_distribution_BP_BC.png
#     figures/107_CTS_heatmap_BP_only.pdf
#     figures/107_CTS_silhouette_BP_only.pdf
#     text/107_CTS_methods_text_EN.txt
#     text/107_CTS_results_template_EN.txt
################################################################################

cat("Running Script 107: CTS ConsensusTranscriptomicSubtype blood classification\n")

# -----------------------------
# 0. Project root
# -----------------------------
project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  project_dir <- getwd()
  message("Project directory not found at default path. Using current working directory: ", project_dir)
}

setwd(project_dir)

out_dir <- file.path("results", "cts_consensus")
out_tables <- file.path(out_dir, "tables")
out_figures <- file.path(out_dir, "figures")
out_text <- file.path(out_dir, "text")
out_objects <- file.path(out_dir, "objects")
out_logs <- file.path(out_dir, "logs")

for (d in c(out_dir, out_tables, out_figures, out_text, out_objects, out_logs)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

log_file <- file.path(out_logs, "107_CTS_run_log.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

cat("Project directory:", project_dir, "\n")
cat("Output directory:", out_dir, "\n")
cat("Run date:", as.character(Sys.time()), "\n\n")

# -----------------------------
# 1. Package helper
# -----------------------------
load_or_stop <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(
      "Required package is not installed: ", pkg, "\n",
      "Install it before running Script 107.\n",
      call. = FALSE
    )
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

required_pkgs <- c(
  "dplyr",
  "ggplot2",
  "openxlsx",
  "DESeq2",
  "org.Hs.eg.db",
  "AnnotationDbi"
)

for (pkg in required_pkgs) load_or_stop(pkg)

if (!requireNamespace("ConsensusTranscriptomicSubtype", quietly = TRUE)) {
  stop(
    "The ConsensusTranscriptomicSubtype package is not installed.\n\n",
    "Install it first in RStudio:\n",
    "  install.packages('devtools')\n",
    "  devtools::install_github('bpscicluna/ConsensusTranscriptomicSubtype')\n\n",
    "Then rerun Script 107.\n",
    call. = FALSE
  )
}

suppressPackageStartupMessages(library(ConsensusTranscriptomicSubtype))

cat("Loaded packages successfully.\n\n")

# -----------------------------
# 2. General readers and helpers
# -----------------------------
read_any_table <- function(path) {
  ext <- tolower(tools::file_ext(path))
  cat("Reading file:", path, "\n")

  if (ext %in% c("csv")) {
    return(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE))
  }

  if (ext %in% c("tsv", "txt")) {
    return(read.delim(path, check.names = FALSE, stringsAsFactors = FALSE))
  }

  if (ext %in% c("xlsx")) {
    return(openxlsx::read.xlsx(path, check.names = FALSE))
  }

  if (ext %in% c("rds")) {
    return(readRDS(path))
  }

  stop("Unsupported file extension: ", ext, call. = FALSE)
}

find_first_existing <- function(candidates) {
  candidates <- candidates[file.exists(candidates)]
  if (length(candidates) == 0) return(NA_character_)
  candidates[[1]]
}

normalize_sample_name <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x
}

standardize_gene_ids <- function(ids) {
  ids <- as.character(ids)
  ids <- trimws(ids)
  ids <- sub("\\.\\d+$", "", ids) # remove Ensembl version suffix if present
  ids
}

extract_numeric_expression_matrix <- function(obj) {
  if (inherits(obj, "DESeqDataSet")) {
    mat <- DESeq2::counts(obj)
    return(as.matrix(mat))
  }

  if (is.matrix(obj)) {
    mat <- obj
    storage.mode(mat) <- "numeric"
    return(mat)
  }

  if (!is.data.frame(obj)) {
    stop("Input object is not a data.frame, matrix, or DESeqDataSet.", call. = FALSE)
  }

  df <- obj

  # Use the first non-numeric column as gene ID if rownames are empty/default.
  default_rownames <- identical(rownames(df), as.character(seq_len(nrow(df))))
  non_numeric_cols <- names(df)[!vapply(df, is.numeric, logical(1))]

  gene_col_candidates <- c(
    "gene_id", "Gene ID", "Gene.ID", "gene", "Gene", "genes", "Genes",
    "symbol", "Symbol", "Gene Symbol", "Gene.Symbol", "external_gene_name",
    "ensembl_gene_id", "Ensembl", "ENSEMBL", "ensembl"
  )

  gene_col <- intersect(gene_col_candidates, names(df))
  if (length(gene_col) > 0) {
    gene_col <- gene_col[[1]]
  } else if (default_rownames && length(non_numeric_cols) > 0) {
    gene_col <- non_numeric_cols[[1]]
  } else {
    gene_col <- NA_character_
  }

  if (!is.na(gene_col)) {
    rownames(df) <- make.unique(as.character(df[[gene_col]]))
    df[[gene_col]] <- NULL
  }

  # Keep only columns that can be interpreted as numeric sample columns.
  numeric_df <- df[, vapply(df, function(z) {
    suppressWarnings(all(!is.na(as.numeric(as.character(z))) | is.na(z)))
  }, logical(1)), drop = FALSE]

  if (ncol(numeric_df) == 0) {
    stop("No numeric sample columns detected in expression/count matrix.", call. = FALSE)
  }

  mat <- as.matrix(data.frame(lapply(numeric_df, function(z) as.numeric(as.character(z))), check.names = FALSE))
  rownames(mat) <- rownames(df)
  colnames(mat) <- colnames(numeric_df)

  mat <- mat[!is.na(rownames(mat)) & rownames(mat) != "", , drop = FALSE]
  mat <- mat[rowSums(!is.na(mat)) > 0, , drop = FALSE]
  mat[is.na(mat)] <- 0

  mat
}

map_rows_to_ensembl <- function(mat) {
  raw_ids <- rownames(mat)
  ids <- standardize_gene_ids(raw_ids)

  if (mean(grepl("^ENSG", ids)) > 0.80) {
    rownames(mat) <- ids
    cat("Gene identifiers appear to be Ensembl IDs.\n")
  } else if (mean(grepl("^[0-9]+$", ids)) > 0.80) {
    cat("Gene identifiers appear to be Entrez IDs. Mapping Entrez -> Ensembl.\n")
    mapped <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = ids,
      column = "ENSEMBL",
      keytype = "ENTREZID",
      multiVals = "first"
    )
    keep <- !is.na(mapped)
    mat <- mat[keep, , drop = FALSE]
    rownames(mat) <- unname(mapped[keep])
  } else {
    cat("Gene identifiers do not look like Ensembl IDs. Mapping SYMBOL -> Ensembl.\n")
    mapped <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = ids,
      column = "ENSEMBL",
      keytype = "SYMBOL",
      multiVals = "first"
    )
    keep <- !is.na(mapped)
    mat <- mat[keep, , drop = FALSE]
    rownames(mat) <- unname(mapped[keep])
  }

  rownames(mat) <- standardize_gene_ids(rownames(mat))

  # Collapse duplicated Ensembl IDs by mean expression.
  if (anyDuplicated(rownames(mat)) > 0) {
    cat("Collapsing duplicated Ensembl IDs by mean expression.\n")
    rs <- rowsum(mat, group = rownames(mat), reorder = FALSE)
    n_by_id <- as.integer(table(rownames(mat))[rownames(rs)])
    mat <- sweep(rs, 1, n_by_id, "/")
  }

  mat <- mat[grepl("^ENSG", rownames(mat)), , drop = FALSE]
  mat <- mat[rowSums(mat) > 0, , drop = FALSE]

  if (nrow(mat) < 1000) {
    warning("After Ensembl mapping, fewer than 1000 genes remain. Check gene identifiers.")
  }

  cat("Expression matrix after Ensembl mapping:", nrow(mat), "genes x", ncol(mat), "samples\n")
  mat
}

# -----------------------------
# 3. Locate count/expression matrix and metadata
# -----------------------------
# Preferred: use existing objects if the script is sourced after previous scripts.
counts_obj <- NULL
metadata_obj <- NULL

if (exists("combined_counts", envir = .GlobalEnv)) {
  counts_obj <- get("combined_counts", envir = .GlobalEnv)
  cat("Using existing object from global environment: combined_counts\n")
}

if (exists("sample_info", envir = .GlobalEnv)) {
  metadata_obj <- get("sample_info", envir = .GlobalEnv)
  cat("Using existing object from global environment: sample_info\n")
} else if (exists("sample_metadata", envir = .GlobalEnv)) {
  metadata_obj <- get("sample_metadata", envir = .GlobalEnv)
  cat("Using existing object from global environment: sample_metadata\n")
} else if (exists("metadata", envir = .GlobalEnv)) {
  metadata_obj <- get("metadata", envir = .GlobalEnv)
  cat("Using existing object from global environment: metadata\n")
}

# If objects are absent, try common output filenames.
if (is.null(counts_obj)) {
  count_candidates <- c(
    file.path("results", "counts", "combined_counts_matrix.csv"),
    file.path("results", "counts", "combined_counts_matrix.tsv"),
    file.path("results", "counts", "combined_counts_matrix.xlsx"),
    file.path("results", "tables", "combined_counts_matrix.csv"),
    file.path("results", "tables", "combined_counts_matrix.tsv"),
    file.path("results", "tables", "combined_counts_matrix.xlsx"),
    file.path("data", "combined_counts_matrix.csv"),
    file.path("data", "combined_counts_matrix.tsv"),
    file.path("data", "combined_counts_matrix.xlsx")
  )

  count_file <- find_first_existing(count_candidates)

  if (is.na(count_file)) {
    recursive_candidates <- list.files(
      path = ".",
      pattern = "combined.*count|count.*matrix|expression.*matrix|normalized.*count",
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
    recursive_candidates <- recursive_candidates[grepl("\\.(csv|tsv|txt|xlsx|rds)$", recursive_candidates, ignore.case = TRUE)]
    count_file <- find_first_existing(recursive_candidates)
  }

  if (is.na(count_file)) {
    stop(
      "Could not find a combined counts/expression matrix.\n",
      "Expected a file such as results/counts/combined_counts_matrix.csv/xlsx/tsv.\n",
      "Alternatively, source this script after creating an object named combined_counts.\n",
      call. = FALSE
    )
  }

  counts_obj <- read_any_table(count_file)
}

if (is.null(metadata_obj)) {
  meta_candidates <- c(
    file.path("results", "metadata", "sample_metadata.csv"),
    file.path("results", "metadata", "sample_metadata.tsv"),
    file.path("results", "metadata", "sample_metadata.xlsx"),
    file.path("results", "tables", "sample_metadata.csv"),
    file.path("results", "tables", "sample_metadata.tsv"),
    file.path("results", "tables", "sample_metadata.xlsx"),
    file.path("data", "sample_metadata.csv"),
    file.path("data", "sample_metadata.tsv"),
    file.path("data", "sample_metadata.xlsx")
  )

  meta_file <- find_first_existing(meta_candidates)

  if (is.na(meta_file)) {
    recursive_meta <- list.files(
      path = ".",
      pattern = "sample.*metadata|metadata|sample_info|clinical",
      recursive = TRUE,
      full.names = TRUE,
      ignore.case = TRUE
    )
    recursive_meta <- recursive_meta[grepl("\\.(csv|tsv|txt|xlsx|rds)$", recursive_meta, ignore.case = TRUE)]
    meta_file <- find_first_existing(recursive_meta)
  }

  if (is.na(meta_file)) {
    stop(
      "Could not find sample metadata.\n",
      "Expected a file such as results/metadata/sample_metadata.xlsx/csv/tsv.\n",
      "Alternatively, source this script after creating an object named sample_info.\n",
      call. = FALSE
    )
  }

  metadata_obj <- read_any_table(meta_file)
}

counts_mat <- extract_numeric_expression_matrix(counts_obj)
meta <- as.data.frame(metadata_obj, stringsAsFactors = FALSE)

cat("Raw expression/count matrix:", nrow(counts_mat), "genes x", ncol(counts_mat), "samples\n")
cat("Metadata:", nrow(meta), "rows x", ncol(meta), "columns\n\n")

# -----------------------------
# 4. Standardize metadata
# -----------------------------
sample_id_candidates <- c("sample_id", "SampleID", "Sample_ID", "sample", "Sample", "id", "ID", "barcode", "Barcode")
sample_id_col <- intersect(sample_id_candidates, names(meta))

if (length(sample_id_col) == 0) {
  stop("Could not detect sample ID column in metadata. Expected sample_id, SampleID, Sample, ID, etc.", call. = FALSE)
}

sample_id_col <- sample_id_col[[1]]
meta$sample_id_107 <- normalize_sample_name(meta[[sample_id_col]])

# Detect sample type / material / condition.
sample_type_candidates <- c("sample_type", "SampleType", "sample.type", "group", "Group", "type", "Type")
material_candidates <- c("material", "Material", "biospecimen", "Biospecimen", "matrix", "Matrix")
condition_candidates <- c("condition", "Condition", "status", "Status", "diagnosis", "Diagnosis", "case_control", "CaseControl")

sample_type_col <- intersect(sample_type_candidates, names(meta))
material_col <- intersect(material_candidates, names(meta))
condition_col <- intersect(condition_candidates, names(meta))

sample_type_col <- if (length(sample_type_col) > 0) sample_type_col[[1]] else NA_character_
material_col <- if (length(material_col) > 0) material_col[[1]] else NA_character_
condition_col <- if (length(condition_col) > 0) condition_col[[1]] else NA_character_

meta$sample_type_107 <- NA_character_

if (!is.na(sample_type_col)) {
  meta$sample_type_107 <- toupper(trimws(as.character(meta[[sample_type_col]])))
}

if (all(is.na(meta$sample_type_107)) && !is.na(material_col) && !is.na(condition_col)) {
  material <- tolower(trimws(as.character(meta[[material_col]])))
  condition <- tolower(trimws(as.character(meta[[condition_col]])))
  meta$sample_type_107 <- dplyr::case_when(
    grepl("blood|кров", material) & grepl("sepsis|сеп", condition) ~ "BP",
    grepl("blood|кров", material) & grepl("control|конт", condition) ~ "BC",
    grepl("urine|моч", material) & grepl("sepsis|сеп", condition) ~ "UP",
    grepl("urine|моч", material) & grepl("control|конт", condition) ~ "UC",
    TRUE ~ NA_character_
  )
}

if (all(is.na(meta$sample_type_107))) {
  # Last-resort inference from sample ID prefixes.
  sid <- toupper(meta$sample_id_107)
  meta$sample_type_107 <- dplyr::case_when(
    grepl("^BP", sid) ~ "BP",
    grepl("^BC", sid) ~ "BC",
    grepl("^UP", sid) ~ "UP",
    grepl("^UC", sid) ~ "UC",
    TRUE ~ NA_character_
  )
}

cat("Sample type summary from metadata:\n")
print(table(meta$sample_type_107, useNA = "ifany"))
cat("\n")

# Match metadata with matrix columns.
colnames(counts_mat) <- normalize_sample_name(colnames(counts_mat))
common_samples <- intersect(colnames(counts_mat), meta$sample_id_107)

if (length(common_samples) < 10) {
  stop(
    "Fewer than 10 samples matched between count matrix columns and metadata sample IDs.\n",
    "Check sample names in metadata and expression matrix.\n",
    call. = FALSE
  )
}

counts_mat <- counts_mat[, common_samples, drop = FALSE]
meta <- meta[match(common_samples, meta$sample_id_107), , drop = FALSE]
rownames(meta) <- meta$sample_id_107

cat("Matched samples:", length(common_samples), "\n")
print(table(meta$sample_type_107, useNA = "ifany"))
cat("\n")

blood_samples <- meta$sample_id_107[meta$sample_type_107 %in% c("BP", "BC")]
bp_samples <- meta$sample_id_107[meta$sample_type_107 == "BP"]
bc_samples <- meta$sample_id_107[meta$sample_type_107 == "BC"]

if (length(bp_samples) < 5) {
  stop("Fewer than 5 BP blood sepsis samples found. CTS analysis cannot be run reliably.", call. = FALSE)
}

cat("Blood samples selected for CTS:\n")
cat("  BP:", length(bp_samples), "\n")
cat("  BC:", length(bc_samples), "\n")
cat("  BP + BC:", length(blood_samples), "\n\n")

# -----------------------------
# 5. Prepare expression matrix for CTS
# -----------------------------
# CTS package expects gene expression data with Ensembl IDs as rownames.
# If raw integer-like counts are detected, apply DESeq2 VST on BP+BC blood samples.
counts_blood <- counts_mat[, blood_samples, drop = FALSE]
meta_blood <- meta[blood_samples, , drop = FALSE]

is_integer_like <- all(abs(counts_blood - round(counts_blood)) < 1e-6, na.rm = TRUE)
is_count_scale <- is_integer_like && max(counts_blood, na.rm = TRUE) > 50

cat("Input matrix integer-like:", is_integer_like, "\n")
cat("Input matrix max value:", max(counts_blood, na.rm = TRUE), "\n")
cat("Treating input as raw counts:", is_count_scale, "\n\n")

if (is_count_scale) {
  cts_condition <- factor(ifelse(meta_blood$sample_type_107 == "BP", "sepsis", "control"))
  meta_blood$cts_condition_107 <- cts_condition

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(counts_blood),
    colData = meta_blood,
    design = ~ cts_condition_107
  )
  dds <- dds[rowSums(DESeq2::counts(dds)) > 10, ]
  dds <- DESeq2::estimateSizeFactors(dds)
  vst_obj <- DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
  expr_blood <- SummarizedExperiment::assay(vst_obj)
  saveRDS(vst_obj, file.path(out_objects, "107_vst_blood_BP_BC.rds"))
} else {
  expr_blood <- counts_blood
  if (max(expr_blood, na.rm = TRUE) > 100) {
    cat("Non-integer high-scale expression detected. Applying log2(x + 1).\n")
    expr_blood <- log2(expr_blood + 1)
  }
}

expr_blood <- map_rows_to_ensembl(expr_blood)

expr_bp <- expr_blood[, bp_samples, drop = FALSE]
expr_bp_bc <- expr_blood[, blood_samples, drop = FALSE]

saveRDS(expr_bp, file.path(out_objects, "107_CTS_input_expression_BP_only_ensembl.rds"))
saveRDS(expr_bp_bc, file.path(out_objects, "107_CTS_input_expression_BP_BC_ensembl.rds"))

# -----------------------------
# 6. Run CTS classifier
# -----------------------------
get_cts_col <- function(pred_df) {
  preferred <- c(
    "CTS", "cts", "subtype", "Subtype", "predicted_subtype", "Predicted_Subtype",
    "prediction", "Prediction", "class", "Class", "predicted_class", "PredictedClass"
  )
  hit <- intersect(preferred, names(pred_df))
  if (length(hit) > 0) return(hit[[1]])

  char_cols <- names(pred_df)[vapply(pred_df, function(x) is.character(x) || is.factor(x), logical(1))]
  char_cols <- setdiff(char_cols, c("sample_id", "SampleID", "sample"))
  hit2 <- char_cols[grepl("CTS|subtype|class|prediction", char_cols, ignore.case = TRUE)]
  if (length(hit2) > 0) return(hit2[[1]])

  if (length(char_cols) > 0) return(char_cols[[1]])

  stop("Could not detect CTS prediction column in classifier output.", call. = FALSE)
}

run_cts <- function(expr, prefix) {
  cat("Running CTS classifier for:", prefix, "\n")
  cat("Input:", nrow(expr), "genes x", ncol(expr), "samples\n")

  heatmap_file <- file.path(out_figures, paste0(prefix, "_heatmap.pdf"))
  silhouette_file <- file.path(out_figures, paste0(prefix, "_silhouette.pdf"))

  result <- ConsensusTranscriptomicSubtype::run_subtype_classifier(
    new_expr_data = expr,
    heatmap_file = heatmap_file,
    silhouette_file = silhouette_file
  )

  saveRDS(result, file.path(out_objects, paste0(prefix, "_classifier_result.rds")))

  pred <- as.data.frame(result$predictions, stringsAsFactors = FALSE)
  if (!"sample_id" %in% names(pred)) {
    pred <- cbind(sample_id = rownames(pred), pred)
  }
  pred$sample_id <- normalize_sample_name(pred$sample_id)

  cts_col <- get_cts_col(pred)
  names(pred)[names(pred) == cts_col] <- "CTS"
  pred$CTS <- as.character(pred$CTS)

  cat("CTS prediction summary for", prefix, ":\n")
  print(table(pred$CTS, useNA = "ifany"))
  cat("\n")

  list(result = result, predictions = pred)
}

cts_bp <- run_cts(expr_bp, "107_CTS_BP_only")
openxlsx::write.xlsx(cts_bp$predictions, file.path(out_tables, "107_CTS_predictions_BP_only.xlsx"), overwrite = TRUE)

cts_bp_bc <- NULL
if (length(bc_samples) > 0) {
  cts_bp_bc <- run_cts(expr_bp_bc, "107_CTS_BP_BC")
  openxlsx::write.xlsx(cts_bp_bc$predictions, file.path(out_tables, "107_CTS_predictions_BP_BC.xlsx"), overwrite = TRUE)
}

# -----------------------------
# 7. CTS distribution figures
# -----------------------------
plot_cts_distribution <- function(pred, meta_use, prefix) {
  df <- pred %>%
    dplyr::left_join(meta_use, by = c("sample_id" = "sample_id_107")) %>%
    dplyr::mutate(
      sample_type_107 = factor(sample_type_107, levels = c("BC", "BP")),
      CTS = factor(CTS, levels = sort(unique(CTS)))
    )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = CTS)) +
    ggplot2::geom_bar() +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::labs(
      title = paste0("CTS distribution: ", prefix),
      x = "Consensus Transcriptomic Subtype",
      y = "Number of samples"
    )

  png_file <- file.path(out_figures, paste0(prefix, "_distribution.png"))
  pdf_file <- file.path(out_figures, paste0(prefix, "_distribution.pdf"))

  ggplot2::ggsave(png_file, p, width = 6, height = 4, dpi = 300)
  ggplot2::ggsave(pdf_file, p, width = 6, height = 4)

  if ("sample_type_107" %in% names(df) && length(unique(na.omit(df$sample_type_107))) > 1) {
    p2 <- ggplot2::ggplot(df, ggplot2::aes(x = sample_type_107, fill = CTS)) +
      ggplot2::geom_bar(position = "fill") +
      ggplot2::theme_bw(base_size = 12) +
      ggplot2::labs(
        title = paste0("CTS distribution by sample type: ", prefix),
        x = "Sample type",
        y = "Proportion",
        fill = "CTS"
      )

    ggplot2::ggsave(file.path(out_figures, paste0(prefix, "_by_sample_type_proportion.png")), p2, width = 6, height = 4, dpi = 300)
    ggplot2::ggsave(file.path(out_figures, paste0(prefix, "_by_sample_type_proportion.pdf")), p2, width = 6, height = 4)
  }
}

plot_cts_distribution(cts_bp$predictions, meta, "107_CTS_BP_only")
if (!is.null(cts_bp_bc)) plot_cts_distribution(cts_bp_bc$predictions, meta, "107_CTS_BP_BC")

# -----------------------------
# 8. Optional: CTS vs SRS cross-table
# -----------------------------
find_srs_file <- function() {
  srs_candidates <- list.files(
    path = "results",
    pattern = "SRS|SepstratifieR|sepstratifie",
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )
  srs_candidates <- srs_candidates[grepl("\\.(csv|tsv|txt|xlsx|rds)$", srs_candidates, ignore.case = TRUE)]
  find_first_existing(srs_candidates)
}

srs_file <- find_srs_file()
cts_for_join <- cts_bp$predictions

if (!is.na(srs_file)) {
  cat("Trying to join CTS with SRS file:", srs_file, "\n")
  srs_df <- as.data.frame(read_any_table(srs_file), stringsAsFactors = FALSE)

  srs_sample_col <- intersect(c("sample_id", "SampleID", "Sample_ID", "sample", "Sample", "ID", "id"), names(srs_df))
  srs_class_col <- names(srs_df)[grepl("SRS|srs|class|Class|prediction|Prediction|subtype|Subtype", names(srs_df))]

  if (length(srs_sample_col) > 0 && length(srs_class_col) > 0) {
    srs_sample_col <- srs_sample_col[[1]]
    srs_class_col <- setdiff(srs_class_col, srs_sample_col)[[1]]

    srs_small <- srs_df %>%
      dplyr::transmute(
        sample_id = normalize_sample_name(.data[[srs_sample_col]]),
        SRS = as.character(.data[[srs_class_col]])
      )

    cts_srs <- cts_for_join %>%
      dplyr::left_join(srs_small, by = "sample_id")

    openxlsx::write.xlsx(cts_srs, file.path(out_tables, "107_CTS_with_SRS_by_sample.xlsx"), overwrite = TRUE)

    cross_tab <- as.data.frame.matrix(table(cts_srs$CTS, cts_srs$SRS, useNA = "ifany"))
    cross_tab <- cbind(CTS = rownames(cross_tab), cross_tab)
    rownames(cross_tab) <- NULL
    openxlsx::write.xlsx(cross_tab, file.path(out_tables, "107_CTS_vs_SRS_cross_table.xlsx"), overwrite = TRUE)

    cat("CTS vs SRS cross-table saved.\n\n")
  } else {
    cat("SRS file found, but sample/SRS columns could not be detected. Skipping CTS vs SRS table.\n\n")
  }
} else {
  cat("No SRS/SepstratifieR result file found. Skipping CTS vs SRS table.\n\n")
}

# -----------------------------
# 9. Clinical associations, if variables are available
# -----------------------------
cts_meta <- cts_bp$predictions %>%
  dplyr::left_join(meta, by = c("sample_id" = "sample_id_107"))

cat_vars_candidates <- c(
  "outcome", "Outcome", "status", "Status", "death", "Death", "mortality", "Mortality",
  "mortality_28d", "Mortality_28d", "discharged", "Discharged", "died", "Died",
  "IVL", "ivl", "ventilation", "Ventilation", "mechanical_ventilation", "Mechanical_ventilation",
  "culture", "Culture", "culture_status", "Culture_status", "blood_culture", "Blood_culture",
  "creatinine_group", "Creatinine_group", "AKI", "aki"
)

num_vars_candidates <- c(
  "SOFA", "sofa", "APACHE", "APACHEII", "APACHE_II", "apache", "creatinine", "Creatinine",
  "lactate", "Lactate", "PCT", "pct", "procalcitonin", "Procalcitonin", "CRP", "crp",
  "leukocytes", "Leukocytes", "WBC", "wbc", "platelets", "Platelets", "PLT", "plt",
  "bilirubin", "Bilirubin", "urea", "Urea"
)

cat_vars <- intersect(cat_vars_candidates, names(cts_meta))
num_vars <- intersect(num_vars_candidates, names(cts_meta))

assoc_rows <- list()

if (length(cat_vars) > 0) {
  for (v in cat_vars) {
    tmp <- cts_meta[, c("CTS", v), drop = FALSE]
    tmp <- tmp[!is.na(tmp$CTS) & !is.na(tmp[[v]]) & tmp[[v]] != "", , drop = FALSE]
    if (nrow(tmp) > 0 && length(unique(tmp$CTS)) > 1 && length(unique(tmp[[v]])) > 1) {
      tab <- table(tmp$CTS, tmp[[v]])
      p <- tryCatch(stats::fisher.test(tab)$p.value, error = function(e) NA_real_)
      assoc_rows[[length(assoc_rows) + 1]] <- data.frame(
        variable = v,
        variable_type = "categorical",
        test = "Fisher exact test",
        p_value = p,
        n = nrow(tmp),
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(num_vars) > 0) {
  for (v in num_vars) {
    x <- suppressWarnings(as.numeric(cts_meta[[v]]))
    tmp <- data.frame(CTS = cts_meta$CTS, value = x)
    tmp <- tmp[!is.na(tmp$CTS) & !is.na(tmp$value), , drop = FALSE]
    if (nrow(tmp) > 0 && length(unique(tmp$CTS)) > 1) {
      p <- tryCatch(stats::kruskal.test(value ~ CTS, data = tmp)$p.value, error = function(e) NA_real_)
      assoc_rows[[length(assoc_rows) + 1]] <- data.frame(
        variable = v,
        variable_type = "numeric",
        test = "Kruskal-Wallis test",
        p_value = p,
        n = nrow(tmp),
        stringsAsFactors = FALSE
      )
    }
  }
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

openxlsx::write.xlsx(assoc_df, file.path(out_tables, "107_CTS_clinical_associations.xlsx"), overwrite = TRUE)
openxlsx::write.xlsx(cts_meta, file.path(out_tables, "107_CTS_predictions_BP_with_metadata.xlsx"), overwrite = TRUE)

cat("Clinical association summary saved. Number of tested variables:", nrow(assoc_df), "\n\n")

# -----------------------------
# 10. Text blocks for manuscript
# -----------------------------
cts_counts <- as.data.frame(table(cts_bp$predictions$CTS, useNA = "ifany"))
names(cts_counts) <- c("CTS", "n")
cts_counts_text <- paste(paste0(cts_counts$CTS, "=", cts_counts$n), collapse = "; ")

methods_text <- paste0(
  "As an additional post hoc molecular endotyping analysis, blood transcriptomes were classified ",
  "into Consensus Transcriptomic Subtypes of sepsis using the ConsensusTranscriptomicSubtype R package. ",
  "The analysis was restricted to blood samples because the CTS classifier was developed for blood ",
  "transcriptomic profiles. Input expression values were prepared from the blood expression/count matrix; ",
  "raw count-like data were variance-stabilized using DESeq2, and gene identifiers were standardized to ",
  "Ensembl IDs. The resulting expression matrix was submitted to the CTS random forest classifier, and ",
  "CTS assignments were compared with available clinical variables and, where available, SepstratifieR SRS classes.\n"
)

results_text <- paste0(
  "CTS classification was successfully performed for ", length(bp_samples), " sepsis blood samples. ",
  "The CTS distribution was: ", cts_counts_text, ". ",
  "These results should be interpreted as a post hoc blood-based molecular endotyping layer and should not be extrapolated to urine transcriptomes.\n"
)

writeLines(methods_text, file.path(out_text, "107_CTS_methods_text_EN.txt"))
writeLines(results_text, file.path(out_text, "107_CTS_results_template_EN.txt"))

# -----------------------------
# 11. Final summary
# -----------------------------
cat("Script 107 completed.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir, winslash = "/", mustWork = FALSE), "\n\n")

cat("Main files:\n")
cat("1) ", file.path(out_tables, "107_CTS_predictions_BP_only.xlsx"), "\n", sep = "")
if (!is.null(cts_bp_bc)) cat("2) ", file.path(out_tables, "107_CTS_predictions_BP_BC.xlsx"), "\n", sep = "")
cat("3) ", file.path(out_tables, "107_CTS_predictions_BP_with_metadata.xlsx"), "\n", sep = "")
cat("4) ", file.path(out_tables, "107_CTS_clinical_associations.xlsx"), "\n", sep = "")
cat("5) ", file.path(out_figures, "107_CTS_BP_only_distribution.png"), "\n", sep = "")
cat("6) ", file.path(out_text, "107_CTS_methods_text_EN.txt"), "\n", sep = "")
cat("7) ", file.path(out_text, "107_CTS_results_template_EN.txt"), "\n", sep = "")