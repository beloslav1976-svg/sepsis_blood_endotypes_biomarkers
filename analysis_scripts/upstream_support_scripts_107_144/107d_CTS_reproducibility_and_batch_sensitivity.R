################################################################################
# Script 107d: CTS reproducibility and batch/preprocessing sensitivity audit
# Project: Sepsis_DESeq2
#
# Purpose:
#   Publication-grade robustness audit of formal blood CTS classification.
#
# Questions:
#   1) Are CTS1/CTS2/CTS3 assignments reproducible across repeated RF seeds?
#   2) Are assignments stable if VST is calculated using BP only rather than
#      BP+BC followed by BP subsetting?
#   3) Are assignments stable after conservative within-BP batch removal?
#   4) Is the original CTS distribution associated with sequencing batch?
#
# IMPORTANT:
#   - Original Script 107 CTS assignments remain PRIMARY.
#   - This script does NOT redefine final CTS labels.
#   - Batch-adjusted CTS is a conservative sensitivity analysis only.
#   - No SRS, clinical outcome, five-gene score, or clinical variable is used
#     during CTS classification.
#
# Primary Script 107 workflow:
#   raw counts -> BP+BC DESeq2 VST (blind=TRUE) -> Ensembl mapping
#   -> BP subset -> ConsensusTranscriptomicSubtype classifier
#
# Output:
#   results/cts_consensus/107d_reproducibility_batch_sensitivity/
################################################################################


cat("====================================================================\n")
cat("Running Script 107d\n")
cat("CTS reproducibility and batch/preprocessing sensitivity audit\n")
cat("====================================================================\n\n")


# =============================================================================
# 1. PROJECT
# =============================================================================

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  project_dir <- "~/Sepsis_DESeq2"
}

if (!dir.exists(project_dir)) {
  stop("Sepsis_DESeq2 project directory not found.")
}

setwd(project_dir)

cat("Project directory:\n")
print(normalizePath(getwd(), winslash = "\\", mustWork = TRUE))


# =============================================================================
# 2. INPUT / OUTPUT PATHS
# =============================================================================

counts_file <- "data/counts_all.xlsx"
metadata_file <- "data/metadata_clinical.xlsx"

primary_expr_file <- file.path(
  "results",
  "cts_consensus",
  "objects",
  "107_CTS_input_expression_BP_only_ensembl.rds"
)

primary_predictions_file <- file.path(
  "results",
  "cts_consensus",
  "tables",
  "107_CTS_predictions_BP_only.xlsx"
)

out_dir <- file.path(
  "results",
  "cts_consensus",
  "107d_reproducibility_batch_sensitivity"
)

table_dir <- file.path(out_dir, "tables")
figure_dir <- file.path(out_dir, "figures")
text_dir <- file.path(out_dir, "text")
object_dir <- file.path(out_dir, "objects")
temp_dir <- file.path(out_dir, "temp")

for (d in c(
  out_dir,
  table_dir,
  figure_dir,
  text_dir,
  object_dir,
  temp_dir
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

cat("Output directory:\n")
print(normalizePath(out_dir, winslash = "\\", mustWork = FALSE))


required_files <- c(
  counts_file,
  metadata_file,
  primary_expr_file,
  primary_predictions_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "Missing required files:\n",
    paste(missing_files, collapse = "\n")
  )
}


# =============================================================================
# 3. PACKAGES
# =============================================================================

required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "openxlsx",
  "DESeq2",
  "SummarizedExperiment",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "limma",
  "ConsensusTranscriptomicSubtype"
)

for (pkg in required_packages) {

  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("Required package not installed: ", pkg)
  }
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(openxlsx)
  library(DESeq2)
  library(SummarizedExperiment)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(limma)
  library(ConsensusTranscriptomicSubtype)
})


package_versions <- data.frame(
  package = c(
    "R",
    "ConsensusTranscriptomicSubtype",
    "DESeq2",
    "limma",
    "org.Hs.eg.db",
    "AnnotationDbi",
    "openxlsx",
    "ggplot2"
  ),
  version = c(
    paste0(
      R.version$major,
      ".",
      strsplit(R.version$minor, "\\.")[[1]][1]
    ),
    as.character(
      packageVersion("ConsensusTranscriptomicSubtype")
    ),
    as.character(packageVersion("DESeq2")),
    as.character(packageVersion("limma")),
    as.character(packageVersion("org.Hs.eg.db")),
    as.character(packageVersion("AnnotationDbi")),
    as.character(packageVersion("openxlsx")),
    as.character(packageVersion("ggplot2"))
  ),
  stringsAsFactors = FALSE
)

cat("Package versions:\n")
print(package_versions)

write.csv(
  package_versions,
  file.path(table_dir, "107d_package_versions.csv"),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(text_dir, "107d_sessionInfo.txt")
)


# =============================================================================
# 4. GLOBAL SETTINGS
# =============================================================================

# Number of repeated random-forest refits.
# 50 is sufficient for a manuscript robustness audit and avoids excessive
# runtime from repeated CTS heatmap/silhouette generation.
n_seeds <- 50

seed_values <- seq_len(n_seeds)

primary_reference_seed <- 1

cat("\nRepeated RF seeds:", n_seeds, "\n\n")


# =============================================================================
# 5. HELPER FUNCTIONS
# =============================================================================

normalize_sample_id <- function(x) {

  x <- as.character(x)
  x <- trimws(x)
  x
}


standardize_gene_ids <- function(ids) {

  ids <- as.character(ids)
  ids <- trimws(ids)
  ids <- sub("\\.\\d+$", "", ids)
  ids
}


normalize_cts_label <- function(x) {

  x <- toupper(trimws(as.character(x)))

  out <- rep(NA_character_, length(x))

  out[x %in% c("1", "CTS1", "CLASS1")] <- "CTS1"
  out[x %in% c("2", "CTS2", "CLASS2")] <- "CTS2"
  out[x %in% c("3", "CTS3", "CLASS3")] <- "CTS3"

  # More permissive fallback
  out[is.na(out) & grepl("CTS.?1|CLASS.?1", x)] <- "CTS1"
  out[is.na(out) & grepl("CTS.?2|CLASS.?2", x)] <- "CTS2"
  out[is.na(out) & grepl("CTS.?3|CLASS.?3", x)] <- "CTS3"

  out
}


get_cts_column <- function(pred_df) {

  preferred <- c(
    "CTS",
    "cts",
    "subtype",
    "Subtype",
    "predicted_subtype",
    "Predicted_Subtype",
    "prediction",
    "Prediction",
    "class",
    "Class",
    "predicted_class",
    "PredictedClass"
  )

  hit <- intersect(preferred, names(pred_df))

  if (length(hit) > 0) {
    return(hit[1])
  }

  candidate_cols <- names(pred_df)[
    vapply(
      pred_df,
      function(x) {
        is.character(x) || is.factor(x) || is.numeric(x)
      },
      logical(1)
    )
  ]

  candidate_cols <- setdiff(
    candidate_cols,
    c(
      "sample_id",
      "SampleID",
      "sample"
    )
  )

  for (nm in candidate_cols) {

    vals <- normalize_cts_label(pred_df[[nm]])

    if (sum(!is.na(vals)) > 0) {
      return(nm)
    }
  }

  stop("Could not identify CTS prediction column.")
}


map_rows_to_ensembl <- function(mat) {

  ids <- standardize_gene_ids(
    rownames(mat)
  )

  # ---------------------------------------------------------
  # Already Ensembl
  # ---------------------------------------------------------

  if (
    mean(
      grepl("^ENSG", ids)
    ) > 0.80
  ) {

    rownames(mat) <- ids

    # ---------------------------------------------------------
    # Entrez
    # ---------------------------------------------------------

  } else if (
    mean(
      grepl("^[0-9]+$", ids)
    ) > 0.80
  ) {

    cat(
      "Mapping Entrez identifiers to Ensembl...\n"
    )

    mapped <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = ids,
      column = "ENSEMBL",
      keytype = "ENTREZID",
      multiVals = "first"
    )

    keep <- !is.na(mapped)

    mat <- mat[
      keep,
      ,
      drop = FALSE
    ]

    rownames(mat) <- unname(
      mapped[keep]
    )

    # ---------------------------------------------------------
    # SYMBOL
    # ---------------------------------------------------------

  } else {

    cat(
      "Mapping gene symbols to Ensembl...\n"
    )

    mapped <- AnnotationDbi::mapIds(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = ids,
      column = "ENSEMBL",
      keytype = "SYMBOL",
      multiVals = "first"
    )

    keep <- !is.na(mapped)

    mat <- mat[
      keep,
      ,
      drop = FALSE
    ]

    rownames(mat) <- unname(
      mapped[keep]
    )
  }

  rownames(mat) <- standardize_gene_ids(
    rownames(mat)
  )


  # ---------------------------------------------------------
  # Collapse duplicated Ensembl IDs by mean expression,
  # matching Script 107.
  # ---------------------------------------------------------

  if (anyDuplicated(rownames(mat)) > 0) {

    cat(
      "Collapsing duplicated Ensembl IDs by mean expression...\n"
    )

    rs <- rowsum(
      mat,
      group = rownames(mat),
      reorder = FALSE
    )

    n_by_id <- as.integer(
      table(
        rownames(mat)
      )[rownames(rs)]
    )

    mat <- sweep(
      rs,
      1,
      n_by_id,
      "/"
    )
  }

  mat <- mat[
    grepl(
      "^ENSG",
      rownames(mat)
    ),
    ,
    drop = FALSE
  ]

  mat
}


run_cts_once <- function(
    expr,
    seed_value,
    preprocessing_label
) {

  set.seed(seed_value)

  temp_heatmap <- file.path(
    temp_dir,
    paste0(
      "tmp_heatmap_",
      preprocessing_label,
      ".pdf"
    )
  )

  temp_silhouette <- file.path(
    temp_dir,
    paste0(
      "tmp_silhouette_",
      preprocessing_label,
      ".pdf"
    )
  )

  result <- NULL

  invisible(
    capture.output({

      result <- suppressMessages(
        suppressWarnings(
          ConsensusTranscriptomicSubtype::run_subtype_classifier(
            new_expr_data = expr,
            heatmap_file = temp_heatmap,
            silhouette_file = temp_silhouette
          )
        )
      )

    })
  )

  pred <- as.data.frame(
    result$predictions,
    stringsAsFactors = FALSE
  )

  if (!"sample_id" %in% names(pred)) {

    pred <- cbind(
      sample_id = rownames(pred),
      pred
    )
  }

  pred$sample_id <- normalize_sample_id(
    pred$sample_id
  )

  cts_col <- get_cts_column(pred)

  CTS_value <- normalize_cts_label(
    pred[[cts_col]]
  )

  if (any(is.na(CTS_value))) {

    stop(
      "Unrecognized CTS labels detected for preprocessing ",
      preprocessing_label,
      ", seed ",
      seed_value
    )
  }

  data.frame(
    sample_id = pred$sample_id,
    preprocessing = preprocessing_label,
    seed = seed_value,
    CTS = CTS_value,
    stringsAsFactors = FALSE
  )
}


run_seed_series <- function(
    expr,
    preprocessing_label,
    seeds
) {

  out <- vector(
    mode = "list",
    length = length(seeds)
  )

  cat(
    "\nRunning repeated CTS classification:",
    preprocessing_label,
    "\n"
  )

  for (i in seq_along(seeds)) {

    current_seed <- seeds[i]

    if (
      i == 1 ||
      i %% 10 == 0 ||
      i == length(seeds)
    ) {

      cat(
        "  ",
        preprocessing_label,
        ": seed ",
        current_seed,
        " (",
        i,
        "/",
        length(seeds),
        ")\n",
        sep = ""
      )
    }

    out[[i]] <- run_cts_once(
      expr = expr,
      seed_value = current_seed,
      preprocessing_label = preprocessing_label
    )
  }

  dplyr::bind_rows(out)
}


modal_cts <- function(x) {

  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return(NA_character_)
  }

  tab <- table(x)

  winners <- names(tab)[
    tab == max(tab)
  ]

  ordered <- c(
    "CTS1",
    "CTS2",
    "CTS3"
  )

  winners <- ordered[
    ordered %in% winners
  ]

  winners[1]
}


cramers_v <- function(tab) {

  n <- sum(tab)

  if (
    n == 0 ||
    nrow(tab) < 2 ||
    ncol(tab) < 2
  ) {
    return(NA_real_)
  }

  chi <- suppressWarnings(
    chisq.test(
      tab,
      correct = FALSE
    )$statistic
  )

  denom <- n *
    min(
      nrow(tab) - 1,
      ncol(tab) - 1
    )

  sqrt(
    as.numeric(chi) /
      denom
  )
}


# =============================================================================
# 6. LOAD PRIMARY SCRIPT 107 EXPRESSION
# =============================================================================

expr_primary <- readRDS(
  primary_expr_file
)

expr_primary <- as.matrix(
  expr_primary
)

storage.mode(expr_primary) <- "numeric"

colnames(expr_primary) <- normalize_sample_id(
  colnames(expr_primary)
)

cat(
  "Primary Script 107 BP expression matrix:",
  nrow(expr_primary),
  "genes x",
  ncol(expr_primary),
  "samples\n"
)

if (ncol(expr_primary) != 35) {

  warning(
    "Expected 35 BP samples in Script 107 expression object; found ",
    ncol(expr_primary)
  )
}


# =============================================================================
# 7. LOAD ORIGINAL CTS ASSIGNMENTS
# =============================================================================

original_pred <- openxlsx::read.xlsx(
  primary_predictions_file
)

if (!"sample_id" %in% names(original_pred)) {

  original_pred <- cbind(
    sample_id = rownames(original_pred),
    original_pred
  )
}

original_pred$sample_id <- normalize_sample_id(
  original_pred$sample_id
)

original_cts_col <- get_cts_column(
  original_pred
)

original_reference <- data.frame(
  sample_id = original_pred$sample_id,
  original_CTS = normalize_cts_label(
    original_pred[[original_cts_col]]
  ),
  stringsAsFactors = FALSE
)

original_reference <- original_reference[
  original_reference$sample_id %in%
    colnames(expr_primary),
  ,
  drop = FALSE
]

original_reference <- original_reference[
  match(
    colnames(expr_primary),
    original_reference$sample_id
  ),
  ,
  drop = FALSE
]

if (
  any(is.na(original_reference$sample_id)) ||
  any(is.na(original_reference$original_CTS))
) {

  stop(
    "Could not create complete original CTS reference."
  )
}

cat("\nOriginal Script 107 CTS distribution:\n")
print(
  table(
    original_reference$original_CTS
  )
)


# =============================================================================
# 8. LOAD RAW COUNTS AND METADATA
# =============================================================================

counts_df <- openxlsx::read.xlsx(
  counts_file
)

metadata <- openxlsx::read.xlsx(
  metadata_file
)

metadata$sample_id <- normalize_sample_id(
  metadata$sample_id
)

cat("\nCounts dimensions:\n")
print(dim(counts_df))

cat("Metadata dimensions:\n")
print(dim(metadata))


# =============================================================================
# 9. PREPARE RAW COUNT MATRIX
# =============================================================================

gene_col <- names(counts_df)[1]

gene_ids <- as.character(
  counts_df[[gene_col]]
)

numeric_cols <- names(counts_df)[
  vapply(
    counts_df,
    is.numeric,
    logical(1)
  )
]

count_mat <- as.matrix(
  counts_df[
    ,
    numeric_cols,
    drop = FALSE
  ]
)

rownames(count_mat) <- make.unique(
  gene_ids
)

storage.mode(count_mat) <- "numeric"

colnames(count_mat) <- normalize_sample_id(
  colnames(count_mat)
)


# =============================================================================
# 10. SELECT BP METADATA
# =============================================================================

if (!"material" %in% names(metadata)) {

  metadata$material <- ifelse(
    grepl("^BP|^BC", metadata$sample_id),
    "blood",
    ifelse(
      grepl("^UP|^UC", metadata$sample_id),
      "urine",
      NA_character_
    )
  )
}

if (!"condition" %in% names(metadata)) {

  metadata$condition <- ifelse(
    grepl("^BP|^UP", metadata$sample_id),
    "sepsis",
    ifelse(
      grepl("^BC|^UC", metadata$sample_id),
      "control",
      NA_character_
    )
  )
}

bp_meta <- metadata %>%
  dplyr::filter(
    material == "blood",
    condition == "sepsis"
  )

bp_samples <- intersect(
  bp_meta$sample_id,
  colnames(count_mat)
)

bp_counts <- count_mat[
  ,
  bp_samples,
  drop = FALSE
]

bp_meta <- bp_meta %>%
  dplyr::filter(
    sample_id %in% bp_samples
  ) %>%
  dplyr::arrange(
    match(
      sample_id,
      colnames(bp_counts)
    )
  )

stopifnot(
  identical(
    bp_meta$sample_id,
    colnames(bp_counts)
  )
)

cat("\nBP samples for sensitivity analysis:", nrow(bp_meta), "\n")


# =============================================================================
# 11. BATCH VARIABLE
# =============================================================================

batch_candidates <- c(
  "batch",
  "chip_short",
  "chip_id"
)

batch_col <- batch_candidates[
  batch_candidates %in%
    names(bp_meta)
][1]

if (is.na(batch_col)) {

  stop(
    "No sequencing batch/chip column detected."
  )
}

bp_meta$.batch <- factor(
  as.character(
    bp_meta[[batch_col]]
  )
)

cat("Batch variable:", batch_col, "\n")

cat("BP batch distribution:\n")
print(
  table(bp_meta$.batch)
)


# =============================================================================
# 12. BP-ONLY VST
# =============================================================================

cat("\nGenerating BP-only DESeq2 VST...\n")

dds_bp <- DESeq2::DESeqDataSetFromMatrix(
  countData = round(bp_counts),
  colData = bp_meta,
  design = ~ 1
)

dds_bp <- dds_bp[
  rowSums(
    DESeq2::counts(dds_bp)
  ) > 10,
]

dds_bp <- DESeq2::estimateSizeFactors(
  dds_bp
)

vst_bp <- DESeq2::varianceStabilizingTransformation(
  dds_bp,
  blind = TRUE
)

expr_bp_only <- SummarizedExperiment::assay(
  vst_bp
)

cat(
  "BP-only VST before Ensembl mapping:",
  nrow(expr_bp_only),
  "genes x",
  ncol(expr_bp_only),
  "samples\n"
)

expr_bp_only <- map_rows_to_ensembl(
  expr_bp_only
)

cat(
  "BP-only VST after Ensembl mapping:",
  nrow(expr_bp_only),
  "genes x",
  ncol(expr_bp_only),
  "samples\n"
)

saveRDS(
  expr_bp_only,
  file.path(
    object_dir,
    "107d_BP_only_VST_ensembl.rds"
  )
)


# =============================================================================
# 13. CONSERVATIVE WITHIN-BP BATCH-ADJUSTED EXPRESSION
# =============================================================================

cat(
  "\nGenerating conservative within-BP batch-adjusted expression...\n"
)

expr_bp_batch_adjusted <- limma::removeBatchEffect(
  expr_bp_only,
  batch = bp_meta$.batch
)

rownames(expr_bp_batch_adjusted) <- rownames(
  expr_bp_only
)

colnames(expr_bp_batch_adjusted) <- colnames(
  expr_bp_only
)

saveRDS(
  expr_bp_batch_adjusted,
  file.path(
    object_dir,
    "107d_BP_only_VST_batch_adjusted.rds"
  )
)


# =============================================================================
# 14. ALIGN SAMPLE ORDER
# =============================================================================

common_bp <- Reduce(
  intersect,
  list(
    colnames(expr_primary),
    colnames(expr_bp_only),
    colnames(expr_bp_batch_adjusted)
  )
)

if (length(common_bp) != 35) {

  warning(
    "Expected 35 samples shared across CTS preprocessing variants; found ",
    length(common_bp)
  )
}

expr_primary <- expr_primary[
  ,
  common_bp,
  drop = FALSE
]

expr_bp_only <- expr_bp_only[
  ,
  common_bp,
  drop = FALSE
]

expr_bp_batch_adjusted <- expr_bp_batch_adjusted[
  ,
  common_bp,
  drop = FALSE
]

original_reference <- original_reference[
  match(
    common_bp,
    original_reference$sample_id
  ),
  ,
  drop = FALSE
]


# =============================================================================
# 15. REPEATED SEED AUDIT
# =============================================================================

primary_seed_results <- run_seed_series(
  expr = expr_primary,
  preprocessing_label = "Primary_BP_from_BP_BC_VST",
  seeds = seed_values
)

bp_only_seed_results <- run_seed_series(
  expr = expr_bp_only,
  preprocessing_label = "BP_only_VST",
  seeds = seed_values
)

batch_seed_results <- run_seed_series(
  expr = expr_bp_batch_adjusted,
  preprocessing_label = "BP_only_VST_batch_adjusted",
  seeds = seed_values
)

all_seed_results <- dplyr::bind_rows(
  primary_seed_results,
  bp_only_seed_results,
  batch_seed_results
)


# =============================================================================
# 16. SAMPLE-LEVEL SEED STABILITY
# =============================================================================

sample_seed_stability <- all_seed_results %>%
  dplyr::group_by(
    preprocessing,
    sample_id
  ) %>%
  dplyr::summarise(
    modal_CTS = modal_cts(CTS),
    modal_n = max(table(CTS)),
    modal_percent = 100 * max(table(CTS)) / dplyr::n(),
    n_unique_CTS = dplyr::n_distinct(CTS),
    CTS1_n = sum(CTS == "CTS1"),
    CTS2_n = sum(CTS == "CTS2"),
    CTS3_n = sum(CTS == "CTS3"),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    original_reference,
    by = "sample_id"
  ) %>%
  dplyr::mutate(
    modal_matches_original =
      modal_CTS == original_CTS,

    stability_category =
      dplyr::case_when(
        modal_percent >= 95 ~ "Stable_ge95",
        modal_percent >= 80 ~ "Moderate_80_95",
        TRUE ~ "Sensitive_lt80"
      )
  )


# =============================================================================
# 17. PREPROCESSING-LEVEL STABILITY SUMMARY
# =============================================================================

preprocessing_summary <- sample_seed_stability %>%
  dplyr::group_by(preprocessing) %>%
  dplyr::summarise(
    n_samples = dplyr::n(),

    modal_matches_original_n =
      sum(
        modal_matches_original,
        na.rm = TRUE
      ),

    modal_matches_original_percent =
      100 *
      mean(
        modal_matches_original,
        na.rm = TRUE
      ),

    samples_stable_ge95 =
      sum(
        modal_percent >= 95,
        na.rm = TRUE
      ),

    samples_stable_100 =
      sum(
        modal_percent == 100,
        na.rm = TRUE
      ),

    minimum_modal_percent =
      min(
        modal_percent,
        na.rm = TRUE
      ),

    median_modal_percent =
      median(
        modal_percent,
        na.rm = TRUE
      ),

    .groups = "drop"
  )


# =============================================================================
# 18. ORIGINAL LABEL AGREEMENT AT EACH SEED
# =============================================================================

seed_agreement_original <- all_seed_results %>%
  dplyr::left_join(
    original_reference,
    by = "sample_id"
  ) %>%
  dplyr::group_by(
    preprocessing,
    seed
  ) %>%
  dplyr::summarise(
    n = dplyr::n(),

    agreement_n =
      sum(
        CTS == original_CTS,
        na.rm = TRUE
      ),

    agreement_percent =
      100 *
      mean(
        CTS == original_CTS,
        na.rm = TRUE
      ),

    exact_full_cohort_match =
      all(
        CTS == original_CTS
      ),

    .groups = "drop"
  )


# =============================================================================
# 19. MODAL CTS COMPARISON BETWEEN PREPROCESSING VARIANTS
# =============================================================================

modal_wide <- sample_seed_stability %>%
  dplyr::select(
    sample_id,
    preprocessing,
    modal_CTS,
    modal_percent
  ) %>%
  tidyr::pivot_wider(
    names_from = preprocessing,
    values_from = c(
      modal_CTS,
      modal_percent
    )
  ) %>%
  dplyr::left_join(
    original_reference,
    by = "sample_id"
  )


modal_primary_col <-
  "modal_CTS_Primary_BP_from_BP_BC_VST"

modal_bp_col <-
  "modal_CTS_BP_only_VST"

modal_batch_col <-
  "modal_CTS_BP_only_VST_batch_adjusted"

modal_wide <- modal_wide %>%
  dplyr::mutate(
    primary_modal_vs_original =
      .data[[modal_primary_col]] ==
      original_CTS,

    BP_only_modal_vs_original =
      .data[[modal_bp_col]] ==
      original_CTS,

    batch_modal_vs_original =
      .data[[modal_batch_col]] ==
      original_CTS,

    primary_modal_vs_BP_only_modal =
      .data[[modal_primary_col]] ==
      .data[[modal_bp_col]],

    primary_modal_vs_batch_modal =
      .data[[modal_primary_col]] ==
      .data[[modal_batch_col]]
  )


modal_comparison_summary <- data.frame(
  comparison = c(
    "Primary modal vs original Script 107",
    "BP-only modal vs original Script 107",
    "Batch-adjusted modal vs original Script 107",
    "Primary modal vs BP-only modal",
    "Primary modal vs batch-adjusted modal"
  ),
  agreement_n = c(
    sum(
      modal_wide$primary_modal_vs_original,
      na.rm = TRUE
    ),
    sum(
      modal_wide$BP_only_modal_vs_original,
      na.rm = TRUE
    ),
    sum(
      modal_wide$batch_modal_vs_original,
      na.rm = TRUE
    ),
    sum(
      modal_wide$primary_modal_vs_BP_only_modal,
      na.rm = TRUE
    ),
    sum(
      modal_wide$primary_modal_vs_batch_modal,
      na.rm = TRUE
    )
  ),
  n_total = nrow(modal_wide),
  stringsAsFactors = FALSE
)

modal_comparison_summary$agreement_percent <-
  100 *
  modal_comparison_summary$agreement_n /
  modal_comparison_summary$n_total


# =============================================================================
# 20. CTS DISTRIBUTION ACROSS SEEDS
# =============================================================================

distribution_by_seed <- all_seed_results %>%
  dplyr::count(
    preprocessing,
    seed,
    CTS,
    name = "n"
  )


distribution_range <- distribution_by_seed %>%
  dplyr::group_by(
    preprocessing,
    CTS
  ) %>%
  dplyr::summarise(
    minimum_n = min(n),
    median_n = median(n),
    maximum_n = max(n),
    .groups = "drop"
  )


# =============================================================================
# 21. DIRECT CTS vs SEQUENCING-BATCH ASSOCIATION
# =============================================================================

batch_lookup <- bp_meta %>%
  dplyr::select(
    sample_id,
    batch = .batch
  )

original_batch_df <- original_reference %>%
  dplyr::left_join(
    batch_lookup,
    by = "sample_id"
  )

cts_batch_table <- table(
  original_batch_df$original_CTS,
  original_batch_df$batch
)

cat("\nOriginal CTS x sequencing batch table:\n")
print(cts_batch_table)


set.seed(107001)

fisher_batch <- fisher.test(
  cts_batch_table,
  simulate.p.value = TRUE,
  B = 100000
)

batch_cramers_v <- cramers_v(
  cts_batch_table
)

batch_association <- data.frame(
  test = "Fisher exact test with Monte Carlo simulation",
  B = 100000,
  p_value = fisher_batch$p.value,
  cramers_V = batch_cramers_v,
  n = sum(cts_batch_table),
  stringsAsFactors = FALSE
)

cat("\nCTS vs batch association:\n")
print(batch_association)


# =============================================================================
# 22. IDENTIFY CLASSIFICATION-SENSITIVE SAMPLES
# =============================================================================

sensitive_samples <- sample_seed_stability %>%
  dplyr::filter(
    modal_percent < 95 |
      !modal_matches_original
  ) %>%
  dplyr::arrange(
    preprocessing,
    modal_percent
  )


preprocessing_changed_samples <- modal_wide %>%
  dplyr::filter(
    !primary_modal_vs_BP_only_modal |
      !primary_modal_vs_batch_modal |
      !primary_modal_vs_original
  )


# =============================================================================
# 23. FIGURE: SEED STABILITY BY SAMPLE
# =============================================================================

p_stability <- ggplot(
  sample_seed_stability,
  aes(
    x = reorder(
      sample_id,
      modal_percent
    ),
    y = modal_percent,
    shape = modal_matches_original
  )
) +
  geom_hline(
    yintercept = 95,
    linetype = "dashed",
    linewidth = 0.5
  ) +
  geom_point(
    size = 2.5
  ) +
  facet_wrap(
    ~ preprocessing,
    ncol = 1
  ) +
  coord_flip() +
  theme_bw(base_size = 11) +
  labs(
    title = "CTS assignment stability across repeated random-forest refits",
    subtitle = paste0(
      n_seeds,
      " fixed random seeds per preprocessing strategy"
    ),
    x = "Blood sepsis sample",
    y = "Modal CTS frequency (%)",
    shape = "Modal CTS matches\noriginal Script 107"
  )

ggsave(
  file.path(
    figure_dir,
    "107d_CTS_seed_stability_by_sample.png"
  ),
  p_stability,
  width = 9,
  height = 12,
  dpi = 300
)

ggsave(
  file.path(
    figure_dir,
    "107d_CTS_seed_stability_by_sample.pdf"
  ),
  p_stability,
  width = 9,
  height = 12
)


# =============================================================================
# 24. FIGURE: AGREEMENT WITH ORIGINAL ACROSS SEEDS
# =============================================================================

p_seed_agreement <- ggplot(
  seed_agreement_original,
  aes(
    x = seed,
    y = agreement_percent,
    linetype = preprocessing
  )
) +
  geom_hline(
    yintercept = 100,
    linetype = "dotted",
    linewidth = 0.4
  ) +
  geom_line(
    linewidth = 0.7
  ) +
  geom_point(
    size = 1.5
  ) +
  theme_bw(base_size = 12) +
  labs(
    title = "CTS agreement with original Script 107 across random seeds",
    x = "Random seed",
    y = "Agreement with original CTS (%)",
    linetype = "Preprocessing"
  )

ggsave(
  file.path(
    figure_dir,
    "107d_CTS_agreement_with_original_across_seeds.png"
  ),
  p_seed_agreement,
  width = 9,
  height = 5,
  dpi = 300
)

ggsave(
  file.path(
    figure_dir,
    "107d_CTS_agreement_with_original_across_seeds.pdf"
  ),
  p_seed_agreement,
  width = 9,
  height = 5
)


# =============================================================================
# 25. MANUSCRIPT SUMMARY
# =============================================================================

get_summary_value <- function(
    preprocessing_name,
    column_name
) {

  x <- preprocessing_summary[
    preprocessing_summary$preprocessing ==
      preprocessing_name,
    column_name,
    drop = TRUE
  ]

  if (length(x) == 0) {
    return(NA)
  }

  x[1]
}


primary_stable95 <- get_summary_value(
  "Primary_BP_from_BP_BC_VST",
  "samples_stable_ge95"
)

primary_stable100 <- get_summary_value(
  "Primary_BP_from_BP_BC_VST",
  "samples_stable_100"
)

primary_min_stability <- get_summary_value(
  "Primary_BP_from_BP_BC_VST",
  "minimum_modal_percent"
)

bp_stable95 <- get_summary_value(
  "BP_only_VST",
  "samples_stable_ge95"
)

batch_stable95 <- get_summary_value(
  "BP_only_VST_batch_adjusted",
  "samples_stable_ge95"
)


manuscript_summary <- data.frame(
  item = c(
    "Blood sepsis samples",
    "Repeated random-forest seeds per preprocessing strategy",

    "Original Script 107 CTS distribution",

    "Primary preprocessing: samples with >=95% modal CTS stability",
    "Primary preprocessing: samples with 100% CTS stability",
    "Primary preprocessing: minimum sample-level modal stability",

    "Primary modal vs original Script 107 agreement",
    "BP-only VST modal vs original Script 107 agreement",
    "Batch-adjusted BP-only modal vs original Script 107 agreement",

    "Primary modal vs BP-only VST modal agreement",
    "Primary modal vs batch-adjusted modal agreement",

    "Original CTS vs sequencing batch Fisher p",
    "Original CTS vs sequencing batch Cramer's V"
  ),

  value = c(
    as.character(
      length(common_bp)
    ),

    as.character(
      n_seeds
    ),

    paste(
      names(
        table(
          original_reference$original_CTS
        )
      ),
      as.integer(
        table(
          original_reference$original_CTS
        )
      ),
      sep = "=",
      collapse = "; "
    ),

    paste0(
      primary_stable95,
      "/",
      length(common_bp)
    ),

    paste0(
      primary_stable100,
      "/",
      length(common_bp)
    ),

    paste0(
      round(
        primary_min_stability,
        1
      ),
      "%"
    ),

    paste0(
      modal_comparison_summary$agreement_n[1],
      "/",
      length(common_bp),
      " (",
      round(
        modal_comparison_summary$agreement_percent[1],
        1
      ),
      "%)"
    ),

    paste0(
      modal_comparison_summary$agreement_n[2],
      "/",
      length(common_bp),
      " (",
      round(
        modal_comparison_summary$agreement_percent[2],
        1
      ),
      "%)"
    ),

    paste0(
      modal_comparison_summary$agreement_n[3],
      "/",
      length(common_bp),
      " (",
      round(
        modal_comparison_summary$agreement_percent[3],
        1
      ),
      "%)"
    ),

    paste0(
      modal_comparison_summary$agreement_n[4],
      "/",
      length(common_bp),
      " (",
      round(
        modal_comparison_summary$agreement_percent[4],
        1
      ),
      "%)"
    ),

    paste0(
      modal_comparison_summary$agreement_n[5],
      "/",
      length(common_bp),
      " (",
      round(
        modal_comparison_summary$agreement_percent[5],
        1
      ),
      "%)"
    ),

    format(
      batch_association$p_value,
      scientific = TRUE,
      digits = 4
    ),

    format(
      round(
        batch_association$cramers_V,
        3
      ),
      nsmall = 3
    )
  ),

  stringsAsFactors = FALSE
)


# =============================================================================
# 26. SAVE MASTER WORKBOOK
# =============================================================================

cts_batch_df <- as.data.frame.matrix(
  cts_batch_table
)

cts_batch_df <- cbind(
  CTS = rownames(cts_batch_df),
  cts_batch_df
)

rownames(cts_batch_df) <- NULL


master_workbook <- file.path(
  table_dir,
  "107d_CTS_reproducibility_batch_sensitivity_audit.xlsx"
)


openxlsx::write.xlsx(
  list(
    Package_versions =
      package_versions,

    Original_CTS_reference =
      original_reference,

    Seed_predictions_all =
      all_seed_results,

    Sample_seed_stability =
      sample_seed_stability,

    Preprocessing_summary =
      preprocessing_summary,

    Seed_agreement_original =
      seed_agreement_original,

    Modal_preprocessing_compare =
      modal_wide,

    Modal_compare_summary =
      modal_comparison_summary,

    CTS_distribution_range =
      distribution_range,

    CTS_by_batch =
      cts_batch_df,

    CTS_batch_association =
      batch_association,

    Sensitive_samples =
      sensitive_samples,

    Preprocessing_changed =
      preprocessing_changed_samples,

    Manuscript_summary =
      manuscript_summary
  ),

  master_workbook,
  overwrite = TRUE
)


# =============================================================================
# 27. SAVE CSV FILES
# =============================================================================

write.csv(
  sample_seed_stability,
  file.path(
    table_dir,
    "107d_CTS_sample_seed_stability.csv"
  ),
  row.names = FALSE
)

write.csv(
  preprocessing_summary,
  file.path(
    table_dir,
    "107d_CTS_preprocessing_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  modal_comparison_summary,
  file.path(
    table_dir,
    "107d_CTS_modal_preprocessing_comparison.csv"
  ),
  row.names = FALSE
)

write.csv(
  batch_association,
  file.path(
    table_dir,
    "107d_CTS_batch_association.csv"
  ),
  row.names = FALSE
)

write.csv(
  sensitive_samples,
  file.path(
    table_dir,
    "107d_CTS_sensitive_samples.csv"
  ),
  row.names = FALSE
)

write.csv(
  manuscript_summary,
  file.path(
    table_dir,
    "107d_CTS_manuscript_summary.csv"
  ),
  row.names = FALSE
)


# =============================================================================
# 28. SAVE R OBJECTS
# =============================================================================

saveRDS(
  all_seed_results,
  file.path(
    object_dir,
    "107d_all_seed_predictions.rds"
  )
)

saveRDS(
  sample_seed_stability,
  file.path(
    object_dir,
    "107d_sample_seed_stability.rds"
  )
)


# =============================================================================
# 29. TEXT SUMMARY
# =============================================================================

summary_lines <- c(
  "SCRIPT 107d: CTS REPRODUCIBILITY AND BATCH SENSITIVITY",
  "====================================================================",
  "",
  paste0(
    "Blood sepsis samples: ",
    length(common_bp)
  ),
  paste0(
    "Repeated RF seeds per preprocessing strategy: ",
    n_seeds
  ),
  "",
  "PRIMARY SCRIPT 107:",
  paste0(
    "CTS distribution: ",
    paste(
      names(
        table(
          original_reference$original_CTS
        )
      ),
      as.integer(
        table(
          original_reference$original_CTS
        )
      ),
      sep = "=",
      collapse = "; "
    )
  ),
  "",
  "SEED REPRODUCIBILITY:",
  paste0(
    "Primary samples with >=95% modal stability: ",
    primary_stable95,
    "/",
    length(common_bp)
  ),
  paste0(
    "Primary samples with 100% stability: ",
    primary_stable100,
    "/",
    length(common_bp)
  ),
  paste0(
    "Minimum primary sample-level modal stability: ",
    round(
      primary_min_stability,
      1
    ),
    "%"
  ),
  "",
  "PREPROCESSING SENSITIVITY:",
  paste0(
    "Primary modal vs original Script 107: ",
    modal_comparison_summary$agreement_n[1],
    "/",
    length(common_bp)
  ),
  paste0(
    "BP-only VST modal vs original Script 107: ",
    modal_comparison_summary$agreement_n[2],
    "/",
    length(common_bp)
  ),
  paste0(
    "Batch-adjusted BP-only modal vs original Script 107: ",
    modal_comparison_summary$agreement_n[3],
    "/",
    length(common_bp)
  ),
  paste0(
    "Primary modal vs BP-only VST modal: ",
    modal_comparison_summary$agreement_n[4],
    "/",
    length(common_bp)
  ),
  paste0(
    "Primary modal vs batch-adjusted modal: ",
    modal_comparison_summary$agreement_n[5],
    "/",
    length(common_bp)
  ),
  "",
  "CTS vs SEQUENCING BATCH:",
  paste0(
    "Monte Carlo Fisher p = ",
    signif(
      batch_association$p_value,
      4
    )
  ),
  paste0(
    "Cramer's V = ",
    round(
      batch_association$cramers_V,
      3
    )
  ),
  "",
  "INTERPRETATION:",
  paste0(
    "Original Script 107 CTS assignments remain primary. ",
    "Repeated-seed analyses assess stochastic random-forest stability. ",
    "BP-only VST evaluates dependence on inclusion of controls during ",
    "variance stabilization. Batch-adjusted BP-only classification is ",
    "a conservative sensitivity analysis and does not replace the ",
    "formal ConsensusTranscriptomicSubtype classification."
  ),
  "",
  "MASTER WORKBOOK:",
  normalizePath(
    master_workbook,
    winslash = "\\",
    mustWork = FALSE
  )
)


summary_file <- file.path(
  text_dir,
  "107d_CTS_reproducibility_batch_sensitivity_summary.txt"
)

writeLines(
  summary_lines,
  summary_file
)


# =============================================================================
# 30. CLEAN TEMP FILES
# =============================================================================

temp_files <- list.files(
  temp_dir,
  full.names = TRUE
)

if (length(temp_files) > 0) {

  suppressWarnings(
    file.remove(temp_files)
  )
}


# =============================================================================
# 31. FINAL CONSOLE OUTPUT
# =============================================================================

cat("\n")
cat("====================================================================\n")
cat("Script 107d completed successfully.\n")
cat("====================================================================\n\n")

cat("ORIGINAL SCRIPT 107 CTS DISTRIBUTION:\n")
print(
  table(
    original_reference$original_CTS
  )
)

cat("\nPREPROCESSING / SEED STABILITY SUMMARY:\n")
print(
  preprocessing_summary
)

cat("\nMODAL CTS PREPROCESSING COMPARISON:\n")
print(
  modal_comparison_summary
)

cat("\nCTS x SEQUENCING BATCH:\n")
print(
  cts_batch_table
)

cat("\nCTS vs BATCH ASSOCIATION:\n")
print(
  batch_association
)

cat("\nCLASSIFICATION-SENSITIVE SAMPLES:\n")
print(
  sensitive_samples
)

cat("\nMANUSCRIPT SUMMARY:\n")
print(
  manuscript_summary
)

cat("\nMASTER WORKBOOK:\n")
print(
  normalizePath(
    master_workbook,
    winslash = "\\",
    mustWork = FALSE
  )
)

cat("\nTEXT SUMMARY:\n")
print(
  normalizePath(
    summary_file,
    winslash = "\\",
    mustWork = FALSE
  )
)

cat("\nDone.\n")