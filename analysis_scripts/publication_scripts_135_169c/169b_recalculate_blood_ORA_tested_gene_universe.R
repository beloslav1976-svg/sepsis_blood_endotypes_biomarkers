################################################################################
# Script 169b
#
# TESTED-GENE UNIVERSE SENSITIVITY ANALYSIS FOR BLOOD ROBUST-CORE ORA
#
# Project:
#   Sepsis_DESeq2
#
# Manuscript:
#   Blood-only sepsis transcriptomic endotypes /
#   five-gene host-response signature
#
#
# PURPOSE
# -------
# Recalculate ONLY the blood robust-core over-representation analysis (ORA)
# using an assay-specific tested-gene background.
#
# The historical blood ORA used the default database-specific annotation
# background because no explicit `universe` argument was supplied.
#
# This sensitivity analysis uses:
#
#   all non-ERCC biological targets retained after the prespecified
#   expression filter and tested in the frozen blood DESeq2 analysis.
#
#
# IMPORTANT
# ---------
# THIS SCRIPT DOES NOT RE-RUN OR MODIFY:
#
#   - raw-count processing
#   - DESeq2 normalization
#   - DESeq2 differential-expression models
#   - primary DEG results
#   - chip-adjusted DEG results
#   - robust-core definition
#   - Hallmark GSEA
#   - SRS
#   - CTS
#   - five-gene score
#   - clinical associations
#   - external validation
#   - existing Table S2
#   - existing Table S3
#   - existing Figure S2
#
#
# EXPECTED FROZEN DE RESULTS
# --------------------------
#
# Frozen DE model-comparison universe:
#   12,400 retained features
#
# Biological targets:
#   12,393
#
# ERCC-prefixed technical features:
#   7
#
# Primary/simple DESeq2:
#   2,659 DEG
#   1,660 UP
#     999 DOWN
#
# Chip-adjusted DESeq2:
#   4,125 DEG
#   2,093 UP
#   2,032 DOWN
#
# Robust core:
#   1,796 DEG
#   1,133 UP
#     663 DOWN
#
#
# HISTORICAL ORA SOURCES
# ----------------------
#
# results/blood_enrichment_core/
#
#   GO_BP_core_UP_blood.csv
#   GO_BP_core_DOWN_blood.csv
#   KEGG_core_UP_blood.csv
#   KEGG_core_DOWN_blood.csv
#   WikiPathways_core_UP_blood.csv
#   WikiPathways_core_DOWN_blood.csv
#
#
# OUTPUT
# ------
#
# results/blood_endotypes_biomarkers/
#   169b_blood_ORA_tested_gene_universe/
#
################################################################################


cat("====================================================================\n")
cat("Running Script 169b\n")
cat("Blood robust-core ORA with tested-gene background\n")
cat("====================================================================\n\n")


# =============================================================================
# 1. PROJECT DIRECTORY
# =============================================================================

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  project_dir <- path.expand("~/Sepsis_DESeq2")
}

if (!dir.exists(project_dir)) {
  stop("Sepsis_DESeq2 project directory not found.")
}

setwd(project_dir)


cat("Project directory:\n")

print(
  normalizePath(
    getwd(),
    winslash = "\\",
    mustWork = TRUE
  )
)


# =============================================================================
# 2. PACKAGES
# =============================================================================

required_packages <- c(
  "dplyr",
  "stringr",
  "tibble",
  "AnnotationDbi",
  "org.Hs.eg.db",
  "clusterProfiler",
  "openxlsx"
)


missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]


if (length(missing_packages) > 0) {

  stop(
    paste0(
      "Missing required package(s): ",
      paste(
        missing_packages,
        collapse = ", "
      )
    )
  )
}


suppressPackageStartupMessages({

  library(dplyr)
  library(stringr)
  library(tibble)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(openxlsx)

})


cat("\nRequired packages loaded successfully.\n")


# =============================================================================
# 3. OUTPUT DIRECTORIES
# =============================================================================

output_dir <- file.path(
  "results",
  "blood_endotypes_biomarkers",
  "169b_blood_ORA_tested_gene_universe"
)


tables_dir <- file.path(
  output_dir,
  "tables"
)


audit_dir <- file.path(
  output_dir,
  "audit"
)


text_dir <- file.path(
  output_dir,
  "text"
)


for (
  directory_name in c(
    output_dir,
    tables_dir,
    audit_dir,
    text_dir
  )
) {

  dir.create(
    directory_name,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


cat("\nOutput directory:\n")

cat(
  normalizePath(
    output_dir,
    winslash = "\\",
    mustWork = FALSE
  ),
  "\n"
)


# =============================================================================
# 4. HELPER FUNCTIONS
# =============================================================================

normalize_gene <- function(x) {

  x <- as.character(x)

  x <- trimws(x)

  toupper(x)
}


find_exact_file <- function(
    preferred_path,
    basename_target,
    required = TRUE
) {

  if (file.exists(preferred_path)) {

    return(
      normalizePath(
        preferred_path,
        winslash = "/",
        mustWork = TRUE
      )
    )
  }


  candidates <- list.files(
    project_dir,
    pattern = paste0(
      "^",
      gsub(
        "([.()+^$|{}\\[\\]\\\\])",
        "\\\\\\1",
        basename_target
      ),
      "$"
    ),
    recursive = TRUE,
    full.names = TRUE,
    ignore.case = TRUE
  )


  if (length(candidates) > 0) {

    return(
      normalizePath(
        candidates[1],
        winslash = "/",
        mustWork = TRUE
      )
    )
  }


  if (required) {

    stop(
      paste0(
        "Required file not found: ",
        basename_target
      )
    )
  }


  NA_character_
}


find_column <- function(
    data,
    exact_candidates,
    regex = NULL,
    label = "column",
    required = TRUE
) {

  column_names <- names(data)


  for (
    candidate in exact_candidates
  ) {

    hit <- which(
      tolower(column_names) ==
        tolower(candidate)
    )


    if (length(hit) > 0) {

      return(
        column_names[
          hit[1]
        ]
      )
    }
  }


  if (!is.null(regex)) {

    hit <- grep(
      regex,
      column_names,
      ignore.case = TRUE,
      perl = TRUE
    )


    if (length(hit) > 0) {

      return(
        column_names[
          hit[1]
        ]
      )
    }
  }


  if (required) {

    stop(
      paste0(
        "Could not identify ",
        label,
        ". Available columns:\n",
        paste(
          column_names,
          collapse = ", "
        )
      )
    )
  }


  NA_character_
}


as_logical_flag <- function(x) {

  if (is.logical(x)) {

    return(x)
  }


  x_character <- tolower(
    trimws(
      as.character(x)
    )
  )


  x_character %in% c(
    "true",
    "t",
    "1",
    "yes",
    "y"
  )
}


safe_numeric <- function(x) {

  suppressWarnings(
    as.numeric(x)
  )
}


map_symbols_to_entrez <- function(symbols) {

  symbols <- normalize_gene(
    symbols
  )


  symbols <- unique(
    symbols[
      !is.na(symbols) &
        nzchar(symbols)
    ]
  )


  mapped <- AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = symbols,
    keytype = "SYMBOL",
    columns = c(
      "SYMBOL",
      "ENTREZID"
    )
  )


  mapped <- mapped %>%

    tibble::as_tibble() %>%

    dplyr::filter(
      !is.na(SYMBOL),
      SYMBOL != "",
      !is.na(ENTREZID),
      ENTREZID != ""
    ) %>%

    dplyr::distinct(
      SYMBOL,
      ENTREZID
    )


  mapped
}


clean_enrichment_result <- function(
    object,
    database,
    direction
) {

  if (is.null(object)) {

    return(
      tibble::tibble()
    )
  }


  out <- as.data.frame(
    object,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )


  if (nrow(out) == 0) {

    return(
      tibble::tibble()
    )
  }


  out %>%

    tibble::as_tibble() %>%

    dplyr::mutate(
      Database = database,
      Direction = direction,
      .before = 1
    )
}


read_historical_ora <- function(
    path,
    database,
    direction
) {

  if (!file.exists(path)) {

    stop(
      paste0(
        "Historical ORA file not found:\n",
        path
      )
    )
  }


  out <- read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )


  required_columns <- c(
    "ID",
    "Description",
    "p.adjust"
  )


  missing_columns <- setdiff(
    required_columns,
    names(out)
  )


  if (length(missing_columns) > 0) {

    stop(
      paste0(
        "Historical ORA table ",
        basename(path),
        " is missing required column(s): ",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    )
  }


  out %>%

    tibble::as_tibble() %>%

    dplyr::mutate(
      Database = database,
      Direction = direction,
      .before = 1
    )
}


safe_sheet <- function(x) {

  x <- gsub(
    "[:\\\\/?*\\[\\]]",
    "_",
    x
  )


  substr(
    x,
    1,
    31
  )
}


write_csv_safe <- function(
    data,
    path
) {

  write.csv(
    data,
    path,
    row.names = FALSE,
    na = ""
  )
}


# =============================================================================
# 5. FROZEN MODEL-COMPARISON SOURCE
# =============================================================================

model_comparison_file <- find_exact_file(

  preferred_path = file.path(
    project_dir,
    "results",
    "blood_BP_vs_BC_model_comparison",
    "blood_model_comparison_all_genes.csv"
  ),

  basename_target =
    "blood_model_comparison_all_genes.csv",

  required = TRUE
)


cat("\nFrozen model-comparison source:\n")

cat(
  normalizePath(
    model_comparison_file,
    winslash = "\\",
    mustWork = TRUE
  ),
  "\n"
)


model_df <- read.csv(
  model_comparison_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)


cat(
  "Model-comparison dimensions: ",
  nrow(model_df),
  " rows x ",
  ncol(model_df),
  " columns\n",
  sep = ""
)


# =============================================================================
# 6. FROZEN ANALYSIS-UNIVERSE AUDIT
# =============================================================================

n_model_features <- nrow(
  model_df
)


if (
  n_model_features !=
  12400
) {

  stop(
    paste0(
      "Expected frozen DE universe of 12,400 features; observed ",
      n_model_features,
      "."
    )
  )
}


cat(
  "Frozen DE universe confirmed: ",
  n_model_features,
  " features.\n",
  sep = ""
)


# =============================================================================
# 7. DETECT MODEL-COMPARISON COLUMNS
# =============================================================================

gene_col <- find_column(

  model_df,

  exact_candidates = c(
    "Gene",
    "gene",
    "gene_symbol",
    "GeneSymbol",
    "symbol"
  ),

  regex =
    "^(gene|gene_symbol|genesymbol|symbol)$",

  label =
    "gene-symbol column"
)


primary_lfc_col <- find_column(

  model_df,

  exact_candidates = c(
    "log2FoldChange_simple",
    "log2FC_simple",
    "simple_log2FoldChange",
    "primary_log2FoldChange",
    "log2FoldChange_primary"
  ),

  regex =
    "(log2foldchange|log2fc).*(simple|primary)|(simple|primary).*(log2foldchange|log2fc)",

  label =
    "primary/simple log2FoldChange"
)


chip_lfc_col <- find_column(

  model_df,

  exact_candidates = c(
    "log2FoldChange_batch",
    "log2FC_batch",
    "batch_log2FoldChange",
    "log2FoldChange_batch_adjusted",
    "batch_adjusted_log2FoldChange",
    "log2FoldChange_chip",
    "chip_log2FoldChange",
    "chip_adjusted_log2FoldChange"
  ),

  regex =
    "(log2foldchange|log2fc).*(batch|chip)|(batch|chip).*(log2foldchange|log2fc)",

  label =
    "chip-adjusted log2FoldChange"
)


primary_padj_col <- find_column(

  model_df,

  exact_candidates = c(
    "padj_simple",
    "simple_padj",
    "padj_primary",
    "primary_padj"
  ),

  regex =
    "(padj|fdr|adj.*p).*(simple|primary)|(simple|primary).*(padj|fdr|adj.*p)",

  label =
    "primary/simple adjusted P value"
)


chip_padj_col <- find_column(

  model_df,

  exact_candidates = c(
    "padj_batch",
    "batch_padj",
    "padj_batch_adjusted",
    "batch_adjusted_padj",
    "padj_chip",
    "chip_padj",
    "chip_adjusted_padj"
  ),

  regex =
    "(padj|fdr|adj.*p).*(batch|chip)|(batch|chip).*(padj|fdr|adj.*p)",

  label =
    "chip-adjusted adjusted P value"
)


primary_deg_col <- find_column(

  model_df,

  exact_candidates = c(
    "DEG_simple",
    "deg_simple",
    "simple_DEG",
    "DEG_primary",
    "primary_DEG"
  ),

  regex =
    "deg.*(simple|primary)|(simple|primary).*deg",

  label =
    "primary DEG flag",

  required = FALSE
)


chip_deg_col <- find_column(

  model_df,

  exact_candidates = c(
    "DEG_batch",
    "deg_batch",
    "batch_DEG",
    "DEG_batch_adjusted",
    "batch_adjusted_DEG",
    "DEG_chip",
    "chip_DEG",
    "chip_adjusted_DEG"
  ),

  regex =
    "deg.*(batch|chip)|(batch|chip).*deg",

  label =
    "chip-adjusted DEG flag",

  required = FALSE
)


core_deg_col <- find_column(

  model_df,

  exact_candidates = c(
    "core_DEG",
    "Core_DEG",
    "core_deg",
    "robust_core_DEG",
    "robust_core"
  ),

  regex =
    "core.*deg|robust.*core",

  label =
    "robust-core DEG flag",

  required = FALSE
)


column_mapping <- tibble::tibble(

  role = c(
    "Gene symbol",
    "Primary log2FoldChange",
    "Primary adjusted P",
    "Primary DEG flag",
    "Chip-adjusted log2FoldChange",
    "Chip-adjusted adjusted P",
    "Chip-adjusted DEG flag",
    "Robust-core DEG flag"
  ),

  source_column = c(
    gene_col,
    primary_lfc_col,
    primary_padj_col,
    primary_deg_col,
    chip_lfc_col,
    chip_padj_col,
    chip_deg_col,
    core_deg_col
  )
)


cat("\nDetected source columns:\n")

print(
  column_mapping,
  n = Inf
)


# =============================================================================
# 8. STANDARDIZE VARIABLES
# =============================================================================

gene_values <- as.character(
  model_df[[gene_col]]
)


gene_upper <- normalize_gene(
  gene_values
)


primary_lfc <- safe_numeric(
  model_df[[primary_lfc_col]]
)


chip_lfc <- safe_numeric(
  model_df[[chip_lfc_col]]
)


primary_padj <- safe_numeric(
  model_df[[primary_padj_col]]
)


chip_padj <- safe_numeric(
  model_df[[chip_padj_col]]
)


# =============================================================================
# 9. RECONSTRUCT FROZEN DEG FLAGS
# =============================================================================

primary_deg_calculated <-

  is.finite(primary_padj) &

  primary_padj <
  0.05 &

  is.finite(primary_lfc) &

  abs(primary_lfc) >=
  1


chip_deg_calculated <-

  is.finite(chip_padj) &

  chip_padj <
  0.05 &

  is.finite(chip_lfc) &

  abs(chip_lfc) >=
  1


if (!is.na(primary_deg_col)) {

  primary_deg <- as_logical_flag(
    model_df[[primary_deg_col]]
  )

} else {

  primary_deg <-
    primary_deg_calculated
}


if (!is.na(chip_deg_col)) {

  chip_deg <- as_logical_flag(
    model_df[[chip_deg_col]]
  )

} else {

  chip_deg <-
    chip_deg_calculated
}


core_calculated <-

  primary_deg &

  chip_deg &

  is.finite(primary_lfc) &

  is.finite(chip_lfc) &

  sign(primary_lfc) ==
  sign(chip_lfc)


if (!is.na(core_deg_col)) {

  robust_core <- as_logical_flag(
    model_df[[core_deg_col]]
  )

} else {

  robust_core <-
    core_calculated
}


# =============================================================================
# 10. AUDIT FROZEN DEG COUNTS
# =============================================================================

primary_up <-

  primary_deg &

  primary_lfc >
  0


primary_down <-

  primary_deg &

  primary_lfc <
  0


chip_up <-

  chip_deg &

  chip_lfc >
  0


chip_down <-

  chip_deg &

  chip_lfc <
  0


core_up <-

  robust_core &

  primary_lfc >
  0


core_down <-

  robust_core &

  primary_lfc <
  0


de_summary <- tibble::tibble(

  Analysis = c(
    "Primary/simple",
    "Chip-adjusted",
    "Robust core"
  ),

  Total_DEG = c(
    sum(primary_deg),
    sum(chip_deg),
    sum(robust_core)
  ),

  UP = c(
    sum(primary_up),
    sum(chip_up),
    sum(core_up)
  ),

  DOWN = c(
    sum(primary_down),
    sum(chip_down),
    sum(core_down)
  ),

  Expected_total = c(
    2659,
    4125,
    1796
  ),

  Expected_UP = c(
    1660,
    2093,
    1133
  ),

  Expected_DOWN = c(
    999,
    2032,
    663
  )
) %>%

  dplyr::mutate(

    Total_match =
      Total_DEG ==
      Expected_total,

    UP_match =
      UP ==
      Expected_UP,

    DOWN_match =
      DOWN ==
      Expected_DOWN
  )


cat("\nFrozen DEG audit:\n")

print(
  de_summary,
  n = Inf
)


if (
  !all(
    de_summary$Total_match &
    de_summary$UP_match &
    de_summary$DOWN_match
  )
) {

  stop(
    "Frozen DEG-count audit failed."
  )
}


if (
  !is.na(core_deg_col)
) {

  core_mismatch <- sum(
    robust_core !=
      core_calculated,
    na.rm = TRUE
  )


  cat(
    "\nRobust-core flag vs reconstructed definition mismatch = ",
    core_mismatch,
    "\n",
    sep = ""
  )


  if (
    core_mismatch >
    0
  ) {

    stop(
      "Stored robust-core flag differs from reconstructed robust-core definition."
    )
  }
}


# =============================================================================
# 11. SEX-LINKED QC SET
# =============================================================================

sex_linked_genes <- c(
  "EIF1AY",
  "KDM5D",
  "DDX3Y",
  "ZFY",
  "TTTY15",
  "USP9Y",
  "RPS4Y1",
  "UTY",
  "SRY",
  "TMSB4Y",
  "NLGN4Y",
  "TXLNGY",
  "XIST",
  "TSIX"
)


sex_linked_flag <-

  gene_upper %in%
  sex_linked_genes


robust_core_no_sex <-

  robust_core &

  !sex_linked_flag


core_no_sex_up <-

  robust_core_no_sex &

  primary_lfc >
  0


core_no_sex_down <-

  robust_core_no_sex &

  primary_lfc <
  0


sex_qc_summary <- tibble::tibble(

  Metric = c(
    "Sex-linked QC genes defined",
    "Sex-linked QC genes present in frozen DE universe",
    "Sex-linked QC genes in robust core",
    "Robust core full",
    "Robust core no-sex",
    "Robust core no-sex UP",
    "Robust core no-sex DOWN"
  ),

  Value = c(
    length(sex_linked_genes),
    sum(
      sex_linked_genes %in%
        gene_upper
    ),
    sum(
      robust_core &
        sex_linked_flag
    ),
    sum(
      robust_core
    ),
    sum(
      robust_core_no_sex
    ),
    sum(
      core_no_sex_up
    ),
    sum(
      core_no_sex_down
    )
  )
)


cat("\nSex-linked QC summary:\n")

print(
  sex_qc_summary,
  n = Inf
)


# =============================================================================
# 12. AUDIT AGAINST EXISTING NO-SEX ROBUST-CORE FILES
# =============================================================================

sex_filter_dir <- file.path(
  project_dir,
  "results",
  "blood_QC_publication",
  "sex_linked_filter"
)


existing_no_sex_up <- file.path(
  sex_filter_dir,
  "blood_core_UP_no_sex_linked.csv"
)


existing_no_sex_down <- file.path(
  sex_filter_dir,
  "blood_core_DOWN_no_sex_linked.csv"
)


extract_gene_set <- function(path) {

  tmp <- read.csv(
    path,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )


  gcol <- find_column(

    tmp,

    exact_candidates = c(
      "Gene",
      "gene",
      "gene_symbol",
      "symbol"
    ),

    regex =
      "^(gene|gene_symbol|symbol)$",

    label =
      paste0(
        "gene column in ",
        basename(path)
      )
  )


  sort(
    unique(
      normalize_gene(
        tmp[[gcol]]
      )
    )
  )
}


derived_no_sex_up_genes <- sort(
  unique(
    gene_upper[
      core_no_sex_up
    ]
  )
)


derived_no_sex_down_genes <- sort(
  unique(
    gene_upper[
      core_no_sex_down
    ]
  )
)


sex_filter_audit <- tibble::tibble(

  File = c(
    basename(
      existing_no_sex_up
    ),
    basename(
      existing_no_sex_down
    )
  ),

  Exists = c(
    file.exists(
      existing_no_sex_up
    ),
    file.exists(
      existing_no_sex_down
    )
  ),

  Set_match =
    NA
)


if (
  file.exists(
    existing_no_sex_up
  )
) {

  existing_up_genes <- extract_gene_set(
    existing_no_sex_up
  )


  sex_filter_audit$Set_match[1] <-

    setequal(
      existing_up_genes,
      derived_no_sex_up_genes
    )
}


if (
  file.exists(
    existing_no_sex_down
  )
) {

  existing_down_genes <- extract_gene_set(
    existing_no_sex_down
  )


  sex_filter_audit$Set_match[2] <-

    setequal(
      existing_down_genes,
      derived_no_sex_down_genes
    )
}


cat("\nExisting no-sex robust-core source audit:\n")

print(
  sex_filter_audit,
  n = Inf
)


if (
  any(
    sex_filter_audit$Exists &
    !sex_filter_audit$Set_match,
    na.rm = TRUE
  )
) {

  stop(
    "Existing no-sex robust-core lists do not match reconstructed QC branch."
  )
}


# =============================================================================
# 13. DEFINE ASSAY-SPECIFIC TESTED-GENE BACKGROUND
# =============================================================================

is_ercc <-

  grepl(
    "^ERCC[-_]",
    gene_upper,
    ignore.case = TRUE
  )


biological_feature_rows <-

  !is.na(gene_upper) &

  nzchar(gene_upper) &

  !is_ercc


n_biological_feature_rows <- sum(
  biological_feature_rows
)


n_ercc_feature_rows <- sum(
  is_ercc
)


cat("\nTested-gene background audit:\n")

cat(
  "  Biological feature rows = ",
  n_biological_feature_rows,
  "\n",
  sep = ""
)

cat(
  "  ERCC feature rows       = ",
  n_ercc_feature_rows,
  "\n",
  sep = ""
)


if (
  n_biological_feature_rows !=
  12393
) {

  stop(
    paste0(
      "Expected 12,393 biological feature rows; observed ",
      n_biological_feature_rows,
      "."
    )
  )
}


if (
  n_ercc_feature_rows !=
  7
) {

  stop(
    paste0(
      "Expected 7 retained ERCC features; observed ",
      n_ercc_feature_rows,
      "."
    )
  )
}


background_symbols <- unique(
  gene_upper[
    biological_feature_rows
  ]
)


duplicate_background_symbols <-

  gene_upper[
    biological_feature_rows
  ][
    duplicated(
      gene_upper[
        biological_feature_rows
      ]
    )
  ]


cat(
  "  Unique biological gene symbols = ",
  length(
    background_symbols
  ),
  "\n",
  sep = ""
)


cat(
  "  Duplicate biological symbols   = ",
  length(
    unique(
      duplicate_background_symbols
    )
  ),
  "\n",
  sep = ""
)


# =============================================================================
# 14. DEFINE ORA FOREGROUND GENE SETS
# =============================================================================
#
# The publication QC branch excludes the predefined sex-linked genes from
# the directional robust-core foreground.
#
# The assay-specific background remains the complete set of tested
# non-ERCC biological targets.
#
# =============================================================================

ora_up_symbols <- derived_no_sex_up_genes


ora_down_symbols <- derived_no_sex_down_genes


cat("\nORA foreground:\n")

cat(
  "  UP robust-core genes after sex-linked QC   = ",
  length(
    ora_up_symbols
  ),
  "\n",
  sep = ""
)

cat(
  "  DOWN robust-core genes after sex-linked QC = ",
  length(
    ora_down_symbols
  ),
  "\n",
  sep = ""
)


# =============================================================================
# 15. SYMBOL -> ENTREZ MAPPING
# =============================================================================

background_map <- map_symbols_to_entrez(
  background_symbols
)


up_map <- map_symbols_to_entrez(
  ora_up_symbols
)


down_map <- map_symbols_to_entrez(
  ora_down_symbols
)


background_entrez <- unique(
  background_map$ENTREZID
)


up_entrez <- unique(
  up_map$ENTREZID
)


down_entrez <- unique(
  down_map$ENTREZID
)


mapping_summary <- tibble::tibble(

  Gene_set = c(
    "Tested biological background",
    "Robust core UP after sex-linked QC",
    "Robust core DOWN after sex-linked QC"
  ),

  Input_symbols = c(
    length(
      background_symbols
    ),
    length(
      ora_up_symbols
    ),
    length(
      ora_down_symbols
    )
  ),

  Mapped_SYMBOL_ENTREZ_pairs = c(
    nrow(
      background_map
    ),
    nrow(
      up_map
    ),
    nrow(
      down_map
    )
  ),

  Unique_ENTREZIDs = c(
    length(
      background_entrez
    ),
    length(
      up_entrez
    ),
    length(
      down_entrez
    )
  )
) %>%

  dplyr::mutate(

    ENTREZ_per_input_symbol =

      Unique_ENTREZIDs /
      Input_symbols
  )


cat("\nIdentifier-mapping summary:\n")

print(
  mapping_summary,
  n = Inf
)


# =============================================================================
# 16. UNMAPPED SYMBOLS
# =============================================================================

mapped_background_symbols <- unique(
  background_map$SYMBOL
)


mapped_up_symbols <- unique(
  up_map$SYMBOL
)


mapped_down_symbols <- unique(
  down_map$SYMBOL
)


unmapped_background <- setdiff(
  background_symbols,
  mapped_background_symbols
)


unmapped_up <- setdiff(
  ora_up_symbols,
  mapped_up_symbols
)


unmapped_down <- setdiff(
  ora_down_symbols,
  mapped_down_symbols
)


unmapped_table <- dplyr::bind_rows(

  tibble::tibble(
    Gene_set =
      "Background",
    SYMBOL =
      unmapped_background
  ),

  tibble::tibble(
    Gene_set =
      "UP",
    SYMBOL =
      unmapped_up
  ),

  tibble::tibble(
    Gene_set =
      "DOWN",
    SYMBOL =
      unmapped_down
  )
)


# =============================================================================
# 17. GO BIOLOGICAL PROCESS ORA
# =============================================================================

cat("\nRunning GO Biological Process ORA...\n")


go_up_object <- clusterProfiler::enrichGO(

  gene =
    up_entrez,

  universe =
    background_entrez,

  OrgDb =
    org.Hs.eg.db::org.Hs.eg.db,

  keyType =
    "ENTREZID",

  ont =
    "BP",

  pAdjustMethod =
    "BH",

  pvalueCutoff =
    1,

  qvalueCutoff =
    1,

  readable =
    TRUE,

  minGSSize =
    10,

  maxGSSize =
    500
)


go_down_object <- clusterProfiler::enrichGO(

  gene =
    down_entrez,

  universe =
    background_entrez,

  OrgDb =
    org.Hs.eg.db::org.Hs.eg.db,

  keyType =
    "ENTREZID",

  ont =
    "BP",

  pAdjustMethod =
    "BH",

  pvalueCutoff =
    1,

  qvalueCutoff =
    1,

  readable =
    TRUE,

  minGSSize =
    10,

  maxGSSize =
    500
)


go_up_all <- clean_enrichment_result(
  go_up_object,
  database =
    "GO Biological Process",
  direction =
    "UP in sepsis"
)


go_down_all <- clean_enrichment_result(
  go_down_object,
  database =
    "GO Biological Process",
  direction =
    "DOWN in sepsis"
)


go_up_sig <- go_up_all %>%

  dplyr::filter(
    !is.na(
      p.adjust
    ),
    p.adjust <
      0.05
  ) %>%

  dplyr::arrange(
    p.adjust,
    dplyr::desc(
      Count
    )
  )


go_down_sig <- go_down_all %>%

  dplyr::filter(
    !is.na(
      p.adjust
    ),
    p.adjust <
      0.05
  ) %>%

  dplyr::arrange(
    p.adjust,
    dplyr::desc(
      Count
    )
  )


# =============================================================================
# 18. KEGG ORA
# =============================================================================

cat("Running KEGG ORA...\n")


run_kegg <- function(
    gene_entrez
) {

  if (
    length(
      gene_entrez
    ) <
    5
  ) {

    return(NULL)
  }


  result <- tryCatch(

    clusterProfiler::enrichKEGG(

      gene =
        gene_entrez,

      universe =
        background_entrez,

      organism =
        "hsa",

      keyType =
        "ncbi-geneid",

      pAdjustMethod =
        "BH",

      pvalueCutoff =
        1,

      qvalueCutoff =
        1,

      minGSSize =
        10,

      maxGSSize =
        500
    ),

    error = function(e1) {

      message(
        "KEGG keyType='ncbi-geneid' failed: ",
        conditionMessage(e1)
      )


      message(
        "Retrying with keyType='kegg'."
      )


      tryCatch(

        clusterProfiler::enrichKEGG(

          gene =
            gene_entrez,

          universe =
            background_entrez,

          organism =
            "hsa",

          keyType =
            "kegg",

          pAdjustMethod =
            "BH",

          pvalueCutoff =
            1,

          qvalueCutoff =
            1,

          minGSSize =
            10,

          maxGSSize =
            500
        ),

        error = function(e2) {

          stop(
            paste0(
              "KEGG ORA failed with both key types.\n",
              conditionMessage(e2)
            )
          )
        }
      )
    }
  )


  result
}


kegg_up_object <- run_kegg(
  up_entrez
)


kegg_down_object <- run_kegg(
  down_entrez
)


kegg_up_all <- clean_enrichment_result(
  kegg_up_object,
  database =
    "KEGG",
  direction =
    "UP in sepsis"
)


kegg_down_all <- clean_enrichment_result(
  kegg_down_object,
  database =
    "KEGG",
  direction =
    "DOWN in sepsis"
)


kegg_up_sig <- kegg_up_all %>%

  dplyr::filter(
    !is.na(
      p.adjust
    ),
    p.adjust <
      0.05
  ) %>%

  dplyr::arrange(
    p.adjust,
    dplyr::desc(
      Count
    )
  )


kegg_down_sig <- kegg_down_all %>%

  dplyr::filter(
    !is.na(
      p.adjust
    ),
    p.adjust <
      0.05
  ) %>%

  dplyr::arrange(
    p.adjust,
    dplyr::desc(
      Count
    )
  )


# =============================================================================
# 19. WIKIPATHWAYS ORA
# =============================================================================

cat("Running WikiPathways ORA...\n")


if (
  !"enrichWP" %in%
  getNamespaceExports(
    "clusterProfiler"
  )
) {

  stop(
    paste0(
      "clusterProfiler::enrichWP is not available in the installed ",
      "clusterProfiler version."
    )
  )
}


wp_up_object <- clusterProfiler::enrichWP(

  gene =
    up_entrez,

  universe =
    background_entrez,

  organism =
    "Homo sapiens",

  pvalueCutoff =
    1,

  pAdjustMethod =
    "BH",

  qvalueCutoff =
    1,

  minGSSize =
    10,

  maxGSSize =
    500
)


wp_down_object <- clusterProfiler::enrichWP(

  gene =
    down_entrez,

  universe =
    background_entrez,

  organism =
    "Homo sapiens",

  pvalueCutoff =
    1,

  pAdjustMethod =
    "BH",

  qvalueCutoff =
    1,

  minGSSize =
    10,

  maxGSSize =
    500
)


wp_up_all <- clean_enrichment_result(
  wp_up_object,
  database =
    "WikiPathways",
  direction =
    "UP in sepsis"
)


wp_down_all <- clean_enrichment_result(
  wp_down_object,
  database =
    "WikiPathways",
  direction =
    "DOWN in sepsis"
)


wp_up_sig <- wp_up_all %>%

  dplyr::filter(
    !is.na(
      p.adjust
    ),
    p.adjust <
      0.05
  ) %>%

  dplyr::arrange(
    p.adjust,
    dplyr::desc(
      Count
    )
  )


wp_down_sig <- wp_down_all %>%

  dplyr::filter(
    !is.na(
      p.adjust
    ),
    p.adjust <
      0.05
  ) %>%

  dplyr::arrange(
    p.adjust,
    dplyr::desc(
      Count
    )
  )


# =============================================================================
# 20. NEW ORA SUMMARY
# =============================================================================

new_ora_summary <- tibble::tibble(

  Database = c(
    "GO Biological Process",
    "GO Biological Process",
    "KEGG",
    "KEGG",
    "WikiPathways",
    "WikiPathways"
  ),

  Direction = c(
    "UP in sepsis",
    "DOWN in sepsis",
    "UP in sepsis",
    "DOWN in sepsis",
    "UP in sepsis",
    "DOWN in sepsis"
  ),

  Tested_terms = c(
    nrow(
      go_up_all
    ),
    nrow(
      go_down_all
    ),
    nrow(
      kegg_up_all
    ),
    nrow(
      kegg_down_all
    ),
    nrow(
      wp_up_all
    ),
    nrow(
      wp_down_all
    )
  ),

  Significant_BH_P_lt_0_05 = c(
    nrow(
      go_up_sig
    ),
    nrow(
      go_down_sig
    ),
    nrow(
      kegg_up_sig
    ),
    nrow(
      kegg_down_sig
    ),
    nrow(
      wp_up_sig
    ),
    nrow(
      wp_down_sig
    )
  )
)


cat("\nNew tested-universe ORA summary:\n")

print(
  new_ora_summary,
  n = Inf
)


# =============================================================================
# 21. HISTORICAL ORA SOURCES
# =============================================================================

historical_dir <- file.path(
  project_dir,
  "results",
  "blood_enrichment_core"
)


historical_files <- c(

  GO_UP = file.path(
    historical_dir,
    "GO_BP_core_UP_blood.csv"
  ),

  GO_DOWN = file.path(
    historical_dir,
    "GO_BP_core_DOWN_blood.csv"
  ),

  KEGG_UP = file.path(
    historical_dir,
    "KEGG_core_UP_blood.csv"
  ),

  KEGG_DOWN = file.path(
    historical_dir,
    "KEGG_core_DOWN_blood.csv"
  ),

  WP_UP = file.path(
    historical_dir,
    "WikiPathways_core_UP_blood.csv"
  ),

  WP_DOWN = file.path(
    historical_dir,
    "WikiPathways_core_DOWN_blood.csv"
  )
)


missing_historical_files <- historical_files[
  !file.exists(
    historical_files
  )
]


if (
  length(
    missing_historical_files
  ) >
  0
) {

  cat("\nMissing historical ORA files:\n")

  print(
    missing_historical_files
  )


  stop(
    "Historical ORA source audit failed."
  )
}


historical_go_up <- read_historical_ora(
  historical_files[["GO_UP"]],
  "GO Biological Process",
  "UP in sepsis"
)


historical_go_down <- read_historical_ora(
  historical_files[["GO_DOWN"]],
  "GO Biological Process",
  "DOWN in sepsis"
)


historical_kegg_up <- read_historical_ora(
  historical_files[["KEGG_UP"]],
  "KEGG",
  "UP in sepsis"
)


historical_kegg_down <- read_historical_ora(
  historical_files[["KEGG_DOWN"]],
  "KEGG",
  "DOWN in sepsis"
)


historical_wp_up <- read_historical_ora(
  historical_files[["WP_UP"]],
  "WikiPathways",
  "UP in sepsis"
)


historical_wp_down <- read_historical_ora(
  historical_files[["WP_DOWN"]],
  "WikiPathways",
  "DOWN in sepsis"
)


# =============================================================================
# 22. HISTORICAL ORA SUMMARY
# =============================================================================

historical_ora_summary <- tibble::tibble(

  Database = c(
    "GO Biological Process",
    "GO Biological Process",
    "KEGG",
    "KEGG",
    "WikiPathways",
    "WikiPathways"
  ),

  Direction = c(
    "UP in sepsis",
    "DOWN in sepsis",
    "UP in sepsis",
    "DOWN in sepsis",
    "UP in sepsis",
    "DOWN in sepsis"
  ),

  Historical_rows = c(
    nrow(
      historical_go_up
    ),
    nrow(
      historical_go_down
    ),
    nrow(
      historical_kegg_up
    ),
    nrow(
      historical_kegg_down
    ),
    nrow(
      historical_wp_up
    ),
    nrow(
      historical_wp_down
    )
  ),

  Historical_BH_P_lt_0_05 = c(

    sum(
      historical_go_up$p.adjust <
        0.05,
      na.rm = TRUE
    ),

    sum(
      historical_go_down$p.adjust <
        0.05,
      na.rm = TRUE
    ),

    sum(
      historical_kegg_up$p.adjust <
        0.05,
      na.rm = TRUE
    ),

    sum(
      historical_kegg_down$p.adjust <
        0.05,
      na.rm = TRUE
    ),

    sum(
      historical_wp_up$p.adjust <
        0.05,
      na.rm = TRUE
    ),

    sum(
      historical_wp_down$p.adjust <
        0.05,
      na.rm = TRUE
    )
  )
)


cat("\nHistorical ORA summary:\n")

print(
  historical_ora_summary,
  n = Inf
)


# =============================================================================
# 23. OLD VS NEW SIGNIFICANT-TERM COMPARISON
# =============================================================================

compare_ora <- function(
    historical,
    new,
    database,
    direction
) {

  historical_sig <- historical %>%

    dplyr::mutate(
      ID =
        as.character(
          ID
        ),
      old_padj =
        safe_numeric(
          p.adjust
        ),
      old_Description =
        as.character(
          Description
        )
    ) %>%

    dplyr::filter(
      !is.na(
        old_padj
      ),
      old_padj <
        0.05
    ) %>%

    dplyr::select(
      ID,
      old_Description,
      old_padj
    )


  new_sig <- new %>%

    dplyr::mutate(
      ID =
        as.character(
          ID
        ),
      new_padj =
        safe_numeric(
          p.adjust
        ),
      new_Description =
        as.character(
          Description
        )
    ) %>%

    dplyr::filter(
      !is.na(
        new_padj
      ),
      new_padj <
        0.05
    ) %>%

    dplyr::select(
      ID,
      new_Description,
      new_padj
    )


  dplyr::full_join(
    historical_sig,
    new_sig,
    by =
      "ID"
  ) %>%

    dplyr::mutate(

      Database =
        database,

      Direction =
        direction,

      Description =
        dplyr::coalesce(
          new_Description,
          old_Description
        ),

      Historical_significant =
        !is.na(
          old_padj
        ),

      Tested_universe_significant =
        !is.na(
          new_padj
        ),

      Status =
        dplyr::case_when(

          Historical_significant &
            Tested_universe_significant ~
            "Significant in both",

          Historical_significant &
            !Tested_universe_significant ~
            "Historical only",

          !Historical_significant &
            Tested_universe_significant ~
            "Tested-universe only",

          TRUE ~
            "Neither"
        )
    ) %>%

    dplyr::select(
      Database,
      Direction,
      ID,
      Description,
      old_padj,
      new_padj,
      Historical_significant,
      Tested_universe_significant,
      Status
    )
}


comparison_go_up <- compare_ora(
  historical_go_up,
  go_up_all,
  "GO Biological Process",
  "UP in sepsis"
)


comparison_go_down <- compare_ora(
  historical_go_down,
  go_down_all,
  "GO Biological Process",
  "DOWN in sepsis"
)


comparison_kegg_up <- compare_ora(
  historical_kegg_up,
  kegg_up_all,
  "KEGG",
  "UP in sepsis"
)


comparison_kegg_down <- compare_ora(
  historical_kegg_down,
  kegg_down_all,
  "KEGG",
  "DOWN in sepsis"
)


comparison_wp_up <- compare_ora(
  historical_wp_up,
  wp_up_all,
  "WikiPathways",
  "UP in sepsis"
)


comparison_wp_down <- compare_ora(
  historical_wp_down,
  wp_down_all,
  "WikiPathways",
  "DOWN in sepsis"
)


comparison_all <- dplyr::bind_rows(
  comparison_go_up,
  comparison_go_down,
  comparison_kegg_up,
  comparison_kegg_down,
  comparison_wp_up,
  comparison_wp_down
)


# =============================================================================
# 24. OVERLAP / JACCARD SUMMARY
# =============================================================================

overlap_summary <- comparison_all %>%

  dplyr::group_by(
    Database,
    Direction
  ) %>%

  dplyr::summarise(

    Historical_significant =
      sum(
        Historical_significant
      ),

    Tested_universe_significant =
      sum(
        Tested_universe_significant
      ),

    Shared_significant =
      sum(
        Status ==
          "Significant in both"
      ),

    Historical_only =
      sum(
        Status ==
          "Historical only"
      ),

    Tested_universe_only =
      sum(
        Status ==
          "Tested-universe only"
      ),

    Union =
      sum(
        Status %in%
          c(
            "Significant in both",
            "Historical only",
            "Tested-universe only"
          )
      ),

    Jaccard =
      ifelse(
        Union >
          0,
        Shared_significant /
          Union,
        NA_real_
      ),

    .groups =
      "drop"
  )


cat("\nOld vs new significant-term overlap:\n")

print(
  overlap_summary,
  n = Inf
)


# =============================================================================
# 25. PADJ CONCORDANCE AMONG SHARED SIGNIFICANT TERMS
# =============================================================================

padj_concordance <- comparison_all %>%

  dplyr::filter(
    Status ==
      "Significant in both",
    is.finite(
      old_padj
    ),
    is.finite(
      new_padj
    )
  ) %>%

  dplyr::group_by(
    Database,
    Direction
  ) %>%

  dplyr::summarise(

    n_shared =
      dplyr::n(),

    Spearman_rho =
      ifelse(
        n_shared >=
          3,
        suppressWarnings(
          cor(
            -log10(
              pmax(
                old_padj,
                .Machine$double.xmin
              )
            ),
            -log10(
              pmax(
                new_padj,
                .Machine$double.xmin
              )
            ),
            method =
              "spearman"
          )
        ),
        NA_real_
      ),

    .groups =
      "drop"
  )


cat("\nAdjusted-P ranking concordance among shared terms:\n")

print(
  padj_concordance,
  n = Inf
)


# =============================================================================
# 26. TOP TERMS FOR RAPID BIOLOGICAL REVIEW
# =============================================================================

extract_top_terms <- function(
    x,
    n = 20
) {

  if (
    nrow(x) ==
    0
  ) {

    return(
      x
    )
  }


  x %>%

    dplyr::filter(
      !is.na(
        p.adjust
      ),
      p.adjust <
        0.05
    ) %>%

    dplyr::arrange(
      p.adjust,
      dplyr::desc(
        Count
      )
    ) %>%

    dplyr::slice_head(
      n = n
    )
}


top_go_up <- extract_top_terms(
  go_up_all
)


top_go_down <- extract_top_terms(
  go_down_all
)


top_kegg_up <- extract_top_terms(
  kegg_up_all
)


top_kegg_down <- extract_top_terms(
  kegg_down_all
)


top_wp_up <- extract_top_terms(
  wp_up_all
)


top_wp_down <- extract_top_terms(
  wp_down_all
)


# =============================================================================
# 27. SAVE CSV OUTPUTS
# =============================================================================

write_csv_safe(
  go_up_all,
  file.path(
    tables_dir,
    "169b_GO_BP_UP_all_tested_universe.csv"
  )
)


write_csv_safe(
  go_down_all,
  file.path(
    tables_dir,
    "169b_GO_BP_DOWN_all_tested_universe.csv"
  )
)


write_csv_safe(
  kegg_up_all,
  file.path(
    tables_dir,
    "169b_KEGG_UP_all_tested_universe.csv"
  )
)


write_csv_safe(
  kegg_down_all,
  file.path(
    tables_dir,
    "169b_KEGG_DOWN_all_tested_universe.csv"
  )
)


write_csv_safe(
  wp_up_all,
  file.path(
    tables_dir,
    "169b_WikiPathways_UP_all_tested_universe.csv"
  )
)


write_csv_safe(
  wp_down_all,
  file.path(
    tables_dir,
    "169b_WikiPathways_DOWN_all_tested_universe.csv"
  )
)


write_csv_safe(
  go_up_sig,
  file.path(
    tables_dir,
    "169b_GO_BP_UP_FDR005.csv"
  )
)


write_csv_safe(
  go_down_sig,
  file.path(
    tables_dir,
    "169b_GO_BP_DOWN_FDR005.csv"
  )
)


write_csv_safe(
  kegg_up_sig,
  file.path(
    tables_dir,
    "169b_KEGG_UP_FDR005.csv"
  )
)


write_csv_safe(
  kegg_down_sig,
  file.path(
    tables_dir,
    "169b_KEGG_DOWN_FDR005.csv"
  )
)


write_csv_safe(
  wp_up_sig,
  file.path(
    tables_dir,
    "169b_WikiPathways_UP_FDR005.csv"
  )
)


write_csv_safe(
  wp_down_sig,
  file.path(
    tables_dir,
    "169b_WikiPathways_DOWN_FDR005.csv"
  )
)


write_csv_safe(
  comparison_all,
  file.path(
    audit_dir,
    "169b_historical_vs_tested_universe_term_comparison.csv"
  )
)


write_csv_safe(
  overlap_summary,
  file.path(
    audit_dir,
    "169b_historical_vs_tested_universe_overlap_summary.csv"
  )
)


write_csv_safe(
  mapping_summary,
  file.path(
    audit_dir,
    "169b_identifier_mapping_summary.csv"
  )
)


write_csv_safe(
  unmapped_table,
  file.path(
    audit_dir,
    "169b_unmapped_gene_symbols.csv"
  )
)


write_csv_safe(
  background_map,
  file.path(
    audit_dir,
    "169b_background_SYMBOL_to_ENTREZ.csv"
  )
)


write_csv_safe(
  sex_filter_audit,
  file.path(
    audit_dir,
    "169b_no_sex_robust_core_source_audit.csv"
  )
)


# =============================================================================
# 28. MASTER EXCEL WORKBOOK
# =============================================================================

workbook_file <- file.path(
  tables_dir,
  "169b_blood_ORA_tested_gene_universe_sensitivity.xlsx"
)


wb <- openxlsx::createWorkbook()


add_sheet <- function(
    workbook,
    sheet_name,
    data
) {

  safe_name <- safe_sheet(
    sheet_name
  )


  openxlsx::addWorksheet(
    workbook,
    safe_name
  )


  openxlsx::writeData(
    workbook,
    safe_name,
    data
  )


  if (
    ncol(
      data
    ) >
    0
  ) {

    openxlsx::freezePane(
      workbook,
      safe_name,
      firstRow = TRUE
    )


    openxlsx::setColWidths(
      workbook,
      safe_name,
      cols =
        1:ncol(
          data
        ),
      widths =
        "auto"
    )
  }
}


readme_table <- tibble::tibble(

  Item = c(
    "Purpose",
    "Frozen DE universe",
    "Biological background",
    "ERCC handling",
    "Robust core",
    "Sex-linked QC",
    "ORA background",
    "GO / KEGG mapping",
    "Multiple testing",
    "Significance threshold",
    "Hallmark GSEA",
    "Existing Table S3",
    "Existing Figure S2",
    "Interpretation"
  ),

  Description = c(

    paste0(
      "Sensitivity re-analysis of blood robust-core ORA using an ",
      "assay-specific tested-gene background."
    ),

    "12,400 retained features after the frozen expression prefilter.",

    paste0(
      "12,393 non-ERCC biological targets retained in the frozen ",
      "blood differential-expression analysis."
    ),

    "Seven retained ERCC-prefixed technical-control features excluded from ORA.",

    paste0(
      "Frozen robust core reconstructed without changing the original ",
      "DESeq2 results: 1,796 genes, 1,133 UP and 663 DOWN."
    ),

    paste0(
      "The predefined sex-linked QC gene set was removed from the ",
      "directional robust-core foreground used for the selected ORA branch."
    ),

    paste0(
      "The complete tested non-ERCC biological gene set was supplied ",
      "explicitly through the universe argument."
    ),

    paste0(
      "Human gene symbols were mapped to Entrez Gene identifiers for ",
      "GO and KEGG analyses; unmapped symbols were excluded."
    ),

    paste0(
      "Benjamini-Hochberg adjustment was performed separately for each ",
      "database and expression direction."
    ),

    "Benjamini-Hochberg-adjusted P < 0.05.",

    paste0(
      "Hallmark ranked-list GSEA was not re-run and remains frozen."
    ),

    "Not overwritten.",

    "Not overwritten.",

    paste0(
      "This script tests sensitivity of pathway-level conclusions to ",
      "replacement of the historical database-default background with ",
      "the assay-specific tested-gene universe."
    )
  )
)


add_sheet(
  wb,
  "README",
  readme_table
)


add_sheet(
  wb,
  "DE_audit",
  de_summary
)


add_sheet(
  wb,
  "Sex_QC",
  sex_qc_summary
)


add_sheet(
  wb,
  "Sex_source_audit",
  sex_filter_audit
)


add_sheet(
  wb,
  "Mapping_summary",
  mapping_summary
)


add_sheet(
  wb,
  "New_ORA_summary",
  new_ora_summary
)


add_sheet(
  wb,
  "Historical_summary",
  historical_ora_summary
)


add_sheet(
  wb,
  "Overlap_summary",
  overlap_summary
)


add_sheet(
  wb,
  "Padj_concordance",
  padj_concordance
)


add_sheet(
  wb,
  "GO_UP_sig",
  go_up_sig
)


add_sheet(
  wb,
  "GO_DOWN_sig",
  go_down_sig
)


add_sheet(
  wb,
  "KEGG_UP_sig",
  kegg_up_sig
)


add_sheet(
  wb,
  "KEGG_DOWN_sig",
  kegg_down_sig
)


add_sheet(
  wb,
  "WP_UP_sig",
  wp_up_sig
)


add_sheet(
  wb,
  "WP_DOWN_sig",
  wp_down_sig
)


add_sheet(
  wb,
  "Top_GO_UP",
  top_go_up
)


add_sheet(
  wb,
  "Top_GO_DOWN",
  top_go_down
)


add_sheet(
  wb,
  "Top_KEGG_UP",
  top_kegg_up
)


add_sheet(
  wb,
  "Top_KEGG_DOWN",
  top_kegg_down
)


add_sheet(
  wb,
  "Top_WP_UP",
  top_wp_up
)


add_sheet(
  wb,
  "Top_WP_DOWN",
  top_wp_down
)


add_sheet(
  wb,
  "Old_vs_new",
  comparison_all
)


add_sheet(
  wb,
  "Background_mapping",
  background_map
)


add_sheet(
  wb,
  "UP_mapping",
  up_map
)


add_sheet(
  wb,
  "DOWN_mapping",
  down_map
)


add_sheet(
  wb,
  "Unmapped",
  unmapped_table
)


openxlsx::saveWorkbook(
  wb,
  workbook_file,
  overwrite = TRUE
)


# =============================================================================
# 29. DECISION-SUPPORT TEXT
# =============================================================================

decision_file <- file.path(
  text_dir,
  "169b_ORA_tested_universe_decision_summary.txt"
)


decision_text <- c(

  "============================================================",
  "SCRIPT 169b",
  "BLOOD ORA TESTED-GENE UNIVERSE SENSITIVITY ANALYSIS",
  "============================================================",
  "",

  paste0(
    "Frozen DE universe: ",
    n_model_features,
    " retained features."
  ),

  paste0(
    "Biological feature rows after ERCC removal: ",
    n_biological_feature_rows,
    "."
  ),

  paste0(
    "Unique biological gene symbols used to construct background: ",
    length(
      background_symbols
    ),
    "."
  ),

  paste0(
    "Unique background Entrez IDs: ",
    length(
      background_entrez
    ),
    "."
  ),

  "",

  paste0(
    "Frozen robust core: ",
    sum(
      robust_core
    ),
    " genes."
  ),

  paste0(
    "Frozen robust core UP: ",
    sum(
      core_up
    ),
    "."
  ),

  paste0(
    "Frozen robust core DOWN: ",
    sum(
      core_down
    ),
    "."
  ),

  paste0(
    "ORA foreground after sex-linked QC: ",
    length(
      ora_up_symbols
    ),
    " UP and ",
    length(
      ora_down_symbols
    ),
    " DOWN gene symbols."
  ),

  "",

  "NEW TESTED-UNIVERSE ORA SUMMARY",
  "--------------------------------",

  capture.output(
    print(
      new_ora_summary,
      n = Inf
    )
  ),

  "",

  "HISTORICAL VS TESTED-UNIVERSE OVERLAP",
  "-------------------------------------",

  capture.output(
    print(
      overlap_summary,
      n = Inf
    )
  ),

  "",

  "ADJUSTED-P RANKING CONCORDANCE",
  "------------------------------",

  capture.output(
    print(
      padj_concordance,
      n = Inf
    )
  ),

  "",

  "DECISION RULE",
  "-------------",

  paste0(
    "If the principal immune/myeloid, inflammatory and adaptive-immune ",
    "biological themes remain significant and overlap with the historical ",
    "ORA is substantial, the tested-gene-universe ORA should replace the ",
    "historical default-background ORA in the final manuscript."
  ),

  paste0(
    "If pathway-level conclusions change materially, inspect the old-only ",
    "and new-only terms before changing Table S3 or Figure S2."
  ),

  "",

  "DO NOT MODIFY BASED ON THIS SCRIPT:",
  "- DESeq2",
  "- robust-core gene definition",
  "- Hallmark GSEA",
  "- SRS/CTS",
  "- five-gene score",
  "- clinical associations",
  "- external validation",
  "",

  paste0(
    "Master workbook: ",
    normalizePath(
      workbook_file,
      winslash = "\\",
      mustWork = FALSE
    )
  )
)


writeLines(
  decision_text,
  decision_file
)


# =============================================================================
# 30. SESSION INFO
# =============================================================================

capture.output(
  sessionInfo(),
  file = file.path(
    audit_dir,
    "169b_sessionInfo.txt"
  )
)


# =============================================================================
# 31. FINAL INTEGRITY CHECKS
# =============================================================================

required_output_files <- c(

  workbook_file,

  decision_file,

  file.path(
    audit_dir,
    "169b_historical_vs_tested_universe_overlap_summary.csv"
  ),

  file.path(
    audit_dir,
    "169b_historical_vs_tested_universe_term_comparison.csv"
  ),

  file.path(
    audit_dir,
    "169b_background_SYMBOL_to_ENTREZ.csv"
  )
)


output_audit <- tibble::tibble(

  File =
    required_output_files,

  Exists =
    file.exists(
      required_output_files
    )
)


if (
  !all(
    output_audit$Exists
  )
) {

  print(
    output_audit,
    n = Inf
  )


  stop(
    "Required output-file audit failed."
  )
}


# =============================================================================
# 32. FINAL REPORT
# =============================================================================

cat("\n")
cat("====================================================================\n")
cat("Script 169b completed successfully.\n")
cat("====================================================================\n\n")


cat("FROZEN COMPONENTS NOT MODIFIED\n")
cat("------------------------------\n")
cat("- DESeq2 models\n")
cat("- Frozen DEG calls\n")
cat("- 1,796-gene robust core\n")
cat("- Hallmark GSEA\n")
cat("- Table S2\n")
cat("- Existing Table S3\n")
cat("- Existing Figure S2\n")
cat("- SRS / CTS\n")
cat("- Five-gene score\n")
cat("- External validation\n\n")


cat("TESTED-GENE BACKGROUND\n")
cat("----------------------\n")

cat(
  "Frozen retained features: ",
  n_model_features,
  "\n",
  sep = ""
)

cat(
  "Non-ERCC biological feature rows: ",
  n_biological_feature_rows,
  "\n",
  sep = ""
)

cat(
  "Unique biological symbols: ",
  length(
    background_symbols
  ),
  "\n",
  sep = ""
)

cat(
  "Unique mapped background Entrez IDs: ",
  length(
    background_entrez
  ),
  "\n\n",
  sep = ""
)


cat("NEW TESTED-UNIVERSE ORA SUMMARY\n")
cat("--------------------------------\n")

print(
  new_ora_summary,
  n = Inf
)


cat("\nOLD VS NEW OVERLAP\n")
cat("------------------\n")

print(
  overlap_summary,
  n = Inf
)


cat("\nPADJ RANKING CONCORDANCE\n")
cat("------------------------\n")

print(
  padj_concordance,
  n = Inf
)


cat("\nMAIN OUTPUT\n")
cat("-----------\n")

cat(
  normalizePath(
    workbook_file,
    winslash = "\\",
    mustWork = FALSE
  ),
  "\n"
)


cat("\nDecision summary:\n")

cat(
  normalizePath(
    decision_file,
    winslash = "\\",
    mustWork = FALSE
  ),
  "\n"
)


cat("\nDone.\n")
