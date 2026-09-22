############################################################
# Script 127b: STRICT biomarker panels vs CTS/SRS endotypes
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Correct and strict analysis of final qPCR/ddPCR biomarker
#   panels in the context of molecular sepsis endotypes:
#
#   1) SRS / SepstratifieR endotypes
#   2) CTS1 / CTS2 / CTS3 blood endotypes
#   3) Urine CTS-like endotypes
#   4) Blood and urine biomarker panel scores
#
# Why 127b:
#   Script 127 could incorrectly auto-select gene-level tables
#   such as informative-gene lists where columns like variance
#   or anova_p were misinterpreted as endotype labels.
#
# Strict safeguards:
#   - Accept only sample-level or patient-level tables.
#   - Reject gene-level/statistical columns.
#   - Require sufficient sample/patient coverage.
#   - Stop before plotting if endotype coverage is inadequate.
#
# Final panels from Script 126b:
#
#   Primary blood panel:
#     CD177, HK3, IRAK3, CARD11, DCAF17
#
#   Supporting blood panel:
#     CD177, HK3, IRAK3, CARD11, IKZF2
#
#   Exploratory urine panel:
#     CNTRL, CYBRD1, AGMAT
#
# Expected prior distributions:
#   SRS blood: SRS1 ~28, SRS2 ~7, SRS3 0
#   CTS blood: CTS1 ~14, CTS2 ~6, CTS3 ~15
#
############################################################

cat("Running Script 127b: STRICT biomarker panels vs CTS/SRS endotypes\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

out_dir   <- file.path("results", "biomarker_panels_vs_endotypes_127b_STRICT")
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

# Manual override.
# Keep NA for strict automatic search.
# If automatic search cannot find the correct table, fill these paths.
#
# Examples:
# srs_file_manual <- "results/sepstratifier/your_SRS_assignment_file.xlsx"
# srs_sheet_manual <- "sample_assignments"
# srs_label_col_manual <- "SRS"
# srs_sample_col_manual <- "sample_id"
# srs_patient_col_manual <- NA_character_

srs_file_manual <- NA_character_
srs_sheet_manual <- NA_character_
srs_label_col_manual <- NA_character_
srs_sample_col_manual <- NA_character_
srs_patient_col_manual <- NA_character_

cts_file_manual <- NA_character_
cts_sheet_manual <- NA_character_
cts_label_col_manual <- NA_character_
cts_sample_col_manual <- NA_character_
cts_patient_col_manual <- NA_character_

urine_cts_file_manual <- NA_character_
urine_cts_sheet_manual <- NA_character_
urine_cts_label_col_manual <- NA_character_
urine_cts_sample_col_manual <- NA_character_
urine_cts_patient_col_manual <- NA_character_

# Required coverage thresholds
min_blood_srs_coverage_fraction <- 0.70
min_blood_cts_coverage_fraction <- 0.70
min_urine_cts_coverage_fraction <- 0.60

# Figure settings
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
# 2. General helper functions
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

infer_material <- function(group) {
  dplyr::case_when(
    group %in% c("BP", "BC") ~ "blood",
    group %in% c("UP", "UC") ~ "urine",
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
      if (!is.infinite(n_max)) {
        if (!is.na(sheet) && sheet != "") {
          readxl::read_excel(path, sheet = sheet, n_max = n_max)
        } else {
          readxl::read_excel(path, n_max = n_max)
        }
      } else {
        if (!is.na(sheet) && sheet != "") {
          readxl::read_excel(path, sheet = sheet)
        } else {
          readxl::read_excel(path)
        }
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

collapse_unique <- function(x) {
  ux <- unique(na.omit(as.character(x)))
  ux <- ux[ux != ""]

  if (length(ux) == 0) {
    return(NA_character_)
  }

  paste(ux, collapse = ";")
}

safe_p_text <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(x < 0.001, format(x, scientific = TRUE, digits = 3), sprintf("%.3f", x))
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
      strip.background = element_rect(fill = "grey90", color = "grey35"),
      strip.text = element_text(face = "bold"),
      legend.position = "top",
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black")
    )
}

############################################################
# 3. Read counts and build expression matrix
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
  dplyr::filter(!is.na(group)) %>%
  dplyr::mutate(material = infer_material(group))

rpm_mat <- sweep(counts_mat, 2, colSums(counts_mat, na.rm = TRUE), "/") * 1e6
log2rpm_mat <- log2(rpm_mat + 1)

cat("Expression matrix:", nrow(log2rpm_mat), "genes x", ncol(log2rpm_mat), "samples\n")
cat("Sample groups:\n")
print(table(sample_meta$group))
cat("\n")

bp_meta <- sample_meta %>% dplyr::filter(group == "BP")
up_meta <- sample_meta %>% dplyr::filter(group == "UP")

expected_bp_n <- nrow(bp_meta)
expected_up_n <- nrow(up_meta)

min_blood_srs_coverage_n <- ceiling(expected_bp_n * min_blood_srs_coverage_fraction)
min_blood_cts_coverage_n <- ceiling(expected_bp_n * min_blood_cts_coverage_fraction)
min_urine_cts_coverage_n <- ceiling(expected_up_n * min_urine_cts_coverage_fraction)

cat("Coverage requirements:\n")
cat("- Blood SRS minimum:", min_blood_srs_coverage_n, "/", expected_bp_n, "\n")
cat("- Blood CTS minimum:", min_blood_cts_coverage_n, "/", expected_bp_n, "\n")
cat("- Urine CTS-like minimum:", min_urine_cts_coverage_n, "/", expected_up_n, "\n\n")

############################################################
# 4. Panel definitions and scoring
############################################################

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

blood_myeloid_axis <- data.frame(
  gene = c("CD177", "HK3", "IRAK3"),
  direction = c("up", "up", "up"),
  stringsAsFactors = FALSE
)

blood_adaptive_down_axis <- data.frame(
  gene = c("CARD11", "DCAF17", "IKZF2"),
  direction = c("down", "down", "down"),
  stringsAsFactors = FALSE
)

panel_defs_blood <- list(
  Blood_primary_5gene_score = primary_blood_panel,
  Blood_supporting_5gene_score = supporting_blood_panel,
  Blood_myeloid_UP_axis = blood_myeloid_axis,
  Blood_adaptive_DOWN_axis = blood_adaptive_down_axis,
  Blood_DCAF17_anchor_score = data.frame(gene = "DCAF17", direction = "down", stringsAsFactors = FALSE),
  Blood_CARD11_anchor_score = data.frame(gene = "CARD11", direction = "down", stringsAsFactors = FALSE),
  Blood_IKZF2_anchor_score = data.frame(gene = "IKZF2", direction = "down", stringsAsFactors = FALSE)
)

panel_defs_urine <- list(
  Urine_exploratory_3gene_score = exploratory_urine_panel,
  Urine_UP_comarker_axis = data.frame(gene = c("CNTRL", "CYBRD1"), direction = c("up", "up"), stringsAsFactors = FALSE),
  Urine_AGMAT_anchor_score = data.frame(gene = "AGMAT", direction = "down", stringsAsFactors = FALSE),
  Urine_CNTRL_score = data.frame(gene = "CNTRL", direction = "up", stringsAsFactors = FALSE),
  Urine_CYBRD1_score = data.frame(gene = "CYBRD1", direction = "up", stringsAsFactors = FALSE)
)

panel_definition_table <- dplyr::bind_rows(
  lapply(names(panel_defs_blood), function(nm) {
    df <- panel_defs_blood[[nm]]
    data.frame(
      score_name = nm,
      material = "blood",
      genes = paste(df$gene, collapse = ";"),
      gene_directions = paste(paste0(df$gene, ":", df$direction), collapse = ";"),
      n_genes = nrow(df),
      stringsAsFactors = FALSE
    )
  }),
  lapply(names(panel_defs_urine), function(nm) {
    df <- panel_defs_urine[[nm]]
    data.frame(
      score_name = nm,
      material = "urine",
      genes = paste(df$gene, collapse = ";"),
      gene_directions = paste(paste0(df$gene, ":", df$direction), collapse = ";"),
      n_genes = nrow(df),
      stringsAsFactors = FALSE
    )
  })
)

score_panel_for_meta <- function(expr_mat, meta, panel_df) {
  panel_df <- panel_df %>%
    dplyr::mutate(
      gene = clean_gene_symbol(gene),
      direction = tolower(direction)
    ) %>%
    dplyr::distinct(gene, .keep_all = TRUE)

  samples <- meta$sample_id
  samples <- intersect(samples, colnames(expr_mat))

  up_genes <- intersect(panel_df$gene[panel_df$direction == "up"], rownames(expr_mat))
  down_genes <- intersect(panel_df$gene[panel_df$direction == "down"], rownames(expr_mat))
  all_genes <- unique(c(up_genes, down_genes))

  if (length(all_genes) == 0 || length(samples) < 2) {
    out <- rep(NA_real_, nrow(meta))
    names(out) <- meta$sample_id
    return(out)
  }

  mat <- expr_mat[all_genes, samples, drop = FALSE]

  gene_means <- rowMeans(mat, na.rm = TRUE)
  gene_sds <- apply(mat, 1, sd, na.rm = TRUE)
  gene_sds[is.na(gene_sds) | gene_sds == 0] <- 1

  zmat <- sweep(mat, 1, gene_means, "-")
  zmat <- sweep(zmat, 1, gene_sds, "/")

  score <- rep(0, length(samples))
  names(score) <- samples

  if (length(up_genes) > 0) {
    score <- score + colMeans(zmat[up_genes, , drop = FALSE], na.rm = TRUE)
  }

  if (length(down_genes) > 0) {
    score <- score - colMeans(zmat[down_genes, , drop = FALSE], na.rm = TRUE)
  }

  out <- rep(NA_real_, nrow(meta))
  names(out) <- meta$sample_id
  matched <- meta$sample_id %in% names(score)
  out[matched] <- score[meta$sample_id[matched]]

  as.numeric(out)
}

add_panel_scores <- function(meta, expr_mat, panel_list) {
  out <- meta

  for (nm in names(panel_list)) {
    out[[nm]] <- score_panel_for_meta(expr_mat, meta, panel_list[[nm]])
  }

  out
}

add_gene_expression <- function(meta, expr_mat, genes) {
  out <- meta

  for (g in clean_gene_symbol(genes)) {
    col <- paste0("gene_", g, "_log2RPM")
    if (g %in% rownames(expr_mat)) {
      out[[col]] <- as.numeric(expr_mat[g, out$sample_id])
    } else {
      out[[col]] <- NA_real_
    }
  }

  out
}

############################################################
# 5. Strict endotype detection helper functions
############################################################

bad_column_name <- function(colname) {
  x <- tolower(as.character(colname))

  stringr::str_detect(
    x,
    paste(
      c(
        "variance",
        "anova",
        "pval",
        "p_val",
        "p.value",
        "padj",
        "fdr",
        "qval",
        "q_val",
        "logfc",
        "log2fc",
        "fold",
        "stat",
        "rank",
        "score_raw",
        "zscore",
        "z_score",
        "mean",
        "median",
        "sd",
        "se",
        "stderr",
        "gene",
        "symbol",
        "entrez",
        "ensembl",
        "description",
        "pathway",
        "term",
        "go_",
        "kegg",
        "hallmark",
        "leading_edge"
      ),
      collapse = "|"
    )
  )
}

bad_file_name <- function(path) {
  x <- tolower(as.character(path))

  stringr::str_detect(
    x,
    paste(
      c(
        "informative_genes",
        "gene_list",
        "genes_used",
        "deg",
        "deseq",
        "gsea",
        "enrichment",
        "pathway",
        "go_",
        "kegg",
        "hallmark",
        "volcano",
        "heatmap",
        "candidate_marker_robustness",
        "biomarker_publication",
        "minimal_qpcr",
        "final_qpcr",
        "panel_comparison",
        "biomarker_panels_vs_endotypes_127"
      ),
      collapse = "|"
    )
  )
}

good_sample_col_name <- function(colname) {
  x <- tolower(as.character(colname))

  !bad_column_name(x) &&
    !stringr::str_detect(x, "srs|cts|endotype|subtype|cluster|class|label|prediction|assignment") &&
    stringr::str_detect(
      x,
      "sample|sample_id|sampleid|sample.name|sample_name|library|barcode|run|file|bam|name|id|проб|образ"
    )
}

good_patient_col_name <- function(colname) {
  x <- tolower(as.character(colname))

  !bad_column_name(x) &&
    !stringr::str_detect(x, "srs|cts|endotype|subtype|cluster|class|label|prediction|assignment") &&
    stringr::str_detect(
      x,
      "patient|patient_id|patientid|subject|participant|case_id|caseid|donor|individual|person|id_patient|пациент|номер"
    )
}

good_endotype_col_name <- function(colname, framework) {
  x <- tolower(as.character(colname))

  if (bad_column_name(x)) {
    return(FALSE)
  }

  if (framework == "SRS") {
    return(stringr::str_detect(x, "srs|sepstratif|sepsis_response|response_signature|endotype|subtype|class|cluster|label|prediction|assignment"))
  }

  if (framework %in% c("CTS", "urine_CTS_like")) {
    return(stringr::str_detect(x, "cts|consensus|transcriptomic|endotype|subtype|class|cluster|label|prediction|assignment"))
  }

  FALSE
}

normalize_endotype_value_strict <- function(x, colname, framework) {
  raw <- as.character(x)
  raw_trim <- trimws(raw)
  raw_upper <- toupper(raw_trim)
  col_lower <- tolower(as.character(colname))

  out <- rep(NA_character_, length(raw_upper))

  if (framework == "SRS") {
    hit <- stringr::str_extract(raw_upper, "SRS\\s*[-_ ]?\\s*[123]")
    hit <- gsub("\\s+|[-_]", "", hit)

    out[!is.na(hit)] <- hit[!is.na(hit)]

    allow_digits <- stringr::str_detect(col_lower, "srs|sepstratif|response_signature|sepsis_response")

    if (allow_digits) {
      digit <- stringr::str_extract(raw_upper, "^[123]$")
      idx <- is.na(out) & !is.na(digit)
      out[idx] <- paste0("SRS", digit[idx])
    }

    return(out)
  }

  if (framework %in% c("CTS", "urine_CTS_like")) {
    hit <- stringr::str_extract(raw_upper, "CTS\\s*[-_ ]?\\s*[123]")
    hit <- gsub("\\s+|[-_]", "", hit)

    out[!is.na(hit)] <- hit[!is.na(hit)]

    allow_digits <- stringr::str_detect(col_lower, "cts|consensus|transcriptomic")

    if (allow_digits) {
      digit <- stringr::str_extract(raw_upper, "^[123]$")
      idx <- is.na(out) & !is.na(digit)
      out[idx] <- paste0("CTS", digit[idx])
    }

    return(out)
  }

  out
}

find_sample_column_candidates <- function(dat, expected_sample_ids) {
  cn <- colnames(dat)

  out <- lapply(cn, function(cc) {
    if (!good_sample_col_name(cc)) {
      return(NULL)
    }

    vals <- standardize_sample_names(dat[[cc]])

    n_match_rows <- sum(vals %in% expected_sample_ids, na.rm = TRUE)
    n_match_unique <- length(unique(vals[vals %in% expected_sample_ids]))

    data.frame(
      sample_col = cc,
      sample_match_rows = n_match_rows,
      sample_match_unique = n_match_unique,
      stringsAsFactors = FALSE
    )
  })

  out <- out[!sapply(out, is.null)]

  if (length(out) == 0) {
    return(data.frame(
      sample_col = NA_character_,
      sample_match_rows = 0,
      sample_match_unique = 0,
      stringsAsFactors = FALSE
    ))
  }

  dplyr::bind_rows(out) %>%
    dplyr::arrange(dplyr::desc(sample_match_unique), dplyr::desc(sample_match_rows))
}

find_patient_column_candidates <- function(dat, expected_patient_ids) {
  cn <- colnames(dat)

  out <- lapply(cn, function(cc) {
    if (!good_patient_col_name(cc)) {
      return(NULL)
    }

    vals <- as.character(dat[[cc]])
    vals_digits <- stringr::str_extract(vals, "[0-9]+")

    n_match_rows <- sum(vals_digits %in% expected_patient_ids, na.rm = TRUE)
    n_match_unique <- length(unique(vals_digits[vals_digits %in% expected_patient_ids]))

    data.frame(
      patient_col = cc,
      patient_match_rows = n_match_rows,
      patient_match_unique = n_match_unique,
      stringsAsFactors = FALSE
    )
  })

  out <- out[!sapply(out, is.null)]

  if (length(out) == 0) {
    return(data.frame(
      patient_col = NA_character_,
      patient_match_rows = 0,
      patient_match_unique = 0,
      stringsAsFactors = FALSE
    ))
  }

  dplyr::bind_rows(out) %>%
    dplyr::arrange(dplyr::desc(patient_match_unique), dplyr::desc(patient_match_rows))
}

find_endotype_column_candidates <- function(dat, framework) {
  cn <- colnames(dat)

  out <- lapply(cn, function(cc) {
    if (!good_endotype_col_name(cc, framework)) {
      return(NULL)
    }

    labels <- normalize_endotype_value_strict(dat[[cc]], cc, framework)

    n_label_rows <- sum(!is.na(labels))
    unique_labels <- paste(sort(unique(na.omit(labels))), collapse = ";")

    data.frame(
      endotype_col = cc,
      n_label_rows = n_label_rows,
      unique_labels = unique_labels,
      stringsAsFactors = FALSE
    )
  })

  out <- out[!sapply(out, is.null)]

  if (length(out) == 0) {
    return(data.frame(
      endotype_col = NA_character_,
      n_label_rows = 0,
      unique_labels = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  dplyr::bind_rows(out) %>%
    dplyr::filter(n_label_rows > 0) %>%
    dplyr::arrange(dplyr::desc(n_label_rows))
}

get_candidate_files <- function(framework) {
  roots <- c("results", "data", "tables")
  roots <- roots[dir.exists(roots)]

  files <- unlist(lapply(roots, function(r) {
    list.files(r, recursive = TRUE, full.names = TRUE)
  }))

  files <- unique(files[file.exists(files)])
  files <- files[get_ext(files) %in% c("xlsx", "xls", "csv", "tsv", "txt")]

  files <- files[!bad_file_name(files)]

  x <- tolower(files)

  if (framework == "SRS") {
    keep <- stringr::str_detect(x, "srs|sepstratif|response_signature|endotype|subtype|projection|assignment|classification|class")
  } else if (framework == "CTS") {
    keep <- stringr::str_detect(x, "cts|consensus|transcriptomic|endotype|subtype|projection|assignment|classification|class")
  } else {
    keep <- stringr::str_detect(x, "urine|up_|cts|consensus|transcriptomic|endotype|subtype|projection|assignment|classification|class")
  }

  files[keep]
}

score_candidate_table <- function(dat,
                                  file,
                                  sheet,
                                  framework,
                                  expected_meta,
                                  min_required_n) {

  expected_sample_ids <- expected_meta$sample_id
  expected_patient_ids <- unique(expected_meta$patient_id)
  expected_patient_ids <- expected_patient_ids[!is.na(expected_patient_ids)]

  sample_cands <- find_sample_column_candidates(dat, expected_sample_ids)
  patient_cands <- find_patient_column_candidates(dat, expected_patient_ids)
  endotype_cands <- find_endotype_column_candidates(dat, framework)

  if (nrow(endotype_cands) == 0 || all(is.na(endotype_cands$endotype_col))) {
    return(data.frame())
  }

  if (nrow(sample_cands) == 0) {
    sample_cands <- data.frame(
      sample_col = NA_character_,
      sample_match_rows = 0,
      sample_match_unique = 0,
      stringsAsFactors = FALSE
    )
  }

  if (nrow(patient_cands) == 0) {
    patient_cands <- data.frame(
      patient_col = NA_character_,
      patient_match_rows = 0,
      patient_match_unique = 0,
      stringsAsFactors = FALSE
    )
  }

  combos <- tidyr::crossing(
    endotype_col = endotype_cands$endotype_col,
    sample_col = sample_cands$sample_col,
    patient_col = patient_cands$patient_col
  )

  out <- lapply(seq_len(nrow(combos)), function(i) {
    e_col <- combos$endotype_col[i]
    s_col <- combos$sample_col[i]
    p_col <- combos$patient_col[i]

    labels <- normalize_endotype_value_strict(dat[[e_col]], e_col, framework)

    sample_ids <- rep(NA_character_, nrow(dat))
    patient_ids <- rep(NA_character_, nrow(dat))

    if (!is.na(s_col) && s_col %in% colnames(dat)) {
      sample_ids <- standardize_sample_names(dat[[s_col]])
    }

    if (!is.na(p_col) && p_col %in% colnames(dat)) {
      patient_ids <- stringr::str_extract(as.character(dat[[p_col]]), "[0-9]+")
    }

    if (all(is.na(patient_ids)) && any(!is.na(sample_ids))) {
      patient_ids <- infer_patient_id(sample_ids)
    }

    valid <- !is.na(labels)

    sample_match_unique <- length(unique(sample_ids[valid & sample_ids %in% expected_sample_ids]))
    sample_match_rows <- sum(valid & sample_ids %in% expected_sample_ids, na.rm = TRUE)

    patient_match_unique <- length(unique(patient_ids[valid & patient_ids %in% expected_patient_ids]))
    patient_match_rows <- sum(valid & patient_ids %in% expected_patient_ids, na.rm = TRUE)

    coverage_unique <- max(sample_match_unique, patient_match_unique)
    coverage_rows <- max(sample_match_rows, patient_match_rows)

    unique_labels <- paste(sort(unique(na.omit(labels))), collapse = ";")

    file_bonus <- 0
    lower_file <- tolower(file)
    lower_sheet <- tolower(ifelse(is.na(sheet), "", sheet))

    if (framework == "SRS") {
      if (stringr::str_detect(lower_file, "srs|sepstratif")) file_bonus <- file_bonus + 100
      if (stringr::str_detect(lower_sheet, "srs|assignment|class|plot|sample|metadata")) file_bonus <- file_bonus + 30
    }

    if (framework == "CTS") {
      if (stringr::str_detect(lower_file, "cts|consensus|transcriptomic")) file_bonus <- file_bonus + 100
      if (stringr::str_detect(lower_file, "blood|bp")) file_bonus <- file_bonus + 50
      if (stringr::str_detect(lower_sheet, "cts|assignment|class|sample|metadata|projection")) file_bonus <- file_bonus + 30
    }

    if (framework == "urine_CTS_like") {
      if (stringr::str_detect(lower_file, "urine|up_")) file_bonus <- file_bonus + 100
      if (stringr::str_detect(lower_file, "cts|consensus|transcriptomic|projection")) file_bonus <- file_bonus + 80
      if (stringr::str_detect(lower_sheet, "urine|cts|assignment|class|sample|metadata|projection")) file_bonus <- file_bonus + 30
    }

    status <- ifelse(
      coverage_unique >= min_required_n,
      "PASS_COVERAGE",
      "FAIL_LOW_COVERAGE"
    )

    score <- file_bonus + 1000 * coverage_unique + 10 * coverage_rows + nrow(dat)

    data.frame(
      framework = framework,
      file = file,
      sheet = ifelse(is.na(sheet), NA_character_, sheet),
      n_rows = nrow(dat),
      n_cols = ncol(dat),
      endotype_col = e_col,
      sample_col = s_col,
      patient_col = p_col,
      unique_labels = unique_labels,
      sample_match_unique = sample_match_unique,
      sample_match_rows = sample_match_rows,
      patient_match_unique = patient_match_unique,
      patient_match_rows = patient_match_rows,
      coverage_unique = coverage_unique,
      coverage_rows = coverage_rows,
      min_required_n = min_required_n,
      coverage_status = status,
      score = score,
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(out)
}

find_strict_endotype_source <- function(framework,
                                        expected_meta,
                                        min_required_n,
                                        manual_file,
                                        manual_sheet,
                                        manual_label_col,
                                        manual_sample_col,
                                        manual_patient_col) {

  # Manual mode
  if (!is.na(manual_file) && file.exists(manual_file)) {
    dat <- safe_read_table(manual_file, sheet = manual_sheet, n_max = Inf)

    if (is.null(dat)) {
      return(list(
        chosen = data.frame(
          framework = framework,
          file = manual_file,
          sheet = manual_sheet,
          status = "MANUAL_FILE_COULD_NOT_BE_READ",
          stringsAsFactors = FALSE
        ),
        candidates = data.frame(),
        assignments = data.frame()
      ))
    }

    if (is.na(manual_label_col) || !(manual_label_col %in% colnames(dat))) {
      diag <- score_candidate_table(
        dat = dat,
        file = manual_file,
        sheet = manual_sheet,
        framework = framework,
        expected_meta = expected_meta,
        min_required_n = min_required_n
      )

      if (nrow(diag) == 0) {
        return(list(
          chosen = data.frame(
            framework = framework,
            file = manual_file,
            sheet = manual_sheet,
            status = "MANUAL_NO_VALID_ENDOTYPE_COL",
            stringsAsFactors = FALSE
          ),
          candidates = data.frame(),
          assignments = data.frame()
        ))
      }

      chosen <- diag %>% dplyr::arrange(dplyr::desc(score)) %>% dplyr::slice(1)
    } else {
      chosen <- data.frame(
        framework = framework,
        file = manual_file,
        sheet = manual_sheet,
        n_rows = nrow(dat),
        n_cols = ncol(dat),
        endotype_col = manual_label_col,
        sample_col = manual_sample_col,
        patient_col = manual_patient_col,
        unique_labels = paste(
          sort(unique(na.omit(normalize_endotype_value_strict(dat[[manual_label_col]], manual_label_col, framework)))),
          collapse = ";"
        ),
        sample_match_unique = NA_integer_,
        sample_match_rows = NA_integer_,
        patient_match_unique = NA_integer_,
        patient_match_rows = NA_integer_,
        coverage_unique = NA_integer_,
        coverage_rows = NA_integer_,
        min_required_n = min_required_n,
        coverage_status = "MANUAL_NOT_YET_CHECKED",
        score = Inf,
        stringsAsFactors = FALSE
      )
    }

    candidates <- chosen

  } else {
    files <- get_candidate_files(framework)

    if (length(files) == 0) {
      return(list(
        chosen = data.frame(
          framework = framework,
          status = "NO_CANDIDATE_FILES_FOUND",
          stringsAsFactors = FALSE
        ),
        candidates = data.frame(
          framework = framework,
          note = "No candidate files found.",
          stringsAsFactors = FALSE
        ),
        assignments = data.frame()
      ))
    }

    diagnostics <- list()

    for (f in files) {
      ext <- get_ext(f)

      sheets <- NA_character_

      if (ext %in% c("xlsx", "xls")) {
        sheets <- tryCatch(readxl::excel_sheets(f), error = function(e) NA_character_)
      }

      for (sh in sheets) {
        dat <- safe_read_table(f, sheet = sh, n_max = 5000)

        if (is.null(dat) || nrow(dat) == 0 || ncol(dat) == 0) {
          next
        }

        diag <- score_candidate_table(
          dat = dat,
          file = f,
          sheet = sh,
          framework = framework,
          expected_meta = expected_meta,
          min_required_n = min_required_n
        )

        if (nrow(diag) > 0) {
          diagnostics[[length(diagnostics) + 1]] <- diag
        }
      }
    }

    if (length(diagnostics) == 0) {
      return(list(
        chosen = data.frame(
          framework = framework,
          status = "NO_VALID_ASSIGNMENT_TABLE_FOUND",
          stringsAsFactors = FALSE
        ),
        candidates = data.frame(
          framework = framework,
          note = "No valid sample-level or patient-level assignment table found.",
          stringsAsFactors = FALSE
        ),
        assignments = data.frame()
      ))
    }

    candidates <- dplyr::bind_rows(diagnostics) %>%
      dplyr::arrange(
        dplyr::desc(coverage_status == "PASS_COVERAGE"),
        dplyr::desc(score),
        dplyr::desc(coverage_unique)
      )

    pass <- candidates %>%
      dplyr::filter(coverage_status == "PASS_COVERAGE")

    if (nrow(pass) == 0) {
      chosen <- candidates %>%
        dplyr::slice(1) %>%
        dplyr::mutate(status = "NO_CANDIDATE_PASSED_COVERAGE")
    } else {
      chosen <- pass %>%
        dplyr::slice(1) %>%
        dplyr::mutate(status = "PASS")
    }

    dat <- safe_read_table(chosen$file[1], sheet = chosen$sheet[1], n_max = Inf)
  }

  # Build assignments from chosen source
  if (is.null(dat) || nrow(dat) == 0 || !("endotype_col" %in% colnames(chosen))) {
    return(list(
      chosen = chosen,
      candidates = candidates,
      assignments = data.frame()
    ))
  }

  e_col <- chosen$endotype_col[1]
  s_col <- chosen$sample_col[1]
  p_col <- chosen$patient_col[1]

  if (!(e_col %in% colnames(dat))) {
    return(list(
      chosen = chosen,
      candidates = candidates,
      assignments = data.frame()
    ))
  }

  labels <- normalize_endotype_value_strict(dat[[e_col]], e_col, framework)

  sample_ids <- rep(NA_character_, nrow(dat))
  patient_ids <- rep(NA_character_, nrow(dat))

  if (!is.na(s_col) && s_col %in% colnames(dat)) {
    sample_ids <- standardize_sample_names(dat[[s_col]])
  }

  if (!is.na(p_col) && p_col %in% colnames(dat)) {
    patient_ids <- stringr::str_extract(as.character(dat[[p_col]]), "[0-9]+")
  }

  if (all(is.na(patient_ids)) && any(!is.na(sample_ids))) {
    patient_ids <- infer_patient_id(sample_ids)
  }

  assignments <- data.frame(
    framework = framework,
    endotype_label = labels,
    sample_id = sample_ids,
    patient_id = patient_ids,
    source_file = chosen$file[1],
    source_sheet = chosen$sheet[1],
    source_endotype_col = e_col,
    source_sample_col = s_col,
    source_patient_col = p_col,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(!is.na(endotype_label)) %>%
    dplyr::mutate(
      sample_group_inferred = infer_sample_group(sample_id),
      sample_material_inferred = infer_material(sample_group_inferred)
    )

  list(
    chosen = chosen,
    candidates = candidates,
    assignments = assignments
  )
}

attach_endotype_strict <- function(meta, assignments, out_col) {
  if (nrow(assignments) == 0) {
    meta[[out_col]] <- NA_character_
    meta[[paste0(out_col, "_source")]] <- NA_character_
    return(meta)
  }

  e_sample <- assignments %>%
    dplyr::filter(!is.na(sample_id), sample_id != "") %>%
    dplyr::group_by(sample_id) %>%
    dplyr::summarise(
      endotype_by_sample = collapse_unique(endotype_label),
      source_by_sample = collapse_unique(basename(source_file)),
      .groups = "drop"
    )

  e_patient <- assignments %>%
    dplyr::filter(!is.na(patient_id), patient_id != "") %>%
    dplyr::group_by(patient_id) %>%
    dplyr::summarise(
      endotype_by_patient = collapse_unique(endotype_label),
      source_by_patient = collapse_unique(basename(source_file)),
      .groups = "drop"
    )

  out <- meta %>%
    dplyr::left_join(e_sample, by = "sample_id") %>%
    dplyr::left_join(e_patient, by = "patient_id") %>%
    dplyr::mutate(
      chosen_endotype = dplyr::case_when(
        !is.na(endotype_by_sample) & !stringr::str_detect(endotype_by_sample, ";") ~ endotype_by_sample,
        !is.na(endotype_by_patient) & !stringr::str_detect(endotype_by_patient, ";") ~ endotype_by_patient,
        TRUE ~ NA_character_
      ),
      chosen_source = dplyr::case_when(
        !is.na(endotype_by_sample) & !stringr::str_detect(endotype_by_sample, ";") ~ source_by_sample,
        !is.na(endotype_by_patient) & !stringr::str_detect(endotype_by_patient, ";") ~ source_by_patient,
        TRUE ~ NA_character_
      )
    )

  out[[out_col]] <- out$chosen_endotype
  out[[paste0(out_col, "_source")]] <- out$chosen_source

  out %>%
    dplyr::select(
      -endotype_by_sample,
      -source_by_sample,
      -endotype_by_patient,
      -source_by_patient,
      -chosen_endotype,
      -chosen_source
    )
}

############################################################
# 6. Strict endotype detection
############################################################

cat("Strict search for SRS / SepstratifieR assignments...\n")

srs_info <- find_strict_endotype_source(
  framework = "SRS",
  expected_meta = bp_meta,
  min_required_n = min_blood_srs_coverage_n,
  manual_file = srs_file_manual,
  manual_sheet = srs_sheet_manual,
  manual_label_col = srs_label_col_manual,
  manual_sample_col = srs_sample_col_manual,
  manual_patient_col = srs_patient_col_manual
)

cat("Strict search for blood CTS assignments...\n")

cts_info <- find_strict_endotype_source(
  framework = "CTS",
  expected_meta = bp_meta,
  min_required_n = min_blood_cts_coverage_n,
  manual_file = cts_file_manual,
  manual_sheet = cts_sheet_manual,
  manual_label_col = cts_label_col_manual,
  manual_sample_col = cts_sample_col_manual,
  manual_patient_col = cts_patient_col_manual
)

cat("Strict search for urine CTS-like assignments...\n")

urine_cts_info <- find_strict_endotype_source(
  framework = "urine_CTS_like",
  expected_meta = up_meta,
  min_required_n = min_urine_cts_coverage_n,
  manual_file = urine_cts_file_manual,
  manual_sheet = urine_cts_sheet_manual,
  manual_label_col = urine_cts_label_col_manual,
  manual_sample_col = urine_cts_sample_col_manual,
  manual_patient_col = urine_cts_patient_col_manual
)

endotype_candidates <- dplyr::bind_rows(
  srs_info$candidates %>% dplyr::mutate(candidate_block = "SRS"),
  cts_info$candidates %>% dplyr::mutate(candidate_block = "CTS"),
  urine_cts_info$candidates %>% dplyr::mutate(candidate_block = "urine_CTS_like")
)

endotype_chosen_sources <- dplyr::bind_rows(
  srs_info$chosen %>% dplyr::mutate(chosen_block = "SRS"),
  cts_info$chosen %>% dplyr::mutate(chosen_block = "CTS"),
  urine_cts_info$chosen %>% dplyr::mutate(chosen_block = "urine_CTS_like")
)

endotype_assignments_raw <- dplyr::bind_rows(
  srs_info$assignments,
  cts_info$assignments,
  urine_cts_info$assignments
)

cat("\nChosen strict endotype sources:\n")
print(endotype_chosen_sources)
cat("\n")

############################################################
# 7. Attach endotypes and validate coverage
############################################################

blood_scores <- bp_meta %>%
  attach_endotype_strict(srs_info$assignments, "SRS_endotype") %>%
  attach_endotype_strict(cts_info$assignments, "CTS_endotype") %>%
  add_panel_scores(log2rpm_mat, panel_defs_blood) %>%
  add_gene_expression(
    log2rpm_mat,
    unique(c(primary_blood_panel$gene, supporting_blood_panel$gene))
  )

urine_scores <- up_meta %>%
  attach_endotype_strict(srs_info$assignments, "blood_SRS_endotype_by_patient") %>%
  attach_endotype_strict(cts_info$assignments, "blood_CTS_endotype_by_patient") %>%
  attach_endotype_strict(urine_cts_info$assignments, "urine_CTS_like_endotype") %>%
  add_panel_scores(log2rpm_mat, panel_defs_urine) %>%
  add_gene_expression(log2rpm_mat, exploratory_urine_panel$gene)

endotype_assignment_summary <- dplyr::bind_rows(
  blood_scores %>%
    dplyr::summarise(
      dataset = "Blood BP",
      n_samples = dplyr::n(),
      n_with_SRS = sum(!is.na(SRS_endotype)),
      n_with_CTS = sum(!is.na(CTS_endotype)),
      n_with_urine_CTS_like = NA_integer_
    ),
  urine_scores %>%
    dplyr::summarise(
      dataset = "Urine UP",
      n_samples = dplyr::n(),
      n_with_SRS = sum(!is.na(blood_SRS_endotype_by_patient)),
      n_with_CTS = sum(!is.na(blood_CTS_endotype_by_patient)),
      n_with_urine_CTS_like = sum(!is.na(urine_CTS_like_endotype))
    )
)

coverage_check <- data.frame(
  framework = c("SRS", "CTS", "urine_CTS_like"),
  expected_n = c(expected_bp_n, expected_bp_n, expected_up_n),
  required_n = c(min_blood_srs_coverage_n, min_blood_cts_coverage_n, min_urine_cts_coverage_n),
  observed_n = c(
    sum(!is.na(blood_scores$SRS_endotype)),
    sum(!is.na(blood_scores$CTS_endotype)),
    sum(!is.na(urine_scores$urine_CTS_like_endotype))
  ),
  stringsAsFactors = FALSE
) %>%
  dplyr::mutate(
    coverage_fraction = observed_n / expected_n,
    coverage_status = ifelse(observed_n >= required_n, "PASS", "FAIL")
  )

blood_SRS_distribution <- blood_scores %>%
  dplyr::count(SRS_endotype, name = "n") %>%
  dplyr::mutate(framework = "Blood SRS")

blood_CTS_distribution <- blood_scores %>%
  dplyr::count(CTS_endotype, name = "n") %>%
  dplyr::mutate(framework = "Blood CTS")

urine_CTS_distribution <- urine_scores %>%
  dplyr::count(urine_CTS_like_endotype, name = "n") %>%
  dplyr::mutate(framework = "Urine CTS-like")

endotype_distributions <- dplyr::bind_rows(
  blood_SRS_distribution %>% dplyr::rename(endotype = SRS_endotype),
  blood_CTS_distribution %>% dplyr::rename(endotype = CTS_endotype),
  urine_CTS_distribution %>% dplyr::rename(endotype = urine_CTS_like_endotype)
) %>%
  dplyr::select(framework, endotype, n)

cat("Coverage check:\n")
print(coverage_check)
cat("\nEndotype distributions:\n")
print(endotype_distributions)
cat("\n")

############################################################
# 8. Export diagnostics early if strict coverage fails
############################################################

export_diagnostics_and_stop <- function(reason_text) {
  cat("\nSTRICT COVERAGE FAILURE:\n")
  cat(reason_text, "\n\n")
  cat("Exporting diagnostics before stopping...\n")

  run_info <- data.frame(
    item = c(
      "run_date",
      "project_dir",
      "counts_file",
      "reason",
      "output_folder"
    ),
    value = c(
      as.character(run_date),
      project_dir,
      counts_file,
      reason_text,
      out_dir
    ),
    stringsAsFactors = FALSE
  )

  sheets <- list(
    "00_run_info" = run_info,
    "01_coverage_check" = coverage_check,
    "02_chosen_sources" = endotype_chosen_sources,
    "03_candidate_diagnostics" = endotype_candidates,
    "04_assignment_summary" = endotype_assignment_summary,
    "05_raw_assignments" = endotype_assignments_raw,
    "06_blood_scores_partial" = blood_scores,
    "07_urine_scores_partial" = urine_scores
  )

  diag_xlsx <- file.path(table_dir, "127b_STRICT_diagnostics_endotype_source_selection.xlsx")

  wb <- openxlsx::createWorkbook()

  for (nm in names(sheets)) {
    write_sheet(wb, nm, sheets[[nm]])
  }

  openxlsx::saveWorkbook(wb, diag_xlsx, overwrite = TRUE)

  write.csv(
    endotype_candidates,
    file.path(table_dir, "127b_candidate_diagnostics.csv"),
    row.names = FALSE
  )

  write.csv(
    coverage_check,
    file.path(table_dir, "127b_coverage_check.csv"),
    row.names = FALSE
  )

  msg <- paste0(
    "Script 127b stopped before final analysis because strict endotype coverage failed.\n\n",
    "Reason:\n",
    reason_text,
    "\n\n",
    "Open diagnostics workbook:\n",
    normalizePath(diag_xlsx),
    "\n\n",
    "Most important sheets:\n",
    "01_coverage_check\n",
    "02_chosen_sources\n",
    "03_candidate_diagnostics\n\n",
    "Fill manual variables at the top of Script 127b if the correct SRS/CTS assignment table exists but was not detected."
  )

  writeLines(msg, file.path(text_dir, "127b_STRICT_STOPPED_README.txt"))

  cat("Diagnostics workbook:\n")
  cat(normalizePath(diag_xlsx), "\n")
  cat("README:\n")
  cat(normalizePath(file.path(text_dir, "127b_STRICT_STOPPED_README.txt")), "\n\n")

  stop(reason_text)
}

failed_frameworks <- coverage_check %>%
  dplyr::filter(coverage_status == "FAIL") %>%
  dplyr::pull(framework)

if (length(failed_frameworks) > 0) {
  reason <- paste0(
    "Insufficient strict endotype coverage for: ",
    paste(failed_frameworks, collapse = ", "),
    ". Required/observed: ",
    paste(
      coverage_check$framework,
      coverage_check$observed_n,
      "/",
      coverage_check$required_n,
      collapse = "; "
    )
  )

  export_diagnostics_and_stop(reason)
}

cat("All strict coverage checks passed. Proceeding to association analysis and figures.\n\n")

############################################################
# 9. Association statistics
############################################################

compare_variables_by_group <- function(df,
                                       group_col,
                                       variables,
                                       dataset_label,
                                       framework_label) {
  variables <- variables[variables %in% colnames(df)]

  if (length(variables) == 0 || !(group_col %in% colnames(df))) {
    return(list(
      summary = data.frame(),
      group_summary = data.frame(),
      pairwise = data.frame()
    ))
  }

  res <- list()
  grp_res <- list()
  pw_res <- list()

  for (v in variables) {
    dat <- df %>%
      dplyr::select(group = dplyr::all_of(group_col), value = dplyr::all_of(v)) %>%
      dplyr::filter(!is.na(group), !is.na(value)) %>%
      dplyr::mutate(group = as.character(group))

    group_count <- dat %>% dplyr::count(group, name = "n")

    if (nrow(dat) < 3 || length(unique(dat$group)) < 2) {
      res[[length(res) + 1]] <- data.frame(
        dataset = dataset_label,
        framework = framework_label,
        group_col = group_col,
        variable = v,
        n_samples = nrow(dat),
        n_groups = length(unique(dat$group)),
        group_sizes = paste(paste0(group_count$group, "=", group_count$n), collapse = ";"),
        test = "skipped",
        p_value = NA_real_,
        effect_summary = NA_character_,
        status = "insufficient_groups_or_samples",
        stringsAsFactors = FALSE
      )
      next
    }

    groups <- sort(unique(dat$group))

    if (length(groups) == 2) {
      g1 <- groups[1]
      g2 <- groups[2]
      x1 <- dat$value[dat$group == g1]
      x2 <- dat$value[dat$group == g2]

      p <- suppressWarnings(
        tryCatch(
          wilcox.test(x2, x1, exact = FALSE)$p.value,
          error = function(e) NA_real_
        )
      )

      test_name <- "Wilcoxon rank-sum"
      effect <- mean(x2, na.rm = TRUE) - mean(x1, na.rm = TRUE)
      effect_summary <- paste0("mean(", g2, ") - mean(", g1, ") = ", round(effect, 3))

    } else {
      p <- suppressWarnings(
        tryCatch(
          kruskal.test(value ~ group, data = dat)$p.value,
          error = function(e) NA_real_
        )
      )

      test_name <- "Kruskal-Wallis"

      means <- dat %>%
        dplyr::group_by(group) %>%
        dplyr::summarise(mean_value = mean(value, na.rm = TRUE), .groups = "drop") %>%
        dplyr::arrange(dplyr::desc(mean_value))

      effect_summary <- paste0(
        "highest mean: ",
        means$group[1],
        " = ",
        round(means$mean_value[1], 3)
      )

      pair <- suppressWarnings(
        tryCatch(
          pairwise.wilcox.test(dat$value, dat$group, p.adjust.method = "BH", exact = FALSE),
          error = function(e) NULL
        )
      )

      if (!is.null(pair)) {
        mat <- pair$p.value
        if (!is.null(mat)) {
          pair_df <- as.data.frame(as.table(mat), stringsAsFactors = FALSE) %>%
            dplyr::filter(!is.na(Freq)) %>%
            dplyr::transmute(
              dataset = dataset_label,
              framework = framework_label,
              group_col = group_col,
              variable = v,
              group_1 = as.character(Var1),
              group_2 = as.character(Var2),
              p_value_BH = as.numeric(Freq)
            )

          pw_res[[length(pw_res) + 1]] <- pair_df
        }
      }
    }

    res[[length(res) + 1]] <- data.frame(
      dataset = dataset_label,
      framework = framework_label,
      group_col = group_col,
      variable = v,
      n_samples = nrow(dat),
      n_groups = length(unique(dat$group)),
      group_sizes = paste(paste0(group_count$group, "=", group_count$n), collapse = ";"),
      test = test_name,
      p_value = p,
      effect_summary = effect_summary,
      status = "completed",
      stringsAsFactors = FALSE
    )

    grp <- dat %>%
      dplyr::group_by(group) %>%
      dplyr::summarise(
        dataset = dataset_label,
        framework = framework_label,
        group_col = group_col,
        variable = v,
        n = dplyr::n(),
        mean = mean(value, na.rm = TRUE),
        median = median(value, na.rm = TRUE),
        sd = sd(value, na.rm = TRUE),
        q1 = quantile(value, 0.25, na.rm = TRUE),
        q3 = quantile(value, 0.75, na.rm = TRUE),
        .groups = "drop"
      )

    grp_res[[length(grp_res) + 1]] <- grp
  }

  summary_df <- dplyr::bind_rows(res)

  if (nrow(summary_df) > 0 && "p_value" %in% colnames(summary_df)) {
    summary_df$p_value_BH_within_table <- p.adjust(summary_df$p_value, method = "BH")
  }

  list(
    summary = summary_df,
    group_summary = dplyr::bind_rows(grp_res),
    pairwise = dplyr::bind_rows(pw_res)
  )
}

blood_score_vars <- names(panel_defs_blood)
urine_score_vars <- names(panel_defs_urine)

blood_gene_vars <- paste0(
  "gene_",
  clean_gene_symbol(unique(c(primary_blood_panel$gene, supporting_blood_panel$gene))),
  "_log2RPM"
)

urine_gene_vars <- paste0(
  "gene_",
  clean_gene_symbol(exploratory_urine_panel$gene),
  "_log2RPM"
)

all_blood_vars <- c(blood_score_vars, blood_gene_vars)
all_urine_vars <- c(urine_score_vars, urine_gene_vars)

blood_by_SRS <- compare_variables_by_group(
  df = blood_scores,
  group_col = "SRS_endotype",
  variables = all_blood_vars,
  dataset_label = "Blood BP",
  framework_label = "SRS/SepstratifieR"
)

blood_by_CTS <- compare_variables_by_group(
  df = blood_scores,
  group_col = "CTS_endotype",
  variables = all_blood_vars,
  dataset_label = "Blood BP",
  framework_label = "CTS"
)

urine_by_blood_SRS <- compare_variables_by_group(
  df = urine_scores,
  group_col = "blood_SRS_endotype_by_patient",
  variables = all_urine_vars,
  dataset_label = "Urine UP by blood SRS",
  framework_label = "blood SRS/SepstratifieR"
)

urine_by_blood_CTS <- compare_variables_by_group(
  df = urine_scores,
  group_col = "blood_CTS_endotype_by_patient",
  variables = all_urine_vars,
  dataset_label = "Urine UP by blood CTS",
  framework_label = "blood CTS"
)

urine_by_urine_CTS <- compare_variables_by_group(
  df = urine_scores,
  group_col = "urine_CTS_like_endotype",
  variables = all_urine_vars,
  dataset_label = "Urine UP by urine CTS-like",
  framework_label = "urine CTS-like"
)

association_summary <- dplyr::bind_rows(
  blood_by_SRS$summary,
  blood_by_CTS$summary,
  urine_by_blood_SRS$summary,
  urine_by_blood_CTS$summary,
  urine_by_urine_CTS$summary
) %>%
  dplyr::mutate(
    p_value_global_BH = p.adjust(p_value, method = "BH"),
    significance_flag = dplyr::case_when(
      !is.na(p_value_global_BH) & p_value_global_BH < 0.05 ~ "BH_global_lt_0.05",
      !is.na(p_value) & p_value < 0.05 ~ "nominal_lt_0.05",
      TRUE ~ "not_significant"
    )
  ) %>%
  dplyr::arrange(p_value)

association_group_summary <- dplyr::bind_rows(
  blood_by_SRS$group_summary,
  blood_by_CTS$group_summary,
  urine_by_blood_SRS$group_summary,
  urine_by_blood_CTS$group_summary,
  urine_by_urine_CTS$group_summary
)

association_pairwise <- dplyr::bind_rows(
  blood_by_SRS$pairwise,
  blood_by_CTS$pairwise,
  urine_by_blood_SRS$pairwise,
  urine_by_blood_CTS$pairwise,
  urine_by_urine_CTS$pairwise
)

top_nominal_associations <- association_summary %>%
  dplyr::filter(status == "completed", !is.na(p_value)) %>%
  dplyr::arrange(p_value) %>%
  dplyr::slice_head(n = 50)

############################################################
# 10. Cross-tables
############################################################

make_cross_table <- function(df, row_col, col_col, label) {
  if (!(row_col %in% colnames(df)) || !(col_col %in% colnames(df))) {
    return(data.frame())
  }

  dat <- df %>%
    dplyr::filter(!is.na(.data[[row_col]]), !is.na(.data[[col_col]]))

  if (nrow(dat) == 0) {
    return(data.frame())
  }

  as.data.frame(table(dat[[row_col]], dat[[col_col]]), stringsAsFactors = FALSE) %>%
    dplyr::rename(row_endotype = Var1, col_endotype = Var2, n = Freq) %>%
    dplyr::mutate(cross_table = label)
}

cross_SRS_CTS_blood <- make_cross_table(
  blood_scores,
  "SRS_endotype",
  "CTS_endotype",
  "Blood BP SRS vs CTS"
)

cross_bloodCTS_urineCTS <- make_cross_table(
  urine_scores,
  "blood_CTS_endotype_by_patient",
  "urine_CTS_like_endotype",
  "Urine UP blood CTS vs urine CTS-like"
)

cross_bloodSRS_urineCTS <- make_cross_table(
  urine_scores,
  "blood_SRS_endotype_by_patient",
  "urine_CTS_like_endotype",
  "Urine UP blood SRS vs urine CTS-like"
)

cross_tables <- dplyr::bind_rows(
  cross_SRS_CTS_blood,
  cross_bloodCTS_urineCTS,
  cross_bloodSRS_urineCTS
)

############################################################
# 11. Figures
############################################################

plot_box_by_endotype <- function(df, group_col, variables, title, subtitle, filename, width = 10, height = 6) {
  variables <- variables[variables %in% colnames(df)]

  if (length(variables) == 0 || !(group_col %in% colnames(df))) {
    return(NULL)
  }

  long <- df %>%
    dplyr::select(group = dplyr::all_of(group_col), dplyr::all_of(variables)) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(variables),
      names_to = "variable",
      values_to = "value"
    ) %>%
    dplyr::filter(!is.na(group), !is.na(value)) %>%
    dplyr::mutate(
      variable = stringr::str_replace_all(variable, "_", " ")
    )

  if (nrow(long) == 0 || length(unique(long$group)) < 2) {
    return(NULL)
  }

  p <- ggplot(long, aes(x = group, y = value, fill = group)) +
    geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 0.72) +
    geom_jitter(width = 0.10, size = 1.6, alpha = 0.80) +
    facet_wrap(~ variable, scales = "free_y", ncol = 3) +
    theme_clean(base_size = 10) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = "Score / log2RPM",
      fill = NULL
    )

  save_plot_all(
    p,
    filename,
    width = width,
    height = height,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )

  p
}

plot_heatmap_means <- function(df, expr_mat, genes, group_col, title, subtitle, filename, width = 8, height = 5) {
  genes <- clean_gene_symbol(genes)
  genes <- intersect(genes, rownames(expr_mat))

  if (length(genes) == 0 || !(group_col %in% colnames(df))) {
    return(NULL)
  }

  dat <- df %>%
    dplyr::filter(!is.na(.data[[group_col]])) %>%
    dplyr::filter(sample_id %in% colnames(expr_mat))

  if (nrow(dat) == 0 || length(unique(dat[[group_col]])) < 2) {
    return(NULL)
  }

  samples <- dat$sample_id
  mat <- expr_mat[genes, samples, drop = FALSE]

  gene_means <- rowMeans(mat, na.rm = TRUE)
  gene_sds <- apply(mat, 1, sd, na.rm = TRUE)
  gene_sds[is.na(gene_sds) | gene_sds == 0] <- 1

  zmat <- sweep(mat, 1, gene_means, "-")
  zmat <- sweep(zmat, 1, gene_sds, "/")

  zdf <- as.data.frame(t(zmat), check.names = FALSE) %>%
    tibble::rownames_to_column("sample_id") %>%
    dplyr::left_join(
      dat %>% dplyr::select(sample_id, endotype = dplyr::all_of(group_col)),
      by = "sample_id"
    ) %>%
    tidyr::pivot_longer(
      cols = dplyr::all_of(genes),
      names_to = "gene",
      values_to = "z_expression"
    )

  mean_df <- zdf %>%
    dplyr::group_by(endotype, gene) %>%
    dplyr::summarise(
      mean_z = mean(z_expression, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    )

  p <- ggplot(mean_df, aes(x = endotype, y = gene, fill = mean_z)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.2f", mean_z)), size = 3) +
    scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0
    ) +
    theme_clean(base_size = 10) +
    labs(
      title = title,
      subtitle = subtitle,
      x = NULL,
      y = NULL,
      fill = "Mean z"
    )

  save_plot_all(
    p,
    filename,
    width = width,
    height = height,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )

  p
}

# Blood panels by SRS
plot_box_by_endotype(
  blood_scores,
  "SRS_endotype",
  c(
    "Blood_primary_5gene_score",
    "Blood_supporting_5gene_score",
    "Blood_myeloid_UP_axis",
    "Blood_adaptive_DOWN_axis",
    "Blood_DCAF17_anchor_score",
    "Blood_IKZF2_anchor_score"
  ),
  "Blood biomarker panel scores by SRS endotype",
  "BP sepsis samples only; strict sample-level/patient-level SRS assignment",
  "127b_A_blood_panel_scores_by_SRS_STRICT",
  width = 11,
  height = 6.5
)

# Blood panels by CTS
plot_box_by_endotype(
  blood_scores,
  "CTS_endotype",
  c(
    "Blood_primary_5gene_score",
    "Blood_supporting_5gene_score",
    "Blood_myeloid_UP_axis",
    "Blood_adaptive_DOWN_axis",
    "Blood_DCAF17_anchor_score",
    "Blood_IKZF2_anchor_score"
  ),
  "Blood biomarker panel scores by CTS endotype",
  "BP sepsis samples only; strict CTS1/CTS2/CTS3 assignment",
  "127b_B_blood_panel_scores_by_CTS_STRICT",
  width = 11,
  height = 6.5
)

plot_heatmap_means(
  blood_scores,
  log2rpm_mat,
  unique(c(primary_blood_panel$gene, supporting_blood_panel$gene)),
  "SRS_endotype",
  "Blood qPCR/ddPCR candidate genes across SRS endotypes",
  "Mean z-scored expression in BP samples; strict SRS assignment",
  "127b_C_blood_gene_heatmap_by_SRS_STRICT",
  width = 7.5,
  height = 4.8
)

plot_heatmap_means(
  blood_scores,
  log2rpm_mat,
  unique(c(primary_blood_panel$gene, supporting_blood_panel$gene)),
  "CTS_endotype",
  "Blood qPCR/ddPCR candidate genes across CTS endotypes",
  "Mean z-scored expression in BP samples; strict CTS assignment",
  "127b_D_blood_gene_heatmap_by_CTS_STRICT",
  width = 7.5,
  height = 4.8
)

# Urine panels by blood SRS/CTS and urine CTS-like
plot_box_by_endotype(
  urine_scores,
  "blood_SRS_endotype_by_patient",
  c(
    "Urine_exploratory_3gene_score",
    "Urine_UP_comarker_axis",
    "Urine_AGMAT_anchor_score",
    "gene_AGMAT_log2RPM",
    "gene_CNTRL_log2RPM",
    "gene_CYBRD1_log2RPM"
  ),
  "Urine panel scores by paired blood SRS endotype",
  "UP urine samples stratified by strict blood-derived SRS labels",
  "127b_E_urine_panel_scores_by_blood_SRS_STRICT",
  width = 11,
  height = 6.5
)

plot_box_by_endotype(
  urine_scores,
  "blood_CTS_endotype_by_patient",
  c(
    "Urine_exploratory_3gene_score",
    "Urine_UP_comarker_axis",
    "Urine_AGMAT_anchor_score",
    "gene_AGMAT_log2RPM",
    "gene_CNTRL_log2RPM",
    "gene_CYBRD1_log2RPM"
  ),
  "Urine panel scores by paired blood CTS endotype",
  "UP urine samples stratified by strict blood-derived CTS labels",
  "127b_F_urine_panel_scores_by_blood_CTS_STRICT",
  width = 11,
  height = 6.5
)

plot_box_by_endotype(
  urine_scores,
  "urine_CTS_like_endotype",
  c(
    "Urine_exploratory_3gene_score",
    "Urine_UP_comarker_axis",
    "Urine_AGMAT_anchor_score",
    "gene_AGMAT_log2RPM",
    "gene_CNTRL_log2RPM",
    "gene_CYBRD1_log2RPM"
  ),
  "Urine panel scores by urine CTS-like endotype",
  "UP urine samples only; strict urine CTS-like assignment",
  "127b_G_urine_panel_scores_by_urine_CTS_like_STRICT",
  width = 11,
  height = 6.5
)

plot_heatmap_means(
  urine_scores,
  log2rpm_mat,
  exploratory_urine_panel$gene,
  "blood_CTS_endotype_by_patient",
  "Urine candidate genes across paired blood CTS endotypes",
  "Mean z-scored expression in UP samples",
  "127b_H_urine_gene_heatmap_by_blood_CTS_STRICT",
  width = 7.5,
  height = 4.2
)

plot_heatmap_means(
  urine_scores,
  log2rpm_mat,
  exploratory_urine_panel$gene,
  "urine_CTS_like_endotype",
  "Urine candidate genes across urine CTS-like endotypes",
  "Mean z-scored expression in UP samples",
  "127b_I_urine_gene_heatmap_by_urine_CTS_like_STRICT",
  width = 7.5,
  height = 4.2
)

# Endotype cross-table heatmap
if (nrow(cross_tables) > 0) {
  p_cross <- ggplot(cross_tables, aes(x = col_endotype, y = row_endotype, fill = n)) +
    geom_tile(color = "white", linewidth = 0.5) +
    geom_text(aes(label = n), size = 4) +
    facet_wrap(~ cross_table, scales = "free") +
    scale_fill_gradient(low = "white", high = "#2166AC") +
    theme_clean(base_size = 10) +
    labs(
      title = "Strict endotype cross-tables",
      x = NULL,
      y = NULL,
      fill = "n"
    )

  save_plot_all(
    p_cross,
    "127b_J_endotype_cross_tables_STRICT",
    width = 10,
    height = 4.8,
    dpi = fig_dpi,
    tiff_res = tiff_dpi
  )
}

############################################################
# 12. Interpretation text
############################################################

srs_n <- blood_scores %>%
  dplyr::filter(!is.na(SRS_endotype)) %>%
  dplyr::count(SRS_endotype, name = "n") %>%
  dplyr::mutate(txt = paste0(SRS_endotype, "=", n)) %>%
  dplyr::pull(txt) %>%
  paste(collapse = "; ")

cts_n <- blood_scores %>%
  dplyr::filter(!is.na(CTS_endotype)) %>%
  dplyr::count(CTS_endotype, name = "n") %>%
  dplyr::mutate(txt = paste0(CTS_endotype, "=", n)) %>%
  dplyr::pull(txt) %>%
  paste(collapse = "; ")

urine_cts_n <- urine_scores %>%
  dplyr::filter(!is.na(urine_CTS_like_endotype)) %>%
  dplyr::count(urine_CTS_like_endotype, name = "n") %>%
  dplyr::mutate(txt = paste0(urine_CTS_like_endotype, "=", n)) %>%
  dplyr::pull(txt) %>%
  paste(collapse = "; ")

if (srs_n == "") srs_n <- "not detected"
if (cts_n == "") cts_n <- "not detected"
if (urine_cts_n == "") urine_cts_n <- "not detected"

sig_txt <- top_nominal_associations %>%
  dplyr::filter(p_value < 0.05) %>%
  dplyr::slice_head(n = 15)

sig_lines <- if (nrow(sig_txt) > 0) {
  paste0(
    "- ",
    sig_txt$dataset,
    " / ",
    sig_txt$framework,
    " / ",
    sig_txt$variable,
    ": p=",
    safe_p_text(sig_txt$p_value),
    "; ",
    sig_txt$effect_summary,
    collapse = "\n"
  )
} else {
  "No nominal p < 0.05 associations detected."
}

summary_en <- paste0(
  "Script 127b completed successfully.\n\n",
  "Strict endotype coverage:\n",
  "- Blood SRS/SepstratifieR: ", srs_n, "\n",
  "- Blood CTS: ", cts_n, "\n",
  "- Urine CTS-like: ", urine_cts_n, "\n\n",
  "Top nominal associations:\n",
  sig_lines,
  "\n\n",
  "Interpretation guide:\n",
  "The primary blood 5-gene panel and supporting blood panel were evaluated as integrated host-response scores combining myeloid/neutrophil activation and adaptive/lymphoid suppression. ",
  "Strict source selection was used to prevent gene-level statistics such as variance or anova_p from being misclassified as endotype assignments. ",
  "If panel scores differ across CTS or SRS groups, the biomarker panels should be interpreted as endotype-informative as well as diagnostic. ",
  "The urine AGMAT-anchored panel should be interpreted as an exploratory urine molecular axis and compared both with urine CTS-like labels and paired blood-derived CTS/SRS labels.\n\n",
  "Important limitation:\n",
  "Endotype associations remain exploratory and require independent validation, especially for small subtype groups."
)

summary_ru <- paste0(
  "Script 127b completed successfully.\n\n",
  "Strict endotype coverage:\n",
  "- Blood SRS/SepstratifieR: ", srs_n, "\n",
  "- Blood CTS: ", cts_n, "\n",
  "- Urine CTS-like: ", urine_cts_n, "\n\n",
  "Топ nominal associations:\n",
  sig_lines,
  "\n\n",
  "Интерпретация:\n",
  "Primary blood 5-gene panel и supporting blood panel были оценены как integrated host-response scores, объединяющие myeloid/neutrophil activation и adaptive/lymphoid suppression. ",
  "Использован строгий выбор источников, чтобы gene-level statistics вроде variance или anova_p не могли быть ошибочно приняты за endotype assignments. ",
  "Если panel scores различаются между CTS или SRS группами, эти biomarker panels можно трактовать не только как диагностические, но и как endotype-informative. ",
  "Urine AGMAT-anchored panel следует трактовать как exploratory urine molecular axis и сравнивать как с urine CTS-like labels, так и с paired blood-derived CTS/SRS labels.\n\n",
  "Ограничение:\n",
  "Endotype associations остаются exploratory и требуют независимой валидации, особенно для малых subtype-групп."
)

writeLines(summary_en, file.path(text_dir, "127b_summary_EN.txt"))
writeLines(summary_ru, file.path(text_dir, "127b_summary_RU.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "127b_summary_EN_RU.txt")
)

############################################################
# 13. Export workbook
############################################################

cat("Exporting Excel workbook...\n")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "counts_file",
    "output_folder",
    "primary_blood_panel",
    "supporting_blood_panel",
    "exploratory_urine_panel",
    "strict_mode",
    "blood_srs_required_n",
    "blood_cts_required_n",
    "urine_cts_required_n"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    counts_file,
    out_dir,
    "CD177;HK3;IRAK3;CARD11;DCAF17",
    "CD177;HK3;IRAK3;CARD11;IKZF2",
    "CNTRL;CYBRD1;AGMAT",
    "TRUE",
    min_blood_srs_coverage_n,
    min_blood_cts_coverage_n,
    min_urine_cts_coverage_n
  ),
  stringsAsFactors = FALSE
)

sheets <- list(
  "00_run_info" = run_info,
  "01_coverage_check" = coverage_check,
  "02_endotype_chosen_sources" = endotype_chosen_sources,
  "03_endotype_candidate_files" = endotype_candidates,
  "04_endotype_assignments_raw" = endotype_assignments_raw,
  "05_endotype_assignment_summary" = endotype_assignment_summary,
  "06_endotype_distributions" = endotype_distributions,
  "07_panel_definitions" = panel_definition_table,
  "08_blood_BP_scores_endotypes" = blood_scores,
  "09_urine_UP_scores_endotypes" = urine_scores,
  "10_association_summary" = association_summary,
  "11_association_group_summary" = association_group_summary,
  "12_association_pairwise" = association_pairwise,
  "13_top_nominal_associations" = top_nominal_associations,
  "14_endotype_cross_tables" = cross_tables,
  "15_blood_by_SRS_summary" = blood_by_SRS$summary,
  "16_blood_by_CTS_summary" = blood_by_CTS$summary,
  "17_urine_by_blood_SRS" = urine_by_blood_SRS$summary,
  "18_urine_by_blood_CTS" = urine_by_blood_CTS$summary,
  "19_urine_by_urine_CTS" = urine_by_urine_CTS$summary
)

main_xlsx <- file.path(table_dir, "127b_STRICT_biomarker_panels_vs_CTS_SRS_endotypes.xlsx")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

write.csv(
  association_summary,
  file.path(table_dir, "127b_STRICT_association_summary.csv"),
  row.names = FALSE
)

write.csv(
  blood_scores,
  file.path(table_dir, "127b_STRICT_blood_BP_scores_endotypes.csv"),
  row.names = FALSE
)

write.csv(
  urine_scores,
  file.path(table_dir, "127b_STRICT_urine_UP_scores_endotypes.csv"),
  row.names = FALSE
)

write.csv(
  top_nominal_associations,
  file.path(table_dir, "127b_STRICT_top_nominal_associations.csv"),
  row.names = FALSE
)

write.csv(
  coverage_check,
  file.path(table_dir, "127b_STRICT_coverage_check.csv"),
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

verification_file <- file.path(table_dir, "127b_STRICT_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

############################################################
# 15. Final console message
############################################################

cat("\nScript 127b completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "127b_STRICT_association_summary.csv")), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "127b_STRICT_blood_BP_scores_endotypes.csv")), "\n", sep = "")
cat("4) ", normalizePath(file.path(table_dir, "127b_STRICT_urine_UP_scores_endotypes.csv")), "\n", sep = "")
cat("5) ", normalizePath(file.path(text_dir, "127b_summary_RU.txt")), "\n", sep = "")
cat("6) ", normalizePath(file.path(text_dir, "127b_summary_EN.txt")), "\n", sep = "")
cat("7) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("8) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nStrict coverage:\n")
print(coverage_check)

cat("\nEndotype distributions:\n")
print(endotype_distributions)

cat("\nOpen first:\n")
cat("01_coverage_check\n")
cat("02_endotype_chosen_sources\n")
cat("06_endotype_distributions\n")
cat("08_blood_BP_scores_endotypes\n")
cat("09_urine_UP_scores_endotypes\n")
cat("10_association_summary\n")
cat("13_top_nominal_associations\n")
cat("14_endotype_cross_tables\n")
cat("127b_summary_EN_RU.txt\n")

cat("\nTop associations:\n")
print(
  top_nominal_associations %>%
    dplyr::select(
      dataset,
      framework,
      group_col,
      variable,
      n_samples,
      n_groups,
      group_sizes,
      test,
      p_value,
      p_value_global_BH,
      significance_flag,
      effect_summary
    ) %>%
    head(25)
)

cat("\nChosen strict endotype sources:\n")
print(endotype_chosen_sources)

cat("\nDone.\n")