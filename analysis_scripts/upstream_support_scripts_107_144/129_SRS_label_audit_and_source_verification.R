############################################################
# Script 129b: SRS label audit and source verification
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Audit all available SRS / SepstratifieR-related files and
#   identify which source gives the correct sample-level / patient-level
#   SRS labels for BP sepsis samples.
#
# Why:
#   Script 127b strict analysis found complete SRS coverage but an
#   unexpected distribution:
#     SRS1 = 0, SRS2 = 1, SRS3 = 34
#
#   Earlier project result was:
#     SRS1 = 28, SRS2 = 7, SRS3 = 0
#
# This script:
#   1. Scans SRS/SepstratifieR candidate files.
#   2. Detects possible SRS label columns.
#   3. Detects sample_id / patient_id mapping columns.
#   4. Computes BP coverage and SRS distribution.
#   5. Flags suspicious sources.
#   6. Recommends the most plausible SRS source.
#
############################################################

cat("Running Script 129b: SRS label audit and source verification\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

counts_file <- "data/counts_all.csv"

if (!file.exists(counts_file)) {
  stop("Counts file not found: ", counts_file)
}

out_dir   <- file.path("results", "SRS_label_audit_129b")
table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
text_dir  <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

run_date <- Sys.time()

# Expected earlier project result.
# This is not forced as truth, but used as a QC reference.
expected_prior_srs_distribution <- c(
  SRS1 = 28,
  SRS2 = 7,
  SRS3 = 0
)

# Minimum acceptable BP coverage for a plausible SRS source.
min_bp_coverage_fraction <- 0.70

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

cat("Packages loaded successfully.\n\n")

############################################################
# 2. Helper functions
############################################################

get_ext <- function(path) {
  tolower(tools::file_ext(path))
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
      if (is.infinite(n_max)) {
        read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
      } else {
        read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, nrows = n_max)
      }
    }, error = function(e) NULL)
  }

  if (ext %in% c("tsv", "txt")) {
    out <- tryCatch({
      if (is.infinite(n_max)) {
        read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
      } else {
        read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, nrows = n_max)
      }
    }, error = function(e) NULL)
  }

  if (is.null(out)) {
    return(NULL)
  }

  as.data.frame(out, check.names = FALSE, stringsAsFactors = FALSE)
}

detect_gene_column <- function(dat) {
  cn <- colnames(dat)

  possible <- c(
    "Gene", "gene", "genes", "Geneid", "gene_id",
    "gene_symbol", "symbol", "GeneSymbol", "Target.Name",
    "Target Name", "target", "Target", "Name", "name"
  )

  hit <- intersect(possible, cn)

  if (length(hit) > 0) {
    return(hit[1])
  }

  cn[1]
}

normalize_srs_label <- function(x, colname = "") {
  raw <- as.character(x)
  raw <- trimws(raw)
  raw_upper <- toupper(raw)
  col_lower <- tolower(as.character(colname))

  out <- rep(NA_character_, length(raw_upper))

  hit <- stringr::str_extract(raw_upper, "SRS\\s*[-_ ]?\\s*[123]")
  hit <- gsub("\\s+|[-_]", "", hit)
  out[!is.na(hit)] <- hit[!is.na(hit)]

  # Allow pure digits only when column name strongly suggests SRS.
  allow_digits <- stringr::str_detect(
    col_lower,
    "srs|sepstrat|sepsis_response|response_signature|endotype|subtype|class|label|prediction|assignment"
  )

  if (allow_digits) {
    digit <- stringr::str_extract(raw_upper, "^[123]$")
    idx <- is.na(out) & !is.na(digit)
    out[idx] <- paste0("SRS", digit[idx])
  }

  out
}

bad_stat_or_gene_col <- function(colname) {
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
        "q_value",
        "logfc",
        "log2fc",
        "foldchange",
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

good_srs_col_name <- function(colname) {
  x <- tolower(as.character(colname))

  !bad_stat_or_gene_col(x) &&
    stringr::str_detect(
      x,
      "srs|sepstrat|sepsis_response|response_signature|endotype|subtype|class|cluster|label|prediction|assignment"
    )
}

good_sample_col_name <- function(colname) {
  x <- tolower(as.character(colname))

  !bad_stat_or_gene_col(x) &&
    !stringr::str_detect(x, "srs|sepstrat|endotype|subtype|class|cluster|label|prediction|assignment") &&
    stringr::str_detect(
      x,
      "sample|sample_id|sampleid|sample.name|sample_name|library|barcode|file|name|id|проб|образ"
    )
}

good_patient_col_name <- function(colname) {
  x <- tolower(as.character(colname))

  !bad_stat_or_gene_col(x) &&
    !stringr::str_detect(x, "srs|sepstrat|endotype|subtype|class|cluster|label|prediction|assignment") &&
    stringr::str_detect(
      x,
      "patient|patient_id|patientid|subject|participant|case_id|caseid|donor|individual|person|id_patient|пациент|номер"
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

save_plot_all <- function(plot, base_filename, width, height, dpi = 300) {
  png_file <- file.path(fig_dir, paste0(base_filename, ".png"))
  pdf_file <- file.path(fig_dir, paste0(base_filename, ".pdf"))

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

  invisible(list(png = png_file, pdf = pdf_file))
}

distance_to_expected <- function(obs_named, expected_named) {
  all_names <- union(names(obs_named), names(expected_named))

  obs <- obs_named[all_names]
  exp <- expected_named[all_names]

  obs[is.na(obs)] <- 0
  exp[is.na(exp)] <- 0

  sqrt(sum((obs - exp)^2))
}

collapse_unique <- function(x) {
  ux <- unique(na.omit(as.character(x)))
  ux <- ux[ux != ""]

  if (length(ux) == 0) {
    return(NA_character_)
  }

  paste(ux, collapse = ";")
}

############################################################
# 3. Read count matrix and define expected BP samples
############################################################

cat("Reading counts file to define BP sample IDs...\n")

counts_raw <- safe_read_table(counts_file)

if (is.null(counts_raw)) {
  stop("Could not read counts file: ", counts_file)
}

gene_col <- detect_gene_column(counts_raw)

sample_cols <- setdiff(colnames(counts_raw), gene_col)
sample_cols <- standardize_sample_names(sample_cols)

sample_meta <- data.frame(
  sample_id = sample_cols,
  group = infer_sample_group(sample_cols),
  patient_id = infer_patient_id(sample_cols),
  stringsAsFactors = FALSE
) %>%
  dplyr::filter(!is.na(group))

bp_meta <- sample_meta %>%
  dplyr::filter(group == "BP") %>%
  dplyr::distinct(sample_id, patient_id, .keep_all = TRUE)

bp_sample_ids <- bp_meta$sample_id
bp_patient_ids <- unique(bp_meta$patient_id)
bp_patient_ids <- bp_patient_ids[!is.na(bp_patient_ids)]

expected_bp_n <- nrow(bp_meta)
min_bp_coverage_n <- ceiling(expected_bp_n * min_bp_coverage_fraction)

cat("BP samples detected:", expected_bp_n, "\n")
cat("Minimum acceptable BP coverage:", min_bp_coverage_n, "\n\n")

############################################################
# 4. Find candidate SRS-related files
############################################################

list_candidate_files <- function() {
  roots <- c("results", "data", "tables")
  roots <- roots[dir.exists(roots)]

  files <- unlist(lapply(roots, function(r) {
    list.files(r, recursive = TRUE, full.names = TRUE)
  }))

  files <- unique(files[file.exists(files)])

  files <- files[get_ext(files) %in% c("xlsx", "xls", "csv", "tsv", "txt")]

  lower <- tolower(files)

  keep <- stringr::str_detect(
    lower,
    "srs|sepstrat|sepsis_response|response_signature|forced|projection|custom_labeled|endotype|subtype|classification|assignment"
  )

  files[keep]
}

candidate_files <- list_candidate_files()

candidate_file_table <- data.frame(
  file = candidate_files,
  basename = basename(candidate_files),
  extension = get_ext(candidate_files),
  stringsAsFactors = FALSE
)

cat("Candidate files found:", nrow(candidate_file_table), "\n\n")

if (nrow(candidate_file_table) == 0) {
  stop("No candidate SRS/SepstratifieR files found.")
}

############################################################
# 5. Detect candidate columns in each table
############################################################

detect_srs_cols <- function(dat) {
  cn <- colnames(dat)

  out <- lapply(cn, function(cc) {
    vals <- dat[[cc]]
    labels <- normalize_srs_label(vals, cc)

    name_hit <- good_srs_col_name(cc)
    value_hit_n <- sum(!is.na(labels))
    unique_labels <- paste(sort(unique(na.omit(labels))), collapse = ";")

    if (!name_hit && value_hit_n == 0) {
      return(NULL)
    }

    data.frame(
      srs_col = cc,
      srs_name_hit = name_hit,
      srs_value_hit_n = value_hit_n,
      srs_unique_labels = unique_labels,
      stringsAsFactors = FALSE
    )
  })

  out <- out[!sapply(out, is.null)]

  if (length(out) == 0) {
    return(data.frame(
      srs_col = NA_character_,
      srs_name_hit = FALSE,
      srs_value_hit_n = 0,
      srs_unique_labels = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  dplyr::bind_rows(out) %>%
    dplyr::filter(!is.na(srs_col)) %>%
    dplyr::arrange(dplyr::desc(srs_value_hit_n), dplyr::desc(srs_name_hit))
}

detect_sample_cols <- function(dat) {
  cn <- colnames(dat)

  out <- lapply(cn, function(cc) {
    vals <- standardize_sample_names(dat[[cc]])

    match_rows <- sum(vals %in% bp_sample_ids, na.rm = TRUE)
    match_unique <- length(unique(vals[vals %in% bp_sample_ids]))

    name_hit <- good_sample_col_name(cc)

    if (!name_hit && match_unique == 0) {
      return(NULL)
    }

    data.frame(
      sample_col = cc,
      sample_name_hit = name_hit,
      sample_match_rows = match_rows,
      sample_match_unique = match_unique,
      stringsAsFactors = FALSE
    )
  })

  out <- out[!sapply(out, is.null)]

  if (length(out) == 0) {
    return(data.frame(
      sample_col = NA_character_,
      sample_name_hit = FALSE,
      sample_match_rows = 0,
      sample_match_unique = 0,
      stringsAsFactors = FALSE
    ))
  }

  dplyr::bind_rows(out) %>%
    dplyr::arrange(dplyr::desc(sample_match_unique), dplyr::desc(sample_match_rows), dplyr::desc(sample_name_hit))
}

detect_patient_cols <- function(dat) {
  cn <- colnames(dat)

  out <- lapply(cn, function(cc) {
    vals <- as.character(dat[[cc]])
    patient_vals <- stringr::str_extract(vals, "[0-9]+")

    match_rows <- sum(patient_vals %in% bp_patient_ids, na.rm = TRUE)
    match_unique <- length(unique(patient_vals[patient_vals %in% bp_patient_ids]))

    name_hit <- good_patient_col_name(cc)

    if (!name_hit && match_unique == 0) {
      return(NULL)
    }

    data.frame(
      patient_col = cc,
      patient_name_hit = name_hit,
      patient_match_rows = match_rows,
      patient_match_unique = match_unique,
      stringsAsFactors = FALSE
    )
  })

  out <- out[!sapply(out, is.null)]

  if (length(out) == 0) {
    return(data.frame(
      patient_col = NA_character_,
      patient_name_hit = FALSE,
      patient_match_rows = 0,
      patient_match_unique = 0,
      stringsAsFactors = FALSE
    ))
  }

  dplyr::bind_rows(out) %>%
    dplyr::arrange(dplyr::desc(patient_match_unique), dplyr::desc(patient_match_rows), dplyr::desc(patient_name_hit))
}

assign_srs_to_bp <- function(dat, srs_col, sample_col, patient_col) {
  labels <- normalize_srs_label(dat[[srs_col]], srs_col)

  source_df <- data.frame(
    source_row = seq_len(nrow(dat)),
    srs_label = labels,
    stringsAsFactors = FALSE
  )

  if (!is.na(sample_col) && sample_col %in% colnames(dat)) {
    source_df$sample_id <- standardize_sample_names(dat[[sample_col]])
  } else {
    source_df$sample_id <- NA_character_
  }

  if (!is.na(patient_col) && patient_col %in% colnames(dat)) {
    source_df$patient_id <- stringr::str_extract(as.character(dat[[patient_col]]), "[0-9]+")
  } else {
    source_df$patient_id <- NA_character_
  }

  if (all(is.na(source_df$patient_id)) && any(!is.na(source_df$sample_id))) {
    source_df$patient_id <- infer_patient_id(source_df$sample_id)
  }

  source_df <- source_df %>%
    dplyr::filter(!is.na(srs_label))

  # Sample-level assignment
  by_sample <- source_df %>%
    dplyr::filter(!is.na(sample_id), sample_id %in% bp_sample_ids) %>%
    dplyr::group_by(sample_id) %>%
    dplyr::summarise(
      srs_label_sample = collapse_unique(srs_label),
      n_source_rows_sample = dplyr::n(),
      .groups = "drop"
    )

  bp_by_sample <- bp_meta %>%
    dplyr::left_join(by_sample, by = "sample_id") %>%
    dplyr::mutate(
      srs_label = ifelse(
        !is.na(srs_label_sample) & !stringr::str_detect(srs_label_sample, ";"),
        srs_label_sample,
        NA_character_
      ),
      assignment_method = "sample_id"
    )

  sample_coverage <- sum(!is.na(bp_by_sample$srs_label))

  # Patient-level assignment
  by_patient <- source_df %>%
    dplyr::filter(!is.na(patient_id), patient_id %in% bp_patient_ids) %>%
    dplyr::group_by(patient_id) %>%
    dplyr::summarise(
      srs_label_patient = collapse_unique(srs_label),
      n_source_rows_patient = dplyr::n(),
      .groups = "drop"
    )

  bp_by_patient <- bp_meta %>%
    dplyr::left_join(by_patient, by = "patient_id") %>%
    dplyr::mutate(
      srs_label = ifelse(
        !is.na(srs_label_patient) & !stringr::str_detect(srs_label_patient, ";"),
        srs_label_patient,
        NA_character_
      ),
      assignment_method = "patient_id"
    )

  patient_coverage <- sum(!is.na(bp_by_patient$srs_label))

  if (sample_coverage >= patient_coverage) {
    out <- bp_by_sample %>%
      dplyr::select(sample_id, patient_id, group, srs_label, assignment_method)
  } else {
    out <- bp_by_patient %>%
      dplyr::select(sample_id, patient_id, group, srs_label, assignment_method)
  }

  out
}

scan_one_table <- function(file, sheet = NA_character_) {
  dat <- safe_read_table(file, sheet = sheet, n_max = Inf)

  if (is.null(dat) || nrow(dat) == 0 || ncol(dat) == 0) {
    return(data.frame())
  }

  srs_cols <- detect_srs_cols(dat)
  srs_cols <- srs_cols %>%
    dplyr::filter(!is.na(srs_col), srs_value_hit_n > 0)

  if (nrow(srs_cols) == 0) {
    return(data.frame())
  }

  sample_cols <- detect_sample_cols(dat)
  patient_cols <- detect_patient_cols(dat)

  if (nrow(sample_cols) == 0) {
    sample_cols <- data.frame(
      sample_col = NA_character_,
      sample_name_hit = FALSE,
      sample_match_rows = 0,
      sample_match_unique = 0,
      stringsAsFactors = FALSE
    )
  }

  if (nrow(patient_cols) == 0) {
    patient_cols <- data.frame(
      patient_col = NA_character_,
      patient_name_hit = FALSE,
      patient_match_rows = 0,
      patient_match_unique = 0,
      stringsAsFactors = FALSE
    )
  }

  combos <- tidyr::crossing(
    srs_col = srs_cols$srs_col,
    sample_col = sample_cols$sample_col,
    patient_col = patient_cols$patient_col
  )

  if (nrow(combos) == 0) {
    return(data.frame())
  }

  res <- lapply(seq_len(nrow(combos)), function(i) {
    srs_col_i <- combos$srs_col[i]
    sample_col_i <- combos$sample_col[i]
    patient_col_i <- combos$patient_col[i]

    assignment <- assign_srs_to_bp(
      dat = dat,
      srs_col = srs_col_i,
      sample_col = sample_col_i,
      patient_col = patient_col_i
    )

    obs_dist <- assignment %>%
      dplyr::filter(!is.na(srs_label)) %>%
      dplyr::count(srs_label, name = "n")

    obs_named <- setNames(obs_dist$n, obs_dist$srs_label)

    srs1_n <- ifelse("SRS1" %in% names(obs_named), obs_named[["SRS1"]], 0)
    srs2_n <- ifelse("SRS2" %in% names(obs_named), obs_named[["SRS2"]], 0)
    srs3_n <- ifelse("SRS3" %in% names(obs_named), obs_named[["SRS3"]], 0)

    assigned_n <- sum(!is.na(assignment$srs_label))
    coverage_fraction <- assigned_n / expected_bp_n

    dist_expected <- distance_to_expected(obs_named, expected_prior_srs_distribution)

    source_bonus <- 0
    source_penalty <- 0

    file_lower <- tolower(file)
    sheet_lower <- tolower(ifelse(is.na(sheet), "", sheet))

    if (stringr::str_detect(file_lower, "sepstrat|srs")) {
      source_bonus <- source_bonus + 200
    }

    if (stringr::str_detect(file_lower, "results/sepstratifier|results\\\\sepstratifier")) {
      source_bonus <- source_bonus + 300
    }

    if (stringr::str_detect(sheet_lower, "assignment|sample|metadata|srs|full_plot|plot_data")) {
      source_bonus <- source_bonus + 50
    }

    if (stringr::str_detect(file_lower, "biomarker_panels_vs|cts_focused|publication|figure|candidate_marker|final_qpcr")) {
      source_penalty <- source_penalty + 500
    }

    if (stringr::str_detect(file_lower, "forced")) {
      source_penalty <- source_penalty + 150
    }

    diversity_n <- sum(c(srs1_n, srs2_n, srs3_n) > 0)

    expected_similarity_score <- max(0, 1000 - 40 * dist_expected)

    score <- assigned_n * 1000 +
      diversity_n * 100 +
      expected_similarity_score +
      source_bonus -
      source_penalty

    flag <- dplyr::case_when(
      assigned_n < min_bp_coverage_n ~ "low_BP_coverage",
      srs1_n == 0 && srs3_n > 0.80 * assigned_n ~ "suspect_SRS_mapping_or_forced_projection",
      dist_expected <= 3 ~ "matches_prior_project_distribution",
      dist_expected <= 8 ~ "close_to_prior_project_distribution",
      TRUE ~ "coverage_ok_but_distribution_differs_from_prior"
    )

    data.frame(
      file = file,
      sheet = ifelse(is.na(sheet), NA_character_, sheet),
      n_rows = nrow(dat),
      n_cols = ncol(dat),
      srs_col = srs_col_i,
      sample_col = sample_col_i,
      patient_col = patient_col_i,
      assigned_BP_n = assigned_n,
      expected_BP_n = expected_bp_n,
      coverage_fraction = coverage_fraction,
      SRS1_n = as.integer(srs1_n),
      SRS2_n = as.integer(srs2_n),
      SRS3_n = as.integer(srs3_n),
      distribution_text = paste0(
        "SRS1=", srs1_n,
        ";SRS2=", srs2_n,
        ";SRS3=", srs3_n
      ),
      distance_to_prior_expected = dist_expected,
      diversity_n = diversity_n,
      qc_flag = flag,
      score = score,
      stringsAsFactors = FALSE
    )
  })

  dplyr::bind_rows(res)
}

############################################################
# 6. Scan candidate files
############################################################

cat("Scanning candidate SRS files...\n")

all_candidates_list <- list()

for (idx in seq_len(nrow(candidate_file_table))) {
  f <- candidate_file_table$file[idx]
  ext <- get_ext(f)

  cat("Scanning", idx, "/", nrow(candidate_file_table), ":", f, "\n")

  sheets <- NA_character_

  if (ext %in% c("xlsx", "xls")) {
    sheets <- tryCatch(readxl::excel_sheets(f), error = function(e) NA_character_)
  }

  for (sh in sheets) {
    diag <- tryCatch(
      scan_one_table(f, sheet = sh),
      error = function(e) {
        data.frame(
          file = f,
          sheet = ifelse(is.na(sh), NA_character_, sh),
          error = as.character(e),
          stringsAsFactors = FALSE
        )
      }
    )

    if (nrow(diag) > 0) {
      all_candidates_list[[length(all_candidates_list) + 1]] <- diag
    }
  }
}

if (length(all_candidates_list) == 0) {
  all_candidates <- data.frame(
    note = "No valid SRS assignment candidate tables detected.",
    stringsAsFactors = FALSE
  )
} else {
  all_candidates <- dplyr::bind_rows(all_candidates_list)
}

if ("assigned_BP_n" %in% colnames(all_candidates)) {
  all_candidates <- all_candidates %>%
    dplyr::arrange(
      dplyr::desc(assigned_BP_n >= min_bp_coverage_n),
      dplyr::desc(qc_flag == "matches_prior_project_distribution"),
      dplyr::desc(score),
      distance_to_prior_expected
    ) %>%
    dplyr::mutate(candidate_rank = dplyr::row_number()) %>%
    dplyr::relocate(candidate_rank)
}

cat("\nCandidate scan completed.\n")
cat("Candidate rows:", nrow(all_candidates), "\n\n")

############################################################
# 7. Build recommendation table
############################################################

if ("assigned_BP_n" %in% colnames(all_candidates)) {
  passing_candidates <- all_candidates %>%
    dplyr::filter(assigned_BP_n >= min_bp_coverage_n)

  prior_match_candidates <- passing_candidates %>%
    dplyr::filter(qc_flag %in% c(
      "matches_prior_project_distribution",
      "close_to_prior_project_distribution"
    ))

  if (nrow(prior_match_candidates) > 0) {
    recommended <- prior_match_candidates %>%
      dplyr::arrange(distance_to_prior_expected, dplyr::desc(score)) %>%
      dplyr::slice(1)

    recommendation_status <- "recommended_candidate_matches_or_close_to_prior_project_distribution"

  } else if (nrow(passing_candidates) > 0) {
    recommended <- passing_candidates %>%
      dplyr::arrange(dplyr::desc(score), distance_to_prior_expected) %>%
      dplyr::slice(1)

    recommendation_status <- "recommended_by_coverage_but_distribution_requires_manual_review"

  } else {
    recommended <- all_candidates %>%
      dplyr::arrange(dplyr::desc(score)) %>%
      dplyr::slice(1)

    recommendation_status <- "no_candidate_passed_coverage_manual_review_required"
  }

  recommendation_table <- recommended %>%
    dplyr::mutate(
      recommendation_status = recommendation_status,
      recommended_manual_file = file,
      recommended_manual_sheet = sheet,
      recommended_srs_label_col = srs_col,
      recommended_sample_col = sample_col,
      recommended_patient_col = patient_col
    ) %>%
    dplyr::select(
      recommendation_status,
      candidate_rank,
      qc_flag,
      file,
      sheet,
      srs_col,
      sample_col,
      patient_col,
      assigned_BP_n,
      expected_BP_n,
      coverage_fraction,
      SRS1_n,
      SRS2_n,
      SRS3_n,
      distribution_text,
      distance_to_prior_expected,
      score,
      recommended_manual_file,
      recommended_manual_sheet,
      recommended_srs_label_col,
      recommended_sample_col,
      recommended_patient_col,
      dplyr::everything()
    )

} else {
  recommendation_table <- data.frame(
    recommendation_status = "no_valid_candidates_detected",
    recommendation = "Check whether SRS assignment files exist in results/sepstratifier or provide manual file path.",
    stringsAsFactors = FALSE
  )
}

cat("Recommendation:\n")
print(recommendation_table)
cat("\n")

############################################################
# 8. Extract assignment for recommended source
############################################################

recommended_assignment <- data.frame()

if ("file" %in% colnames(recommendation_table) &&
    nrow(recommendation_table) > 0 &&
    file.exists(recommendation_table$file[1])) {

  rec_file <- recommendation_table$file[1]
  rec_sheet <- recommendation_table$sheet[1]
  rec_srs_col <- recommendation_table$srs_col[1]
  rec_sample_col <- recommendation_table$sample_col[1]
  rec_patient_col <- recommendation_table$patient_col[1]

  rec_dat <- safe_read_table(rec_file, sheet = rec_sheet, n_max = Inf)

  if (!is.null(rec_dat) &&
      rec_srs_col %in% colnames(rec_dat)) {

    recommended_assignment <- assign_srs_to_bp(
      dat = rec_dat,
      srs_col = rec_srs_col,
      sample_col = rec_sample_col,
      patient_col = rec_patient_col
    ) %>%
      dplyr::mutate(
        source_file = rec_file,
        source_sheet = rec_sheet,
        source_srs_col = rec_srs_col,
        source_sample_col = rec_sample_col,
        source_patient_col = rec_patient_col
      )
  }
}

recommended_distribution <- recommended_assignment %>%
  dplyr::count(srs_label, name = "n") %>%
  dplyr::mutate(
    fraction = n / sum(n, na.rm = TRUE)
  )

############################################################
# 9. Compare top candidates pairwise
############################################################

top_candidate_assignments <- list()

if ("assigned_BP_n" %in% colnames(all_candidates)) {
  top_candidates <- all_candidates %>%
    dplyr::filter(assigned_BP_n >= min_bp_coverage_n) %>%
    dplyr::arrange(candidate_rank) %>%
    dplyr::slice_head(n = 10)

  if (nrow(top_candidates) > 0) {
    for (i in seq_len(nrow(top_candidates))) {
      cand <- top_candidates[i, ]
      dat_i <- safe_read_table(cand$file, sheet = cand$sheet, n_max = Inf)

      if (is.null(dat_i)) {
        next
      }

      if (!(cand$srs_col %in% colnames(dat_i))) {
        next
      }

      ass_i <- assign_srs_to_bp(
        dat = dat_i,
        srs_col = cand$srs_col,
        sample_col = cand$sample_col,
        patient_col = cand$patient_col
      ) %>%
        dplyr::mutate(candidate_rank = cand$candidate_rank)

      top_candidate_assignments[[as.character(cand$candidate_rank)]] <- ass_i
    }
  }
}

pairwise_candidate_agreement <- data.frame()

if (length(top_candidate_assignments) >= 2) {
  ranks <- names(top_candidate_assignments)
  pairs <- utils::combn(ranks, 2, simplify = FALSE)

  pairwise_candidate_agreement <- dplyr::bind_rows(lapply(pairs, function(pr) {
    a <- top_candidate_assignments[[pr[1]]] %>%
      dplyr::select(sample_id, srs_a = srs_label)

    b <- top_candidate_assignments[[pr[2]]] %>%
      dplyr::select(sample_id, srs_b = srs_label)

    joined <- a %>%
      dplyr::left_join(b, by = "sample_id") %>%
      dplyr::filter(!is.na(srs_a), !is.na(srs_b))

    data.frame(
      candidate_rank_a = pr[1],
      candidate_rank_b = pr[2],
      n_compared = nrow(joined),
      n_same = sum(joined$srs_a == joined$srs_b, na.rm = TRUE),
      agreement_fraction = ifelse(nrow(joined) > 0, mean(joined$srs_a == joined$srs_b, na.rm = TRUE), NA_real_),
      stringsAsFactors = FALSE
    )
  }))
}

top_candidate_assignments_long <- if (length(top_candidate_assignments) > 0) {
  dplyr::bind_rows(top_candidate_assignments)
} else {
  data.frame()
}

############################################################
# 10. Figures
############################################################

cat("Creating QC figures...\n")

if (nrow(recommended_distribution) > 0) {
  fig_rec_dist <- recommended_distribution %>%
    dplyr::filter(!is.na(srs_label)) %>%
    ggplot(aes(x = srs_label, y = n, fill = srs_label)) +
    geom_col(width = 0.65, alpha = 0.85) +
    geom_text(aes(label = n), vjust = -0.4, size = 4) +
    theme_clean(base_size = 12) +
    labs(
      title = "Recommended SRS source: BP distribution",
      subtitle = paste0("Expected prior reference: SRS1=28, SRS2=7, SRS3=0"),
      x = NULL,
      y = "Number of BP samples",
      fill = "SRS"
    )

  save_plot_all(
    fig_rec_dist,
    "129b_recommended_SRS_distribution",
    width = 6.5,
    height = 4.8,
    dpi = 300
  )
}

if ("assigned_BP_n" %in% colnames(all_candidates)) {
  plot_candidates <- all_candidates %>%
    dplyr::filter(assigned_BP_n > 0) %>%
    dplyr::slice_head(n = 25) %>%
    dplyr::mutate(
      candidate_label = paste0(
        "#", candidate_rank,
        " | ",
        basename(file),
        " | ",
        ifelse(is.na(sheet), "NA", sheet)
      ),
      candidate_label = factor(candidate_label, levels = rev(candidate_label))
    )

  if (nrow(plot_candidates) > 0) {
    fig_cov <- ggplot(plot_candidates, aes(x = assigned_BP_n, y = candidate_label, fill = qc_flag)) +
      geom_col(width = 0.70, alpha = 0.85) +
      geom_vline(xintercept = min_bp_coverage_n, linetype = "dashed", color = "grey35") +
      theme_clean(base_size = 9) +
      labs(
        title = "Top SRS candidate sources by BP coverage",
        subtitle = "Dashed line indicates minimum acceptable BP coverage",
        x = "Assigned BP samples",
        y = NULL,
        fill = "QC flag"
      )

    save_plot_all(
      fig_cov,
      "129b_top_SRS_candidate_coverage",
      width = 10,
      height = 7,
      dpi = 300
    )
  }
}

############################################################
# 11. Text summaries
############################################################

rec_text <- if (nrow(recommendation_table) > 0 && "file" %in% colnames(recommendation_table)) {
  paste0(
    "Recommended SRS source:\n",
    "- file: ", recommendation_table$file[1], "\n",
    "- sheet: ", recommendation_table$sheet[1], "\n",
    "- SRS column: ", recommendation_table$srs_col[1], "\n",
    "- sample column: ", recommendation_table$sample_col[1], "\n",
    "- patient column: ", recommendation_table$patient_col[1], "\n",
    "- assigned BP n: ", recommendation_table$assigned_BP_n[1], "/", recommendation_table$expected_BP_n[1], "\n",
    "- distribution: ", recommendation_table$distribution_text[1], "\n",
    "- QC flag: ", recommendation_table$qc_flag[1], "\n",
    "- recommendation status: ", recommendation_table$recommendation_status[1], "\n"
  )
} else {
  "No recommended SRS source could be selected."
}

summary_en <- paste0(
  "Script 129b completed successfully.\n\n",
  "Purpose:\n",
  "The script audited all detectable SRS / SepstratifieR-related files and compared their BP sample coverage and SRS label distributions.\n\n",
  rec_text,
  "\nInterpretation:\n",
  "A valid final SRS source should have high BP sample coverage and should not rely on gene-level/statistical columns. ",
  "Sources producing SRS1=0 with almost all samples assigned to SRS3 are flagged as suspicious if they differ from the earlier project-level SepstratifieR result.\n\n",
  "Next step:\n",
  "Use the recommended source variables as manual overrides in the downstream SRS-aware analysis if the recommendation matches the expected biological/technical result."
)

summary_ru <- paste0(
  "Script 129b completed successfully.\n\n",
  "Цель:\n",
  "Скрипт проверил все найденные SRS / SepstratifieR-related files и сравнил покрытие BP samples и распределение SRS labels.\n\n",
  rec_text,
  "\nИнтерпретация:\n",
  "Корректный финальный SRS source должен иметь высокое покрытие BP samples и не должен использовать gene-level/statistical columns. ",
  "Источники, которые дают SRS1=0 и почти все образцы как SRS3, помечаются как подозрительные, если это не совпадает с прежним проектным результатом SepstratifieR.\n\n",
  "Следующий шаг:\n",
  "Использовать recommended source variables как manual overrides в downstream SRS-aware analysis, если рекомендация совпадает с ожидаемым техническим/биологическим результатом."
)

writeLines(summary_en, file.path(text_dir, "129b_SRS_audit_summary_EN.txt"))
writeLines(summary_ru, file.path(text_dir, "129b_SRS_audit_summary_RU.txt"))
writeLines(
  paste(summary_en, "\n\n", summary_ru),
  file.path(text_dir, "129b_SRS_audit_summary_EN_RU.txt")
)

############################################################
# 12. Export workbook and CSV files
############################################################

cat("Exporting workbook and CSV files...\n")

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "counts_file",
    "output_folder",
    "expected_BP_n",
    "min_BP_coverage_n",
    "expected_prior_SRS1",
    "expected_prior_SRS2",
    "expected_prior_SRS3"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    counts_file,
    out_dir,
    as.character(expected_bp_n),
    as.character(min_bp_coverage_n),
    as.character(expected_prior_srs_distribution[["SRS1"]]),
    as.character(expected_prior_srs_distribution[["SRS2"]]),
    as.character(expected_prior_srs_distribution[["SRS3"]])
  ),
  stringsAsFactors = FALSE
)

manual_override_template <- if (nrow(recommendation_table) > 0 && "file" %in% colnames(recommendation_table)) {
  data.frame(
    variable = c(
      "srs_file_manual",
      "srs_sheet_manual",
      "srs_label_col_manual",
      "srs_sample_col_manual",
      "srs_patient_col_manual"
    ),
    value = c(
      recommendation_table$file[1],
      recommendation_table$sheet[1],
      recommendation_table$srs_col[1],
      recommendation_table$sample_col[1],
      recommendation_table$patient_col[1]
    ),
    stringsAsFactors = FALSE
  )
} else {
  data.frame(
    variable = c(
      "srs_file_manual",
      "srs_sheet_manual",
      "srs_label_col_manual",
      "srs_sample_col_manual",
      "srs_patient_col_manual"
    ),
    value = NA_character_,
    stringsAsFactors = FALSE
  )
}

sheets <- list(
  "00_run_info" = run_info,
  "01_recommendation" = recommendation_table,
  "02_manual_override_template" = manual_override_template,
  "03_all_candidate_sources" = all_candidates,
  "04_recommended_assignment" = recommended_assignment,
  "05_recommended_distribution" = recommended_distribution,
  "06_top_candidate_assignments" = top_candidate_assignments_long,
  "07_pairwise_candidate_agreement" = pairwise_candidate_agreement,
  "08_candidate_files_scanned" = candidate_file_table,
  "09_BP_sample_reference" = bp_meta
)

main_xlsx <- file.path(table_dir, "129b_SRS_label_audit_and_source_verification.xlsx")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

write.csv(
  recommendation_table,
  file.path(table_dir, "129b_SRS_recommendation.csv"),
  row.names = FALSE
)

write.csv(
  all_candidates,
  file.path(table_dir, "129b_all_SRS_candidate_sources.csv"),
  row.names = FALSE
)

write.csv(
  recommended_assignment,
  file.path(table_dir, "129b_recommended_SRS_assignment_BP.csv"),
  row.names = FALSE
)

write.csv(
  recommended_distribution,
  file.path(table_dir, "129b_recommended_SRS_distribution.csv"),
  row.names = FALSE
)

write.csv(
  manual_override_template,
  file.path(table_dir, "129b_manual_override_template.csv"),
  row.names = FALSE
)

############################################################
# 13. Verification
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

verification_file <- file.path(table_dir, "129b_export_verification_sheet_dimensions.csv")

write.csv(
  verification,
  verification_file,
  row.names = FALSE
)

############################################################
# 14. Final console message
############################################################

cat("\nScript 129b completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(table_dir, "129b_SRS_recommendation.csv")), "\n", sep = "")
cat("3) ", normalizePath(file.path(table_dir, "129b_all_SRS_candidate_sources.csv")), "\n", sep = "")
cat("4) ", normalizePath(file.path(table_dir, "129b_recommended_SRS_assignment_BP.csv")), "\n", sep = "")
cat("5) ", normalizePath(file.path(text_dir, "129b_SRS_audit_summary_RU.txt")), "\n", sep = "")
cat("6) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("7) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nOpen first:\n")
cat("01_recommendation\n")
cat("02_manual_override_template\n")
cat("03_all_candidate_sources\n")
cat("04_recommended_assignment\n")
cat("05_recommended_distribution\n")
cat("129b_SRS_audit_summary_EN_RU.txt\n\n")

cat("Recommendation preview:\n")
print(recommendation_table)

cat("\nManual override template:\n")
print(manual_override_template)

cat("\nRecommended distribution:\n")
print(recommended_distribution)

cat("\nDone.\n")