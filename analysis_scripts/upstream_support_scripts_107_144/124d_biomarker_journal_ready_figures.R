############################################################
# Script 124d: Journal-ready biomarker figures
#
# Project: Sepsis_DESeq2
#
# Purpose:
#   Final journal-ready export of biomarker figures:
#
#   Benchmark:
#     SeptiCyte-like score: CEACAM4, LAMP1, PLAC8, PLA2G7
#
#   Study-specific candidate markers:
#     Blood: DCAF17
#     Urine:  AGMAT
#
# Improvements over 124c:
#   1) Remove empty groups from raw-expression x-axes:
#        Blood panel: BC and BP only
#        Urine panel:  UC and UP only
#   2) Add panel labels A/B/C
#   3) Export PNG, PDF, and TIFF 600 dpi
#   4) Create final main figure + standalone panels
############################################################

cat("Running Script 124d: journal-ready biomarker figures\n\n")

############################################################
# 0. Settings
############################################################

project_dir <- Sys.getenv("SEPSIS_PROJECT_DIR", unset = path.expand("~/Sepsis_DESeq2"))

if (!dir.exists(project_dir)) {
  stop("Project directory not found: ", project_dir)
}

setwd(project_dir)
cat("Project directory:", getwd(), "\n\n")

out_dir   <- file.path("results", "biomarker_publication_journal_ready_124d")
table_dir <- file.path(out_dir, "tables")
fig_dir   <- file.path(out_dir, "figures")
text_dir  <- file.path(out_dir, "text")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(text_dir, recursive = TRUE, showWarnings = FALSE)

run_date <- Sys.time()

input_workbook_124c <- file.path(
  "results",
  "biomarker_publication_polished_124c",
  "tables",
  "124c_polished_biomarker_figure_package_FIXED_ROC.xlsx"
)

input_workbook_124 <- file.path(
  "results",
  "biomarker_publication_package_124",
  "tables",
  "124_biomarker_publication_package.xlsx"
)

if (file.exists(input_workbook_124c)) {
  input_workbook <- input_workbook_124c
  input_source <- "124c"
} else if (file.exists(input_workbook_124)) {
  input_workbook <- input_workbook_124
  input_source <- "124"
} else {
  stop(
    "Neither Script 124c nor Script 124 workbook was found.\n",
    "Expected:\n",
    input_workbook_124c, "\n",
    input_workbook_124
  )
}

cat("Input workbook:\n")
cat(input_workbook, "\n\n")

# Journal export dimensions
main_width_in  <- 7.5
main_height_in <- 6.6

panel_a_width_in  <- 6.8
panel_a_height_in <- 4.4

panel_b_width_in  <- 5.5
panel_b_height_in <- 4.4

panel_c_width_in  <- 7.2
panel_c_height_in <- 4.6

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
load_or_stop("grid")

cat("Packages loaded successfully.\n\n")

############################################################
# 2. Helper functions
############################################################

safe_read_sheet <- function(file, sheet) {
  tryCatch(
    readxl::read_excel(file, sheet = sheet) %>% as.data.frame(),
    error = function(e) {
      warning("Could not read sheet: ", sheet, "\n", e$message)
      data.frame()
    }
  )
}

to_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

clean_gene_symbol <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  toupper(x)
}

safe_sheet_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[\\[\\]\\*\\?/\\\\:]", "_", x)
  substr(x, 1, 31)
}

format_p <- function(x) {
  x <- to_num(x)
  ifelse(
    is.na(x),
    "NA",
    ifelse(
      x < 0.001,
      format(x, scientific = TRUE, digits = 2),
      sprintf("%.3f", x)
    )
  )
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

save_plot_all <- function(plot, base_filename, width, height, dpi = 600) {
  png_file  <- file.path(fig_dir, paste0(base_filename, ".png"))
  pdf_file  <- file.path(fig_dir, paste0(base_filename, ".pdf"))
  tiff_file <- file.path(fig_dir, paste0(base_filename, ".tiff"))

  ggsave(
    filename = png_file,
    plot = plot,
    width = width,
    height = height,
    dpi = 300
  )

  ggsave(
    filename = pdf_file,
    plot = plot,
    width = width,
    height = height,
    device = cairo_pdf
  )

  ggsave(
    filename = tiff_file,
    plot = plot,
    width = width,
    height = height,
    dpi = dpi,
    compression = "lzw"
  )

  invisible(list(png = png_file, pdf = pdf_file, tiff = tiff_file))
}

save_combined_figure_all <- function(plot_a, plot_b, plot_c,
                                     base_filename,
                                     width = 7.5,
                                     height = 6.6,
                                     dpi = 600) {

  png_file  <- file.path(fig_dir, paste0(base_filename, ".png"))
  pdf_file  <- file.path(fig_dir, paste0(base_filename, ".pdf"))
  tiff_file <- file.path(fig_dir, paste0(base_filename, ".tiff"))

  draw_combined <- function() {
    grid::grid.newpage()

    layout <- grid::grid.layout(
      nrow = 2,
      ncol = 2,
      heights = grid::unit(c(0.40, 0.60), "npc"),
      widths  = grid::unit(c(0.52, 0.48), "npc")
    )

    grid::pushViewport(grid::viewport(layout = layout))

    print(
      plot_a,
      vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)
    )

    print(
      plot_b,
      vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 2)
    )

    print(
      plot_c,
      vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1:2)
    )

    grid::popViewport()
  }

  grDevices::png(
    filename = png_file,
    width = width,
    height = height,
    units = "in",
    res = 300
  )
  draw_combined()
  dev.off()

  grDevices::pdf(
    file = pdf_file,
    width = width,
    height = height,
    useDingbats = FALSE
  )
  draw_combined()
  dev.off()

  grDevices::tiff(
    filename = tiff_file,
    width = width,
    height = height,
    units = "in",
    res = dpi,
    compression = "lzw"
  )
  draw_combined()
  dev.off()

  invisible(list(png = png_file, pdf = pdf_file, tiff = tiff_file))
}

############################################################
# 3. Read input tables
############################################################

cat("Reading input tables...\n")

if (input_source == "124c") {
  final_evidence_table <- safe_read_sheet(input_workbook, "03_final_evidence_table")
  manuscript_table     <- safe_read_sheet(input_workbook, "02_polished_manuscript_table")
  raw_marker_data_in   <- safe_read_sheet(input_workbook, "06_raw_marker_plot_data")
} else {
  final_evidence_table <- safe_read_sheet(input_workbook, "01_final_evidence_table")
  manuscript_table     <- safe_read_sheet(input_workbook, "02_manuscript_table")
  raw_marker_data_in   <- safe_read_sheet(input_workbook, "07_candidate_raw_values")
}

if (nrow(final_evidence_table) == 0) {
  stop("Final evidence table could not be read.")
}

if (nrow(raw_marker_data_in) == 0) {
  stop("Candidate raw marker values could not be read.")
}

cat("Input source:", input_source, "\n")
cat("Final evidence rows:", nrow(final_evidence_table), "\n")
cat("Raw marker rows:", nrow(raw_marker_data_in), "\n\n")

############################################################
# 4. Clean tables
############################################################

numeric_cols_evidence <- c(
  "n_samples", "n_cases", "n_controls", "auc", "p_wilcox",
  "p_wilcox_BH", "loocv_frequency", "loocv_fraction"
)

for (cc in intersect(numeric_cols_evidence, colnames(final_evidence_table))) {
  final_evidence_table[[cc]] <- to_num(final_evidence_table[[cc]])
}

for (cc in intersect(numeric_cols_evidence, colnames(manuscript_table))) {
  manuscript_table[[cc]] <- to_num(manuscript_table[[cc]])
}

for (cc in c("raw_count", "log2_count", "rpm", "log2_rpm", "score_oriented")) {
  if (cc %in% colnames(raw_marker_data_in)) {
    raw_marker_data_in[[cc]] <- to_num(raw_marker_data_in[[cc]])
  }
}

final_evidence_table <- final_evidence_table %>%
  dplyr::mutate(
    marker_or_signature = as.character(marker_or_signature),
    dataset = as.character(dataset),
    biomarker_type = as.character(biomarker_type),
    marker_class = dplyr::case_when(
      biomarker_type == "External benchmark signature" ~ "Benchmark",
      TRUE ~ "Study-specific"
    ),
    display_label = dplyr::case_when(
      dataset == "Blood BP_vs_BC" & marker_or_signature == "SeptiCyte-like" ~ "Blood\nSeptiCyte-like",
      dataset == "Blood BP_vs_BC" & marker_or_signature == "DCAF17" ~ "Blood\nDCAF17",
      dataset == "Urine UP_vs_UC" & marker_or_signature == "SeptiCyte-like" ~ "Urine\nSeptiCyte-like",
      dataset == "Urine UP_vs_UC" & marker_or_signature == "AGMAT" ~ "Urine\nAGMAT",
      TRUE ~ marker_or_signature
    )
  )

label_order <- c(
  "Blood\nSeptiCyte-like",
  "Blood\nDCAF17",
  "Urine\nSeptiCyte-like",
  "Urine\nAGMAT"
)

final_evidence_table$display_label <- factor(
  final_evidence_table$display_label,
  levels = label_order
)

auc_plot_df <- final_evidence_table %>%
  dplyr::select(
    dataset,
    marker_or_signature,
    marker_class,
    display_label,
    auc,
    candidate_status
  ) %>%
  dplyr::arrange(display_label)

loocv_plot_df <- final_evidence_table %>%
  dplyr::filter(marker_class == "Study-specific") %>%
  dplyr::select(
    dataset,
    marker_or_signature,
    display_label,
    loocv_frequency,
    loocv_fraction,
    n_samples,
    candidate_status
  ) %>%
  dplyr::mutate(
    display_label = factor(display_label, levels = c("Blood\nDCAF17", "Urine\nAGMAT")),
    loocv_label = paste0(loocv_frequency, "/", n_samples)
  )

# Raw marker data with empty x-axis groups removed
raw_marker_data <- raw_marker_data_in %>%
  dplyr::mutate(
    gene = clean_gene_symbol(gene),
    dataset = as.character(dataset),
    group = as.character(group),
    panel = dplyr::case_when(
      dataset == "Blood BP_vs_BC" & gene == "DCAF17" ~ "Blood: DCAF17",
      dataset == "Urine UP_vs_UC" & gene == "AGMAT" ~ "Urine: AGMAT",
      TRUE ~ NA_character_
    ),
    group_plot = dplyr::case_when(
      panel == "Blood: DCAF17" & group %in% c("BC", "BP") ~ group,
      panel == "Urine: AGMAT" & group %in% c("UC", "UP") ~ group,
      TRUE ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(panel), !is.na(group_plot)) %>%
  dplyr::mutate(
    panel = factor(panel, levels = c("Blood: DCAF17", "Urine: AGMAT")),
    group_plot = factor(group_plot, levels = c("BC", "BP", "UC", "UP"))
  )

if (nrow(raw_marker_data) == 0) {
  stop("No raw marker data remained after filtering. Check input workbook.")
}

############################################################
# 5. Theme and colors
############################################################

theme_journal <- function(base_size = 8.5) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.8, hjust = 0),
      plot.subtitle = element_text(size = base_size, hjust = 0),
      plot.tag = element_text(face = "bold", size = base_size + 4),
      plot.tag.position = c(0.00, 1.02),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      strip.background = element_rect(fill = "grey90", color = "grey40"),
      strip.text = element_text(face = "bold", size = base_size),
      legend.title = element_blank(),
      legend.position = "top",
      legend.text = element_text(size = base_size),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.major.x = element_blank()
    )
}

fill_class <- c(
  "Benchmark" = "#E69F00",
  "Study-specific" = "#009E73"
)

fill_group <- c(
  "BC" = "#D55E00",
  "BP" = "#0072B2",
  "UC" = "#CC79A7",
  "UP" = "#009E73"
)

############################################################
# 6. Panel A: AUC comparison
############################################################

fig_a <- ggplot(
  auc_plot_df,
  aes(x = display_label, y = auc, fill = marker_class)
) +
  geom_col(width = 0.62, alpha = 0.94) +
  geom_hline(
    yintercept = 0.80,
    linetype = "dotted",
    linewidth = 0.35,
    color = "grey35"
  ) +
  geom_text(
    aes(label = sprintf("%.3f", auc)),
    vjust = -0.32,
    size = 3.0
  ) +
  scale_fill_manual(values = fill_class) +
  coord_cartesian(ylim = c(0, 1.08), clip = "off") +
  theme_journal(base_size = 8.5) +
  labs(
    tag = "A",
    title = "AUC comparison",
    subtitle = "Benchmark vs study-specific candidates",
    x = NULL,
    y = "AUC"
  ) +
  theme(
    plot.margin = margin(12, 8, 8, 10)
  )

save_plot_all(
  fig_a,
  "124d_Fig1A_AUC_comparison_journal_ready",
  width = panel_a_width_in,
  height = panel_a_height_in,
  dpi = tiff_dpi
)

############################################################
# 7. Panel B: LOOCV stability
############################################################

fig_b <- ggplot(
  loocv_plot_df,
  aes(x = display_label, y = loocv_fraction, fill = marker_or_signature)
) +
  geom_col(width = 0.58, alpha = 0.94) +
  geom_hline(
    yintercept = 0.75,
    linetype = "dotted",
    linewidth = 0.35,
    color = "grey35"
  ) +
  geom_text(
    aes(label = loocv_label),
    vjust = -0.32,
    size = 3.1
  ) +
  scale_fill_manual(
    values = c("DCAF17" = "#0072B2", "AGMAT" = "#009E73")
  ) +
  coord_cartesian(ylim = c(0, 1.08), clip = "off") +
  theme_journal(base_size = 8.5) +
  labs(
    tag = "B",
    title = "LOOCV stability",
    subtitle = "Gene-selection frequency",
    x = NULL,
    y = "Selection fraction"
  ) +
  theme(
    legend.position = "none",
    plot.margin = margin(12, 8, 8, 10)
  )

save_plot_all(
  fig_b,
  "124d_Fig1B_LOOCV_stability_journal_ready",
  width = panel_b_width_in,
  height = panel_b_height_in,
  dpi = tiff_dpi
)

############################################################
# 8. Panel C: raw expression, no empty groups
############################################################

fig_c <- ggplot(
  raw_marker_data,
  aes(x = group_plot, y = log2_rpm, fill = group_plot)
) +
  geom_boxplot(
    width = 0.52,
    outlier.shape = NA,
    alpha = 0.72,
    color = "grey20",
    linewidth = 0.35
  ) +
  geom_jitter(
    width = 0.10,
    size = 1.35,
    alpha = 0.88,
    color = "black"
  ) +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  scale_fill_manual(values = fill_group, drop = TRUE) +
  scale_x_discrete(drop = TRUE) +
  theme_journal(base_size = 8.5) +
  labs(
    tag = "C",
    title = "Raw expression direction",
    subtitle = "Study-specific markers are reduced in sepsis samples",
    x = NULL,
    y = "log2(RPM + 1)"
  ) +
  theme(
    plot.margin = margin(12, 8, 8, 10)
  )

save_plot_all(
  fig_c,
  "124d_Fig1C_raw_expression_no_empty_groups_journal_ready",
  width = panel_c_width_in,
  height = panel_c_height_in,
  dpi = tiff_dpi
)

############################################################
# 9. Combined main figure
############################################################

save_combined_figure_all(
  plot_a = fig_a,
  plot_b = fig_b,
  plot_c = fig_c,
  base_filename = "124d_MAIN_Figure_biomarker_summary_journal_ready",
  width = main_width_in,
  height = main_height_in,
  dpi = tiff_dpi
)

############################################################
# 10. Additional raw expression violin version
############################################################

fig_c_violin <- ggplot(
  raw_marker_data,
  aes(x = group_plot, y = log2_rpm, fill = group_plot)
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.42,
    color = "grey25",
    linewidth = 0.35
  ) +
  geom_boxplot(
    width = 0.16,
    outlier.shape = NA,
    alpha = 0.75,
    color = "grey20",
    linewidth = 0.35
  ) +
  geom_jitter(
    width = 0.08,
    size = 1.35,
    alpha = 0.85,
    color = "black"
  ) +
  facet_wrap(~ panel, scales = "free_x", ncol = 2) +
  scale_fill_manual(values = fill_group, drop = TRUE) +
  scale_x_discrete(drop = TRUE) +
  theme_journal(base_size = 8.5) +
  labs(
    title = "Candidate marker expression",
    subtitle = "Raw log2(RPM + 1), not oriented",
    x = NULL,
    y = "log2(RPM + 1)"
  ) +
  theme(
    plot.margin = margin(12, 8, 8, 10)
  )

save_plot_all(
  fig_c_violin,
  "124d_SuppFig_candidate_raw_expression_violin_no_empty_groups",
  width = panel_c_width_in,
  height = panel_c_height_in,
  dpi = tiff_dpi
)

############################################################
# 11. Captions
############################################################

caption_main_en <- paste0(
  "Figure X. Study-specific transcriptomic candidate biomarkers outperform a SeptiCyte-like benchmark in the discovery cohort. ",
  "(A) AUC comparison between the four-gene SeptiCyte-like benchmark score and study-specific candidate markers. ",
  "The SeptiCyte-like score showed moderate discrimination in blood and urine, whereas DCAF17 in blood and AGMAT in urine showed higher internal performance. ",
  "(B) Nested leave-one-out cross-validation (LOOCV) gene-selection stability of the study-specific candidates. ",
  "DCAF17 was selected in 35/45 LOOCV iterations and AGMAT in 27/28 iterations. ",
  "(C) Raw log2(RPM+1) expression of DCAF17 and AGMAT. ",
  "DCAF17 was lower in blood from sepsis patients compared with blood controls, and AGMAT was markedly lower in urine from sepsis patients compared with urine controls. ",
  "These markers should be considered exploratory candidates requiring independent validation."
)

caption_main_ru <- paste0(
  "Рисунок X. Собственные транскриптомные кандидатные биомаркеры превосходят SeptiCyte-like benchmark в discovery-когорте. ",
  "(A) Сравнение AUC между четырехгенным SeptiCyte-like benchmark score и собственными кандидатными маркерами. ",
  "SeptiCyte-like score показал умеренное разделение в крови и моче, тогда как DCAF17 в крови и AGMAT в моче показали более высокую внутреннюю эффективность. ",
  "(B) Устойчивость выбора кандидатных генов в nested leave-one-out cross-validation (LOOCV). ",
  "DCAF17 выбирался в 35/45 итераций LOOCV, AGMAT — в 27/28 итераций. ",
  "(C) Исходная log2(RPM+1) экспрессия DCAF17 и AGMAT. ",
  "DCAF17 был ниже в крови пациентов с сепсисом по сравнению с контролями крови, а AGMAT был резко ниже в моче пациентов с сепсисом по сравнению с контролями мочи. ",
  "Эти маркеры следует рассматривать как exploratory candidates, требующие независимой валидации."
)

writeLines(caption_main_en, file.path(text_dir, "124d_main_figure_caption_EN.txt"))
writeLines(caption_main_ru, file.path(text_dir, "124d_main_figure_caption_RU.txt"))
writeLines(
  paste(caption_main_en, "\n\n", caption_main_ru),
  file.path(text_dir, "124d_main_figure_caption_EN_RU.txt")
)

############################################################
# 12. Export workbook
############################################################

figure_index <- data.frame(
  figure_id = c(
    "Main Figure",
    "Panel A",
    "Panel B",
    "Panel C",
    "Supplementary raw violin"
  ),
  file_base = c(
    "124d_MAIN_Figure_biomarker_summary_journal_ready",
    "124d_Fig1A_AUC_comparison_journal_ready",
    "124d_Fig1B_LOOCV_stability_journal_ready",
    "124d_Fig1C_raw_expression_no_empty_groups_journal_ready",
    "124d_SuppFig_candidate_raw_expression_violin_no_empty_groups"
  ),
  formats = c(
    "png;pdf;tiff",
    "png;pdf;tiff",
    "png;pdf;tiff",
    "png;pdf;tiff",
    "png;pdf;tiff"
  ),
  recommended_use = c(
    "Main manuscript figure",
    "Standalone AUC panel",
    "Standalone LOOCV panel",
    "Standalone raw expression panel",
    "Supplementary raw expression violin"
  ),
  stringsAsFactors = FALSE
)

run_info <- data.frame(
  item = c(
    "run_date",
    "project_dir",
    "input_workbook",
    "input_source",
    "main_output_folder",
    "tiff_dpi",
    "main_figure_width_in",
    "main_figure_height_in",
    "main_recommended_figure"
  ),
  value = c(
    as.character(run_date),
    project_dir,
    input_workbook,
    input_source,
    out_dir,
    tiff_dpi,
    main_width_in,
    main_height_in,
    "124d_MAIN_Figure_biomarker_summary_journal_ready.png/pdf/tiff"
  ),
  stringsAsFactors = FALSE
)

sheets <- list(
  "00_run_info" = run_info,
  "01_figure_index" = figure_index,
  "02_final_evidence_table" = final_evidence_table,
  "03_manuscript_table" = manuscript_table,
  "04_auc_plot_data" = auc_plot_df,
  "05_loocv_plot_data" = loocv_plot_df,
  "06_raw_marker_data_no_empty" = raw_marker_data
)

main_xlsx <- file.path(table_dir, "124d_journal_ready_biomarker_figures.xlsx")

wb <- openxlsx::createWorkbook()

for (nm in names(sheets)) {
  cat("Writing sheet:", nm, "\n")
  write_sheet(wb, nm, sheets[[nm]])
}

openxlsx::saveWorkbook(wb, main_xlsx, overwrite = TRUE)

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

verification_file <- file.path(table_dir, "124d_export_verification_sheet_dimensions.csv")
write.csv(verification, verification_file, row.names = FALSE)

############################################################
# 14. Final console message
############################################################

cat("\nScript 124d completed successfully.\n")
cat("Main output folder:\n")
cat(normalizePath(out_dir), "\n\n")

cat("Main outputs:\n")
cat("1) ", normalizePath(main_xlsx), "\n", sep = "")
cat("2) ", normalizePath(file.path(text_dir, "124d_main_figure_caption_EN_RU.txt")), "\n", sep = "")
cat("3) Figures folder: ", normalizePath(fig_dir), "\n", sep = "")
cat("4) Verification CSV: ", normalizePath(verification_file), "\n", sep = "")

cat("\nJournal-ready main figure:\n")
cat("- 124d_MAIN_Figure_biomarker_summary_journal_ready.png\n")
cat("- 124d_MAIN_Figure_biomarker_summary_journal_ready.pdf\n")
cat("- 124d_MAIN_Figure_biomarker_summary_journal_ready.tiff\n")

cat("\nStandalone panels:\n")
cat("- 124d_Fig1A_AUC_comparison_journal_ready.png/pdf/tiff\n")
cat("- 124d_Fig1B_LOOCV_stability_journal_ready.png/pdf/tiff\n")
cat("- 124d_Fig1C_raw_expression_no_empty_groups_journal_ready.png/pdf/tiff\n")

cat("\nSupplementary:\n")
cat("- 124d_SuppFig_candidate_raw_expression_violin_no_empty_groups.png/pdf/tiff\n")

cat("\nOpen first:\n")
cat(file.path(fig_dir, "124d_MAIN_Figure_biomarker_summary_journal_ready.png"), "\n")
cat(file.path(text_dir, "124d_main_figure_caption_EN_RU.txt"), "\n")

cat("\nDone.\n")