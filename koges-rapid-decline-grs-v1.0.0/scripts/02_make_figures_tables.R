###############################################################################
# 02_make_figures_tables.R
#
# Project:
#   KoGES rapid FEV1 decline-derived GRS study
#
# Purpose:
#   Generate all report-ready figures and tables from the full-sample
#   rapid FEV1 decline pipeline outputs.
#
# Important:
#   This script is NOT a validation script.
#   This script is NOT primarily a GWAS rerun script.
#   This script is a figure/table output generator.
#
# Expected upstream output root:
#   /path/to/project/
#   koges-rapid-decline-grs/results/koges_rapid_decline_v1_0_0
#
# Expected upstream files:
#   01_explicit_phenotype/phenotype_main_explicit_AS01_AS07.tsv
#   01_explicit_phenotype/spirometry_long_explicit_AS01_AS07.tsv
#   01_explicit_phenotype/phenotype_summary_explicit_AS01_AS07.tsv
#   02_gwas/gwas_full_add_clean.tsv
#   02_gwas/gwas_summary.tsv
#   03_clumping/full_clump_diagnostics.tsv
#   04_weights/weights_main_62SNP_fullsample.tsv
#   04_weights/weights_compact_top5_fullsample.tsv
#   05_scores/score_summary.tsv
#   06_analysis_dataset/analysis_dataset_fullsample_with_62SNP_GRS.tsv
#   06_analysis_dataset/analysis_dataset_summary.tsv
#   07_association_results/rapid_decline_logistic_association_results.tsv
#   07_association_results/incident_airflow70_cox_association_results.tsv
#   08_ROC_AUC/ROC_AUC_results_full.tsv
#   08_ROC_AUC/ROC_AUC_table_for_reporting.tsv
#   08_ROC_AUC/ROC_AUC_DeLong_comparisons.tsv
#   08_ROC_AUC/ROC_curve_coordinates.tsv
#
# Figure/table outputs:
#   - Table 1. Baseline characteristics by rapid decline status
#   - Table 2. GRS construction and top SNPs
#   - Table 3. Rapid FEV1 decline logistic association results
#   - Table 4. Incident airflow limitation Cox association results
#   - Table 5. ROC/AUC and DeLong test results
#   - Figure 1. Study design and analysis flow
#   - Figure 2. Rapid decline definition and slope distribution
#   - Figure 3. GWAS Manhattan and QQ plots
#   - Figure 4. SNP selection and GRS construction flowchart
#   - Figure 5. Incident airflow limitation and joint GRS-smoking risk
#   - Figure 6. ROC curves for rapid FEV1 decline prediction
#   - Supplementary tables and figures
###############################################################################


###############################################################################
# 00. Clean environment and load packages
###############################################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

required_packages <- c("data.table", "ggplot2", "survival", "grid")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop("Install required packages first: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(survival)
  library(grid)
})

data.table::setDTthreads(0L)

xlsx_available <- requireNamespace("openxlsx", quietly = TRUE)
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf


###############################################################################
# 01. User settings
###############################################################################

PROJECT_ROOT <- Sys.getenv("KOGES_PROJECT_ROOT", unset = getwd())
PROJECT_ROOT <- normalizePath(PROJECT_ROOT, winslash = "/", mustWork = FALSE)
setwd(PROJECT_ROOT)
WD <- PROJECT_ROOT

UPSTREAM_ROOT <- Sys.getenv("KOGES_OUTPUT_DIR", unset = file.path(PROJECT_ROOT, "results", "koges_rapid_decline_v1_0_0"))
UPSTREAM_ROOT <- normalizePath(UPSTREAM_ROOT, winslash = "/", mustWork = FALSE)

OUT_ROOT <- Sys.getenv("KOGES_FIGURE_TABLE_OUTPUT_DIR", unset = file.path(UPSTREAM_ROOT, "Figures_Tables"))
OUT_ROOT <- normalizePath(OUT_ROOT, winslash = "/", mustWork = FALSE)

DIR_INPUT <- file.path(OUT_ROOT, "00_input_check")
DIR_TABLE <- file.path(OUT_ROOT, "Tables")
DIR_FIG <- file.path(OUT_ROOT, "Figures")
DIR_SUPP <- file.path(OUT_ROOT, "Supplementary")
DIR_VALUES <- file.path(OUT_ROOT, "Figure_Source_Data")
DIR_EXCEL <- file.path(OUT_ROOT, "Excel_Workbook")

for (dd in c(OUT_ROOT, DIR_INPUT, DIR_TABLE, DIR_FIG, DIR_SUPP, DIR_VALUES, DIR_EXCEL)) {
  dir.create(dd, showWarnings = FALSE, recursive = TRUE)
}

FIGURE_DPI <- 1200

# Conservative color palette for publication figures
COL_LOW <- "#1B9E77"
COL_MID <- "#377EB8"
COL_HIGH <- "#D95F02"

MODEL_COLORS <- c(
  "Model 1" = "#4D4D4D",
  "Model 2" = "#0072B2",
  "Model 3" = "#D55E00",
  "Model 4" = "#009E73"
)

RAPID_DECLINE_THRESHOLD_ML_PER_YEAR <- -60


###############################################################################
# 02. Helper functions
###############################################################################

logmsg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n", sep = "")
}

safe_num <- function(x) suppressWarnings(as.numeric(x))
safe_int <- function(x) suppressWarnings(as.integer(x))

fmt_n <- function(x) {
  format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

fmt_p <- function(p) {
  fifelse(
    is.na(p),
    "",
    fifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
}

fmt_p_dash <- function(p) {
  fifelse(
    is.na(p),
    "\u2014",
    fifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
  )
}

fmt_mean_sd <- function(x, digits = 2) {
  x <- safe_num(x)
  sprintf(
    paste0("%.", digits, "f \u00b1 %.", digits, "f"),
    mean(x, na.rm = TRUE),
    sd(x, na.rm = TRUE)
  )
}

fmt_median_iqr <- function(x, digits = 2) {
  x <- safe_num(x)
  qs <- quantile(x, probs = c(0.25, 0.50, 0.75), na.rm = TRUE, type = 7)
  sprintf(
    paste0("%.", digits, "f [%.", digits, "f-%.", digits, "f]"),
    qs[2], qs[1], qs[3]
  )
}

fmt_count_pct <- function(n, d, digits = 1) {
  if (is.na(d) || d == 0) return("")
  sprintf(paste0("%d (%.", digits, "f%%)"), n, 100 * n / d)
}

safe_t_test_p <- function(x, g) {
  tryCatch(
    t.test(x ~ g)$p.value,
    error = function(e) NA_real_
  )
}

safe_chisq_or_fisher_p <- function(x, g) {
  tab <- table(g, x, useNA = "no")
  if (nrow(tab) < 2 || ncol(tab) < 2) return(NA_real_)
  expected <- suppressWarnings(chisq.test(tab, correct = FALSE)$expected)
  tryCatch(
    if (any(expected < 5)) fisher.test(tab)$p.value else suppressWarnings(chisq.test(tab, correct = FALSE)$p.value),
    error = function(e) NA_real_
  )
}

check_file <- function(path) {
  file.exists(path)
}

read_required <- function(path, label) {
  if (!file.exists(path)) {
    stop("Required input missing for ", label, ": ", path)
  }
  fread(path, sep = "\t", showProgress = FALSE)
}

get_metric <- function(dt, metric_name, default = NA_real_) {
  if (!all(c("metric", "value") %in% names(dt))) return(default)
  x <- dt[metric == metric_name, value]
  if (length(x) == 0) return(default)
  suppressWarnings(as.numeric(x[1]))
}

save_plot_both <- function(plot_object, base_file, width, height) {
  ggsave(
    paste0(base_file, ".pdf"),
    plot_object,
    width = width,
    height = height,
    units = "in",
    device = pdf_device,
    bg = "white"
  )
  ggsave(
    paste0(base_file, ".png"),
    plot_object,
    width = width,
    height = height,
    units = "in",
    dpi = FIGURE_DPI,
    bg = "white"
  )
}

add_excel_sheet <- function(workbook, sheet_name, data_object) {
  sheet_name <- substr(sheet_name, 1, 31)
  openxlsx::addWorksheet(workbook, sheet_name)
  openxlsx::writeData(workbook, sheet_name, data_object)
}


###############################################################################
# 03. Define and check input files
###############################################################################

file_map <- data.table(
  label = c(
    "phenotype_main",
    "spirometry_long",
    "phenotype_summary",
    "gwas_data",
    "gwas_summary",
    "clump_diagnostics",
    "weights_main",
    "weights_compact",
    "score_summary",
    "analysis_dataset",
    "analysis_dataset_summary",
    "rapid_results",
    "cox_results",
    "roc_auc_full",
    "roc_auc_reporting",
    "roc_delong",
    "roc_coordinates"
  ),
  file = c(
    file.path(UPSTREAM_ROOT, "01_explicit_phenotype", "phenotype_main_explicit_AS01_AS07.tsv"),
    file.path(UPSTREAM_ROOT, "01_explicit_phenotype", "spirometry_long_explicit_AS01_AS07.tsv"),
    file.path(UPSTREAM_ROOT, "01_explicit_phenotype", "phenotype_summary_explicit_AS01_AS07.tsv"),
    file.path(UPSTREAM_ROOT, "02_gwas", "gwas_full_add_clean.tsv"),
    file.path(UPSTREAM_ROOT, "02_gwas", "gwas_summary.tsv"),
    file.path(UPSTREAM_ROOT, "03_clumping", "full_clump_diagnostics.tsv"),
    file.path(UPSTREAM_ROOT, "04_weights", "weights_main_62SNP_fullsample.tsv"),
    file.path(UPSTREAM_ROOT, "04_weights", "weights_compact_top5_fullsample.tsv"),
    file.path(UPSTREAM_ROOT, "05_scores", "score_summary.tsv"),
    file.path(UPSTREAM_ROOT, "06_analysis_dataset", "analysis_dataset_fullsample_with_62SNP_GRS.tsv"),
    file.path(UPSTREAM_ROOT, "06_analysis_dataset", "analysis_dataset_summary.tsv"),
    file.path(UPSTREAM_ROOT, "07_association_results", "rapid_decline_logistic_association_results.tsv"),
    file.path(UPSTREAM_ROOT, "07_association_results", "incident_airflow70_cox_association_results.tsv"),
    file.path(UPSTREAM_ROOT, "08_ROC_AUC", "ROC_AUC_results_full.tsv"),
    file.path(UPSTREAM_ROOT, "08_ROC_AUC", "ROC_AUC_table_for_reporting.tsv"),
    file.path(UPSTREAM_ROOT, "08_ROC_AUC", "ROC_AUC_DeLong_comparisons.tsv"),
    file.path(UPSTREAM_ROOT, "08_ROC_AUC", "ROC_curve_coordinates.tsv")
  )
)

file_map[, exists := file.exists(file)]

fwrite(file_map, file.path(DIR_INPUT, "required_input_file_check.tsv"), sep = "\t")

if (any(file_map$exists == FALSE)) {
  stop("Some required upstream files are missing. Check: ", file.path(DIR_INPUT, "required_input_file_check.tsv"))
}


###############################################################################
# 04. Read input data
###############################################################################

logmsg("Reading upstream full-pipeline results")

phenotype_main <- read_required(file_map[label == "phenotype_main", file], "phenotype_main")
spirometry_long <- read_required(file_map[label == "spirometry_long", file], "spirometry_long")
phenotype_summary <- read_required(file_map[label == "phenotype_summary", file], "phenotype_summary")
gwas_data <- read_required(file_map[label == "gwas_data", file], "gwas_data")
gwas_summary <- read_required(file_map[label == "gwas_summary", file], "gwas_summary")
clump_diagnostics <- read_required(file_map[label == "clump_diagnostics", file], "clump_diagnostics")
weights_main <- read_required(file_map[label == "weights_main", file], "weights_main")
weights_compact <- read_required(file_map[label == "weights_compact", file], "weights_compact")
score_summary <- read_required(file_map[label == "score_summary", file], "score_summary")
analysis_dataset <- read_required(file_map[label == "analysis_dataset", file], "analysis_dataset")
analysis_dataset_summary <- read_required(file_map[label == "analysis_dataset_summary", file], "analysis_dataset_summary")
rapid_results <- read_required(file_map[label == "rapid_results", file], "rapid_results")
cox_results <- read_required(file_map[label == "cox_results", file], "cox_results")
roc_auc_full <- read_required(file_map[label == "roc_auc_full", file], "roc_auc_full")
roc_auc_reporting <- read_required(file_map[label == "roc_auc_reporting", file], "roc_auc_reporting")
roc_delong <- read_required(file_map[label == "roc_delong", file], "roc_delong")
roc_coordinates <- read_required(file_map[label == "roc_coordinates", file], "roc_coordinates")

# Harmonize factors
analysis_dataset[, RAPID_DECLINE_BIN := safe_int(RAPID_DECLINE_BIN)]
analysis_dataset[, SEX_F := factor(SEX_BASE)]
analysis_dataset[, SMOKE_BIN := safe_int(SMOKE_BIN)]

if (!"SMOKE_F_EXPLICIT" %in% names(analysis_dataset)) {
  analysis_dataset[, SMOKE_F_EXPLICIT := fifelse(SMOKE_BIN == 0L, "Never", fifelse(SMOKE_BIN == 1L, "Ever", NA_character_))]
}
analysis_dataset[, SMOKE_F_EXPLICIT := factor(SMOKE_F_EXPLICIT, levels = c("Never", "Ever"))]

if ("WEIGHTED_GRS_TERTILE" %in% names(analysis_dataset)) {
  analysis_dataset[, WEIGHTED_GRS_TERTILE := factor(WEIGHTED_GRS_TERTILE, levels = c("LOW", "MIDDLE", "HIGH"))]
}
if ("COMPACT_PRS_GROUP" %in% names(analysis_dataset)) {
  analysis_dataset[, COMPACT_PRS_GROUP := factor(COMPACT_PRS_GROUP, levels = c("LOW", "MIDDLE", "HIGH"))]
}

analysis_dataset[, AGE_GROUP_60 := factor(
  fifelse(AGE_BASE < 60, "Younger (<60)", "Older (\u226560)"),
  levels = c("Younger (<60)", "Older (\u226560)")
)]


###############################################################################
# 05. Table 1. Baseline characteristics by rapid decline status
###############################################################################

logmsg("Creating Table 1")

n_nonrapid <- sum(analysis_dataset$RAPID_DECLINE_BIN == 0L, na.rm = TRUE)
n_rapid <- sum(analysis_dataset$RAPID_DECLINE_BIN == 1L, na.rm = TRUE)

table1 <- data.table(
  Characteristic = character(),
  `Non-rapid decline` = character(),
  `Rapid decline` = character(),
  `P value` = character(),
  FDR = character()
)

continuous_vars <- data.table(
  variable = c(
    "AGE_BASE",
    "BMI_BASE",
    "HEIGHT_BASE_CM",
    "FEV1_BASE_L",
    "FVC_BASE_L",
    "FEV1FVC_BASE_PCT",
    "SLOPE_ML_PER_YEAR",
    "PACKYEAR_BASE0",
    "AIRFLOW_LAST_OBS_TIME_Y",
    "WEIGHTED_GRS_Z",
    "COMPACT_PRS_RAW"
  ),
  label = c(
    "Age, years",
    "BMI, kg/m\u00b2",
    "Height, cm",
    "Baseline FEV1, L",
    "Baseline FVC, L",
    "Baseline FEV1/FVC, %",
    "Annual FEV1 slope, mL/year",
    "Pack-years",
    "Follow-up duration, years",
    "62-SNP weighted GRS, z-score",
    "5-SNP risk allele score"
  )
)

continuous_vars <- continuous_vars[variable %in% names(analysis_dataset)]

table1_raw <- data.table(
  Characteristic = character(),
  nonrapid_value = character(),
  rapid_value = character(),
  p_value = numeric()
)

for (i in seq_len(nrow(continuous_vars))) {
  var_i <- continuous_vars$variable[i]
  label_i <- continuous_vars$label[i]

  d_i <- analysis_dataset[!is.na(RAPID_DECLINE_BIN) & !is.na(get(var_i)), .(
    RAPID_DECLINE_BIN,
    value = safe_num(get(var_i))
  )]

  nonrapid_values <- d_i[RAPID_DECLINE_BIN == 0L, value]
  rapid_values <- d_i[RAPID_DECLINE_BIN == 1L, value]

  p_i <- if (length(nonrapid_values) > 1 && length(rapid_values) > 1) {
    safe_t_test_p(d_i$value, factor(d_i$RAPID_DECLINE_BIN))
  } else {
    NA_real_
  }

  table1_raw <- rbind(
    table1_raw,
    data.table(
      Characteristic = label_i,
      nonrapid_value = paste0(fmt_mean_sd(nonrapid_values), "; n=", length(nonrapid_values)),
      rapid_value = paste0(fmt_mean_sd(rapid_values), "; n=", length(rapid_values)),
      p_value = p_i
    )
  )
}

binary_vars <- data.table(
  variable = c(
    "SEX_BASE",
    "SMOKE_BIN",
    "RESP_SYMP_BASE",
    "TB_HX_BASE",
    "ASTHMA_BASE",
    "CVD_BASE",
    "HTN_BASE",
    "DM_BASE",
    "AIRFLOW_BASELINE_70",
    "AIRFLOW_INCIDENT_70"
  ),
  label = c(
    "Male sex",
    "Ever smoking",
    "Respiratory symptoms",
    "Tuberculosis history",
    "Asthma history",
    "Cardiovascular disease",
    "Hypertension",
    "Diabetes mellitus",
    "Baseline airflow limitation",
    "Incident airflow limitation"
  ),
  positive_value = c(1, 1, 1, 1, 1, 1, 1, 1, 1, 1)
)

binary_vars <- binary_vars[variable %in% names(analysis_dataset)]

for (i in seq_len(nrow(binary_vars))) {
  var_i <- binary_vars$variable[i]
  label_i <- binary_vars$label[i]
  positive_i <- binary_vars$positive_value[i]

  d_i <- analysis_dataset[!is.na(RAPID_DECLINE_BIN), .(
    RAPID_DECLINE_BIN,
    value_raw = get(var_i)
  )]
  d_i[, value := fifelse(value_raw == positive_i, 1L, fifelse(!is.na(value_raw), 0L, NA_integer_))]
  d_i <- d_i[!is.na(value)]

  nonrapid_d <- d_i[RAPID_DECLINE_BIN == 0L, .N]
  rapid_d <- d_i[RAPID_DECLINE_BIN == 1L, .N]
  nonrapid_n <- d_i[RAPID_DECLINE_BIN == 0L & value == 1L, .N]
  rapid_n <- d_i[RAPID_DECLINE_BIN == 1L & value == 1L, .N]

  p_i <- safe_chisq_or_fisher_p(d_i$value, factor(d_i$RAPID_DECLINE_BIN))

  table1_raw <- rbind(
    table1_raw,
    data.table(
      Characteristic = label_i,
      nonrapid_value = fmt_count_pct(nonrapid_n, nonrapid_d),
      rapid_value = fmt_count_pct(rapid_n, rapid_d),
      p_value = p_i
    )
  )
}

categorical_vars <- data.table(
  variable = c("WEIGHTED_GRS_TERTILE", "COMPACT_PRS_GROUP"),
  label = c("62-SNP weighted GRS tertile", "5-SNP risk allele score group")
)
categorical_vars <- categorical_vars[variable %in% names(analysis_dataset)]

for (i in seq_len(nrow(categorical_vars))) {
  var_i <- categorical_vars$variable[i]
  label_i <- categorical_vars$label[i]

  d_i <- analysis_dataset[!is.na(RAPID_DECLINE_BIN) & !is.na(get(var_i)), .(
    RAPID_DECLINE_BIN,
    value = as.character(get(var_i))
  )]

  p_i <- safe_chisq_or_fisher_p(d_i$value, factor(d_i$RAPID_DECLINE_BIN))

  levels_i <- unique(d_i$value)
  levels_i <- levels_i[order(match(levels_i, c("LOW", "MIDDLE", "HIGH")))]

  for (j in seq_along(levels_i)) {
    lev_j <- levels_i[j]
    nonrapid_d <- d_i[RAPID_DECLINE_BIN == 0L, .N]
    rapid_d <- d_i[RAPID_DECLINE_BIN == 1L, .N]
    nonrapid_n <- d_i[RAPID_DECLINE_BIN == 0L & value == lev_j, .N]
    rapid_n <- d_i[RAPID_DECLINE_BIN == 1L & value == lev_j, .N]

    table1_raw <- rbind(
      table1_raw,
      data.table(
        Characteristic = paste0(label_i, ": ", lev_j),
        nonrapid_value = fmt_count_pct(nonrapid_n, nonrapid_d),
        rapid_value = fmt_count_pct(rapid_n, rapid_d),
        p_value = ifelse(j == 1L, p_i, NA_real_)
      )
    )
  }
}

table1_raw[, FDR_value := p.adjust(p_value, method = "BH")]
table1_export <- table1_raw[, .(
  Characteristic,
  `Non-rapid decline` = nonrapid_value,
  `Rapid decline` = rapid_value,
  `P value` = fmt_p(p_value),
  FDR = fmt_p(FDR_value)
)]

setnames(table1_export, c("Non-rapid decline", "Rapid decline"), c(
  paste0("Non-rapid decline (N=", fmt_n(n_nonrapid), ")"),
  paste0("Rapid decline (N=", fmt_n(n_rapid), ")")
))

fwrite(table1_export, file.path(DIR_TABLE, "Table_1_baseline_characteristics.tsv"), sep = "\t")


###############################################################################
# 06. Table 2. GRS construction and SNP tables
###############################################################################

logmsg("Creating Table 2")

table2_summary <- data.table(
  Component = c("Primary 62-SNP weighted GRS", "Secondary 5-SNP risk allele score"),
  `SNP selection` = c(
    "Up to 62 clumped SNPs selected from full-sample rapid decline GWAS",
    "Top 5 SNPs from the primary weighted GRS set"
  ),
  `Number of SNPs selected` = c(nrow(weights_main), nrow(weights_compact)),
  Coding = c(
    "Beta-weighted effect-allele dosage sum, standardized to z-score",
    "Unweighted effect-allele dosage count"
  ),
  `Primary use` = c(
    "Main genetic predictor and ROC Model 3",
    "Optional compact genetic predictor and ROC Model 4"
  )
)

snp_cols <- intersect(
  c("SNP", "CHR", "BP", "P", "OR", "BETA", "A1_GWAS", "A1_BIM", "A2_BIM", "EFFECT_ALLELE", "WEIGHT", "SET"),
  names(weights_main)
)

table2_weighted_snps <- copy(weights_main[, ..snp_cols])
if ("P" %in% names(table2_weighted_snps)) {
  table2_weighted_snps[, P_formatted := fmt_p(P)]
}
if ("OR" %in% names(table2_weighted_snps)) {
  table2_weighted_snps[, OR_formatted := sprintf("%.3f", OR)]
}
if ("BETA" %in% names(table2_weighted_snps)) {
  table2_weighted_snps[, BETA_formatted := sprintf("%.4f", BETA)]
}

table2_compact_snps <- copy(weights_compact[, ..snp_cols])
if ("P" %in% names(table2_compact_snps)) {
  table2_compact_snps[, P_formatted := fmt_p(P)]
}
if ("OR" %in% names(table2_compact_snps)) {
  table2_compact_snps[, OR_formatted := sprintf("%.3f", OR)]
}
if ("BETA" %in% names(table2_compact_snps)) {
  table2_compact_snps[, BETA_formatted := sprintf("%.4f", BETA)]
}

fwrite(table2_summary, file.path(DIR_TABLE, "Table_2_GRS_construction_summary.tsv"), sep = "\t")
fwrite(table2_compact_snps, file.path(DIR_TABLE, "Table_2_top5_compact_score_SNPs.tsv"), sep = "\t")
fwrite(table2_weighted_snps, file.path(DIR_SUPP, "Supplementary_Table_62SNP_weighted_GRS_SNPs.tsv"), sep = "\t")


###############################################################################
# 07. Table 3. Rapid decline logistic association results
###############################################################################

logmsg("Creating Table 3")

rapid_table <- copy(rapid_results)

if (nrow(rapid_table) > 0) {
  if (!"FDR_BH" %in% names(rapid_table)) rapid_table[, FDR_BH := p.adjust(p, method = "BH")]
  rapid_table[, OR_95CI := sprintf("%.2f (%.2f-%.2f)", OR, L95, U95)]
  rapid_table[, p_value := fmt_p(p)]
  rapid_table[, FDR := fmt_p(FDR_BH)]

  rapid_table[, score_label := fifelse(
    score %in% c("WEIGHTED_GRS_Z", "WEIGHTED_Z"),
    "62-SNP weighted GRS, per 1-SD",
    fifelse(
      grepl("WEIGHTED_GRS_TERTILE", score) | grepl("WEIGHTED_T", score),
      "62-SNP weighted GRS tertile",
      fifelse(
        score %in% c("COMPACT_PRS_RAW", "COMPACT_RAW"),
        "5-SNP risk allele score, raw count",
        fifelse(score %in% c("COMPACT_PRS_Z", "COMPACT_Z"), "5-SNP risk allele score, per 1-SD", score)
      )
    )
  )]

  rapid_table[, term_label := term]
  rapid_table[term == "WEIGHTED_GRS_Z", term_label := "Per 1-SD increase"]
  rapid_table[term == "COMPACT_PRS_Z", term_label := "Per 1-SD increase"]
  rapid_table[term == "COMPACT_PRS_RAW", term_label := "Per allele increase"]
  rapid_table[grepl("WEIGHTED_GRS_TERTILEMIDDLE", term), term_label := "Middle vs Low"]
  rapid_table[grepl("WEIGHTED_GRS_TERTILEHIGH", term), term_label := "High vs Low"]

  # Prefer the most adjusted model if available
  if ("M3_full" %in% rapid_table$model) {
    table3_main <- rapid_table[model == "M3_full"]
  } else if ("B0" %in% rapid_table$model) {
    table3_main <- rapid_table[model == "B0"]
  } else {
    table3_main <- copy(rapid_table)
  }

  table3_export <- table3_main[, .(
    Model = model,
    Score = score_label,
    Contrast = term_label,
    N,
    Events = events,
    OR = OR_95CI,
    `P value` = p_value,
    FDR
  )]

  table3_all_export <- rapid_table[, .(
    Model = model,
    Score = score_label,
    Term = term,
    Contrast = term_label,
    N,
    Events = events,
    beta,
    se,
    OR,
    L95,
    U95,
    `OR (95% CI)` = OR_95CI,
    `P value` = p_value,
    FDR
  )]

} else {
  table3_export <- data.table()
  table3_all_export <- data.table()
}

fwrite(table3_export, file.path(DIR_TABLE, "Table_3_rapid_decline_logistic_results.tsv"), sep = "\t")
fwrite(table3_all_export, file.path(DIR_SUPP, "Supplementary_Table_rapid_decline_logistic_all_models.tsv"), sep = "\t")


###############################################################################
# 08. Table 4. Incident airflow limitation Cox results
###############################################################################

logmsg("Creating Table 4")

cox_table <- copy(cox_results)

if (nrow(cox_table) > 0) {
  if (!"FDR_BH" %in% names(cox_table)) cox_table[, FDR_BH := p.adjust(p, method = "BH")]
  cox_table[, HR_95CI := sprintf("%.2f (%.2f-%.2f)", HR, L95, U95)]
  cox_table[, p_value := fmt_p(p)]
  cox_table[, FDR := fmt_p(FDR_BH)]

  cox_table[, score_label := fifelse(
    score %in% c("WEIGHTED_GRS_Z", "WEIGHTED_Z"),
    "62-SNP weighted GRS, per 1-SD",
    fifelse(
      grepl("WEIGHTED_GRS_TERTILE", score) | grepl("WEIGHTED_T", score),
      "62-SNP weighted GRS tertile",
      fifelse(
        score %in% c("COMPACT_PRS_RAW", "COMPACT_RAW"),
        "5-SNP risk allele score, raw count",
        fifelse(
          score %in% c("COMPACT_PRS_Z", "COMPACT_Z"),
          "5-SNP risk allele score, per 1-SD",
          fifelse(score == "RAPID_DECLINE_BIN", "Rapid FEV1 decline status", score)
        )
      )
    )
  )]

  cox_table[, term_label := term]
  cox_table[term == "WEIGHTED_GRS_Z", term_label := "Per 1-SD increase"]
  cox_table[term == "COMPACT_PRS_Z", term_label := "Per 1-SD increase"]
  cox_table[term == "COMPACT_PRS_RAW", term_label := "Per allele increase"]
  cox_table[term == "RAPID_DECLINE_BIN", term_label := "Rapid vs non-rapid decline"]
  cox_table[grepl("WEIGHTED_GRS_TERTILEMIDDLE", term), term_label := "Middle vs Low"]
  cox_table[grepl("WEIGHTED_GRS_TERTILEHIGH", term), term_label := "High vs Low"]

  if ("C3_full" %in% cox_table$model) {
    table4_main <- cox_table[model == "C3_full"]
  } else {
    table4_main <- copy(cox_table)
  }

  table4_export <- table4_main[, .(
    Model = model,
    Score = score_label,
    Contrast = term_label,
    N,
    Events = events,
    HR = HR_95CI,
    `P value` = p_value,
    FDR
  )]

  table4_all_export <- cox_table[, .(
    Model = model,
    Score = score_label,
    Term = term,
    Contrast = term_label,
    N,
    Events = events,
    beta,
    se,
    HR,
    L95,
    U95,
    `HR (95% CI)` = HR_95CI,
    `P value` = p_value,
    FDR
  )]

} else {
  table4_export <- data.table()
  table4_all_export <- data.table()
}

fwrite(table4_export, file.path(DIR_TABLE, "Table_4_incident_airflow70_cox_results.tsv"), sep = "\t")
fwrite(table4_all_export, file.path(DIR_SUPP, "Supplementary_Table_incident_airflow70_cox_all_models.tsv"), sep = "\t")


###############################################################################
# 09. Table 5. ROC/AUC
###############################################################################

logmsg("Creating Table 5")

table5_export <- copy(roc_auc_reporting)
fwrite(table5_export, file.path(DIR_TABLE, "Table_5_ROC_AUC_prediction_models.tsv"), sep = "\t")
fwrite(roc_auc_full, file.path(DIR_SUPP, "Supplementary_Table_ROC_AUC_full.tsv"), sep = "\t")
fwrite(roc_delong, file.path(DIR_SUPP, "Supplementary_Table_ROC_AUC_DeLong.tsv"), sep = "\t")


###############################################################################
# 10. Supplementary summary tables
###############################################################################

logmsg("Creating supplementary summary tables")

fwrite(phenotype_summary, file.path(DIR_SUPP, "Supplementary_Table_phenotype_summary.tsv"), sep = "\t")
fwrite(gwas_summary, file.path(DIR_SUPP, "Supplementary_Table_GWAS_summary.tsv"), sep = "\t")
fwrite(clump_diagnostics, file.path(DIR_SUPP, "Supplementary_Table_clump_diagnostics.tsv"), sep = "\t")
fwrite(score_summary, file.path(DIR_SUPP, "Supplementary_Table_score_summary.tsv"), sep = "\t")
fwrite(analysis_dataset_summary, file.path(DIR_SUPP, "Supplementary_Table_analysis_dataset_summary.tsv"), sep = "\t")
fwrite(roc_coordinates, file.path(DIR_SUPP, "Supplementary_Table_ROC_curve_coordinates.tsv"), sep = "\t")


###############################################################################
# 11. Figure 1. Study design and analysis flow
###############################################################################

logmsg("Creating Figure 1")

n_raw <- get_metric(phenotype_summary, "n_raw", nrow(phenotype_main))
n_with_slope <- get_metric(phenotype_summary, "n_with_fev1_slope", sum(!is.na(phenotype_main$SLOPE_ML_PER_YEAR)))
n_analysis <- get_metric(analysis_dataset_summary, "n_analysis_dataset", nrow(analysis_dataset))
n_rapid_events <- get_metric(analysis_dataset_summary, "n_rapid_decline", sum(analysis_dataset$RAPID_DECLINE_BIN == 1L, na.rm = TRUE))
n_nonrapid <- get_metric(analysis_dataset_summary, "n_non_rapid_decline", sum(analysis_dataset$RAPID_DECLINE_BIN == 0L, na.rm = TRUE))
n_gwas <- get_metric(gwas_summary, "n_variants_add_clean", nrow(gwas_data))
n_weighted <- nrow(weights_main)
n_compact <- nrow(weights_compact)
n_incident_eligible <- get_metric(
  analysis_dataset_summary,
  "n_incident_airflow70_eligible",
  sum(analysis_dataset$AIRFLOW_BASELINE_70 == 0L & !is.na(analysis_dataset$AIRFLOW_INCIDENT_70), na.rm = TRUE)
)
n_incident_events <- get_metric(
  analysis_dataset_summary,
  "n_incident_airflow70_events",
  sum(analysis_dataset$AIRFLOW_INCIDENT_70 == 1L, na.rm = TRUE)
)

figure1_boxes <- data.table(
  xmin = c(0.04, 0.28, 0.52, 0.76, 0.28, 0.52, 0.28, 0.52),
  xmax = c(0.22, 0.46, 0.70, 0.94, 0.46, 0.70, 0.46, 0.70),
  ymin = c(0.72, 0.72, 0.72, 0.72, 0.42, 0.42, 0.14, 0.14),
  ymax = c(0.90, 0.90, 0.90, 0.90, 0.60, 0.60, 0.32, 0.32),
  label = c(
    paste0("KoGES ASAS raw cohort\nN = ", fmt_n(n_raw)),
    paste0("AS01-AS07 spirometry\nFEV1 slope available\nN = ", fmt_n(n_with_slope)),
    paste0("Full-sample GWAS\nRapid decline endpoint\nVariants = ", fmt_n(n_gwas)),
    paste0("LD clumping\nSNP selection\nr\u00b2 \u2264 0.10, 250 kb"),
    paste0("62-SNP weighted GRS\nSelected SNPs = ", fmt_n(n_weighted)),
    paste0("5-SNP compact score\nSelected SNPs = ", fmt_n(n_compact)),
    paste0("Rapid decline analysis\nN = ", fmt_n(n_analysis), "\nEvents = ", fmt_n(n_rapid_events)),
    paste0("Incident airflow limitation\nEligible N = ", fmt_n(n_incident_eligible), "\nEvents = ", fmt_n(n_incident_events))
  )
)

figure1_arrows <- data.table(
  x = c(0.22, 0.46, 0.70, 0.85, 0.37, 0.61, 0.37, 0.61),
  y = c(0.81, 0.81, 0.81, 0.72, 0.42, 0.42, 0.14, 0.14),
  xend = c(0.28, 0.52, 0.76, 0.61, 0.37, 0.61, 0.37, 0.61),
  yend = c(0.81, 0.81, 0.81, 0.60, 0.32, 0.32, 0.32, 0.32)
)

figure1_plot <- ggplot() +
  geom_rect(
    data = figure1_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "white",
    color = "black",
    linewidth = 0.45
  ) +
  geom_segment(
    data = figure1_arrows,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = grid::arrow(length = grid::unit(0.17, "cm")),
    linewidth = 0.42
  ) +
  geom_text(
    data = figure1_boxes,
    aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label),
    size = 3.2,
    lineheight = 0.90
  ) +
  annotate(
    "text",
    x = 0.50,
    y = 0.66,
    label = "Full-sample derivation and evaluation; no train/test validation split",
    size = 3.3,
    fontface = "italic"
  ) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(8, 8, 8, 8)
  )

save_plot_both(figure1_plot, file.path(DIR_FIG, "Figure_1_study_design_analysis_flow"), width = 11.0, height = 6.2)


###############################################################################
# 12. Figure 2. Rapid decline definition and slope distribution
###############################################################################

logmsg("Creating Figure 2")

figure2_candidate <- analysis_dataset[
  !is.na(RAPID_DECLINE_BIN) &
    !is.na(SLOPE_ML_PER_YEAR) &
    !is.na(N_SPIRO) &
    N_SPIRO >= 5,
  .(FID, IID, RAPID_DECLINE_BIN, N_SPIRO, SLOPE_ML_PER_YEAR, FEV1_BASE_L)
]

if (
  nrow(figure2_candidate[RAPID_DECLINE_BIN == 0L]) == 0L ||
  nrow(figure2_candidate[RAPID_DECLINE_BIN == 1L]) == 0L
) {
  figure2_candidate <- analysis_dataset[
    !is.na(RAPID_DECLINE_BIN) &
      !is.na(SLOPE_ML_PER_YEAR) &
      !is.na(N_SPIRO) &
      N_SPIRO >= 3,
    .(FID, IID, RAPID_DECLINE_BIN, N_SPIRO, SLOPE_ML_PER_YEAR, FEV1_BASE_L)
  ]
}

figure2_target <- figure2_candidate[, .(
  target_slope = median(SLOPE_ML_PER_YEAR, na.rm = TRUE)
), by = RAPID_DECLINE_BIN]

figure2_candidate <- merge(figure2_candidate, figure2_target, by = "RAPID_DECLINE_BIN", all.x = TRUE)
figure2_candidate[, slope_distance := abs(SLOPE_ML_PER_YEAR - target_slope)]

figure2_selected <- figure2_candidate[order(RAPID_DECLINE_BIN, slope_distance, -N_SPIRO)]
figure2_selected <- figure2_selected[, .SD[1], by = RAPID_DECLINE_BIN]
figure2_selected[, representative_group := factor(
  fifelse(RAPID_DECLINE_BIN == 1L, "Representative rapid decline", "Representative non-rapid decline"),
  levels = c("Representative non-rapid decline", "Representative rapid decline")
)]

figure2a_data <- merge(
  spirometry_long[!is.na(FEV1_BEST_L) & !is.na(YEAR_FROM_BASE), .(FID, IID, WAVE, YEAR_FROM_BASE, FEV1_BEST_L)],
  figure2_selected[, .(FID, IID, representative_group, SLOPE_ML_PER_YEAR, N_SPIRO)],
  by = c("FID", "IID"),
  all = FALSE
)

figure2a_data[, representative_group := factor(
  representative_group,
  levels = c("Representative non-rapid decline", "Representative rapid decline")
)]
setorder(figure2a_data, representative_group, YEAR_FROM_BASE, WAVE)

figure2a_label_data <- figure2a_data[order(YEAR_FROM_BASE), .SD[.N], by = representative_group]
figure2a_label_data[, label := sprintf("Observed slope = %.1f mL/year", SLOPE_ML_PER_YEAR)]

figure2a_threshold_start <- figure2a_data[representative_group == "Representative rapid decline"][order(YEAR_FROM_BASE)][1]
figure2a_threshold_start_year <- figure2a_threshold_start$YEAR_FROM_BASE
figure2a_threshold_start_fev1 <- figure2a_threshold_start$FEV1_BEST_L
figure2a_threshold_end_year <- max(figure2a_data$YEAR_FROM_BASE, na.rm = TRUE)

figure2a_threshold <- data.table(
  year = c(figure2a_threshold_start_year, figure2a_threshold_end_year)
)
figure2a_threshold[, fev1 := figure2a_threshold_start_fev1 +
  (RAPID_DECLINE_THRESHOLD_ML_PER_YEAR / 1000) * (year - figure2a_threshold_start_year)]

figure2a_export <- figure2a_data[, .(
  representative_group = as.character(representative_group),
  WAVE,
  YEAR_FROM_BASE,
  FEV1_BEST_L,
  SLOPE_ML_PER_YEAR,
  N_SPIRO
)]

fwrite(figure2a_export, file.path(DIR_VALUES, "Figure_2A_representative_trajectory_values.tsv"), sep = "\t")

figure2a_plot <- ggplot(
  figure2a_data,
  aes(x = YEAR_FROM_BASE, y = FEV1_BEST_L, linetype = representative_group, shape = representative_group)
) +
  geom_line(linewidth = 0.85) +
  geom_point(size = 2.4) +
  geom_line(
    data = figure2a_threshold,
    aes(x = year, y = fev1),
    inherit.aes = FALSE,
    linetype = "dashed",
    linewidth = 0.55
  ) +
  geom_text(
    data = figure2a_label_data,
    aes(label = label),
    hjust = 0,
    nudge_x = 0.25,
    size = 3.0,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = figure2a_threshold_end_year * 0.45,
    y = mean(figure2a_threshold$fev1, na.rm = TRUE),
    label = "Rapid-decline threshold: -60 mL/year",
    hjust = 0,
    size = 3.0
  ) +
  coord_cartesian(xlim = c(0, figure2a_threshold_end_year + 1.6), clip = "off") +
  labs(x = "Follow-up time from baseline (years)", y = "Observed FEV1 (L)") +
  theme_classic(base_size = 11) +
  theme(
    legend.title = element_blank(),
    legend.position = "bottom",
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(5.5, 36, 5.5, 5.5)
  )

slope_distribution_data <- analysis_dataset[!is.na(SLOPE_ML_PER_YEAR)]
slope_distribution_data[, rapid_status := factor(
  fifelse(RAPID_DECLINE_BIN == 1L, "Rapid decline", "Non-rapid decline"),
  levels = c("Non-rapid decline", "Rapid decline")
)]

slope_xlim <- quantile(slope_distribution_data$SLOPE_ML_PER_YEAR, probs = c(0.005, 0.995), na.rm = TRUE)
slope_xlim[1] <- min(slope_xlim[1], -160)
slope_xlim[2] <- max(slope_xlim[2], 80)

figure2b_plot <- ggplot(slope_distribution_data, aes(x = SLOPE_ML_PER_YEAR)) +
  geom_histogram(bins = 70, color = "white", linewidth = 0.08) +
  geom_vline(xintercept = RAPID_DECLINE_THRESHOLD_ML_PER_YEAR, linetype = "dashed", linewidth = 0.65) +
  annotate(
    "text",
    x = RAPID_DECLINE_THRESHOLD_ML_PER_YEAR,
    y = Inf,
    label = "-60 mL/year",
    hjust = -0.08,
    vjust = 1.4,
    size = 3.1
  ) +
  coord_cartesian(xlim = slope_xlim) +
  labs(x = "Annual FEV1 slope (mL/year)", y = "Participants") +
  theme_classic(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

save_plot_both(figure2a_plot, file.path(DIR_FIG, "Figure_2A_rapid_decline_definition_schema"), width = 6.0, height = 4.8)
save_plot_both(figure2b_plot, file.path(DIR_FIG, "Figure_2B_FEV1_slope_distribution"), width = 6.0, height = 4.8)

pdf(file.path(DIR_FIG, "Figure_2_definition_distribution.pdf"), width = 11.5, height = 5.5, bg = "white")
grid.newpage()
grid.rect(gp = gpar(fill = "white", col = NA))
print(figure2a_plot, vp = viewport(x = 0.25, y = 0.50, width = 0.47, height = 0.88))
print(figure2b_plot, vp = viewport(x = 0.75, y = 0.50, width = 0.47, height = 0.88))
grid.text("A", x = 0.02, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
grid.text("B", x = 0.51, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
dev.off()

png(file.path(DIR_FIG, "Figure_2_definition_distribution.png"), width = 11.5, height = 5.5, units = "in", res = FIGURE_DPI, bg = "white")
grid.newpage()
grid.rect(gp = gpar(fill = "white", col = NA))
print(figure2a_plot, vp = viewport(x = 0.25, y = 0.50, width = 0.47, height = 0.88))
print(figure2b_plot, vp = viewport(x = 0.75, y = 0.50, width = 0.47, height = 0.88))
grid.text("A", x = 0.02, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
grid.text("B", x = 0.51, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
dev.off()


###############################################################################
# 13. Figure 3. Manhattan and QQ
###############################################################################

logmsg("Creating Figure 3")

gwas_plot <- copy(gwas_data)
chr_col <- if ("CHR_BIM" %in% names(gwas_plot)) "CHR_BIM" else "CHR"
bp_col <- if ("BP_BIM" %in% names(gwas_plot)) "BP_BIM" else "BP"

gwas_plot[, CHR_PLOT := safe_int(get(chr_col))]
gwas_plot[, BP_PLOT := safe_num(get(bp_col))]
gwas_plot[, P := safe_num(P)]

gwas_plot <- gwas_plot[
  CHR_PLOT %between% c(1, 22) &
    !is.na(BP_PLOT) &
    !is.na(P) &
    P > 0 &
    P <= 1
]

gwas_plot[, minus_log10_p := -log10(P)]

chr_len <- gwas_plot[, .(chr_max = max(BP_PLOT, na.rm = TRUE)), by = CHR_PLOT][order(CHR_PLOT)]
chr_len[, offset := shift(cumsum(chr_max), fill = 0)]
gwas_plot <- merge(gwas_plot, chr_len[, .(CHR_PLOT, offset)], by = "CHR_PLOT", all.x = TRUE)
gwas_plot[, bp_cumulative := BP_PLOT + offset]
gwas_plot[, chromosome_color_group := factor(ifelse(CHR_PLOT %% 2 == 0, "Even", "Odd"), levels = c("Odd", "Even"))]

chromosome_axis <- gwas_plot[, .(midpoint = median(bp_cumulative, na.rm = TRUE)), by = CHR_PLOT][order(CHR_PLOT)]
manhattan_ymax <- max(10, ceiling(max(gwas_plot$minus_log10_p, -log10(5e-8), na.rm = TRUE) / 2) * 2)

figure3a_plot <- ggplot(gwas_plot, aes(x = bp_cumulative, y = minus_log10_p, color = chromosome_color_group)) +
  geom_point(size = 1.35, alpha = 0.88) +
  geom_hline(yintercept = -log10(1e-5), linewidth = 0.48, linetype = "dashed") +
  geom_hline(yintercept = -log10(5e-8), linewidth = 0.48) +
  annotate(
    "text",
    x = max(gwas_plot$bp_cumulative, na.rm = TRUE) * 0.985,
    y = -log10(1e-5) + 0.25,
    label = "italic(P) < 1 %*% 10^{-5}",
    parse = TRUE,
    hjust = 1,
    size = 3.1
  ) +
  annotate(
    "text",
    x = max(gwas_plot$bp_cumulative, na.rm = TRUE) * 0.985,
    y = -log10(5e-8) + 0.25,
    label = "italic(P) < 5 %*% 10^{-8}",
    parse = TRUE,
    hjust = 1,
    size = 3.1
  ) +
  scale_color_manual(values = c("Odd" = "#4D4D4D", "Even" = "#8C8C8C"), guide = "none") +
  scale_x_continuous(breaks = chromosome_axis$midpoint, labels = chromosome_axis$CHR_PLOT, expand = c(0.002, 0.002)) +
  scale_y_continuous(breaks = seq(0, manhattan_ymax, by = 2), limits = c(0, manhattan_ymax), expand = c(0, 0.25)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(P)))) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(size = 8),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

qq_data <- data.table(observed_p = sort(gwas_plot$P))
qq_data <- qq_data[!is.na(observed_p) & observed_p > 0]
qq_data[, expected := -log10((seq_len(.N) - 0.5) / .N)]
qq_data[, observed := -log10(observed_p)]
qq_limit <- max(c(qq_data$expected, qq_data$observed), na.rm = TRUE) * 1.02
lambda_gc <- get_metric(gwas_summary, "lambda_gc", NA_real_)

figure3b_plot <- ggplot(qq_data, aes(x = expected, y = observed)) +
  geom_point(size = 0.65, alpha = 0.70) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.35) +
  annotate(
    "text",
    x = qq_limit * 0.05,
    y = qq_limit * 0.95,
    label = paste0("lambda[GC] == ", sprintf("%.3f", lambda_gc)),
    parse = TRUE,
    hjust = 0,
    size = 3.2
  ) +
  coord_cartesian(xlim = c(0, qq_limit), ylim = c(0, qq_limit)) +
  labs(x = expression(Expected~-log[10](italic(P))), y = expression(Observed~-log[10](italic(P)))) +
  theme_classic(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

save_plot_both(figure3a_plot, file.path(DIR_FIG, "Figure_3A_Manhattan"), width = 12, height = 5)
save_plot_both(figure3b_plot, file.path(DIR_FIG, "Figure_3B_QQ"), width = 5.5, height = 5.5)

pdf(file.path(DIR_FIG, "Figure_3_GWAS_Manhattan_QQ.pdf"), width = 12, height = 7, bg = "white")
grid.newpage()
grid.rect(gp = gpar(fill = "white", col = NA))
print(figure3a_plot, vp = viewport(x = 0.50, y = 0.73, width = 0.96, height = 0.48))
print(figure3b_plot, vp = viewport(x = 0.50, y = 0.22, width = 0.40, height = 0.34))
grid.text("A", x = 0.02, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
grid.text("B", x = 0.28, y = 0.42, gp = gpar(fontface = "bold", fontsize = 14))
dev.off()

png(file.path(DIR_FIG, "Figure_3_GWAS_Manhattan_QQ.png"), width = 12, height = 7, units = "in", res = FIGURE_DPI, bg = "white")
grid.newpage()
grid.rect(gp = gpar(fill = "white", col = NA))
print(figure3a_plot, vp = viewport(x = 0.50, y = 0.73, width = 0.96, height = 0.48))
print(figure3b_plot, vp = viewport(x = 0.50, y = 0.22, width = 0.40, height = 0.34))
grid.text("A", x = 0.02, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
grid.text("B", x = 0.28, y = 0.42, gp = gpar(fontface = "bold", fontsize = 14))
dev.off()


###############################################################################
# 14. Figure 4. SNP selection and GRS construction flowchart
###############################################################################

logmsg("Creating Figure 4")

n_p5e8 <- get_metric(gwas_summary, "n_p_lt_5e8", sum(gwas_data$P < 5e-8, na.rm = TRUE))
n_p1e5 <- get_metric(gwas_summary, "n_p_lt_1e5", sum(gwas_data$P < 1e-5, na.rm = TRUE))
n_p1e4 <- get_metric(gwas_summary, "n_p_lt_1e4", sum(gwas_data$P < 1e-4, na.rm = TRUE))
n_p1e3 <- get_metric(gwas_summary, "n_p_lt_1e3", sum(gwas_data$P < 1e-3, na.rm = TRUE))

n_clumped_total <- if ("n_clumped_snps" %in% names(clump_diagnostics)) {
  max(clump_diagnostics$n_clumped_snps, na.rm = TRUE)
} else {
  NA_integer_
}

figure4_boxes <- data.table(
  xmin = c(0.28, 0.28, 0.05, 0.05, 0.05, 0.05, 0.55, 0.55, 0.55, 0.55, 0.28),
  xmax = c(0.72, 0.72, 0.45, 0.45, 0.45, 0.45, 0.95, 0.95, 0.95, 0.95, 0.72),
  ymin = c(0.88, 0.76, 0.60, 0.45, 0.30, 0.13, 0.60, 0.45, 0.30, 0.13, 0.01),
  ymax = c(0.98, 0.84, 0.70, 0.55, 0.40, 0.25, 0.70, 0.55, 0.40, 0.25, 0.09),
  label = c(
    paste0("Full-sample rapid decline GWAS\nAdditive-clean variants = ", fmt_n(get_metric(gwas_summary, "n_variants_add_clean", nrow(gwas_data)))),
    "LD clumping and SNP prioritization",
    paste0("Candidate thresholds\nP<5e-8: ", fmt_n(n_p5e8), "\nP<1e-5: ", fmt_n(n_p1e5), "\nP<1e-4: ", fmt_n(n_p1e4), "\nP<1e-3: ", fmt_n(n_p1e3)),
    paste0("Clumped lead variants\nr\u00b2 \u2264 0.10; 250-kb window\nMax clumped SNPs = ", fmt_n(n_clumped_total)),
    "Effect-allele alignment\nGWAS A1 matched to BIM alleles\nWeight = log(OR)",
    paste0("Primary 62-SNP weighted GRS\nSelected SNPs = ", nrow(weights_main), "\n\u03a3 beta \u00d7 effect-allele dosage"),
    "Top-signal subset\nRanked by GWAS P value\nwithin selected GRS set",
    paste0("Secondary compact score\nSelected SNPs = ", nrow(weights_compact), "\nTop 5 effect alleles"),
    "Unweighted allele count\n\u03a3 effect-allele dosage",
    "Optional ROC Model 4\nClinical model + compact score",
    paste0("Downstream analyses\nLogistic association, Cox model, and ROC/AUC\nFinal scored N = ", fmt_n(n_analysis))
  )
)

figure4_arrows <- data.table(
  x = c(0.50, 0.50, 0.50, 0.25, 0.25, 0.25, 0.75, 0.75, 0.75, 0.25, 0.75),
  y = c(0.88, 0.76, 0.76, 0.60, 0.45, 0.30, 0.60, 0.45, 0.30, 0.13, 0.13),
  xend = c(0.50, 0.25, 0.75, 0.25, 0.25, 0.25, 0.75, 0.75, 0.75, 0.42, 0.58),
  yend = c(0.84, 0.70, 0.70, 0.55, 0.40, 0.25, 0.55, 0.40, 0.25, 0.09, 0.09)
)

figure4_plot <- ggplot() +
  geom_rect(
    data = figure4_boxes,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = "white",
    color = "black",
    linewidth = 0.45
  ) +
  geom_segment(
    data = figure4_arrows,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = grid::arrow(length = grid::unit(0.16, "cm")),
    linewidth = 0.42
  ) +
  geom_text(
    data = figure4_boxes,
    aes(x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label),
    size = 3.0,
    lineheight = 0.88
  ) +
  annotate("text", x = 0.25, y = 0.73, label = "Primary weighted GRS", size = 3.25, fontface = "bold") +
  annotate("text", x = 0.75, y = 0.73, label = "Secondary compact score", size = 3.25, fontface = "bold") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
  theme_void() +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(8, 8, 8, 8)
  )

save_plot_both(figure4_plot, file.path(DIR_FIG, "Figure_4_SNP_selection_GRS_construction_flowchart"), width = 10.5, height = 9.0)


###############################################################################
# 15. Figure 5. Incident airflow limitation and joint risk
###############################################################################

logmsg("Creating Figure 5")

km_data <- analysis_dataset[
  AIRFLOW_BASELINE_70 == 0L &
    !is.na(AIRFLOW_INCIDENT_70) &
    !is.na(AIRFLOW_EVENT_OR_CENSOR_TIME_Y) &
    AIRFLOW_EVENT_OR_CENSOR_TIME_Y > 0 &
    !is.na(WEIGHTED_GRS_TERTILE)
]

figure5a_plot <- NULL
figure5b_plot <- NULL
figure5c_plot <- NULL

if (nrow(km_data) > 0 && length(unique(km_data$WEIGHTED_GRS_TERTILE)) >= 2) {
  km_data[, WEIGHTED_GRS_TERTILE := factor(WEIGHTED_GRS_TERTILE, levels = c("LOW", "MIDDLE", "HIGH"))]

  km_fit <- survfit(Surv(AIRFLOW_EVENT_OR_CENSOR_TIME_Y, AIRFLOW_INCIDENT_70) ~ WEIGHTED_GRS_TERTILE, data = km_data)
  km_summary <- summary(km_fit)

  km_plot_data <- data.table(
    time = km_summary$time,
    survival = km_summary$surv,
    strata = km_summary$strata
  )
  km_plot_data[, cumulative_incidence := 1 - survival]
  km_plot_data[, group := sub("WEIGHTED_GRS_TERTILE=", "", strata)]

  km_start <- data.table(
    time = 0,
    survival = 1,
    strata = paste0("WEIGHTED_GRS_TERTILE=", c("LOW", "MIDDLE", "HIGH")),
    cumulative_incidence = 0,
    group = c("LOW", "MIDDLE", "HIGH")
  )

  km_plot_data <- rbind(km_start, km_plot_data, fill = TRUE)
  km_plot_data[, group_label := factor(group, levels = c("LOW", "MIDDLE", "HIGH"), labels = c("Low", "Middle", "High"))]

  fwrite(km_plot_data, file.path(DIR_VALUES, "Figure_5A_KM_cumulative_incidence_values.tsv"), sep = "\t")

  km_ymax <- ceiling(max(km_plot_data$cumulative_incidence, na.rm = TRUE) * 100 + 2) / 100
  km_ymax <- max(km_ymax, 0.15)
  km_ymax <- min(km_ymax, 0.35)

  # HR annotation from Cox results when available
  cox_tert <- cox_table[model %in% c("C3_full", "C3_FULL") & grepl("WEIGHTED_GRS_TERTILE", term)]
  if (nrow(cox_tert) == 0) cox_tert <- cox_table[grepl("WEIGHTED_GRS_TERTILE", term)]

  hr_text <- ""
  if (nrow(cox_tert) > 0) {
    cox_middle <- cox_tert[grepl("MIDDLE", term)][1]
    cox_high <- cox_tert[grepl("HIGH", term)][1]

    if (nrow(cox_middle) > 0 && nrow(cox_high) > 0) {
      hr_text <- paste0(
        "Middle vs Low: HR ", sprintf("%.2f", cox_middle$HR), " (", sprintf("%.2f", cox_middle$L95), "-", sprintf("%.2f", cox_middle$U95), ")\n",
        "High vs Low: HR ", sprintf("%.2f", cox_high$HR), " (", sprintf("%.2f", cox_high$L95), "-", sprintf("%.2f", cox_high$U95), ")"
      )
    }
  }

  figure5a_plot <- ggplot(km_plot_data, aes(x = time, y = cumulative_incidence, color = group_label)) +
    geom_step(linewidth = 0.9) +
    scale_color_manual(values = c("Low" = COL_LOW, "Middle" = COL_MID, "High" = COL_HIGH)) +
    coord_cartesian(ylim = c(0, km_ymax)) +
    labs(x = "Follow-up time (years)", y = "Cumulative incidence", color = "Weighted GRS") +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "right",
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )

  if (nzchar(hr_text)) {
    figure5a_plot <- figure5a_plot +
      annotate(
        "text",
        x = max(km_plot_data$time, na.rm = TRUE) * 0.52,
        y = km_ymax * 0.95,
        label = hr_text,
        hjust = 0,
        vjust = 1,
        size = 3.0
      )
  }

  save_plot_both(figure5a_plot, file.path(DIR_FIG, "Figure_5A_KM_incident_airflow_limitation"), width = 7.0, height = 5.0)
}

# Figure 5B: Cox forest plot for weighted GRS
figure5b_data <- cox_table[model %in% c("C3_full", "C3_FULL") & score %in% c("WEIGHTED_GRS_Z", "WEIGHTED_Z", "WEIGHTED_GRS_TERTILE", "WEIGHTED_T3")]
if (nrow(figure5b_data) == 0) {
  figure5b_data <- cox_table[score %in% c("WEIGHTED_GRS_Z", "WEIGHTED_Z", "WEIGHTED_GRS_TERTILE", "WEIGHTED_T3")]
}

if (nrow(figure5b_data) > 0) {
  figure5b_data[, scale_label := fifelse(
    term == "WEIGHTED_GRS_Z",
    "Per 1-SD increase",
    fifelse(grepl("MIDDLE", term), "Middle vs Low", fifelse(grepl("HIGH", term), "High vs Low", term))
  )]
  figure5b_data <- figure5b_data[scale_label %in% c("Per 1-SD increase", "Middle vs Low", "High vs Low")]
  figure5b_data[, scale_label := factor(scale_label, levels = rev(c("Per 1-SD increase", "Middle vs Low", "High vs Low")))]
  figure5b_data[, estimate_text := sprintf("%.2f (%.2f-%.2f)", HR, L95, U95)]

  figure5b_values <- figure5b_data[, .(
    Scale = as.character(scale_label),
    N,
    Events = events,
    HR = sprintf("%.2f", HR),
    `95% CI` = sprintf("%.2f-%.2f", L95, U95),
    `P value` = fmt_p(p),
    FDR = if ("FDR_BH" %in% names(figure5b_data)) fmt_p(FDR_BH) else ""
  )]

  fwrite(figure5b_values, file.path(DIR_VALUES, "Figure_5B_Cox_weighted_GRS_forest_values.tsv"), sep = "\t")

  figure5b_xmax <- max(figure5b_data$U95, na.rm = TRUE) * 1.35
  figure5b_xmin <- min(0.75, min(figure5b_data$L95, na.rm = TRUE) * 0.85)

  figure5b_plot <- ggplot(figure5b_data, aes(x = HR, y = scale_label)) +
    geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35) +
    geom_errorbar(aes(xmin = L95, xmax = U95), width = 0.16, linewidth = 0.45, orientation = "y") +
    geom_point(size = 2.3) +
    geom_text(aes(x = U95 + 0.04, label = estimate_text), hjust = 0, size = 3.0) +
    coord_cartesian(xlim = c(figure5b_xmin, figure5b_xmax)) +
    labs(x = "Adjusted hazard ratio (95% CI)", y = NULL) +
    theme_classic(base_size = 11) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )

  save_plot_both(figure5b_plot, file.path(DIR_FIG, "Figure_5B_Cox_weighted_GRS_forest"), width = 6.5, height = 3.3)
}

# Figure 5C: joint GRS tertile x smoking logistic model for rapid decline
joint_data <- analysis_dataset[
  !is.na(RAPID_DECLINE_BIN) &
    !is.na(WEIGHTED_GRS_TERTILE) &
    !is.na(SMOKE_F_EXPLICIT) &
    !is.na(AGE_BASE) &
    !is.na(SEX_BASE) &
    !is.na(BMI_BASE) &
    !is.na(FEV1_BASE_L) &
    !is.na(FEV1FVC_BASE_PCT) &
    !is.na(RESP_SYMP_BASE) &
    !is.na(TB_HX_BASE) &
    !is.na(ASTHMA_BASE) &
    !is.na(CVD_BASE) &
    !is.na(HTN_BASE) &
    !is.na(DM_BASE)
]

if (nrow(joint_data) > 0) {
  joint_data[, GRS_SMOKING_GROUP := factor(
    paste(WEIGHTED_GRS_TERTILE, SMOKE_F_EXPLICIT, sep = " + "),
    levels = c("LOW + Never", "MIDDLE + Never", "HIGH + Never", "LOW + Ever", "MIDDLE + Ever", "HIGH + Ever"),
    labels = c("Low + Never", "Middle + Never", "High + Never", "Low + Ever", "Middle + Ever", "High + Ever")
  )]

  joint_model <- tryCatch(
    glm(
      RAPID_DECLINE_BIN ~ GRS_SMOKING_GROUP + AGE_BASE + factor(SEX_BASE) + BMI_BASE +
        FEV1_BASE_L + FEV1FVC_BASE_PCT + RESP_SYMP_BASE + TB_HX_BASE + ASTHMA_BASE + CVD_BASE + HTN_BASE + DM_BASE,
      data = joint_data,
      family = binomial()
    ),
    error = function(e) NULL
  )

  if (!is.null(joint_model)) {
    joint_coefficients <- as.data.table(summary(joint_model)$coefficients, keep.rownames = "term")
    setnames(joint_coefficients, c("Estimate", "Std. Error", "z value", "Pr(>|z|)"), c("beta", "se", "z", "p"))
    joint_coefficients <- joint_coefficients[grepl("^GRS_SMOKING_GROUP", term)]
    joint_coefficients[, category := sub("^GRS_SMOKING_GROUP", "", term)]
    joint_coefficients[, `:=`(
      OR = exp(beta),
      L95 = exp(beta - 1.96 * se),
      U95 = exp(beta + 1.96 * se)
    )]

    joint_plot_data <- rbind(
      data.table(category = "Low + Never", OR = 1, L95 = 1, U95 = 1, p = NA_real_),
      joint_coefficients[, .(category, OR, L95, U95, p)],
      use.names = TRUE,
      fill = TRUE
    )

    joint_plot_data[, category := factor(
      category,
      levels = c("Low + Never", "Middle + Never", "High + Never", "Low + Ever", "Middle + Ever", "High + Ever")
    )]
    setorder(joint_plot_data, category)

    joint_plot_data[, FDR := NA_real_]
    joint_plot_data[!is.na(p), FDR := p.adjust(p, method = "BH")]
    joint_plot_data[, estimate_text := fifelse(
      category == "Low + Never",
      "Reference",
      sprintf("%.2f (%.2f-%.2f)", OR, L95, U95)
    )]

    joint_plot_export <- joint_plot_data[, .(
      Category = as.character(category),
      OR = sprintf("%.2f", OR),
      `95% CI` = fifelse(category == "Low + Never", "Reference", sprintf("%.2f-%.2f", L95, U95)),
      `P value` = fmt_p(p),
      FDR = fmt_p(FDR),
      estimate_text
    )]

    fwrite(joint_plot_export, file.path(DIR_VALUES, "Figure_5C_joint_GRS_smoking_values.tsv"), sep = "\t")

    figure5c_xmax <- max(joint_plot_data$U95[is.finite(joint_plot_data$U95)], na.rm = TRUE) * 1.45
    figure5c_xmax <- max(figure5c_xmax, 4)

    figure5c_plot <- ggplot(joint_plot_data, aes(x = OR, y = factor(category, levels = rev(levels(category))))) +
      geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35) +
      geom_errorbar(
        data = joint_plot_data[category != "Low + Never"],
        aes(xmin = L95, xmax = U95),
        width = 0.16,
        linewidth = 0.45,
        orientation = "y"
      ) +
      geom_point(size = 2.2) +
      geom_text(
        aes(x = fifelse(category == "Low + Never", 1.08, U95 + 0.12), label = estimate_text),
        hjust = 0,
        size = 3.0
      ) +
      coord_cartesian(xlim = c(0.8, figure5c_xmax)) +
      labs(x = "Adjusted odds ratio (95% CI)", y = NULL) +
      theme_classic(base_size = 11) +
      theme(
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA)
      )

    save_plot_both(figure5c_plot, file.path(DIR_FIG, "Figure_5C_joint_GRS_smoking"), width = 8.0, height = 5.1)
  }
}

# Combined Figure 5 if components exist
if (!is.null(figure5a_plot) && !is.null(figure5b_plot) && !is.null(figure5c_plot)) {
  pdf(file.path(DIR_FIG, "Figure_5_incident_airflow_limitation_joint_risk.pdf"), width = 12, height = 8, bg = "white")
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  print(figure5a_plot, vp = viewport(x = 0.31, y = 0.70, width = 0.58, height = 0.52))
  print(figure5b_plot, vp = viewport(x = 0.78, y = 0.70, width = 0.40, height = 0.42))
  print(figure5c_plot, vp = viewport(x = 0.52, y = 0.23, width = 0.88, height = 0.42))
  grid.text("A", x = 0.02, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
  grid.text("B", x = 0.59, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
  grid.text("C", x = 0.02, y = 0.46, gp = gpar(fontface = "bold", fontsize = 14))
  dev.off()

  png(file.path(DIR_FIG, "Figure_5_incident_airflow_limitation_joint_risk.png"), width = 12, height = 8, units = "in", res = FIGURE_DPI, bg = "white")
  grid.newpage()
  grid.rect(gp = gpar(fill = "white", col = NA))
  print(figure5a_plot, vp = viewport(x = 0.31, y = 0.70, width = 0.58, height = 0.52))
  print(figure5b_plot, vp = viewport(x = 0.78, y = 0.70, width = 0.40, height = 0.42))
  print(figure5c_plot, vp = viewport(x = 0.52, y = 0.23, width = 0.88, height = 0.42))
  grid.text("A", x = 0.02, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
  grid.text("B", x = 0.59, y = 0.97, gp = gpar(fontface = "bold", fontsize = 14))
  grid.text("C", x = 0.02, y = 0.46, gp = gpar(fontface = "bold", fontsize = 14))
  dev.off()
}


###############################################################################
# 16. Figure 6. ROC curves
###############################################################################

logmsg("Creating Figure 6")

roc_plot_data <- copy(roc_coordinates)
if (!all(c("FPR", "Sensitivity", "Model") %in% names(roc_plot_data))) {
  stop("ROC coordinates must contain FPR, Sensitivity, and Model columns.")
}

available_models <- unique(roc_plot_data$Model)
available_models <- available_models[available_models %in% names(MODEL_COLORS)]

auc_lookup <- copy(roc_auc_full)
if (!all(c("Model", "AUC") %in% names(auc_lookup))) {
  stop("ROC AUC table must contain Model and AUC columns.")
}

legend_labels <- setNames(
  paste0(auc_lookup$Model, ": AUC ", sprintf("%.3f", safe_num(auc_lookup$AUC))),
  auc_lookup$Model
)
legend_labels <- legend_labels[names(legend_labels) %in% available_models]

figure6_plot <- ggplot(roc_plot_data, aes(x = FPR, y = Sensitivity, color = Model)) +
  geom_line(linewidth = 1.1) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.55, color = "grey50") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_color_manual(
    values = MODEL_COLORS[available_models],
    labels = legend_labels
  ) +
  labs(
    title = "Figure 6. ROC curves for prediction of rapid FEV1 decline",
    x = "1 - Specificity",
    y = "Sensitivity",
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0),
    panel.grid.minor = element_blank(),
    legend.position = c(0.64, 0.20),
    legend.background = element_rect(fill = "white", color = "grey70", linewidth = 0.4),
    legend.key = element_rect(fill = "white"),
    legend.text = element_text(size = 9),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

save_plot_both(figure6_plot, file.path(DIR_FIG, "Figure_6_ROC_curves_rapid_decline"), width = 6.8, height = 5.8)


###############################################################################
# 17. Supplementary Figures: slope by age/smoking/GRS
###############################################################################

logmsg("Creating supplementary figures")

supp_slope_data <- analysis_dataset[
  !is.na(SMOKE_F_EXPLICIT) &
    !is.na(WEIGHTED_GRS_TERTILE) &
    !is.na(AGE_GROUP_60) &
    !is.na(SLOPE_ML_PER_YEAR)
]

if (nrow(supp_slope_data) > 0) {
  supp_slope_data[, case_label := factor(
    paste(SMOKE_F_EXPLICIT, WEIGHTED_GRS_TERTILE, sep = " / "),
    levels = c("Never / LOW", "Never / MIDDLE", "Never / HIGH", "Ever / LOW", "Ever / MIDDLE", "Ever / HIGH"),
    labels = c("Never / Low", "Never / Middle", "Never / High", "Ever / Low", "Ever / Middle", "Ever / High")
  )]

  supp_fev1_slope_values <- supp_slope_data[, .(
    n = .N,
    mean_slope = mean(SLOPE_ML_PER_YEAR, na.rm = TRUE),
    se_slope = sd(SLOPE_ML_PER_YEAR, na.rm = TRUE) / sqrt(.N)
  ), by = .(case_label, AGE_GROUP_60)]

  supp_fev1_slope_values[, lower := mean_slope - 1.96 * se_slope]
  supp_fev1_slope_values[, upper := mean_slope + 1.96 * se_slope]

  fwrite(supp_fev1_slope_values, file.path(DIR_VALUES, "Supplementary_Figure_FEV1_slope_values.tsv"), sep = "\t")

  supp_fev1_plot <- ggplot(supp_fev1_slope_values, aes(x = AGE_GROUP_60, y = mean_slope, group = 1)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2.2) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.08, linewidth = 0.4) +
    facet_wrap(~case_label, ncol = 3, drop = TRUE) +
    labs(x = "Age group", y = "Annual FEV1 slope (mL/year)") +
    theme_classic(base_size = 11) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )

  save_plot_both(supp_fev1_plot, file.path(DIR_SUPP, "Supplementary_Figure_FEV1_slope_smoking_GRS_age"), width = 11.5, height = 7.2)
}

# FEV1/FVC slope supplementary figure
ratio_slope_data <- spirometry_long[
  !is.na(FEV1FVC_BEST_PCT) & !is.na(YEAR_FROM_BASE),
  if (.N >= 2L) {
    ratio_model <- lm(FEV1FVC_BEST_PCT ~ YEAR_FROM_BASE)
    .(FEV1FVC_SLOPE_PER_YEAR = unname(coef(ratio_model)[2]))
  } else {
    .(FEV1FVC_SLOPE_PER_YEAR = NA_real_)
  },
  by = .(FID, IID)
]

ratio_slope_data <- merge(
  analysis_dataset[, .(FID, IID, SMOKE_F_EXPLICIT, WEIGHTED_GRS_TERTILE, AGE_GROUP_60)],
  ratio_slope_data,
  by = c("FID", "IID"),
  all.x = TRUE,
  sort = FALSE
)

ratio_slope_data <- ratio_slope_data[
  !is.na(SMOKE_F_EXPLICIT) &
    !is.na(WEIGHTED_GRS_TERTILE) &
    !is.na(AGE_GROUP_60) &
    !is.na(FEV1FVC_SLOPE_PER_YEAR)
]

if (nrow(ratio_slope_data) > 0) {
  ratio_slope_data[, case_label := factor(
    paste(SMOKE_F_EXPLICIT, WEIGHTED_GRS_TERTILE, sep = " / "),
    levels = c("Never / LOW", "Never / MIDDLE", "Never / HIGH", "Ever / LOW", "Ever / MIDDLE", "Ever / HIGH"),
    labels = c("Never / Low", "Never / Middle", "Never / High", "Ever / Low", "Ever / Middle", "Ever / High")
  )]

  ratio_age_values <- ratio_slope_data[, .(
    n = .N,
    mean_slope = mean(FEV1FVC_SLOPE_PER_YEAR, na.rm = TRUE),
    se_slope = sd(FEV1FVC_SLOPE_PER_YEAR, na.rm = TRUE) / sqrt(.N)
  ), by = .(case_label, AGE_GROUP_60)]

  ratio_age_values[, lower := mean_slope - 1.96 * se_slope]
  ratio_age_values[, upper := mean_slope + 1.96 * se_slope]

  fwrite(ratio_age_values, file.path(DIR_VALUES, "Supplementary_Figure_FEV1FVC_slope_values.tsv"), sep = "\t")

  supp_ratio_plot <- ggplot(ratio_age_values, aes(x = AGE_GROUP_60, y = mean_slope, group = 1)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_line(linewidth = 0.6) +
    geom_point(size = 2.2) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.08, linewidth = 0.4) +
    facet_wrap(~case_label, ncol = 3, drop = TRUE) +
    labs(x = "Age group", y = "Annual FEV1/FVC slope (%-points/year)") +
    theme_classic(base_size = 11) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )

  save_plot_both(supp_ratio_plot, file.path(DIR_SUPP, "Supplementary_Figure_FEV1FVC_slope_smoking_GRS_age"), width = 11.5, height = 7.2)
}


###############################################################################
# 18. Text template generation removed for code-only release

# 19. Excel workbook
###############################################################################

logmsg("Creating Excel workbook")

if (xlsx_available) {
  workbook <- openxlsx::createWorkbook()

  add_excel_sheet(workbook, "Table1_baseline", table1_export)
  add_excel_sheet(workbook, "Table2_GRS_summary", table2_summary)
  add_excel_sheet(workbook, "Table2_top5_SNPs", table2_compact_snps)
  add_excel_sheet(workbook, "Table3_rapid", table3_export)
  add_excel_sheet(workbook, "Table4_incident", table4_export)
  add_excel_sheet(workbook, "Table5_ROC", table5_export)
  add_excel_sheet(workbook, "Delong", roc_delong)
  add_excel_sheet(workbook, "Phenotype_summary", phenotype_summary)
  add_excel_sheet(workbook, "GWAS_summary", gwas_summary)
  add_excel_sheet(workbook, "Clump_diagnostics", clump_diagnostics)
  add_excel_sheet(workbook, "Score_summary", score_summary)
  add_excel_sheet(workbook, "Analysis_summary", analysis_dataset_summary)
  add_excel_sheet(workbook, "Supp_62SNPs", table2_weighted_snps)
  add_excel_sheet(workbook, "Rapid_all_models", table3_all_export)
  add_excel_sheet(workbook, "Cox_all_models", table4_all_export)
  add_excel_sheet(workbook, "ROC_coordinates", roc_coordinates)

  if (exists("figure2a_export")) add_excel_sheet(workbook, "Fig2A_values", figure2a_export)
  if (exists("figure5b_values")) add_excel_sheet(workbook, "Fig5B_values", figure5b_values)
  if (exists("joint_plot_export")) add_excel_sheet(workbook, "Fig5C_values", joint_plot_export)

  openxlsx::saveWorkbook(
    workbook,
    file.path(DIR_EXCEL, "KoGES_RapidDecline_Tables_Figures.xlsx"),
    overwrite = TRUE
  )
}


###############################################################################
# 20. Output manifest and session info
###############################################################################

manifest <- data.table(file = list.files(OUT_ROOT, recursive = TRUE))
manifest[, size_bytes := file.info(file.path(OUT_ROOT, file))$size]
fwrite(manifest, file.path(OUT_ROOT, "manifest.tsv"), sep = "\t")

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_ROOT, "sessionInfo_FiguresTables.txt")
)


###############################################################################
# 21. Console summary
###############################################################################

logmsg("DONE")
logmsg("Figure/table output root: ", normalizePath(OUT_ROOT, winslash = "/", mustWork = FALSE))
logmsg("Tables: ", normalizePath(DIR_TABLE, winslash = "/", mustWork = FALSE))
logmsg("Figures: ", normalizePath(DIR_FIG, winslash = "/", mustWork = FALSE))
logmsg("Supplementary: ", normalizePath(DIR_SUPP, winslash = "/", mustWork = FALSE))
logmsg("Excel workbook: ", normalizePath(DIR_EXCEL, winslash = "/", mustWork = FALSE))
