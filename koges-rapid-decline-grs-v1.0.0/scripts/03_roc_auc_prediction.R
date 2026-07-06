############################################################
# 04_ROC_AUC_rapid_decline_prediction.R
#
# Project:
#   KoGES rapid FEV1 decline-derived GRS study
#
# Purpose:
#   Evaluate incremental predictive value of genetic risk scores
#   for rapid FEV1 decline using ROC/AUC analysis.
#
# Input:
#   results/koges_rapid_decline_v1_0_0/
#     2_gwas_clumping_grs/6_dataset/analysis_dataset_with_scores.tsv
#
# Main models:
#   Model 1: Age + Sex + BMI
#   Model 2: Model 1 + Smoking
#   Model 3: Model 2 + 62-SNP weighted GRS
#
# Optional model:
#   Model 4: Model 2 + 5-SNP risk allele score
#
# Main outputs:
#   - ROC curves
#   - AUC and 95% CI
#   - Paired DeLong test
#       Model 1 vs Model 2
#       Model 2 vs Model 3
#       Model 2 vs Model 4, if available
#   - Report-ready tables
#
# Important:
#   - Model 1-3 are fitted and compared in the same complete-case
#     dataset.
#   - Model 4 is optional. If the 5-SNP score has a different
#     missingness pattern, Model 2 is refitted in the Model 4
#     complete-case dataset before Model 2 vs Model 4 DeLong test.
#
# Suggested run order:
#   01_prepare_phenotype_from_raw.R
#   02_run_gwas_clumping_grs.R
#   03_make_tables_figures.R
#   04_ROC_AUC_rapid_decline_prediction.R
############################################################


############################################################
# Module 00. Clean environment and package check
############################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

required_packages <- c("data.table", "pROC", "ggplot2", "grid")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop("Install required packages first: ", paste(missing_packages, collapse = ", "))
}

library(data.table)
library(pROC)
library(ggplot2)
library(grid)

setDTthreads(0L)

xlsx_available <- requireNamespace("openxlsx", quietly = TRUE)
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf


############################################################
# Module 01. Project paths and analysis settings
############################################################

project_root <- Sys.getenv("KOGES_PROJECT_ROOT", unset = getwd())
project_root <- normalizePath(project_root, winslash = "/", mustWork = TRUE)

data_dir <- Sys.getenv("KOGES_DATA_DIR", unset = file.path(project_root, "data"))
data_dir <- normalizePath(data_dir, winslash = "/", mustWork = FALSE)

output_root <- Sys.getenv(
  "KOGES_OUTPUT_DIR",
  unset = file.path(project_root, "results", "koges_rapid_decline_v1_0_0")
)
output_root <- normalizePath(output_root, winslash = "/", mustWork = FALSE)

analysis_dir <- file.path(output_root, "2_gwas_clumping_grs")
analysis_dataset_file <- file.path(analysis_dir, "6_dataset", "analysis_dataset_with_scores.tsv")

output_dir <- file.path(output_root, "4_roc_auc_prediction")
table_dir <- file.path(output_dir, "Tables")
figure_dir <- file.path(output_dir, "Figures")
model_dir <- file.path(output_dir, "Model_summaries")
supplementary_dir <- file.path(output_dir, "Supplementary")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supplementary_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Main variable settings
# ------------------------------------------------------------

outcome_variable <- "RAPID_DECLINE_BIN"

age_variable <- "AGE_BASE"
sex_variable <- "SEX_BASE"
bmi_variable <- "BMI_BASE"

# Smoking choice:
#   Default = SMOKE_BIN, matching the existing GWAS/logistic pipeline.
#   Alternative = PACKYEAR_BASE0 or PACKYEAR_BASE0_LOG1P for pack-years.
#   In the later report, main ROC models used smoking status unless otherwise specified.
smoking_variable <- "SMOKE_BIN"
smoking_is_categorical <- TRUE

# To use pack-years instead, use:
# smoking_variable <- "PACKYEAR_BASE0"
# smoking_is_categorical <- FALSE

# Genetic score variables:
#   WEIGHTED_GRS_Z is the standardized 62-SNP weighted GRS produced in 02.
#   COMPACT_PRS_RAW is the unweighted 5-SNP risk/effect allele count.
weighted_grs_variable <- "WEIGHTED_GRS_Z"
score5_variable <- "COMPACT_PRS_RAW"

# If preferred, Model 4 can use standardized compact score instead:
# score5_variable <- "COMPACT_PRS_Z"

# Figure settings
figure_width <- 6.8
figure_height <- 5.8
figure_dpi <- 1200

model_colors <- c(
  "Model 1" = "#4D4D4D",
  "Model 2" = "#0072B2",
  "Model 3" = "#D55E00",
  "Model 4" = "#009E73"
)


############################################################
# Module 02. Input file check and load analysis dataset
############################################################

input_file_check <- data.table(
  file = analysis_dataset_file,
  exists = file.exists(analysis_dataset_file)
)

fwrite(
  input_file_check,
  file.path(output_dir, "input_file_check.tsv"),
  sep = "\t"
)

if (!file.exists(analysis_dataset_file)) {
  stop(
    "Required input file was not found: ", analysis_dataset_file, "\n",
    "Please run 02_run_gwas_clumping_grs.R first."
  )
}

analysis_dataset <- fread(file = analysis_dataset_file)

message("Loaded analysis dataset: ", analysis_dataset_file)
message("N rows: ", nrow(analysis_dataset))
message("N columns: ", ncol(analysis_dataset))


############################################################
# Module 03. Required variable check
############################################################

required_main_variables <- c(
  outcome_variable,
  age_variable,
  sex_variable,
  bmi_variable,
  smoking_variable,
  weighted_grs_variable
)

missing_main_variables <- setdiff(required_main_variables, names(analysis_dataset))

variable_check_main <- data.table(
  variable = required_main_variables,
  exists = required_main_variables %in% names(analysis_dataset)
)

fwrite(
  variable_check_main,
  file.path(output_dir, "required_variable_check_main_models.tsv"),
  sep = "\t"
)

if (length(missing_main_variables) > 0) {
  stop(
    "The following required variables are missing from analysis_dataset_with_scores.tsv: ",
    paste(missing_main_variables, collapse = ", ")
  )
}

model4_available <- score5_variable %in% names(analysis_dataset)

variable_check_model4 <- data.table(
  variable = score5_variable,
  exists = model4_available
)

fwrite(
  variable_check_model4,
  file.path(output_dir, "required_variable_check_optional_model4.tsv"),
  sep = "\t"
)

if (!model4_available) {
  message("Optional Model 4 will be skipped because this variable is missing: ", score5_variable)
}


############################################################
# Module 04. Format variables
############################################################

analysis_dataset[, ROC_OUTCOME := suppressWarnings(as.integer(get(outcome_variable)))]

valid_outcome_values <- sort(unique(na.omit(analysis_dataset$ROC_OUTCOME)))

if (!all(valid_outcome_values %in% c(0L, 1L))) {
  stop(
    "Outcome must be coded as 0/1. Current non-missing values are: ",
    paste(valid_outcome_values, collapse = ", ")
  )
}

analysis_dataset[, ROC_AGE := suppressWarnings(as.numeric(get(age_variable)))]
analysis_dataset[, ROC_SEX := factor(get(sex_variable))]
analysis_dataset[, ROC_BMI := suppressWarnings(as.numeric(get(bmi_variable)))]

if (smoking_is_categorical) {
  analysis_dataset[, ROC_SMOKING := factor(get(smoking_variable))]
  smoking_label <- "smoking status"
} else {
  analysis_dataset[, ROC_SMOKING := suppressWarnings(as.numeric(get(smoking_variable)))]
  smoking_label <- "pack-years"
}

analysis_dataset[, ROC_WEIGHTED_GRS_62 := suppressWarnings(as.numeric(get(weighted_grs_variable)))]

if (model4_available) {
  analysis_dataset[, ROC_SCORE5 := suppressWarnings(as.numeric(get(score5_variable)))]
}

outcome_distribution <- analysis_dataset[, .N, by = ROC_OUTCOME][order(ROC_OUTCOME)]
outcome_distribution[, outcome_label := fifelse(
  ROC_OUTCOME == 1L,
  "Rapid FEV1 decline",
  "Non-rapid FEV1 decline"
)]

fwrite(
  outcome_distribution[, .(outcome_label, ROC_OUTCOME, N)],
  file.path(table_dir, "Outcome_distribution_raw.tsv"),
  sep = "\t"
)


############################################################
# Module 05. Main complete-case dataset for Model 1-3
############################################################

main_variables_for_complete_case <- c(
  "FID",
  "IID",
  "ROC_OUTCOME",
  "ROC_AGE",
  "ROC_SEX",
  "ROC_BMI",
  "ROC_SMOKING",
  "ROC_WEIGHTED_GRS_62"
)

analysis_main <- analysis_dataset[
  complete.cases(analysis_dataset[, ..main_variables_for_complete_case]),
  ..main_variables_for_complete_case
]

if (nrow(analysis_main) == 0L) {
  stop("The main complete-case dataset for Model 1-3 has 0 rows.")
}

if (length(unique(analysis_main$ROC_OUTCOME)) < 2L) {
  stop("The main complete-case dataset does not contain both rapid and non-rapid groups.")
}

if (length(unique(analysis_main$ROC_SEX)) < 2L) {
  stop("The main complete-case dataset contains only one sex level. Model fitting is not valid.")
}

if (smoking_is_categorical && length(unique(analysis_main$ROC_SMOKING)) < 2L) {
  stop("The main complete-case dataset contains only one smoking level. Model fitting is not valid.")
}

n_main_total <- nrow(analysis_main)
n_main_events <- sum(analysis_main$ROC_OUTCOME == 1L)
n_main_controls <- sum(analysis_main$ROC_OUTCOME == 0L)

sample_summary_main <- data.table(
  dataset = "Main complete-case dataset for Model 1-3",
  N_total = n_main_total,
  N_rapid_decline = n_main_events,
  N_non_rapid_decline = n_main_controls,
  outcome_variable = outcome_variable,
  age_variable = age_variable,
  sex_variable = sex_variable,
  bmi_variable = bmi_variable,
  smoking_variable = smoking_variable,
  smoking_variable_type = fifelse(smoking_is_categorical, "categorical", "numeric"),
  weighted_grs_variable = weighted_grs_variable
)

fwrite(
  sample_summary_main,
  file.path(table_dir, "Sample_summary_main_Model1_3.tsv"),
  sep = "\t"
)


############################################################
# Module 06. Fit Model 1-3
############################################################

model1 <- glm(
  ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI,
  data = analysis_main,
  family = binomial()
)

model2 <- glm(
  ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING,
  data = analysis_main,
  family = binomial()
)

model3 <- glm(
  ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING + ROC_WEIGHTED_GRS_62,
  data = analysis_main,
  family = binomial()
)

analysis_main[, pred_model1 := predict(model1, newdata = analysis_main, type = "response")]
analysis_main[, pred_model2 := predict(model2, newdata = analysis_main, type = "response")]
analysis_main[, pred_model3 := predict(model3, newdata = analysis_main, type = "response")]

fwrite(
  analysis_main,
  file.path(supplementary_dir, "Main_complete_case_predictions_Model1_3.tsv"),
  sep = "\t"
)


############################################################
# Module 07. ROC/AUC and paired DeLong test for Model 1-3
############################################################

roc_model1 <- roc(
  response = analysis_main$ROC_OUTCOME,
  predictor = analysis_main$pred_model1,
  levels = c(0, 1),
  direction = "<",
  quiet = TRUE,
  ci = TRUE
)

roc_model2 <- roc(
  response = analysis_main$ROC_OUTCOME,
  predictor = analysis_main$pred_model2,
  levels = c(0, 1),
  direction = "<",
  quiet = TRUE,
  ci = TRUE
)

roc_model3 <- roc(
  response = analysis_main$ROC_OUTCOME,
  predictor = analysis_main$pred_model3,
  levels = c(0, 1),
  direction = "<",
  quiet = TRUE,
  ci = TRUE
)

auc_model1 <- as.numeric(auc(roc_model1))
auc_model2 <- as.numeric(auc(roc_model2))
auc_model3 <- as.numeric(auc(roc_model3))

ci_model1 <- as.numeric(ci.auc(roc_model1))
ci_model2 <- as.numeric(ci.auc(roc_model2))
ci_model3 <- as.numeric(ci.auc(roc_model3))

delong_model1_vs_model2 <- roc.test(
  roc_model1,
  roc_model2,
  method = "delong",
  paired = TRUE
)

delong_model2_vs_model3 <- roc.test(
  roc_model2,
  roc_model3,
  method = "delong",
  paired = TRUE
)


############################################################
# Module 08. Optional Model 4: 5-SNP risk allele score
############################################################

if (model4_available) {

  model4_variables_for_complete_case <- c(
    "FID",
    "IID",
    "ROC_OUTCOME",
    "ROC_AGE",
    "ROC_SEX",
    "ROC_BMI",
    "ROC_SMOKING",
    "ROC_SCORE5"
  )

  analysis_model4 <- analysis_dataset[
    complete.cases(analysis_dataset[, ..model4_variables_for_complete_case]),
    ..model4_variables_for_complete_case
  ]

  if (nrow(analysis_model4) == 0L) {
    warning("The Model 4 complete-case dataset has 0 rows. Model 4 will be skipped.")
    model4_available <- FALSE
  } else if (length(unique(analysis_model4$ROC_OUTCOME)) < 2L) {
    warning("The Model 4 complete-case dataset does not contain both outcome classes. Model 4 will be skipped.")
    model4_available <- FALSE
  } else if (length(unique(analysis_model4$ROC_SEX)) < 2L) {
    warning("The Model 4 complete-case dataset contains only one sex level. Model 4 will be skipped.")
    model4_available <- FALSE
  } else if (smoking_is_categorical && length(unique(analysis_model4$ROC_SMOKING)) < 2L) {
    warning("The Model 4 complete-case dataset contains only one smoking level. Model 4 will be skipped.")
    model4_available <- FALSE
  }
}

if (model4_available) {

  n_model4_total <- nrow(analysis_model4)
  n_model4_events <- sum(analysis_model4$ROC_OUTCOME == 1L)
  n_model4_controls <- sum(analysis_model4$ROC_OUTCOME == 0L)

  sample_summary_model4 <- data.table(
    dataset = "Optional complete-case dataset for Model 2 vs Model 4",
    N_total = n_model4_total,
    N_rapid_decline = n_model4_events,
    N_non_rapid_decline = n_model4_controls,
    outcome_variable = outcome_variable,
    age_variable = age_variable,
    sex_variable = sex_variable,
    bmi_variable = bmi_variable,
    smoking_variable = smoking_variable,
    smoking_variable_type = fifelse(smoking_is_categorical, "categorical", "numeric"),
    score5_variable = score5_variable
  )

  fwrite(
    sample_summary_model4,
    file.path(table_dir, "Sample_summary_optional_Model4.tsv"),
    sep = "\t"
  )

  # Refit Model 2 in the Model 4 complete-case dataset for paired comparison.
  model2_refit_for_model4 <- glm(
    ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING,
    data = analysis_model4,
    family = binomial()
  )

  model4 <- glm(
    ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING + ROC_SCORE5,
    data = analysis_model4,
    family = binomial()
  )

  analysis_model4[, pred_model2_refit_for_model4 := predict(model2_refit_for_model4, newdata = analysis_model4, type = "response")]
  analysis_model4[, pred_model4 := predict(model4, newdata = analysis_model4, type = "response")]

  fwrite(
    analysis_model4,
    file.path(supplementary_dir, "Optional_Model4_complete_case_predictions.tsv"),
    sep = "\t"
  )

  roc_model2_refit_for_model4 <- roc(
    response = analysis_model4$ROC_OUTCOME,
    predictor = analysis_model4$pred_model2_refit_for_model4,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE,
    ci = TRUE
  )

  roc_model4 <- roc(
    response = analysis_model4$ROC_OUTCOME,
    predictor = analysis_model4$pred_model4,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE,
    ci = TRUE
  )

  auc_model2_refit_for_model4 <- as.numeric(auc(roc_model2_refit_for_model4))
  auc_model4 <- as.numeric(auc(roc_model4))

  ci_model2_refit_for_model4 <- as.numeric(ci.auc(roc_model2_refit_for_model4))
  ci_model4 <- as.numeric(ci.auc(roc_model4))

  delong_model2_vs_model4 <- roc.test(
    roc_model2_refit_for_model4,
    roc_model4,
    method = "delong",
    paired = TRUE
  )
}


############################################################
# Module 09. Main AUC result table
############################################################

auc_result_main <- data.table(
  Model = c("Model 1", "Model 2", "Model 3"),
  Variables = c(
    "Age, sex, BMI",
    paste0("Age, sex, BMI, ", smoking_label),
    paste0("Age, sex, BMI, ", smoking_label, ", 62-SNP weighted GRS")
  ),
  Dataset = "Main complete-case dataset for Model 1-3",
  N = c(n_main_total, n_main_total, n_main_total),
  Events = c(n_main_events, n_main_events, n_main_events),
  Controls = c(n_main_controls, n_main_controls, n_main_controls),
  AUC = c(auc_model1, auc_model2, auc_model3),
  CI_low = c(ci_model1[1], ci_model2[1], ci_model3[1]),
  CI_high = c(ci_model1[3], ci_model2[3], ci_model3[3]),
  Delta_AUC = c(
    NA_real_,
    auc_model2 - auc_model1,
    auc_model3 - auc_model2
  ),
  Delta_AUC_reference = c(
    "Reference",
    "Model 1",
    "Model 2"
  ),
  P_for_Delta_AUC = c(
    NA_real_,
    delong_model1_vs_model2$p.value,
    delong_model2_vs_model3$p.value
  )
)

if (model4_available) {

  auc_result_model4 <- data.table(
    Model = "Model 4",
    Variables = paste0("Age, sex, BMI, ", smoking_label, ", 5-SNP risk allele score"),
    Dataset = "Optional complete-case dataset for Model 2 vs Model 4",
    N = n_model4_total,
    Events = n_model4_events,
    Controls = n_model4_controls,
    AUC = auc_model4,
    CI_low = ci_model4[1],
    CI_high = ci_model4[3],
    Delta_AUC = auc_model4 - auc_model2_refit_for_model4,
    Delta_AUC_reference = "Model 2 refit in Model 4 complete-case dataset",
    P_for_Delta_AUC = delong_model2_vs_model4$p.value
  )

  auc_result <- rbind(
    auc_result_main,
    auc_result_model4,
    use.names = TRUE,
    fill = TRUE
  )

} else {

  auc_result <- copy(auc_result_main)
}

auc_result[, AUC_95CI := sprintf("%.3f (%.3f-%.3f)", AUC, CI_low, CI_high)]
auc_result[, Delta_AUC_formatted := fifelse(
  is.na(Delta_AUC),
  "Reference",
  sprintf("%+.3f", Delta_AUC)
)]
auc_result[, P_for_Delta_AUC_formatted := fifelse(
  is.na(P_for_Delta_AUC),
  "\u2014",
  fifelse(P_for_Delta_AUC < 0.001, "<0.001", sprintf("%.3f", P_for_Delta_AUC))
)]

reporting_table <- auc_result[, .(
  Model,
  Variables,
  AUC = AUC_95CI,
  Delta_AUC = Delta_AUC_formatted,
  `P for Delta AUC` = P_for_Delta_AUC_formatted
)]

fwrite(
  auc_result,
  file.path(table_dir, "ROC_AUC_results_full.tsv"),
  sep = "\t"
)

fwrite(
  reporting_table,
  file.path(table_dir, "Table_ROC_AUC_for_reporting.tsv"),
  sep = "\t"
)


############################################################
# Module 10. DeLong comparison table
############################################################

delong_comparison_main <- data.table(
  Comparison = c("Model 1 vs Model 2", "Model 2 vs Model 3"),
  Dataset = c(
    "Main complete-case dataset for Model 1-3",
    "Main complete-case dataset for Model 1-3"
  ),
  Interpretation = c(
    paste0("Incremental predictive value of ", smoking_label),
    "Incremental predictive value of 62-SNP weighted GRS"
  ),
  N = c(n_main_total, n_main_total),
  Events = c(n_main_events, n_main_events),
  Controls = c(n_main_controls, n_main_controls),
  AUC_reference_model = c(auc_model1, auc_model2),
  AUC_extended_model = c(auc_model2, auc_model3),
  Delta_AUC = c(
    auc_model2 - auc_model1,
    auc_model3 - auc_model2
  ),
  P_DeLong = c(
    delong_model1_vs_model2$p.value,
    delong_model2_vs_model3$p.value
  )
)

if (model4_available) {

  delong_comparison_model4 <- data.table(
    Comparison = "Model 2 vs Model 4",
    Dataset = "Optional complete-case dataset for Model 2 vs Model 4",
    Interpretation = "Incremental predictive value of 5-SNP risk allele score",
    N = n_model4_total,
    Events = n_model4_events,
    Controls = n_model4_controls,
    AUC_reference_model = auc_model2_refit_for_model4,
    AUC_extended_model = auc_model4,
    Delta_AUC = auc_model4 - auc_model2_refit_for_model4,
    P_DeLong = delong_model2_vs_model4$p.value
  )

  delong_comparison <- rbind(
    delong_comparison_main,
    delong_comparison_model4,
    use.names = TRUE,
    fill = TRUE
  )

} else {

  delong_comparison <- copy(delong_comparison_main)
}

delong_comparison[, Delta_AUC_formatted := sprintf("%+.3f", Delta_AUC)]
delong_comparison[, P_DeLong_formatted := fifelse(
  P_DeLong < 0.001,
  "<0.001",
  sprintf("%.3f", P_DeLong)
)]

fwrite(
  delong_comparison,
  file.path(table_dir, "ROC_AUC_DeLong_comparisons.tsv"),
  sep = "\t"
)


############################################################
# Module 11. ROC coordinates for main Model 1-3 figure
############################################################

roc_coordinates_main <- rbindlist(
  list(
    data.table(
      FPR = 1 - roc_model1$specificities,
      Sensitivity = roc_model1$sensitivities,
      Model = "Model 1"
    ),
    data.table(
      FPR = 1 - roc_model2$specificities,
      Sensitivity = roc_model2$sensitivities,
      Model = "Model 2"
    ),
    data.table(
      FPR = 1 - roc_model3$specificities,
      Sensitivity = roc_model3$sensitivities,
      Model = "Model 3"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

setorder(roc_coordinates_main, Model, FPR, Sensitivity)

fwrite(
  roc_coordinates_main,
  file.path(supplementary_dir, "ROC_coordinates_main_Model1_3.tsv"),
  sep = "\t"
)


############################################################
# Module 12. Figure 6A: ROC curves for main Model 1-3
############################################################

legend_labels_main <- c(
  "Model 1" = sprintf("Model 1: AUC %.3f", auc_model1),
  "Model 2" = sprintf("Model 2: AUC %.3f", auc_model2),
  "Model 3" = sprintf("Model 3: AUC %.3f", auc_model3)
)

figure6a <- ggplot(
  roc_coordinates_main,
  aes(x = FPR, y = Sensitivity, color = Model)
) +
  geom_line(linewidth = 1.1) +
  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.55,
    color = "grey50"
  ) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_color_manual(
    values = model_colors[c("Model 1", "Model 2", "Model 3")],
    labels = legend_labels_main
  ) +
  labs(
    title = "ROC curves for prediction of rapid FEV1 decline",
    subtitle = "Main complete-case dataset for Model 1-3",
    x = "1 - Specificity",
    y = "Sensitivity",
    color = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0),
    plot.subtitle = element_text(hjust = 0),
    panel.grid.minor = element_blank(),
    legend.position = c(0.64, 0.20),
    legend.background = element_rect(fill = "white", color = "grey70", linewidth = 0.4),
    legend.key = element_rect(fill = "white"),
    legend.text = element_text(size = 9)
  )

ggsave(
  file.path(figure_dir, "Figure_6A_ROC_curves_main_Model1_3.pdf"),
  figure6a,
  width = figure_width,
  height = figure_height,
  units = "in",
  device = pdf_device,
  bg = "white"
)

ggsave(
  file.path(figure_dir, "Figure_6A_ROC_curves_main_Model1_3.png"),
  figure6a,
  width = figure_width,
  height = figure_height,
  units = "in",
  dpi = figure_dpi,
  bg = "white"
)


############################################################
# Module 13. Optional same-sample ROC figure for Model 1-4
############################################################

same_sample_model4_figure_available <- FALSE

if (model4_available) {

  all_model_variables_for_complete_case <- c(
    "FID",
    "IID",
    "ROC_OUTCOME",
    "ROC_AGE",
    "ROC_SEX",
    "ROC_BMI",
    "ROC_SMOKING",
    "ROC_WEIGHTED_GRS_62",
    "ROC_SCORE5"
  )

  analysis_all_models <- analysis_dataset[
    complete.cases(analysis_dataset[, ..all_model_variables_for_complete_case]),
    ..all_model_variables_for_complete_case
  ]

  if (
    nrow(analysis_all_models) > 0L &&
    length(unique(analysis_all_models$ROC_OUTCOME)) == 2L &&
    length(unique(analysis_all_models$ROC_SEX)) >= 2L &&
    (!smoking_is_categorical || length(unique(analysis_all_models$ROC_SMOKING)) >= 2L)
  ) {

    same_sample_model4_figure_available <- TRUE

    model1_all <- glm(
      ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI,
      data = analysis_all_models,
      family = binomial()
    )

    model2_all <- glm(
      ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING,
      data = analysis_all_models,
      family = binomial()
    )

    model3_all <- glm(
      ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING + ROC_WEIGHTED_GRS_62,
      data = analysis_all_models,
      family = binomial()
    )

    model4_all <- glm(
      ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING + ROC_SCORE5,
      data = analysis_all_models,
      family = binomial()
    )

    analysis_all_models[, pred_model1_all := predict(model1_all, newdata = analysis_all_models, type = "response")]
    analysis_all_models[, pred_model2_all := predict(model2_all, newdata = analysis_all_models, type = "response")]
    analysis_all_models[, pred_model3_all := predict(model3_all, newdata = analysis_all_models, type = "response")]
    analysis_all_models[, pred_model4_all := predict(model4_all, newdata = analysis_all_models, type = "response")]

    roc_model1_all <- roc(
      response = analysis_all_models$ROC_OUTCOME,
      predictor = analysis_all_models$pred_model1_all,
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE,
      ci = TRUE
    )

    roc_model2_all <- roc(
      response = analysis_all_models$ROC_OUTCOME,
      predictor = analysis_all_models$pred_model2_all,
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE,
      ci = TRUE
    )

    roc_model3_all <- roc(
      response = analysis_all_models$ROC_OUTCOME,
      predictor = analysis_all_models$pred_model3_all,
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE,
      ci = TRUE
    )

    roc_model4_all <- roc(
      response = analysis_all_models$ROC_OUTCOME,
      predictor = analysis_all_models$pred_model4_all,
      levels = c(0, 1),
      direction = "<",
      quiet = TRUE,
      ci = TRUE
    )

    auc_model1_all <- as.numeric(auc(roc_model1_all))
    auc_model2_all <- as.numeric(auc(roc_model2_all))
    auc_model3_all <- as.numeric(auc(roc_model3_all))
    auc_model4_all <- as.numeric(auc(roc_model4_all))

    ci_model1_all <- as.numeric(ci.auc(roc_model1_all))
    ci_model2_all <- as.numeric(ci.auc(roc_model2_all))
    ci_model3_all <- as.numeric(ci.auc(roc_model3_all))
    ci_model4_all <- as.numeric(ci.auc(roc_model4_all))

    delong_model1_vs_model2_all <- roc.test(
      roc_model1_all,
      roc_model2_all,
      method = "delong",
      paired = TRUE
    )

    delong_model2_vs_model3_all <- roc.test(
      roc_model2_all,
      roc_model3_all,
      method = "delong",
      paired = TRUE
    )

    delong_model2_vs_model4_all <- roc.test(
      roc_model2_all,
      roc_model4_all,
      method = "delong",
      paired = TRUE
    )

    n_all_models_total <- nrow(analysis_all_models)
    n_all_models_events <- sum(analysis_all_models$ROC_OUTCOME == 1L)
    n_all_models_controls <- sum(analysis_all_models$ROC_OUTCOME == 0L)

    same_sample_result_table <- data.table(
      Model = c("Model 1", "Model 2", "Model 3", "Model 4"),
      Variables = c(
        "Age, sex, BMI",
        paste0("Age, sex, BMI, ", smoking_label),
        paste0("Age, sex, BMI, ", smoking_label, ", 62-SNP weighted GRS"),
        paste0("Age, sex, BMI, ", smoking_label, ", 5-SNP risk allele score")
      ),
      Dataset = "Same complete-case dataset for Model 1-4 visualization",
      N = n_all_models_total,
      Events = n_all_models_events,
      Controls = n_all_models_controls,
      AUC = c(auc_model1_all, auc_model2_all, auc_model3_all, auc_model4_all),
      CI_low = c(ci_model1_all[1], ci_model2_all[1], ci_model3_all[1], ci_model4_all[1]),
      CI_high = c(ci_model1_all[3], ci_model2_all[3], ci_model3_all[3], ci_model4_all[3]),
      Delta_AUC = c(
        NA_real_,
        auc_model2_all - auc_model1_all,
        auc_model3_all - auc_model2_all,
        auc_model4_all - auc_model2_all
      ),
      Delta_AUC_reference = c("Reference", "Model 1", "Model 2", "Model 2"),
      P_for_Delta_AUC = c(
        NA_real_,
        delong_model1_vs_model2_all$p.value,
        delong_model2_vs_model3_all$p.value,
        delong_model2_vs_model4_all$p.value
      )
    )

    same_sample_result_table[, AUC_95CI := sprintf("%.3f (%.3f-%.3f)", AUC, CI_low, CI_high)]
    same_sample_result_table[, Delta_AUC_formatted := fifelse(is.na(Delta_AUC), "Reference", sprintf("%+.3f", Delta_AUC))]
    same_sample_result_table[, P_for_Delta_AUC_formatted := fifelse(
      is.na(P_for_Delta_AUC),
      "\u2014",
      fifelse(P_for_Delta_AUC < 0.001, "<0.001", sprintf("%.3f", P_for_Delta_AUC))
    )]

    fwrite(
      same_sample_result_table,
      file.path(table_dir, "ROC_AUC_same_sample_Model1_4_for_visualization.tsv"),
      sep = "\t"
    )

    fwrite(
      analysis_all_models,
      file.path(supplementary_dir, "Same_sample_predictions_Model1_4_for_visualization.tsv"),
      sep = "\t"
    )

    roc_coordinates_all <- rbindlist(
      list(
        data.table(
          FPR = 1 - roc_model1_all$specificities,
          Sensitivity = roc_model1_all$sensitivities,
          Model = "Model 1"
        ),
        data.table(
          FPR = 1 - roc_model2_all$specificities,
          Sensitivity = roc_model2_all$sensitivities,
          Model = "Model 2"
        ),
        data.table(
          FPR = 1 - roc_model3_all$specificities,
          Sensitivity = roc_model3_all$sensitivities,
          Model = "Model 3"
        ),
        data.table(
          FPR = 1 - roc_model4_all$specificities,
          Sensitivity = roc_model4_all$sensitivities,
          Model = "Model 4"
        )
      ),
      use.names = TRUE,
      fill = TRUE
    )

    setorder(roc_coordinates_all, Model, FPR, Sensitivity)

    fwrite(
      roc_coordinates_all,
      file.path(supplementary_dir, "ROC_coordinates_same_sample_Model1_4.tsv"),
      sep = "\t"
    )

    legend_labels_all <- c(
      "Model 1" = sprintf("Model 1: AUC %.3f", auc_model1_all),
      "Model 2" = sprintf("Model 2: AUC %.3f", auc_model2_all),
      "Model 3" = sprintf("Model 3: AUC %.3f", auc_model3_all),
      "Model 4" = sprintf("Model 4: AUC %.3f", auc_model4_all)
    )

    figure6b <- ggplot(
      roc_coordinates_all,
      aes(x = FPR, y = Sensitivity, color = Model)
    ) +
      geom_line(linewidth = 1.1) +
      geom_abline(
        intercept = 0,
        slope = 1,
        linetype = "dashed",
        linewidth = 0.55,
        color = "grey50"
      ) +
      coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
      scale_color_manual(
        values = model_colors[c("Model 1", "Model 2", "Model 3", "Model 4")],
        labels = legend_labels_all
      ) +
      labs(
        title = "ROC curves for prediction of rapid FEV1 decline",
        subtitle = "Same complete-case dataset for Model 1-4",
        x = "1 - Specificity",
        y = "Sensitivity",
        color = NULL
      ) +
      theme_bw(base_size = 12) +
      theme(
        plot.title = element_text(face = "bold", hjust = 0),
        plot.subtitle = element_text(hjust = 0),
        panel.grid.minor = element_blank(),
        legend.position = c(0.64, 0.20),
        legend.background = element_rect(fill = "white", color = "grey70", linewidth = 0.4),
        legend.key = element_rect(fill = "white"),
        legend.text = element_text(size = 9)
      )

    ggsave(
      file.path(figure_dir, "Figure_6B_ROC_curves_same_sample_Model1_4.pdf"),
      figure6b,
      width = figure_width,
      height = figure_height,
      units = "in",
      device = pdf_device,
      bg = "white"
    )

    ggsave(
      file.path(figure_dir, "Figure_6B_ROC_curves_same_sample_Model1_4.png"),
      figure6b,
      width = figure_width,
      height = figure_height,
      units = "in",
      dpi = figure_dpi,
      bg = "white"
    )

  } else {

    warning("Same-sample Model 1-4 ROC figure could not be created because complete-case requirements were not met.")
  }
}


############################################################
# Module 14. Save model summaries
############################################################

capture.output(
  summary(model1),
  file = file.path(model_dir, "Model1_logistic_summary.txt")
)

capture.output(
  summary(model2),
  file = file.path(model_dir, "Model2_logistic_summary.txt")
)

capture.output(
  summary(model3),
  file = file.path(model_dir, "Model3_logistic_summary.txt")
)

if (model4_available) {

  capture.output(
    summary(model2_refit_for_model4),
    file = file.path(model_dir, "Model2_refit_for_Model4_comparison_summary.txt")
  )

  capture.output(
    summary(model4),
    file = file.path(model_dir, "Model4_logistic_summary.txt")
  )
}

if (same_sample_model4_figure_available) {

  capture.output(
    summary(model1_all),
    file = file.path(model_dir, "Same_sample_Model1_logistic_summary.txt")
  )

  capture.output(
    summary(model2_all),
    file = file.path(model_dir, "Same_sample_Model2_logistic_summary.txt")
  )

  capture.output(
    summary(model3_all),
    file = file.path(model_dir, "Same_sample_Model3_logistic_summary.txt")
  )

  capture.output(
    summary(model4_all),
    file = file.path(model_dir, "Same_sample_Model4_logistic_summary.txt")
  )
}


############################################################
# Module 15. Excel workbook
############################################################

if (xlsx_available) {

  workbook <- openxlsx::createWorkbook()

  openxlsx::addWorksheet(workbook, "Sample_main")
  openxlsx::writeData(workbook, "Sample_main", sample_summary_main)

  if (model4_available) {
    openxlsx::addWorksheet(workbook, "Sample_Model4")
    openxlsx::writeData(workbook, "Sample_Model4", sample_summary_model4)
  }

  openxlsx::addWorksheet(workbook, "AUC_full")
  openxlsx::writeData(workbook, "AUC_full", auc_result)

  openxlsx::addWorksheet(workbook, "Reporting_table")
  openxlsx::writeData(workbook, "Reporting_table", reporting_table)

  openxlsx::addWorksheet(workbook, "DeLong")
  openxlsx::writeData(workbook, "DeLong", delong_comparison)

  openxlsx::addWorksheet(workbook, "ROC_coordinates_main")
  openxlsx::writeData(workbook, "ROC_coordinates_main", roc_coordinates_main)

  if (same_sample_model4_figure_available) {
    openxlsx::addWorksheet(workbook, "AUC_same_sample_1_4")
    openxlsx::writeData(workbook, "AUC_same_sample_1_4", same_sample_result_table)

    openxlsx::addWorksheet(workbook, "ROC_coordinates_1_4")
    openxlsx::writeData(workbook, "ROC_coordinates_1_4", roc_coordinates_all)
  }

  openxlsx::saveWorkbook(
    workbook,
    file.path(output_dir, "ROC_AUC_rapid_decline_prediction_results.xlsx"),
    overwrite = TRUE
  )
}


############################################################
# Module 16. Text template generation removed for code-only release

# Module 17. Manifest and session info
############################################################

manifest <- data.table(file = list.files(output_dir, recursive = TRUE))
manifest[, size_bytes := file.info(file.path(output_dir, file))$size]
fwrite(manifest, file.path(output_dir, "manifest.tsv"), sep = "\t")

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo_4_ROC_AUC_rapid_decline_prediction.txt")
)


############################################################
# Module 18. Console summary
############################################################

message("============================================================")
message("04 ROC/AUC analysis completed.")
message("Output directory: ", normalizePath(output_dir, winslash = "/", mustWork = FALSE))
message("Main complete-case N: ", n_main_total)
message("Main rapid decline events: ", n_main_events)
message("Main non-rapid controls: ", n_main_controls)
message("AUC Model 1: ", sprintf("%.3f", auc_model1))
message("AUC Model 2: ", sprintf("%.3f", auc_model2))
message("AUC Model 3: ", sprintf("%.3f", auc_model3))
message("Delta AUC Model 2 - Model 1: ", sprintf("%+.3f", auc_model2 - auc_model1))
message("DeLong p Model 1 vs Model 2: ", sprintf("%.4g", delong_model1_vs_model2$p.value))
message("Delta AUC Model 3 - Model 2: ", sprintf("%+.3f", auc_model3 - auc_model2))
message("DeLong p Model 2 vs Model 3: ", sprintf("%.4g", delong_model2_vs_model3$p.value))

if (model4_available) {
  message("Optional Model 4 complete-case N: ", n_model4_total)
  message("AUC Model 4: ", sprintf("%.3f", auc_model4))
  message("Delta AUC Model 4 - refit Model 2: ", sprintf("%+.3f", auc_model4 - auc_model2_refit_for_model4))
  message("DeLong p Model 2 vs Model 4: ", sprintf("%.4g", delong_model2_vs_model4$p.value))
} else {
  message("Optional Model 4 was not performed.")
}

if (same_sample_model4_figure_available) {
  message("Same-sample Model 1-4 ROC figure was created.")
} else {
  message("Same-sample Model 1-4 ROC figure was not created.")
}

message("============================================================")
