# KoGES rapid FEV1 decline analysis runner
#
# Usage:
#   1) Copy config/project_config_template.R to config/project_config.R
#   2) Edit local controlled-access data paths in config/project_config.R
#   3) Run source("run_analysis.R") from the repository root
#
# This runner executes all analysis scripts in order. Generated outputs are
# intentionally ignored by .gitignore and should not be committed.

config_file <- file.path("config", "project_config.R")
if (file.exists(config_file)) {
  source(config_file)
} else {
  message("config/project_config.R not found. Using environment variables and script defaults.")
}

source(file.path("scripts", "01_run_full_pipeline_no_validation.R"))
source(file.path("scripts", "02_make_figures_tables.R"))
source(file.path("scripts", "03_roc_auc_prediction.R"))
source(file.path("scripts", "04_annotate_snp_gene_pathway.R"))
