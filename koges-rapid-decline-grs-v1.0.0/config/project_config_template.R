# Project configuration template for KoGES rapid FEV1 decline GRS code-only release
# Copy this file to config/project_config.R and edit paths for your local machine.
# Do not commit private data paths or controlled-access data files.

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)

Sys.setenv(
  KOGES_PROJECT_ROOT = PROJECT_ROOT,
  KOGES_OUTPUT_DIR = file.path(PROJECT_ROOT, "results", "koges_rapid_decline_v1_0_0"),
  KOGES_RAW_FILE = file.path(PROJECT_ROOT, "data", "raw", "ASAS01to10_Processed.txt.gz"),
  KOGES_CODEBOOK_FILE = file.path(PROJECT_ROOT, "data", "codebook", "HW027_KoGES2024.xlsx"),
  KOGES_BFILE_PREFIX = file.path(PROJECT_ROOT, "data", "genotype", "qc_snps"),
  KOGES_PLINK_EXE = "plink",
  KOGES_AFFY_ANNOTATION_FILE = file.path(PROJECT_ROOT, "data", "annotation", "GenomeWideSNP_5.na35.annot.csv")
)
