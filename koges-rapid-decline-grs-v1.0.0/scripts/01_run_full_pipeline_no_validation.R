###############################################################################
# 01_run_full_pipeline_no_validation.R
#
# Project:
#   KoGES rapid FEV1 decline-derived GRS study
#
# Purpose:
#   Run the full rapid FEV1 decline workflow from the beginning using the
#   basic raw inputs:
#     - ASAS01to10_Processed.txt.gz
#     - HW027_KoGES2024.xlsx
#     - qc_snps.bed / qc_snps.bim / qc_snps.fam
#     - plink.exe
#
# Scope:
#   Full-sample analysis only.
#   No train/test split.
#   No validation analysis.
#
# Pipeline:
#   01) Build explicit AS01-AS07 phenotype
#   02) Run full-sample rapid FEV1 decline GWAS
#   03) Run LD clumping
#   04) Select up to 62 SNPs for weighted GRS
#   05) Select top 5 SNPs for compact risk allele score
#   06) Score individuals using PLINK dosage output
#   07) Build final scored analysis dataset
#   08) Run rapid decline logistic association models
#   09) Run incident airflow limitation Cox models
#   10) Run ROC/AUC and DeLong tests
#   11) Generate report-ready tables and figures
#
# Main output root:
#   /path/to/project/
#   koges-rapid-decline-grs/results/koges_rapid_decline_v1_0_0
###############################################################################


###############################################################################
# 00. Clean environment and load packages
###############################################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

required_packages <- c(
  "data.table",
  "survival",
  "pROC",
  "ggplot2",
  "grid"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop("Install required packages first: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(pROC)
  library(ggplot2)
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

OUT_ROOT <- Sys.getenv("KOGES_OUTPUT_DIR", unset = file.path(PROJECT_ROOT, "results", "koges_rapid_decline_v1_0_0"))
OUT_ROOT <- normalizePath(OUT_ROOT, winslash = "/", mustWork = FALSE)

DIR_INPUT   <- file.path(OUT_ROOT, "00_input_check")
DIR_PHENO   <- file.path(OUT_ROOT, "01_explicit_phenotype")
DIR_GWAS    <- file.path(OUT_ROOT, "02_gwas")
DIR_CLUMP   <- file.path(OUT_ROOT, "03_clumping")
DIR_WEIGHT  <- file.path(OUT_ROOT, "04_weights")
DIR_SCORE   <- file.path(OUT_ROOT, "05_scores")
DIR_DATASET <- file.path(OUT_ROOT, "06_analysis_dataset")
DIR_ASSOC   <- file.path(OUT_ROOT, "07_association_results")
DIR_ROC     <- file.path(OUT_ROOT, "08_ROC_AUC")
DIR_TABLE   <- file.path(OUT_ROOT, "09_tables")
DIR_FIG     <- file.path(OUT_ROOT, "10_figures")
DIR_LOG     <- file.path(OUT_ROOT, "logs")

for (dd in c(
  OUT_ROOT, DIR_INPUT, DIR_PHENO, DIR_GWAS, DIR_CLUMP, DIR_WEIGHT,
  DIR_SCORE, DIR_DATASET, DIR_ASSOC, DIR_ROC, DIR_TABLE, DIR_FIG,
  DIR_LOG
)) {
  dir.create(dd, showWarnings = FALSE, recursive = TRUE)
}

# ---------------------------------------------------------------------------
# Input file candidates
# ---------------------------------------------------------------------------

RAW_FILE_CANDIDATES <- unique(c(
  Sys.getenv("KOGES_RAW_FILE", unset = ""),
  file.path(PROJECT_ROOT, "data", "raw", "ASAS01to10_Processed.txt.gz"),
  file.path(PROJECT_ROOT, "data", "raw", "ASAS01to10_Processed.txt"),
  file.path(PROJECT_ROOT, "ASAS01to10_Processed.txt.gz"),
  file.path(PROJECT_ROOT, "ASAS01to10_Processed.txt")
))
RAW_FILE_CANDIDATES <- RAW_FILE_CANDIDATES[nzchar(RAW_FILE_CANDIDATES)]

CODEBOOK_FILE_CANDIDATES <- unique(c(
  Sys.getenv("KOGES_CODEBOOK_FILE", unset = ""),
  file.path(PROJECT_ROOT, "data", "codebook", "HW027_KoGES2024.xlsx"),
  file.path(PROJECT_ROOT, "HW027_KoGES2024.xlsx")
))
CODEBOOK_FILE_CANDIDATES <- CODEBOOK_FILE_CANDIDATES[nzchar(CODEBOOK_FILE_CANDIDATES)]

PLINK_CANDIDATES <- unique(c(
  Sys.getenv("PLINK_EXE", unset = ""),
  file.path(PROJECT_ROOT, "tools", "plink.exe"),
  "plink.exe",
  "plink"
))
PLINK_CANDIDATES <- PLINK_CANDIDATES[nzchar(PLINK_CANDIDATES)]

BFILE_CANDIDATES <- unique(c(
  Sys.getenv("KOGES_BFILE", unset = ""),
  file.path(PROJECT_ROOT, "data", "genotype", "qc_snps"),
  file.path(PROJECT_ROOT, "data", "genotype", "2024-045_KARE_affy5_8840_maskingID"),
  file.path(PROJECT_ROOT, "qc_snps")
))
BFILE_CANDIDATES <- BFILE_CANDIDATES[nzchar(BFILE_CANDIDATES)],
  file.path(WD, "qc_snps"),
  file.path(WD, "genotype/qc_snps"),
  file.path(WD, "data/genotype/qc_snps")
)

# ---------------------------------------------------------------------------
# Phenotype settings
# ---------------------------------------------------------------------------

RAPID_DECLINE_THRESHOLD_ML_PER_YEAR <- -60
N_WAVES <- 7L

# ---------------------------------------------------------------------------
# GWAS / clumping / GRS settings
# ---------------------------------------------------------------------------
# Genotype QC criteria used for the later report methods:
#   sample call rate >= 99% (--mind 0.01)
#   SNP call rate >= 99% (--geno 0.01)
#   MAF >= 5% (--maf 0.05)
#   HWE P >= 0.05 (--hwe 0.05)
#   no imputation INFO threshold for hard-call Affymetrix PLINK data


P_PRIMARY     <- 5e-8
P_SUGGESTIVE  <- 1e-5
P_RELAXED_1E4 <- 1e-4
P_RELAXED_1E3 <- 1e-3

CLUMP_KB <- 250
CLUMP_R2 <- 0.10
CLUMP_P2 <- 1e-2

N_WEIGHTED_GRS_TARGET <- 62L
N_COMPACT_TOP <- 5L

# Missingness rule for score assignment.
# Missing SNP dosages are mean-imputed for score calculation, but a participant
# is set to NA if fewer than this proportion of selected SNPs are non-missing.
MIN_SCORE_NONMISS_PROP <- 0.80

# ---------------------------------------------------------------------------
# ROC model settings
# ---------------------------------------------------------------------------

# "status"    = never/ever smoking
# "packyears" = log1p pack-years
ROC_SMOKING_MODE <- "status"

FIGURE_DPI <- 1200

MODEL_COLORS <- c(
  "Model 1" = "#4D4D4D",
  "Model 2" = "#0072B2",
  "Model 3" = "#D55E00",
  "Model 4" = "#009E73"
)


###############################################################################
# 02. Helper functions
###############################################################################

logmsg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n", sep = "")
}

safe_num <- function(x) suppressWarnings(as.numeric(x))
safe_int <- function(x) suppressWarnings(as.integer(x))

first_existing_file <- function(x) {
  hit <- x[file.exists(x)]
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}

first_existing_bfile <- function(prefix_candidates) {
  for (prefix in prefix_candidates) {
    if (all(file.exists(paste0(prefix, c(".bed", ".bim", ".fam"))))) {
      return(prefix)
    }
  }
  NA_character_
}

qarg <- function(x) {
  shQuote(normalizePath(x, winslash = "/", mustWork = FALSE))
}

run_plink <- function(args, runlog) {
  logmsg("[PLINK] ", paste(args, collapse = " "))
  status <- suppressWarnings(system2(
    command = PLINK_EXE,
    args = args,
    stdout = runlog,
    stderr = runlog
  ))
  if (length(status) == 0L || is.null(status) || is.na(status)) status <- 0L
  as.integer(status)
}

escape_regex <- function(x) {
  gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)
}

format_p <- function(p) {
  ifelse(is.na(p), "\u2014", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

safe_quantile <- function(x, prob) {
  x <- safe_num(x)
  x <- x[!is.na(x) & is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(quantile(x, probs = prob, type = 7, names = FALSE))
}

z_score <- function(x) {
  x <- safe_num(x)
  mu <- mean(x, na.rm = TRUE)
  sdv <- sd(x, na.rm = TRUE)
  if (!is.finite(mu) || !is.finite(sdv) || sdv <= 0) return(rep(NA_real_, length(x)))
  (x - mu) / sdv
}

tertile_factor <- function(x) {
  x <- safe_num(x)
  out <- rep(NA_character_, length(x))
  q1 <- safe_quantile(x, 1/3)
  q2 <- safe_quantile(x, 2/3)
  out[!is.na(x) & x <= q1] <- "LOW"
  out[!is.na(x) & x > q1 & x <= q2] <- "MIDDLE"
  out[!is.na(x) & x > q2] <- "HIGH"
  factor(out, levels = c("LOW", "MIDDLE", "HIGH"))
}

safe_glm_binom <- function(fml, d) {
  tryCatch(
    glm(fml, data = d, family = binomial()),
    error = function(e) {
      warning("glm failed: ", conditionMessage(e))
      NULL
    }
  )
}

safe_coxph <- function(fml, d) {
  tryCatch(
    coxph(fml, data = d, ties = "efron"),
    error = function(e) {
      warning("coxph failed: ", conditionMessage(e))
      NULL
    }
  )
}

extract_logistic_terms <- function(fit, dataset_label, model_name, score_label, keep_terms = NULL) {
  if (is.null(fit)) return(data.table())
  sm <- as.matrix(summary(fit)$coefficients)
  out <- data.table(
    dataset = dataset_label,
    model = model_name,
    score = score_label,
    term = rownames(sm),
    beta = sm[, 1],
    se = sm[, 2],
    z = sm[, 3],
    p = sm[, 4]
  )
  out[, OR := exp(beta)]
  out[, L95 := exp(beta - 1.96 * se)]
  out[, U95 := exp(beta + 1.96 * se)]
  out[, N := nobs(fit)]
  out[, events := sum(model.frame(fit)[[1]] == 1L, na.rm = TRUE)]
  if (!is.null(keep_terms)) {
    out <- out[term %in% keep_terms | startsWith(term, keep_terms)]
  }
  out[]
}

extract_cox_terms <- function(fit, dataset_label, model_name, score_label, keep_terms = NULL) {
  if (is.null(fit)) return(data.table())
  sm <- summary(fit)
  cf <- as.matrix(sm$coefficients)
  ci <- as.matrix(sm$conf.int)
  out <- data.table(
    dataset = dataset_label,
    model = model_name,
    score = score_label,
    term = rownames(cf),
    beta = cf[, "coef"],
    se = cf[, "se(coef)"],
    z = cf[, "z"],
    p = cf[, "Pr(>|z|)"],
    HR = ci[, "exp(coef)"],
    L95 = ci[, "lower .95"],
    U95 = ci[, "upper .95"],
    N = sm$n,
    events = sm$nevent
  )
  if (!is.null(keep_terms)) {
    out <- out[term %in% keep_terms | startsWith(term, keep_terms)]
  }
  out[]
}

read_clumped_safe <- function(prefix, label) {
  clumped_file <- paste0(prefix, ".clumped")
  log_file <- paste0(prefix, ".log")

  if (file.exists(clumped_file)) {
    x <- fread(clumped_file, fill = TRUE)
    if (!"SNP" %in% names(x)) return(data.table())
    x <- x[!is.na(SNP)]
    x[, CLUMP_SET := label]
    return(x)
  }

  reason <- NA_character_
  if (file.exists(log_file)) {
    log_lines <- readLines(log_file, warn = FALSE)
    hit <- grep("No significant|No variant|Warning|Error|Failed|error", log_lines, value = TRUE)
    if (length(hit) > 0L) reason <- paste(tail(unique(hit), 10), collapse = " | ")
  }

  data.table(CLUMP_SET = label, reason_if_missing = reason)[0]
}

build_weight_table <- function(snp_dt, gwas_dt, bim_dt, set_label) {
  if (nrow(snp_dt) == 0L) return(data.table())

  x <- unique(snp_dt[, .(SNP)])
  x <- merge(
    x,
    gwas_dt[, .(SNP, CHR, BP, P, OR, BETA, A1_GWAS)],
    by = "SNP",
    all.x = TRUE,
    sort = FALSE
  )
  x <- merge(
    x,
    bim_dt[, .(SNP, CHR_BIM, BP_BIM, A1_BIM, A2_BIM)],
    by = "SNP",
    all.x = TRUE,
    sort = FALSE
  )

  x[, A1_GWAS := toupper(as.character(A1_GWAS))]
  x[, A1_BIM := toupper(as.character(A1_BIM))]
  x[, A2_BIM := toupper(as.character(A2_BIM))]

  x[, EFFECT_ALLELE := fifelse(
    !is.na(A1_GWAS) & A1_GWAS %in% c(A1_BIM, A2_BIM),
    A1_GWAS,
    NA_character_
  )]

  x <- x[
    !is.na(SNP) &
      !is.na(P) &
      !is.na(BETA) &
      !is.na(EFFECT_ALLELE)
  ]

  x[, CHR := fifelse(is.na(CHR), CHR_BIM, CHR)]
  x[, BP := fifelse(is.na(BP), BP_BIM, BP)]
  x[, WEIGHT := BETA]
  x[, SET := set_label]
  setorder(x, P)

  x[, .(
    SNP,
    CHR,
    BP,
    P,
    OR,
    BETA,
    A1_GWAS,
    A1_BIM,
    A2_BIM,
    EFFECT_ALLELE,
    WEIGHT,
    SET
  )]
}

make_effect_dose_scores <- function(raw_dt, weight_dt, n_compact_top = 5L, min_nonmiss_prop = 0.80) {
  raw_dt <- copy(raw_dt)
  weight_dt <- copy(weight_dt)

  for (id_col in c("FID", "IID")) {
    raw_dt[, (id_col) := as.character(get(id_col))]
  }

  core_cols <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
  dosage_cols <- setdiff(names(raw_dt), core_cols)

  if (length(dosage_cols) == 0L) {
    stop("No genotype dosage columns were found in PLINK .raw file.")
  }

  raw_map <- data.table(raw_col = dosage_cols)
  raw_map[, COUNTED_ALLELE := toupper(sub("^.*_([^_]+)$", "\\1", raw_col))]
  raw_map[, SNP_BASE := sub("_[^_]+$", "", raw_col)]

  score_dt <- raw_dt[, .(FID, IID)]
  score_dt[, WEIGHTED_GRS_RAW := 0]
  score_dt[, COMPACT_PRS_RAW := 0]
  score_dt[, UNWEIGHTED_GRS_RAW := 0]
  score_dt[, N_WEIGHTED_NONMISS := 0L]
  score_dt[, N_COMPACT_NONMISS := 0L]
  score_dt[, N_UNWEIGHTED_NONMISS := 0L]

  compact_snps <- weight_dt$SNP[seq_len(min(n_compact_top, nrow(weight_dt)))]

  scoring_qc <- data.table()

  for (i in seq_len(nrow(weight_dt))) {
    snp_i <- as.character(weight_dt$SNP[i])
    effect_i <- toupper(as.character(weight_dt$EFFECT_ALLELE[i]))
    a1_i <- toupper(as.character(weight_dt$A1_BIM[i]))
    a2_i <- toupper(as.character(weight_dt$A2_BIM[i]))
    weight_i <- as.numeric(weight_dt$WEIGHT[i])

    raw_hit <- raw_map[SNP_BASE == snp_i]

    if (nrow(raw_hit) == 0L) {
      scoring_qc <- rbind(
        scoring_qc,
        data.table(
          SNP = snp_i,
          EFFECT_ALLELE = effect_i,
          raw_col = NA_character_,
          counted_allele = NA_character_,
          score_included = FALSE,
          reason = "No matching dosage column"
        )
      )
      next
    }

    raw_col_i <- raw_hit$raw_col[1]
    counted_i <- raw_hit$COUNTED_ALLELE[1]

    dosage_i <- safe_num(raw_dt[[raw_col_i]])

    if (counted_i == effect_i) {
      effect_dose_i <- dosage_i
      score_included_i <- TRUE
      reason_i <- "Counted allele equals effect allele"
    } else if (
      counted_i %in% c(a1_i, a2_i) &&
        effect_i %in% c(a1_i, a2_i) &&
        counted_i != effect_i
    ) {
      effect_dose_i <- 2 - dosage_i
      score_included_i <- TRUE
      reason_i <- "Flipped from non-effect allele dosage"
    } else {
      effect_dose_i <- rep(NA_real_, nrow(raw_dt))
      score_included_i <- FALSE
      reason_i <- "Allele mismatch"
    }

    if (!score_included_i) {
      scoring_qc <- rbind(
        scoring_qc,
        data.table(
          SNP = snp_i,
          EFFECT_ALLELE = effect_i,
          raw_col = raw_col_i,
          counted_allele = counted_i,
          score_included = FALSE,
          reason = reason_i
        )
      )
      next
    }

    effect_dose_i[!is.finite(effect_dose_i)] <- NA_real_
    nonmissing_i <- !is.na(effect_dose_i)

    mean_dose_i <- mean(effect_dose_i, na.rm = TRUE)
    if (!is.finite(mean_dose_i)) {
      score_included_i <- FALSE
      reason_i <- "All dosages missing"
      scoring_qc <- rbind(
        scoring_qc,
        data.table(
          SNP = snp_i,
          EFFECT_ALLELE = effect_i,
          raw_col = raw_col_i,
          counted_allele = counted_i,
          score_included = FALSE,
          reason = reason_i
        )
      )
      next
    }

    effect_dose_imp_i <- effect_dose_i
    effect_dose_imp_i[is.na(effect_dose_imp_i)] <- mean_dose_i

    score_dt[, WEIGHTED_GRS_RAW := WEIGHTED_GRS_RAW + effect_dose_imp_i * weight_i]
    score_dt[, UNWEIGHTED_GRS_RAW := UNWEIGHTED_GRS_RAW + effect_dose_imp_i]
    score_dt[, N_WEIGHTED_NONMISS := N_WEIGHTED_NONMISS + as.integer(nonmissing_i)]
    score_dt[, N_UNWEIGHTED_NONMISS := N_UNWEIGHTED_NONMISS + as.integer(nonmissing_i)]

    if (snp_i %in% compact_snps) {
      score_dt[, COMPACT_PRS_RAW := COMPACT_PRS_RAW + effect_dose_imp_i]
      score_dt[, N_COMPACT_NONMISS := N_COMPACT_NONMISS + as.integer(nonmissing_i)]
    }

    scoring_qc <- rbind(
      scoring_qc,
      data.table(
        SNP = snp_i,
        EFFECT_ALLELE = effect_i,
        raw_col = raw_col_i,
        counted_allele = counted_i,
        score_included = TRUE,
        reason = reason_i,
        mean_dose = mean_dose_i,
        n_nonmissing = sum(nonmissing_i),
        n_missing = sum(!nonmissing_i)
      ),
      fill = TRUE
    )
  }

  n_weighted_included <- scoring_qc[score_included == TRUE, .N]
  n_compact_included <- sum(scoring_qc[score_included == TRUE, SNP] %in% compact_snps)

  min_weighted_nonmiss <- ceiling(n_weighted_included * min_nonmiss_prop)
  min_compact_nonmiss <- ceiling(n_compact_included * min_nonmiss_prop)

  score_dt[N_WEIGHTED_NONMISS < min_weighted_nonmiss, `:=`(
    WEIGHTED_GRS_RAW = NA_real_,
    UNWEIGHTED_GRS_RAW = NA_real_
  )]

  score_dt[N_COMPACT_NONMISS < min_compact_nonmiss, COMPACT_PRS_RAW := NA_real_]

  score_dt[, WEIGHTED_GRS_Z := z_score(WEIGHTED_GRS_RAW)]
  score_dt[, COMPACT_PRS_Z := z_score(COMPACT_PRS_RAW)]
  score_dt[, UNWEIGHTED_GRS_Z := z_score(UNWEIGHTED_GRS_RAW)]

  score_dt[, WEIGHTED_GRS_TERTILE := tertile_factor(WEIGHTED_GRS_RAW)]
  score_dt[, COMPACT_PRS_TERTILE := tertile_factor(COMPACT_PRS_RAW)]
  score_dt[, UNWEIGHTED_GRS_TERTILE := tertile_factor(UNWEIGHTED_GRS_RAW)]

  score_dt[, WEIGHTED_GRS_HIGH := fifelse(
    WEIGHTED_GRS_TERTILE == "HIGH",
    1L,
    fifelse(!is.na(WEIGHTED_GRS_TERTILE), 0L, NA_integer_)
  )]

  score_dt[, COMPACT_PRS_GROUP := fifelse(
    is.na(COMPACT_PRS_RAW),
    NA_character_,
    fifelse(COMPACT_PRS_RAW <= 0, "LOW", fifelse(COMPACT_PRS_RAW <= 1, "MIDDLE", "HIGH"))
  )]
  score_dt[, COMPACT_PRS_GROUP := factor(COMPACT_PRS_GROUP, levels = c("LOW", "MIDDLE", "HIGH"))]

  attr(score_dt, "scoring_qc") <- scoring_qc
  score_dt
}

make_roc_object <- function(response, predictor) {
  roc(
    response = response,
    predictor = predictor,
    levels = c(0, 1),
    direction = "<",
    quiet = TRUE,
    ci = TRUE
  )
}

safe_roc_test <- function(roc1, roc2) {
  tryCatch(
    roc.test(roc1, roc2, method = "delong", paired = TRUE),
    error = function(e) {
      warning("DeLong test failed: ", conditionMessage(e))
      NULL
    }
  )
}


###############################################################################
# 03. Input check
###############################################################################

logmsg("Input check")

RAW_FILE <- first_existing_file(RAW_FILE_CANDIDATES)
CODEBOOK_FILE <- first_existing_file(CODEBOOK_FILE_CANDIDATES)
PLINK_EXE <- first_existing_file(PLINK_CANDIDATES)
BFILE <- first_existing_bfile(BFILE_CANDIDATES)

input_check <- data.table(
  item = c("RAW_FILE", "CODEBOOK_FILE", "PLINK_EXE", "BFILE"),
  path = c(RAW_FILE, CODEBOOK_FILE, PLINK_EXE, BFILE),
  exists = c(
    !is.na(RAW_FILE) && file.exists(RAW_FILE),
    !is.na(CODEBOOK_FILE) && file.exists(CODEBOOK_FILE),
    !is.na(PLINK_EXE) && file.exists(PLINK_EXE),
    !is.na(BFILE) && all(file.exists(paste0(BFILE, c(".bed", ".bim", ".fam"))))
  )
)

fwrite(input_check, file.path(DIR_INPUT, "input_check.tsv"), sep = "\t")

if (is.na(RAW_FILE) || !file.exists(RAW_FILE)) stop("Raw ASAS file was not found.")
if (is.na(PLINK_EXE) || !file.exists(PLINK_EXE)) stop("plink.exe was not found.")
if (is.na(BFILE) || !all(file.exists(paste0(BFILE, c(".bed", ".bim", ".fam"))))) {
  stop("qc_snps bed/bim/fam genotype files were not found.")
}

if (!is.na(CODEBOOK_FILE) && xlsx_available) {
  codebook_sheets <- tryCatch(openxlsx::getSheetNames(CODEBOOK_FILE), error = function(e) character())
  fwrite(
    data.table(sheet = codebook_sheets),
    file.path(DIR_INPUT, "codebook_sheet_names.tsv"),
    sep = "\t"
  )
}


###############################################################################
# 04. Build explicit AS01-AS07 phenotype from raw file
###############################################################################

logmsg("Reading raw KoGES ASAS file")

raw_dt <- fread(RAW_FILE, sep = "\t", showProgress = TRUE)

ID_VAR <- "DIST_ID"

DATE_VARS <- c(
  "AS01_EDATE1", "AS02_EDATE2", "AS03_EDATE3",
  "AS04_EDATE4", "AS05_EDATE5", "AS06_EDATE6", "AS07_EDATE7"
)

FEV1_BEST_VARS <- c(
  "AS01_SPFEVB", "AS02_SPFEVB", "AS03_SPFEVB",
  "AS04_SP2_2", "AS05_SP2_2", "AS06_SP2_2", "AS07_SP2_2"
)

FVC_BEST_VARS <- c(
  "AS01_SPFVCB", "AS02_SPFVCB", "AS03_SPFVCB",
  "AS04_SP1_2", "AS05_SP1_2", "AS06_SP1_2", "AS07_SP1_2"
)

FEV1FVC_BEST_VARS <- c(
  "AS01_SPFEV_FVCB", "AS02_SPFEV_FVCB", "AS03_SPFEV_FVCB",
  "AS04_SP3_2", "AS05_SP3_2", "AS06_SP3_2", "AS07_SP3_2"
)

SMOKE_WAVE_VARS <- c(
  "AS01_SMOKEA", "AS02_SMOKEA", "AS03_SMOKE",
  "AS04_SMOKE", "AS05_SMOKE", "AS06_SMOKE", "AS07_SMOKE"
)

PACKYEAR_WAVE_VARS <- c(
  "AS01_PACKYR", "AS02_PACKYR", "AS03_PACKYR",
  "AS04_PACKYR", "AS05_PACKYR", "AS06_PACKYR", "AS07_PACKYR"
)

BASELINE_VARS <- c(
  "AS01_AGE", "AS01_SEX", "AS01_HEIGHT", "AS01_WEIGHT", "AS01_BMI",
  "AS01_SPFEVB", "AS01_SPFVCB", "AS01_SPFEV_FVCB",
  "AS01_SMOKEA", "AS01_PACKYR",
  "AS01_CGH", "AS01_SPTMCGH", "AS01_BLFLT",
  "AS01_CH5", "AS01_PDAS", "AS01_PDMI", "AS01_PDCD", "AS01_PDCV",
  "AS01_PDHT", "AS01_PDDM"
)

required_raw_vars <- unique(c(
  ID_VAR,
  DATE_VARS,
  FEV1_BEST_VARS,
  FVC_BEST_VARS,
  FEV1FVC_BEST_VARS,
  SMOKE_WAVE_VARS,
  PACKYEAR_WAVE_VARS,
  BASELINE_VARS
))

raw_var_check <- data.table(
  variable = required_raw_vars,
  exists = required_raw_vars %in% names(raw_dt)
)

fwrite(raw_var_check, file.path(DIR_INPUT, "required_raw_variable_check.tsv"), sep = "\t")

missing_raw_vars <- raw_var_check[exists == FALSE, variable]
if (length(missing_raw_vars) > 0L) {
  stop("Missing required raw variables: ", paste(missing_raw_vars, collapse = ", "))
}

raw_dt[, IID := as.character(get(ID_VAR))]
raw_dt[, FID := IID]

nominal_followup_years <- c(0, 2, 4, 6, 8, 10, 12)

for (wave_index in seq_len(N_WAVES)) {
  date_text <- as.character(raw_dt[[DATE_VARS[wave_index]]])
  date_text <- gsub("[^0-9]", "", date_text)

  parsed_date <- rep(as.IDate(NA), nrow(raw_dt))
  valid_date <- !is.na(date_text) & nchar(date_text) >= 6

  if (any(valid_date)) {
    parsed_date[valid_date] <- as.IDate(
      paste0(
        substr(date_text[valid_date], 1, 4),
        "-",
        substr(date_text[valid_date], 5, 6),
        "-15"
      )
    )
  }

  raw_dt[[paste0("DATE_W", wave_index)]] <- parsed_date
}

for (wave_index in seq_len(N_WAVES)) {
  years_i <- rep(NA_real_, nrow(raw_dt))

  valid_pair <- !is.na(raw_dt[["DATE_W1"]]) &
    !is.na(raw_dt[[paste0("DATE_W", wave_index)]])

  if (any(valid_pair)) {
    years_i[valid_pair] <- as.numeric(
      raw_dt[[paste0("DATE_W", wave_index)]][valid_pair] -
        raw_dt[["DATE_W1"]][valid_pair]
    ) / 365.25
  }

  years_i[is.na(years_i)] <- nominal_followup_years[wave_index]
  raw_dt[[paste0("YEAR_W", wave_index)]] <- years_i
}

for (wave_index in seq_len(N_WAVES)) {
  smoking_raw <- safe_int(raw_dt[[SMOKE_WAVE_VARS[wave_index]]])

  smoking_ever <- rep(NA_integer_, nrow(raw_dt))
  smoking_status <- rep(NA_character_, nrow(raw_dt))

  if (wave_index <= 2L) {
    smoking_ever[smoking_raw == 0L] <- 0L
    smoking_ever[smoking_raw %in% c(1L, 2L, 3L)] <- 1L

    smoking_status[smoking_raw == 0L] <- "Never"
    smoking_status[smoking_raw == 1L] <- "Former"
    smoking_status[smoking_raw %in% c(2L, 3L)] <- "Current"
  } else {
    smoking_ever[smoking_raw == 1L] <- 0L
    smoking_ever[smoking_raw %in% c(2L, 3L)] <- 1L

    smoking_status[smoking_raw == 1L] <- "Never"
    smoking_status[smoking_raw == 2L] <- "Former"
    smoking_status[smoking_raw == 3L] <- "Current"
  }

  raw_dt[[paste0("SMOKE_EVER_W", wave_index)]] <- smoking_ever
  raw_dt[[paste0("SMOKE_STATUS3_W", wave_index)]] <- smoking_status
  raw_dt[[paste0("PACKYEAR_W", wave_index)]] <- safe_num(raw_dt[[PACKYEAR_WAVE_VARS[wave_index]]])
}

spirometry_long_list <- vector("list", N_WAVES)

for (wave_index in seq_len(N_WAVES)) {
  spirometry_long_list[[wave_index]] <- data.table(
    FID = raw_dt$FID,
    IID = raw_dt$IID,
    WAVE = wave_index,
    YEAR_FROM_BASE = raw_dt[[paste0("YEAR_W", wave_index)]],
    FEV1_BEST_L = safe_num(raw_dt[[FEV1_BEST_VARS[wave_index]]]),
    FVC_BEST_L = safe_num(raw_dt[[FVC_BEST_VARS[wave_index]]]),
    FEV1FVC_BEST_PCT = safe_num(raw_dt[[FEV1FVC_BEST_VARS[wave_index]]]),
    SMOKE_EVER = raw_dt[[paste0("SMOKE_EVER_W", wave_index)]],
    SMOKE_STATUS3 = raw_dt[[paste0("SMOKE_STATUS3_W", wave_index)]],
    PACKYEAR = raw_dt[[paste0("PACKYEAR_W", wave_index)]]
  )
}

spirometry_long <- rbindlist(spirometry_long_list, use.names = TRUE, fill = TRUE)
setorder(spirometry_long, IID, WAVE)

logmsg("Estimating individual FEV1 slopes")

slope_dt <- spirometry_long[
  !is.na(FEV1_BEST_L) & !is.na(YEAR_FROM_BASE),
  if (.N >= 2L) {
    slope_model <- lm(FEV1_BEST_L ~ YEAR_FROM_BASE)
    .(
      N_SPIRO = .N,
      SLOPE_L_PER_YEAR = unname(coef(slope_model)[2]),
      SLOPE_ML_PER_YEAR = 1000 * unname(coef(slope_model)[2])
    )
  } else {
    .(
      N_SPIRO = .N,
      SLOPE_L_PER_YEAR = NA_real_,
      SLOPE_ML_PER_YEAR = NA_real_
    )
  },
  by = .(FID, IID)
]

slope_dt[, RAPID_DECLINE_BIN := fifelse(
  !is.na(SLOPE_ML_PER_YEAR) & SLOPE_ML_PER_YEAR <= RAPID_DECLINE_THRESHOLD_ML_PER_YEAR,
  1L,
  fifelse(!is.na(SLOPE_ML_PER_YEAR), 0L, NA_integer_)
)]

baseline_dt <- raw_dt[, .(
  FID,
  IID,
  AGE_BASE = safe_num(AS01_AGE),
  SEX_BASE = safe_int(AS01_SEX),
  HEIGHT_BASE_CM = safe_num(AS01_HEIGHT),
  WEIGHT_BASE_KG = safe_num(AS01_WEIGHT),
  BMI_BASE = safe_num(AS01_BMI),
  FEV1_BASE_L = safe_num(AS01_SPFEVB),
  FVC_BASE_L = safe_num(AS01_SPFVCB),
  FEV1FVC_BASE_PCT = safe_num(AS01_SPFEV_FVCB),
  SMOKE_BASE_RAW = safe_int(AS01_SMOKEA),
  PACKYEAR_BASE = safe_num(AS01_PACKYR),
  RESP_SYMP_BASE = fifelse(
    safe_int(AS01_CGH) == 1L |
      safe_int(AS01_SPTMCGH) == 1L |
      safe_int(AS01_BLFLT) == 1L,
    1L,
    0L
  ),
  TB_HX_BASE = fifelse(safe_int(AS01_CH5) == 1L, 1L, 0L),
  ASTHMA_BASE = fifelse(safe_int(AS01_PDAS) == 2L, 1L, 0L),
  CVD_BASE = fifelse(
    safe_int(AS01_PDMI) == 2L |
      safe_int(AS01_PDCD) == 2L |
      safe_int(AS01_PDCV) == 2L,
    1L,
    0L
  ),
  HTN_BASE = fifelse(safe_int(AS01_PDHT) == 2L, 1L, 0L),
  DM_BASE = fifelse(safe_int(AS01_PDDM) == 2L, 1L, 0L)
)]

baseline_dt[, SMOKE_EVER_BASE := fifelse(
  SMOKE_BASE_RAW == 0L,
  0L,
  fifelse(SMOKE_BASE_RAW %in% c(1L, 2L, 3L), 1L, NA_integer_)
)]

baseline_dt[, SMOKE_STATUS3_BASE := fifelse(
  SMOKE_BASE_RAW == 0L,
  "Never",
  fifelse(
    SMOKE_BASE_RAW == 1L,
    "Former",
    fifelse(SMOKE_BASE_RAW %in% c(2L, 3L), "Current", NA_character_)
  )
)]

baseline_airflow <- spirometry_long[WAVE == 1L, .(
  FID,
  IID,
  AIRFLOW_BASELINE_70 = fifelse(
    !is.na(FEV1FVC_BEST_PCT),
    as.integer(FEV1FVC_BEST_PCT < 70),
    NA_integer_
  )
)]

airflow_event <- spirometry_long[
  WAVE >= 2L &
    !is.na(FEV1FVC_BEST_PCT) &
    !is.na(YEAR_FROM_BASE),
  {
    event_index <- which(FEV1FVC_BEST_PCT < 70)
    if (length(event_index) > 0L) {
      .(
        AIRFLOW_INCIDENT_70 = 1L,
        AIRFLOW_EVENT_TIME_Y = YEAR_FROM_BASE[event_index[1]],
        AIRFLOW_EVENT_OR_CENSOR_TIME_Y = YEAR_FROM_BASE[event_index[1]],
        AIRFLOW_LAST_OBS_TIME_Y = max(YEAR_FROM_BASE, na.rm = TRUE)
      )
    } else {
      .(
        AIRFLOW_INCIDENT_70 = 0L,
        AIRFLOW_EVENT_TIME_Y = NA_real_,
        AIRFLOW_EVENT_OR_CENSOR_TIME_Y = max(YEAR_FROM_BASE, na.rm = TRUE),
        AIRFLOW_LAST_OBS_TIME_Y = max(YEAR_FROM_BASE, na.rm = TRUE)
      )
    }
  },
  by = .(FID, IID)
]

phenotype_main <- merge(baseline_dt, slope_dt, by = c("FID", "IID"), all = TRUE, sort = FALSE)
phenotype_main <- merge(phenotype_main, baseline_airflow, by = c("FID", "IID"), all = TRUE, sort = FALSE)
phenotype_main <- merge(phenotype_main, airflow_event, by = c("FID", "IID"), all = TRUE, sort = FALSE)

phenotype_main[AIRFLOW_BASELINE_70 == 1L, `:=`(
  AIRFLOW_INCIDENT_70 = NA_integer_,
  AIRFLOW_EVENT_TIME_Y = NA_real_,
  AIRFLOW_EVENT_OR_CENSOR_TIME_Y = NA_real_
)]

phenotype_main[, RAPID_DECLINE := RAPID_DECLINE_BIN]
phenotype_main[, SEX_F := factor(SEX_BASE)]
phenotype_main[, SMOKE_BIN := as.integer(SMOKE_EVER_BASE)]
phenotype_main[, SMOKE_F_EXPLICIT := fifelse(
  SMOKE_BIN == 0L,
  "Never",
  fifelse(SMOKE_BIN == 1L, "Ever", NA_character_)
)]
phenotype_main[, SMOKE_F_EXPLICIT := factor(SMOKE_F_EXPLICIT, levels = c("Never", "Ever"))]
phenotype_main[, PACKYEAR_BASE0 := fifelse(SMOKE_BIN == 0L, 0, PACKYEAR_BASE)]
phenotype_main[, PACKYEAR_BASE0_LOG1P := log1p(PACKYEAR_BASE0)]

phenotype_summary <- data.table(
  metric = c(
    "n_raw",
    "n_with_fev1_slope",
    "n_rapid_decline",
    "rapid_decline_rate_percent",
    "n_with_baseline_fev1",
    "n_with_baseline_fev1fvc",
    "n_with_baseline_smoking",
    "n_baseline_airflow70",
    "n_incident_airflow70",
    "n_baseline_non_airflow70_for_incident"
  ),
  value = c(
    nrow(raw_dt),
    sum(!is.na(phenotype_main$SLOPE_ML_PER_YEAR)),
    sum(phenotype_main$RAPID_DECLINE_BIN == 1L, na.rm = TRUE),
    round(100 * mean(phenotype_main$RAPID_DECLINE_BIN == 1L, na.rm = TRUE), 2),
    sum(!is.na(phenotype_main$FEV1_BASE_L)),
    sum(!is.na(phenotype_main$FEV1FVC_BASE_PCT)),
    sum(!is.na(phenotype_main$SMOKE_BIN)),
    sum(phenotype_main$AIRFLOW_BASELINE_70 == 1L, na.rm = TRUE),
    sum(phenotype_main$AIRFLOW_INCIDENT_70 == 1L, na.rm = TRUE),
    sum(
      phenotype_main$AIRFLOW_BASELINE_70 == 0L &
        !is.na(phenotype_main$AIRFLOW_EVENT_OR_CENSOR_TIME_Y),
      na.rm = TRUE
    )
  )
)

spirometry_wave_summary <- spirometry_long[, .(
  n_total = .N,
  n_fev1_nonmissing = sum(!is.na(FEV1_BEST_L)),
  n_fvc_nonmissing = sum(!is.na(FVC_BEST_L)),
  n_fev1fvc_nonmissing = sum(!is.na(FEV1FVC_BEST_PCT))
), by = WAVE][order(WAVE)]

fwrite(spirometry_long, file.path(DIR_PHENO, "spirometry_long_explicit_AS01_AS07.tsv"), sep = "\t")
fwrite(phenotype_main, file.path(DIR_PHENO, "phenotype_main_explicit_AS01_AS07.tsv"), sep = "\t")
fwrite(phenotype_summary, file.path(DIR_PHENO, "phenotype_summary_explicit_AS01_AS07.tsv"), sep = "\t")
fwrite(spirometry_wave_summary, file.path(DIR_PHENO, "spirometry_wave_missing_summary.tsv"), sep = "\t")


###############################################################################
# 05. Build GWAS input tables
###############################################################################

logmsg("Preparing GWAS input tables")

fam_dt <- fread(paste0(BFILE, ".fam"), header = FALSE)
setnames(fam_dt, c("FID", "IID", "PAT", "MAT", "SEX_PLINK", "PHENO_PLINK"))
fam_dt[, FID := as.character(FID)]
fam_dt[, IID := as.character(IID)]

bim_dt <- fread(paste0(BFILE, ".bim"), header = FALSE)
setnames(bim_dt, c("CHR_BIM", "SNP", "CM_BIM", "BP_BIM", "A1_BIM", "A2_BIM"))
bim_dt[, A1_BIM := toupper(as.character(A1_BIM))]
bim_dt[, A2_BIM := toupper(as.character(A2_BIM))]

gwas_input <- phenotype_main[, .(
  FID,
  IID,
  RAPID_DECLINE_BIN = safe_int(RAPID_DECLINE_BIN),
  AGE = safe_num(AGE_BASE),
  SEX = safe_int(SEX_BASE),
  BMI = safe_num(BMI_BASE),
  SMOKE = safe_int(SMOKE_BIN),
  FEV1_BASE_L = safe_num(FEV1_BASE_L),
  RESP_SYMP = safe_int(RESP_SYMP_BASE),
  TB_HX = safe_int(TB_HX_BASE),
  ASTHMA = safe_int(ASTHMA_BASE),
  CVD = safe_int(CVD_BASE),
  HTN = safe_int(HTN_BASE),
  DM = safe_int(DM_BASE)
)]

gwas_input <- merge(
  gwas_input,
  fam_dt[, .(FID, IID)],
  by = c("FID", "IID"),
  all = FALSE,
  sort = FALSE
)

gwas_input <- gwas_input[
  !is.na(RAPID_DECLINE_BIN) &
    !is.na(AGE) &
    !is.na(SEX) &
    !is.na(BMI) &
    !is.na(SMOKE) &
    !is.na(FEV1_BASE_L) &
    !is.na(RESP_SYMP) &
    !is.na(TB_HX) &
    !is.na(ASTHMA) &
    !is.na(CVD) &
    !is.na(HTN) &
    !is.na(DM)
]

gwas_input[, PHENO := fifelse(RAPID_DECLINE_BIN == 1L, 2L, 1L)]

pheno_plink <- gwas_input[, .(FID, IID, PHENO)]
covar_plink <- gwas_input[, .(
  FID,
  IID,
  AGE,
  SEX,
  BMI,
  SMOKE,
  FEV1_BASE_L,
  RESP_SYMP,
  TB_HX,
  ASTHMA,
  CVD,
  HTN,
  DM
)]
keep_plink <- gwas_input[, .(FID, IID)]

fwrite(pheno_plink, file.path(DIR_INPUT, "pheno_rapid_decline_plink.tsv"), sep = "\t", quote = FALSE)
fwrite(covar_plink, file.path(DIR_INPUT, "covar_rapid_decline_plink.tsv"), sep = "\t", quote = FALSE)
fwrite(keep_plink, file.path(DIR_INPUT, "keep_rapid_decline_gwas.txt"), sep = "\t", col.names = FALSE, quote = FALSE)

gwas_input_summary <- data.table(
  metric = c(
    "n_phenotype_total",
    "n_fam_total",
    "n_gwas_eligible",
    "n_rapid_decline_case",
    "n_rapid_decline_control",
    "n_bim_variants"
  ),
  value = c(
    nrow(phenotype_main),
    nrow(fam_dt),
    nrow(gwas_input),
    sum(gwas_input$RAPID_DECLINE_BIN == 1L),
    sum(gwas_input$RAPID_DECLINE_BIN == 0L),
    nrow(bim_dt)
  )
)

fwrite(gwas_input_summary, file.path(DIR_INPUT, "gwas_input_summary.tsv"), sep = "\t")


###############################################################################
# 06. Run full-sample GWAS
###############################################################################

logmsg("Running full-sample rapid decline GWAS")

gwas_prefix <- file.path(DIR_GWAS, "gwas_rapid_decline_fullsample")

gwas_args <- c(
  "--bfile", qarg(BFILE),
  "--keep", qarg(file.path(DIR_INPUT, "keep_rapid_decline_gwas.txt")),
  "--pheno", qarg(file.path(DIR_INPUT, "pheno_rapid_decline_plink.tsv")),
  "--pheno-name", "PHENO",
  "--covar", qarg(file.path(DIR_INPUT, "covar_rapid_decline_plink.tsv")),
  "--covar-name", "AGE,SEX,BMI,SMOKE,FEV1_BASE_L,RESP_SYMP,TB_HX,ASTHMA,CVD,HTN,DM",
  "--logistic", "hide-covar",
  "--ci", "0.95",
  "--allow-no-sex",
  "--out", qarg(gwas_prefix)
)

gwas_status <- run_plink(
  args = gwas_args,
  runlog = file.path(DIR_LOG, "plink_gwas_rapid_decline_fullsample.log")
)

if (!identical(gwas_status, 0L)) {
  stop("PLINK GWAS failed. Check log: ", file.path(DIR_LOG, "plink_gwas_rapid_decline_fullsample.log"))
}

gwas_assoc_file <- paste0(gwas_prefix, ".assoc.logistic")

if (!file.exists(gwas_assoc_file)) {
  stop("GWAS output file was not created: ", gwas_assoc_file)
}

gwas_raw <- fread(gwas_assoc_file)

gwas_add <- gwas_raw[TEST == "ADD"]
gwas_add[, CHR := safe_int(CHR)]
gwas_add[, BP := safe_num(BP)]
gwas_add[, OR := safe_num(OR)]
gwas_add[, SE := safe_num(SE)]
gwas_add[, STAT := safe_num(STAT)]
gwas_add[, P := safe_num(P)]

gwas_add <- gwas_add[
  !is.na(SNP) &
    !is.na(P) &
    P > 0 &
    P <= 1 &
    !is.na(OR) &
    OR > 0
]

gwas_add[, BETA := log(OR)]
gwas_add[, A1_GWAS := toupper(as.character(A1))]

gwas_add <- merge(
  gwas_add,
  bim_dt[, .(SNP, CHR_BIM, BP_BIM, A1_BIM, A2_BIM)],
  by = "SNP",
  all.x = TRUE,
  sort = FALSE
)

fwrite(gwas_add, file.path(DIR_GWAS, "gwas_full_add_clean.tsv"), sep = "\t")
fwrite(gwas_add[, .(SNP, P)], file.path(DIR_GWAS, "gwas_full_forClump.pval"), sep = "\t", quote = FALSE)

gwas_summary <- data.table(
  metric = c(
    "n_variants_raw",
    "n_variants_add_clean",
    "lambda_gc",
    "n_p_lt_5e8",
    "n_p_lt_1e5",
    "n_p_lt_1e4",
    "n_p_lt_1e3"
  ),
  value = c(
    nrow(gwas_raw),
    nrow(gwas_add),
    median(qchisq(1 - gwas_add$P, df = 1), na.rm = TRUE) / qchisq(0.5, df = 1),
    sum(gwas_add$P < 5e-8, na.rm = TRUE),
    sum(gwas_add$P < 1e-5, na.rm = TRUE),
    sum(gwas_add$P < 1e-4, na.rm = TRUE),
    sum(gwas_add$P < 1e-3, na.rm = TRUE)
  )
)

fwrite(gwas_summary, file.path(DIR_GWAS, "gwas_summary.tsv"), sep = "\t")


###############################################################################
# 07. LD clumping and 62-SNP GRS selection
###############################################################################

logmsg("Running LD clumping")

clump_plan <- data.table(
  set_name = c("primary_5e8", "suggestive_1e5", "relaxed_1e4", "relaxed_1e3"),
  p1 = c(P_PRIMARY, P_SUGGESTIVE, P_RELAXED_1E4, P_RELAXED_1E3),
  prefix = c(
    file.path(DIR_CLUMP, "full_primary_5e8"),
    file.path(DIR_CLUMP, "full_suggestive_1e5"),
    file.path(DIR_CLUMP, "full_relaxed_1e4"),
    file.path(DIR_CLUMP, "full_relaxed_1e3")
  )
)

clump_diagnostics <- data.table()
clumped_list <- list()

for (i in seq_len(nrow(clump_plan))) {
  set_i <- clump_plan$set_name[i]
  p1_i <- clump_plan$p1[i]
  prefix_i <- clump_plan$prefix[i]

  n_pre_i <- sum(gwas_add$P <= p1_i, na.rm = TRUE)

  if (n_pre_i == 0L) {
    clump_diagnostics <- rbind(
      clump_diagnostics,
      data.table(
        set_name = set_i,
        p1 = p1_i,
        n_pre_candidates = n_pre_i,
        plink_exit_status = NA_integer_,
        clumped_file_exists = FALSE,
        n_clumped_snps = 0L
      )
    )
    clumped_list[[set_i]] <- data.table()
    next
  }

  clump_args <- c(
    "--bfile", qarg(BFILE),
    "--keep", qarg(file.path(DIR_INPUT, "keep_rapid_decline_gwas.txt")),
    "--clump", qarg(file.path(DIR_GWAS, "gwas_full_forClump.pval")),
    "--clump-snp-field", "SNP",
    "--clump-field", "P",
    "--clump-p1", format(p1_i, scientific = TRUE),
    "--clump-p2", format(CLUMP_P2, scientific = TRUE),
    "--clump-r2", as.character(CLUMP_R2),
    "--clump-kb", as.character(CLUMP_KB),
    "--allow-no-sex",
    "--out", qarg(prefix_i)
  )

  clump_status <- run_plink(
    args = clump_args,
    runlog = file.path(DIR_LOG, paste0("plink_clump_", set_i, ".log"))
  )

  clumped_i <- read_clumped_safe(prefix_i, set_i)
  clumped_list[[set_i]] <- clumped_i

  clump_diagnostics <- rbind(
    clump_diagnostics,
    data.table(
      set_name = set_i,
      p1 = p1_i,
      n_pre_candidates = n_pre_i,
      plink_exit_status = clump_status,
      clumped_file_exists = file.exists(paste0(prefix_i, ".clumped")),
      n_clumped_snps = ifelse("SNP" %in% names(clumped_i), nrow(clumped_i), 0L)
    ),
    fill = TRUE
  )
}

fwrite(clump_diagnostics, file.path(DIR_CLUMP, "full_clump_diagnostics.tsv"), sep = "\t")

# Choose the first clumped set that can provide at least N_WEIGHTED_GRS_TARGET SNPs.
# If none can, use the largest available clumped set and fill from top GWAS hits if needed.
selection_set_name <- NA_character_
selection_clumped <- data.table()

for (set_i in clump_plan$set_name) {
  clumped_i <- clumped_list[[set_i]]
  if (nrow(clumped_i) >= N_WEIGHTED_GRS_TARGET) {
    selection_set_name <- set_i
    selection_clumped <- copy(clumped_i)
    break
  }
}

if (is.na(selection_set_name)) {
  available_counts <- vapply(clumped_list, nrow, integer(1))
  if (max(available_counts) > 0L) {
    selection_set_name <- names(which.max(available_counts))[1]
    selection_clumped <- copy(clumped_list[[selection_set_name]])
  } else {
    selection_set_name <- "top_gwas_fallback"
    selection_clumped <- gwas_add[order(P)][seq_len(min(N_WEIGHTED_GRS_TARGET, .N)), .(SNP)]
  }
}

selected_snps <- unique(selection_clumped[, .(SNP)])

if (nrow(selected_snps) < N_WEIGHTED_GRS_TARGET) {
  filler <- gwas_add[
    !SNP %in% selected_snps$SNP
  ][order(P)][
    seq_len(min(N_WEIGHTED_GRS_TARGET - nrow(selected_snps), .N)),
    .(SNP)
  ]
  selected_snps <- unique(rbind(selected_snps, filler, use.names = TRUE, fill = TRUE))
}

selected_snps <- selected_snps[seq_len(min(N_WEIGHTED_GRS_TARGET, nrow(selected_snps)))]

weights_main <- build_weight_table(
  snp_dt = selected_snps,
  gwas_dt = gwas_add,
  bim_dt = bim_dt,
  set_label = selection_set_name
)

weights_main <- weights_main[order(P)]
weights_main <- weights_main[seq_len(min(N_WEIGHTED_GRS_TARGET, .N))]
weights_compact <- weights_main[seq_len(min(N_COMPACT_TOP, .N))]
weights_compact[, SET := "top5_compact_from_weighted_GRS"]

fwrite(weights_main, file.path(DIR_WEIGHT, "weights_main_62SNP_fullsample.tsv"), sep = "\t")
fwrite(weights_compact, file.path(DIR_WEIGHT, "weights_compact_top5_fullsample.tsv"), sep = "\t")
fwrite(weights_main[, .(SNP)], file.path(DIR_WEIGHT, "main_62SNP_extract.txt"), sep = "\t", col.names = FALSE)
fwrite(weights_compact[, .(SNP)], file.path(DIR_WEIGHT, "compact_top5_extract.txt"), sep = "\t", col.names = FALSE)

weight_summary <- data.table(
  metric = c(
    "selection_set_name",
    "n_weighted_grs_target",
    "n_weighted_snps_selected",
    "n_compact_snps_selected",
    "min_p_selected",
    "max_p_selected"
  ),
  value = c(
    selection_set_name,
    N_WEIGHTED_GRS_TARGET,
    nrow(weights_main),
    nrow(weights_compact),
    min(weights_main$P, na.rm = TRUE),
    max(weights_main$P, na.rm = TRUE)
  )
)

fwrite(weight_summary, file.path(DIR_WEIGHT, "weight_selection_summary.tsv"), sep = "\t")


###############################################################################
# 08. Score individuals with selected SNPs
###############################################################################

logmsg("Scoring individuals using selected SNPs")

score_prefix <- file.path(DIR_SCORE, "recodeA_main_62SNP")
raw_score_file <- paste0(score_prefix, ".raw")

score_args <- c(
  "--bfile", qarg(BFILE),
  "--keep", qarg(file.path(DIR_INPUT, "keep_rapid_decline_gwas.txt")),
  "--extract", qarg(file.path(DIR_WEIGHT, "main_62SNP_extract.txt")),
  "--recode", "A",
  "--allow-no-sex",
  "--out", qarg(score_prefix)
)

score_status <- run_plink(
  args = score_args,
  runlog = file.path(DIR_LOG, "plink_recodeA_main_62SNP.log")
)

if (!identical(score_status, 0L)) {
  stop("PLINK --recode A failed. Check log: ", file.path(DIR_LOG, "plink_recodeA_main_62SNP.log"))
}

if (!file.exists(raw_score_file)) {
  stop("PLINK .raw dosage file was not created: ", raw_score_file)
}

raw_score_dt <- fread(raw_score_file, check.names = FALSE, showProgress = FALSE)

if (ncol(raw_score_dt) == 1L && grepl("^FID IID PAT MAT SEX PHENOTYPE", names(raw_score_dt)[1])) {
  raw_score_dt <- fread(raw_score_file, sep = " ", header = TRUE, check.names = FALSE, showProgress = FALSE)
}

scores <- make_effect_dose_scores(
  raw_dt = raw_score_dt,
  weight_dt = weights_main,
  n_compact_top = N_COMPACT_TOP,
  min_nonmiss_prop = MIN_SCORE_NONMISS_PROP
)

scoring_qc <- attr(scores, "scoring_qc")

fwrite(scores, file.path(DIR_SCORE, "scores_fullsample.tsv"), sep = "\t")
fwrite(scoring_qc, file.path(DIR_SCORE, "scoring_qc_62SNP.tsv"), sep = "\t")

score_summary <- data.table(
  metric = c(
    "n_score_rows",
    "n_weighted_score_nonmissing",
    "n_compact_score_nonmissing",
    "n_unweighted_score_nonmissing",
    "n_weighted_snps_selected",
    "n_weighted_snps_score_included",
    "n_compact_snps_selected",
    "n_compact_snps_score_included",
    "min_score_nonmiss_prop"
  ),
  value = c(
    nrow(scores),
    sum(!is.na(scores$WEIGHTED_GRS_RAW)),
    sum(!is.na(scores$COMPACT_PRS_RAW)),
    sum(!is.na(scores$UNWEIGHTED_GRS_RAW)),
    nrow(weights_main),
    scoring_qc[score_included == TRUE, .N],
    nrow(weights_compact),
    sum(scoring_qc[score_included == TRUE, SNP] %in% weights_compact$SNP),
    MIN_SCORE_NONMISS_PROP
  )
)

fwrite(score_summary, file.path(DIR_SCORE, "score_summary.tsv"), sep = "\t")


###############################################################################
# 09. Build final analysis dataset
###############################################################################

logmsg("Building final scored analysis dataset")

analysis_dataset <- merge(
  phenotype_main,
  scores,
  by = c("FID", "IID"),
  all = FALSE,
  sort = FALSE
)

analysis_dataset[, SEX_F := factor(SEX_BASE)]
analysis_dataset[, SMOKE_BIN := as.integer(SMOKE_BIN)]
analysis_dataset[, SMOKE_F_EXPLICIT := factor(SMOKE_F_EXPLICIT, levels = c("Never", "Ever"))]
analysis_dataset[, AGE_GROUP_60 := factor(
  fifelse(AGE_BASE < 60, "Younger (<60)", "Older (>=60)"),
  levels = c("Younger (<60)", "Older (>=60)")
)]

analysis_dataset_summary <- data.table(
  metric = c(
    "n_analysis_dataset",
    "n_rapid_decline",
    "n_non_rapid_decline",
    "n_weighted_grs_nonmissing",
    "n_compact_score_nonmissing",
    "n_incident_airflow70_eligible",
    "n_incident_airflow70_events"
  ),
  value = c(
    nrow(analysis_dataset),
    sum(analysis_dataset$RAPID_DECLINE_BIN == 1L, na.rm = TRUE),
    sum(analysis_dataset$RAPID_DECLINE_BIN == 0L, na.rm = TRUE),
    sum(!is.na(analysis_dataset$WEIGHTED_GRS_Z)),
    sum(!is.na(analysis_dataset$COMPACT_PRS_RAW)),
    sum(
      analysis_dataset$AIRFLOW_BASELINE_70 == 0L &
        !is.na(analysis_dataset$AIRFLOW_INCIDENT_70) &
        !is.na(analysis_dataset$AIRFLOW_EVENT_OR_CENSOR_TIME_Y),
      na.rm = TRUE
    ),
    sum(analysis_dataset$AIRFLOW_INCIDENT_70 == 1L, na.rm = TRUE)
  )
)

fwrite(analysis_dataset, file.path(DIR_DATASET, "analysis_dataset_fullsample_with_62SNP_GRS.tsv"), sep = "\t")
fwrite(analysis_dataset_summary, file.path(DIR_DATASET, "analysis_dataset_summary.tsv"), sep = "\t")


###############################################################################
# 10. Rapid decline logistic association analysis
###############################################################################

logmsg("Running rapid decline logistic association analyses")

rapid_model_covariates <- list(
  M1_basic = c("AGE_BASE", "SEX_F", "BMI_BASE"),
  M2_clinical = c("AGE_BASE", "SEX_F", "BMI_BASE", "SMOKE_BIN"),
  M3_full = c(
    "AGE_BASE", "SEX_F", "BMI_BASE", "SMOKE_BIN",
    "FEV1_BASE_L", "FEV1FVC_BASE_PCT",
    "RESP_SYMP_BASE", "TB_HX_BASE", "ASTHMA_BASE", "CVD_BASE", "HTN_BASE", "DM_BASE"
  )
)

rapid_score_specs <- data.table(
  score_label = c("WEIGHTED_GRS_Z", "WEIGHTED_GRS_TERTILE", "COMPACT_PRS_RAW", "COMPACT_PRS_Z"),
  rhs = c("WEIGHTED_GRS_Z", "WEIGHTED_GRS_TERTILE", "COMPACT_PRS_RAW", "COMPACT_PRS_Z")
)

rapid_results_list <- list()
rr <- 0L

for (model_name in names(rapid_model_covariates)) {
  covar_rhs <- paste(rapid_model_covariates[[model_name]], collapse = " + ")

  for (i in seq_len(nrow(rapid_score_specs))) {
    score_label_i <- rapid_score_specs$score_label[i]
    rhs_i <- rapid_score_specs$rhs[i]

    if (!rhs_i %in% names(analysis_dataset)) next

    fml <- as.formula(paste0("RAPID_DECLINE_BIN ~ ", rhs_i, " + ", covar_rhs))
    vars_needed <- all.vars(fml)

    d <- analysis_dataset[complete.cases(analysis_dataset[, ..vars_needed])]

    if (nrow(d) == 0L || length(unique(d$RAPID_DECLINE_BIN)) < 2L) next

    fit <- safe_glm_binom(fml, d)

    keep_terms <- rhs_i
    tab <- extract_logistic_terms(
      fit = fit,
      dataset_label = "full_sample",
      model_name = model_name,
      score_label = score_label_i,
      keep_terms = keep_terms
    )

    if (nrow(tab) > 0L) {
      rr <- rr + 1L
      rapid_results_list[[rr]] <- tab
    }
  }
}

rapid_results <- rbindlist(rapid_results_list, use.names = TRUE, fill = TRUE)

if (nrow(rapid_results) > 0L) {
  rapid_results[, FDR_BH := p.adjust(p, method = "BH")]
  rapid_results[, OR_95CI := sprintf("%.2f (%.2f-%.2f)", OR, L95, U95)]
  rapid_results[, p_formatted := format_p(p)]
  rapid_results[, FDR_formatted := format_p(FDR_BH)]
}

fwrite(rapid_results, file.path(DIR_ASSOC, "rapid_decline_logistic_association_results.tsv"), sep = "\t")


###############################################################################
# 11. Incident airflow limitation Cox analysis
###############################################################################

logmsg("Running incident airflow limitation Cox analyses")

incident_dataset <- analysis_dataset[
  AIRFLOW_BASELINE_70 == 0L &
    !is.na(AIRFLOW_INCIDENT_70) &
    !is.na(AIRFLOW_EVENT_OR_CENSOR_TIME_Y) &
    AIRFLOW_EVENT_OR_CENSOR_TIME_Y > 0
]

cox_model_covariates <- list(
  C1_basic = c("AGE_BASE", "SEX_F", "BMI_BASE", "SMOKE_BIN", "FEV1_BASE_L"),
  C2_packyears = c("AGE_BASE", "SEX_F", "BMI_BASE", "PACKYEAR_BASE0_LOG1P", "FEV1_BASE_L"),
  C3_full = c(
    "AGE_BASE", "SEX_F", "BMI_BASE", "PACKYEAR_BASE0_LOG1P",
    "FEV1_BASE_L", "FEV1FVC_BASE_PCT",
    "RESP_SYMP_BASE", "TB_HX_BASE", "ASTHMA_BASE", "CVD_BASE", "HTN_BASE", "DM_BASE"
  )
)

cox_score_specs <- data.table(
  score_label = c("WEIGHTED_GRS_Z", "WEIGHTED_GRS_TERTILE", "COMPACT_PRS_RAW", "COMPACT_PRS_Z", "RAPID_DECLINE_BIN"),
  rhs = c("WEIGHTED_GRS_Z", "WEIGHTED_GRS_TERTILE", "COMPACT_PRS_RAW", "COMPACT_PRS_Z", "RAPID_DECLINE_BIN")
)

cox_results_list <- list()
cc <- 0L

for (model_name in names(cox_model_covariates)) {
  covar_rhs <- paste(cox_model_covariates[[model_name]], collapse = " + ")

  for (i in seq_len(nrow(cox_score_specs))) {
    score_label_i <- cox_score_specs$score_label[i]
    rhs_i <- cox_score_specs$rhs[i]

    if (!rhs_i %in% names(incident_dataset)) next

    fml <- as.formula(paste0(
      "Surv(AIRFLOW_EVENT_OR_CENSOR_TIME_Y, AIRFLOW_INCIDENT_70) ~ ",
      rhs_i,
      " + ",
      covar_rhs
    ))

    vars_needed <- all.vars(fml)
    d <- incident_dataset[complete.cases(incident_dataset[, ..vars_needed])]

    if (nrow(d) == 0L || sum(d$AIRFLOW_INCIDENT_70 == 1L) == 0L) next

    fit <- safe_coxph(fml, d)

    tab <- extract_cox_terms(
      fit = fit,
      dataset_label = "full_sample",
      model_name = model_name,
      score_label = score_label_i,
      keep_terms = rhs_i
    )

    if (nrow(tab) > 0L) {
      cc <- cc + 1L
      cox_results_list[[cc]] <- tab
    }
  }
}

cox_results <- rbindlist(cox_results_list, use.names = TRUE, fill = TRUE)

if (nrow(cox_results) > 0L) {
  cox_results[, FDR_BH := p.adjust(p, method = "BH")]
  cox_results[, HR_95CI := sprintf("%.2f (%.2f-%.2f)", HR, L95, U95)]
  cox_results[, p_formatted := format_p(p)]
  cox_results[, FDR_formatted := format_p(FDR_BH)]
}

fwrite(cox_results, file.path(DIR_ASSOC, "incident_airflow70_cox_association_results.tsv"), sep = "\t")


###############################################################################
# 12. ROC/AUC analysis for rapid FEV1 decline
###############################################################################

logmsg("Running ROC/AUC analysis")

roc_dt <- copy(analysis_dataset)

roc_dt[, ROC_OUTCOME := safe_int(RAPID_DECLINE_BIN)]
roc_dt[, ROC_AGE := safe_num(AGE_BASE)]
roc_dt[, ROC_SEX := factor(SEX_BASE)]
roc_dt[, ROC_BMI := safe_num(BMI_BASE)]

if (ROC_SMOKING_MODE == "status") {
  roc_dt[, ROC_SMOKING := factor(SMOKE_BIN)]
  roc_smoking_label <- "smoking status"
  roc_smoking_variable <- "SMOKE_BIN"
} else if (ROC_SMOKING_MODE == "packyears") {
  roc_dt[, ROC_SMOKING := safe_num(PACKYEAR_BASE0_LOG1P)]
  roc_smoking_label <- "pack-years"
  roc_smoking_variable <- "PACKYEAR_BASE0_LOG1P"
} else {
  stop("ROC_SMOKING_MODE must be either 'status' or 'packyears'.")
}

roc_dt[, ROC_WEIGHTED_GRS_62 := safe_num(WEIGHTED_GRS_Z)]
roc_dt[, ROC_SCORE5 := safe_num(COMPACT_PRS_RAW)]

roc_variable_map <- data.table(
  model_variable = c("Outcome", "Age", "Sex", "BMI", "Smoking", "62-SNP weighted GRS", "5-SNP risk allele score"),
  source_variable = c(
    "RAPID_DECLINE_BIN",
    "AGE_BASE",
    "SEX_BASE",
    "BMI_BASE",
    roc_smoking_variable,
    "WEIGHTED_GRS_Z",
    "COMPACT_PRS_RAW"
  )
)

fwrite(roc_variable_map, file.path(DIR_ROC, "ROC_variable_map.tsv"), sep = "\t")

main_roc_vars <- c(
  "ROC_OUTCOME",
  "ROC_AGE",
  "ROC_SEX",
  "ROC_BMI",
  "ROC_SMOKING",
  "ROC_WEIGHTED_GRS_62"
)

roc_main <- roc_dt[complete.cases(roc_dt[, ..main_roc_vars])]

if (nrow(roc_main) == 0L) stop("ROC main complete-case dataset has 0 rows.")
if (length(unique(roc_main$ROC_OUTCOME)) < 2L) stop("ROC main dataset lacks both outcome classes.")

model1 <- safe_glm_binom(
  ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI,
  roc_main
)

model2 <- safe_glm_binom(
  ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING,
  roc_main
)

model3 <- safe_glm_binom(
  ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING + ROC_WEIGHTED_GRS_62,
  roc_main
)

if (is.null(model1) || is.null(model2) || is.null(model3)) {
  stop("One or more main ROC models failed.")
}

roc_main[, pred_model1 := predict(model1, newdata = roc_main, type = "response")]
roc_main[, pred_model2 := predict(model2, newdata = roc_main, type = "response")]
roc_main[, pred_model3 := predict(model3, newdata = roc_main, type = "response")]

fwrite(roc_main, file.path(DIR_ROC, "ROC_main_complete_case_predictions_Model1_3.tsv"), sep = "\t")

roc_model1 <- make_roc_object(roc_main$ROC_OUTCOME, roc_main$pred_model1)
roc_model2 <- make_roc_object(roc_main$ROC_OUTCOME, roc_main$pred_model2)
roc_model3 <- make_roc_object(roc_main$ROC_OUTCOME, roc_main$pred_model3)

auc_model1 <- as.numeric(auc(roc_model1))
auc_model2 <- as.numeric(auc(roc_model2))
auc_model3 <- as.numeric(auc(roc_model3))

ci_model1 <- as.numeric(ci.auc(roc_model1))
ci_model2 <- as.numeric(ci.auc(roc_model2))
ci_model3 <- as.numeric(ci.auc(roc_model3))

delong_12 <- safe_roc_test(roc_model1, roc_model2)
delong_23 <- safe_roc_test(roc_model2, roc_model3)

p_delong_12 <- if (is.null(delong_12)) NA_real_ else delong_12$p.value
p_delong_23 <- if (is.null(delong_23)) NA_real_ else delong_23$p.value

model4_available <- sum(!is.na(roc_dt$ROC_SCORE5)) > 0L

if (model4_available) {
  model4_vars <- c(
    "ROC_OUTCOME",
    "ROC_AGE",
    "ROC_SEX",
    "ROC_BMI",
    "ROC_SMOKING",
    "ROC_SCORE5"
  )

  roc_model4_dt <- roc_dt[complete.cases(roc_dt[, ..model4_vars])]

  if (nrow(roc_model4_dt) == 0L || length(unique(roc_model4_dt$ROC_OUTCOME)) < 2L) {
    model4_available <- FALSE
  }
}

if (model4_available) {
  model2_refit_for_model4 <- safe_glm_binom(
    ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING,
    roc_model4_dt
  )

  model4 <- safe_glm_binom(
    ROC_OUTCOME ~ ROC_AGE + ROC_SEX + ROC_BMI + ROC_SMOKING + ROC_SCORE5,
    roc_model4_dt
  )

  if (is.null(model2_refit_for_model4) || is.null(model4)) {
    model4_available <- FALSE
  }
}

if (model4_available) {
  roc_model4_dt[, pred_model2_refit_for_model4 := predict(model2_refit_for_model4, newdata = roc_model4_dt, type = "response")]
  roc_model4_dt[, pred_model4 := predict(model4, newdata = roc_model4_dt, type = "response")]

  fwrite(roc_model4_dt, file.path(DIR_ROC, "ROC_optional_Model4_predictions.tsv"), sep = "\t")

  roc_model2_refit_for_model4 <- make_roc_object(
    roc_model4_dt$ROC_OUTCOME,
    roc_model4_dt$pred_model2_refit_for_model4
  )

  roc_model4 <- make_roc_object(
    roc_model4_dt$ROC_OUTCOME,
    roc_model4_dt$pred_model4
  )

  auc_model2_refit_for_model4 <- as.numeric(auc(roc_model2_refit_for_model4))
  auc_model4 <- as.numeric(auc(roc_model4))

  ci_model2_refit_for_model4 <- as.numeric(ci.auc(roc_model2_refit_for_model4))
  ci_model4 <- as.numeric(ci.auc(roc_model4))

  delong_24 <- safe_roc_test(roc_model2_refit_for_model4, roc_model4)
  p_delong_24 <- if (is.null(delong_24)) NA_real_ else delong_24$p.value
}


###############################################################################
# 13. ROC tables
###############################################################################

n_roc_main <- nrow(roc_main)
events_roc_main <- sum(roc_main$ROC_OUTCOME == 1L)
controls_roc_main <- sum(roc_main$ROC_OUTCOME == 0L)

roc_auc_table <- data.table(
  Model = c("Model 1", "Model 2", "Model 3"),
  Variables = c(
    "Age, sex, BMI",
    paste0("Age, sex, BMI, ", roc_smoking_label),
    paste0("Age, sex, BMI, ", roc_smoking_label, ", 62-SNP weighted GRS")
  ),
  Dataset = "Main complete-case dataset for Model 1-3",
  N = c(n_roc_main, n_roc_main, n_roc_main),
  Events = c(events_roc_main, events_roc_main, events_roc_main),
  Controls = c(controls_roc_main, controls_roc_main, controls_roc_main),
  AUC = c(auc_model1, auc_model2, auc_model3),
  CI_low = c(ci_model1[1], ci_model2[1], ci_model3[1]),
  CI_high = c(ci_model1[3], ci_model2[3], ci_model3[3]),
  Delta_AUC = c(
    NA_real_,
    auc_model2 - auc_model1,
    auc_model3 - auc_model2
  ),
  Delta_AUC_reference = c("Reference", "Model 1", "Model 2"),
  P_for_Delta_AUC = c(NA_real_, p_delong_12, p_delong_23)
)

if (model4_available) {
  roc_auc_model4 <- data.table(
    Model = "Model 4",
    Variables = paste0("Age, sex, BMI, ", roc_smoking_label, ", 5-SNP risk allele score"),
    Dataset = "Optional complete-case dataset for Model 2 vs Model 4",
    N = nrow(roc_model4_dt),
    Events = sum(roc_model4_dt$ROC_OUTCOME == 1L),
    Controls = sum(roc_model4_dt$ROC_OUTCOME == 0L),
    AUC = auc_model4,
    CI_low = ci_model4[1],
    CI_high = ci_model4[3],
    Delta_AUC = auc_model4 - auc_model2_refit_for_model4,
    Delta_AUC_reference = "Model 2 refit in Model 4 complete-case dataset",
    P_for_Delta_AUC = p_delong_24
  )

  roc_auc_table <- rbind(roc_auc_table, roc_auc_model4, use.names = TRUE, fill = TRUE)
}

roc_auc_table[, AUC_95CI := sprintf("%.3f (%.3f-%.3f)", AUC, CI_low, CI_high)]
roc_auc_table[, Delta_AUC_formatted := fifelse(is.na(Delta_AUC), "Reference", sprintf("%+.3f", Delta_AUC))]
roc_auc_table[, P_for_Delta_AUC_formatted := format_p(P_for_Delta_AUC)]

roc_table_for_reporting <- roc_auc_table[, .(
  Model,
  Variables,
  AUC = AUC_95CI,
  `Delta AUC` = Delta_AUC_formatted,
  `P for Delta AUC` = P_for_Delta_AUC_formatted
)]

delong_table <- data.table(
  Comparison = c("Model 1 vs Model 2", "Model 2 vs Model 3"),
  Interpretation = c(
    paste0("Incremental predictive value of ", roc_smoking_label),
    "Incremental predictive value of 62-SNP weighted GRS"
  ),
  N = c(n_roc_main, n_roc_main),
  Events = c(events_roc_main, events_roc_main),
  Controls = c(controls_roc_main, controls_roc_main),
  AUC_reference_model = c(auc_model1, auc_model2),
  AUC_extended_model = c(auc_model2, auc_model3),
  Delta_AUC = c(auc_model2 - auc_model1, auc_model3 - auc_model2),
  P_DeLong = c(p_delong_12, p_delong_23)
)

if (model4_available) {
  delong_table <- rbind(
    delong_table,
    data.table(
      Comparison = "Model 2 vs Model 4",
      Interpretation = "Incremental predictive value of 5-SNP risk allele score",
      N = nrow(roc_model4_dt),
      Events = sum(roc_model4_dt$ROC_OUTCOME == 1L),
      Controls = sum(roc_model4_dt$ROC_OUTCOME == 0L),
      AUC_reference_model = auc_model2_refit_for_model4,
      AUC_extended_model = auc_model4,
      Delta_AUC = auc_model4 - auc_model2_refit_for_model4,
      P_DeLong = p_delong_24
    ),
    use.names = TRUE,
    fill = TRUE
  )
}

delong_table[, Delta_AUC_formatted := sprintf("%+.3f", Delta_AUC)]
delong_table[, P_DeLong_formatted := format_p(P_DeLong)]

fwrite(roc_auc_table, file.path(DIR_ROC, "ROC_AUC_results_full.tsv"), sep = "\t")
fwrite(roc_table_for_reporting, file.path(DIR_ROC, "ROC_AUC_table_for_reporting.tsv"), sep = "\t")
fwrite(delong_table, file.path(DIR_ROC, "ROC_AUC_DeLong_comparisons.tsv"), sep = "\t")


###############################################################################
# 14. Figures: Manhattan, QQ, and ROC
###############################################################################

logmsg("Generating figures")

# Manhattan plot
gwas_plot_dt <- copy(gwas_add)
gwas_plot_dt <- gwas_plot_dt[
  CHR_BIM %in% 1:22 &
    !is.na(BP_BIM) &
    !is.na(P) &
    P > 0 &
    P <= 1
]
gwas_plot_dt[, CHR_PLOT := as.integer(CHR_BIM)]
gwas_plot_dt[, BP_PLOT := as.numeric(BP_BIM)]
gwas_plot_dt[, minus_log10_p := -log10(P)]

chr_len <- gwas_plot_dt[, .(chr_max = max(BP_PLOT, na.rm = TRUE)), by = CHR_PLOT][order(CHR_PLOT)]
chr_len[, offset := shift(cumsum(chr_max), fill = 0)]
gwas_plot_dt <- merge(gwas_plot_dt, chr_len[, .(CHR_PLOT, offset)], by = "CHR_PLOT", all.x = TRUE)
gwas_plot_dt[, bp_cum := BP_PLOT + offset]
gwas_plot_dt[, chr_color_group := factor(ifelse(CHR_PLOT %% 2 == 0, "Even", "Odd"), levels = c("Odd", "Even"))]
chr_axis <- gwas_plot_dt[, .(midpoint = median(bp_cum, na.rm = TRUE)), by = CHR_PLOT][order(CHR_PLOT)]
manhattan_ymax <- max(10, ceiling(max(gwas_plot_dt$minus_log10_p, -log10(5e-8), na.rm = TRUE) / 2) * 2)

figure_manhattan <- ggplot(gwas_plot_dt, aes(x = bp_cum, y = minus_log10_p, color = chr_color_group)) +
  geom_point(size = 1.2, alpha = 0.85) +
  geom_hline(yintercept = -log10(1e-5), linewidth = 0.45, linetype = "dashed") +
  geom_hline(yintercept = -log10(5e-8), linewidth = 0.45, linetype = "solid") +
  scale_color_manual(values = c("Odd" = "#4D4D4D", "Even" = "#8C8C8C"), guide = "none") +
  scale_x_continuous(breaks = chr_axis$midpoint, labels = chr_axis$CHR_PLOT, expand = c(0.002, 0.002)) +
  scale_y_continuous(breaks = seq(0, manhattan_ymax, by = 2), limits = c(0, manhattan_ymax), expand = c(0, 0.25)) +
  labs(x = "Chromosome", y = expression(-log[10](italic(P)))) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(size = 8),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

ggsave(file.path(DIR_FIG, "Figure_GWAS_Manhattan.png"), figure_manhattan, width = 12, height = 5, units = "in", dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(DIR_FIG, "Figure_GWAS_Manhattan.pdf"), figure_manhattan, width = 12, height = 5, units = "in", device = pdf_device, bg = "white")

# QQ plot
qq_dt <- data.table(observed_p = sort(gwas_plot_dt$P))
qq_dt <- qq_dt[!is.na(observed_p) & observed_p > 0]
qq_dt[, expected := -log10((seq_len(.N) - 0.5) / .N)]
qq_dt[, observed := -log10(observed_p)]
qq_limit <- max(c(qq_dt$expected, qq_dt$observed), na.rm = TRUE) * 1.02
lambda_gc <- gwas_summary[metric == "lambda_gc", as.numeric(value)]

figure_qq <- ggplot(qq_dt, aes(x = expected, y = observed)) +
  geom_point(size = 0.65, alpha = 0.70) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.35) +
  annotate("text", x = qq_limit * 0.05, y = qq_limit * 0.95, label = paste0("lambda[GC] == ", sprintf("%.3f", lambda_gc)), parse = TRUE, hjust = 0, size = 3.2) +
  coord_cartesian(xlim = c(0, qq_limit), ylim = c(0, qq_limit)) +
  labs(x = expression(Expected~-log[10](italic(P))), y = expression(Observed~-log[10](italic(P)))) +
  theme_classic(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

ggsave(file.path(DIR_FIG, "Figure_GWAS_QQ.png"), figure_qq, width = 5.5, height = 5.5, units = "in", dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(DIR_FIG, "Figure_GWAS_QQ.pdf"), figure_qq, width = 5.5, height = 5.5, units = "in", device = pdf_device, bg = "white")

# ROC Figure 6
roc_coordinates_main <- rbindlist(
  list(
    data.table(FPR = 1 - roc_model1$specificities, Sensitivity = roc_model1$sensitivities, Model = "Model 1"),
    data.table(FPR = 1 - roc_model2$specificities, Sensitivity = roc_model2$sensitivities, Model = "Model 2"),
    data.table(FPR = 1 - roc_model3$specificities, Sensitivity = roc_model3$sensitivities, Model = "Model 3")
  ),
  use.names = TRUE,
  fill = TRUE
)

if (model4_available) {
  roc_coordinates_main <- rbind(
    roc_coordinates_main,
    data.table(FPR = 1 - roc_model4$specificities, Sensitivity = roc_model4$sensitivities, Model = "Model 4"),
    use.names = TRUE,
    fill = TRUE
  )
}

fwrite(roc_coordinates_main, file.path(DIR_ROC, "ROC_curve_coordinates.tsv"), sep = "\t")

legend_labels <- c(
  "Model 1" = sprintf("Model 1: AUC %.3f", auc_model1),
  "Model 2" = sprintf("Model 2: AUC %.3f", auc_model2),
  "Model 3" = sprintf("Model 3: AUC %.3f", auc_model3)
)

model_colors_for_roc <- MODEL_COLORS[c("Model 1", "Model 2", "Model 3")]

if (model4_available) {
  legend_labels <- c(legend_labels, "Model 4" = sprintf("Model 4: AUC %.3f", auc_model4))
  model_colors_for_roc <- MODEL_COLORS[c("Model 1", "Model 2", "Model 3", "Model 4")]
}

figure_roc <- ggplot(roc_coordinates_main, aes(x = FPR, y = Sensitivity, color = Model)) +
  geom_line(linewidth = 1.1) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.55, color = "grey50") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_color_manual(values = model_colors_for_roc, labels = legend_labels) +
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

ggsave(file.path(DIR_FIG, "Figure_6_ROC_curves_rapid_decline.png"), figure_roc, width = 6.8, height = 5.8, units = "in", dpi = FIGURE_DPI, bg = "white")
ggsave(file.path(DIR_FIG, "Figure_6_ROC_curves_rapid_decline.pdf"), figure_roc, width = 6.8, height = 5.8, units = "in", device = pdf_device, bg = "white")


###############################################################################
# 15. Report tables and Excel workbook
###############################################################################

logmsg("Writing report tables")

# Main SNP tables
table_grs_summary <- data.table(
  component = c("62-SNP weighted GRS", "5-SNP risk allele score"),
  n_snps_selected = c(nrow(weights_main), nrow(weights_compact)),
  coding = c("Beta-weighted effect-allele dosage sum", "Unweighted effect-allele dosage count"),
  selection_source = c(selection_set_name, "Top 5 SNPs from 62-SNP weighted GRS set")
)

fwrite(table_grs_summary, file.path(DIR_TABLE, "Table_GRS_construction_summary.tsv"), sep = "\t")
fwrite(weights_main, file.path(DIR_TABLE, "Table_62SNP_weighted_GRS_SNPs.tsv"), sep = "\t")
fwrite(weights_compact, file.path(DIR_TABLE, "Table_5SNP_compact_score_SNPs.tsv"), sep = "\t")
fwrite(rapid_results, file.path(DIR_TABLE, "Table_rapid_decline_logistic_results.tsv"), sep = "\t")
fwrite(cox_results, file.path(DIR_TABLE, "Table_incident_airflow70_cox_results.tsv"), sep = "\t")
fwrite(roc_table_for_reporting, file.path(DIR_TABLE, "Table_ROC_AUC_for_reporting.tsv"), sep = "\t")
fwrite(delong_table, file.path(DIR_TABLE, "Table_ROC_AUC_DeLong_comparisons.tsv"), sep = "\t")

if (xlsx_available) {
  workbook <- openxlsx::createWorkbook()

  sheet_list <- list(
    Input_check = input_check,
    Phenotype_summary = phenotype_summary,
    GWAS_summary = gwas_summary,
    Clump_diagnostics = clump_diagnostics,
    GRS_summary = table_grs_summary,
    SNP_62_weighted = weights_main,
    SNP_5_compact = weights_compact,
    Score_summary = score_summary,
    Dataset_summary = analysis_dataset_summary,
    Rapid_logistic = rapid_results,
    Incident_Cox = cox_results,
    ROC_AUC = roc_auc_table,
    ROC_report = roc_table_for_reporting,
    DeLong = delong_table
  )

  for (sheet_name in names(sheet_list)) {
    openxlsx::addWorksheet(workbook, sheet_name)
    openxlsx::writeData(workbook, sheet_name, sheet_list[[sheet_name]])
  }

  openxlsx::saveWorkbook(
    workbook,
    file.path(OUT_ROOT, "KoGES_RapidDecline_full_pipeline_results.xlsx"),
    overwrite = TRUE
  )
}


###############################################################################
# 16. Text template generation removed for code-only release

# 17. Manifest and session info
###############################################################################

manifest <- data.table(file = list.files(OUT_ROOT, recursive = TRUE))
manifest[, size_bytes := file.info(file.path(OUT_ROOT, file))$size]
fwrite(manifest, file.path(OUT_ROOT, "manifest.tsv"), sep = "\t")

writeLines(
  capture.output(sessionInfo()),
  file.path(OUT_ROOT, "sessionInfo_KoGES_RapidDecline_FullPipeline.txt")
)


###############################################################################
# 18. Console summary
###############################################################################

logmsg("DONE")
logmsg("OUT_ROOT: ", normalizePath(OUT_ROOT, winslash = "/", mustWork = FALSE))
logmsg("Raw file: ", normalizePath(RAW_FILE, winslash = "/", mustWork = FALSE))
logmsg("BFILE: ", normalizePath(BFILE, winslash = "/", mustWork = FALSE))
logmsg("N analysis dataset: ", nrow(analysis_dataset))
logmsg("Rapid decline events: ", sum(analysis_dataset$RAPID_DECLINE_BIN == 1L, na.rm = TRUE))
logmsg("Weighted GRS SNPs selected: ", nrow(weights_main))
logmsg("Compact score SNPs selected: ", nrow(weights_compact))
logmsg("ROC Model 1 AUC: ", sprintf("%.3f", auc_model1))
logmsg("ROC Model 2 AUC: ", sprintf("%.3f", auc_model2))
logmsg("ROC Model 3 AUC: ", sprintf("%.3f", auc_model3))
logmsg("Delta AUC Model 3 - Model 2: ", sprintf("%+.3f", auc_model3 - auc_model2))
logmsg("DeLong p Model 2 vs Model 3: ", format_p(p_delong_23))

if (model4_available) {
  logmsg("ROC Model 4 AUC: ", sprintf("%.3f", auc_model4))
  logmsg("Delta AUC Model 4 - refit Model 2: ", sprintf("%+.3f", auc_model4 - auc_model2_refit_for_model4))
  logmsg("DeLong p Model 2 vs Model 4: ", format_p(p_delong_24))
} else {
  logmsg("ROC Model 4 was not performed.")
}
