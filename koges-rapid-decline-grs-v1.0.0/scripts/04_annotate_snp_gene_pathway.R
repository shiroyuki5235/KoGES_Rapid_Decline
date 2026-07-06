###############################################################################
# 04_annotate_snp_gene_pathway.R
#
# Project:
#   KoGES rapid FEV1 decline-derived 62-SNP weighted GRS / 5-SNP risk score
#
# Purpose:
#   Create report-ready SNP annotation and pathway-analysis files for the
#   reviewer/coauthor question:
#     1) Supplementary Table: 62-SNP weighted GRS with rsID, gene annotation,
#        variant location, and distance-to-gene.
#     2) Main Table: 5-SNP risk allele score SNP list with the same annotation.
#     3) Pathway-analysis input/output tables and optional GO BP / Reactome /
#        Enrichr enrichment dot plots.
#
# Gout-code logic adapted:
#   - Primary mapping: local KoGES/Affymetrix annotation file
#       e.g. aff/GenomeWideSNP_5.na35.annot.csv
#   - Fallback rsID mapping: dbSNP155 GRCh37 position-based mapping
#   - Gene annotation: TxDb.Hsapiens.UCSC.hg19.knownGene + org.Hs.eg.db
#   - Enrichment: clusterProfiler GO BP, ReactomePA, optional enrichR
#
# This script does NOT rerun GWAS or scoring.
# It starts from the latest rapid-decline output folder.
#
# Expected upstream folder:
#   /path/to/project/
#   koges-rapid-decline-grs/results/koges_rapid_decline_v1_0_0
#
# Main expected input files:
#   04_weights/weights_main_62SNP_fullsample.tsv
#   04_weights/weights_compact_top5_fullsample.tsv
#   02_gwas/gwas_summary.tsv
#   05_scores/score_summary.tsv
#
# Key outputs:
#   12_rsID_gene_pathway_annotation_YYYYMMDD/
#     00_run_settings.tsv
#     01_input_file_check.tsv
#     02_local_annotation_candidates.tsv
#     03_local_affymetrix_mapping_62SNP.tsv
#     04_dbsnp155_GRCh37_mapping_62SNP.tsv
#     05_gene_context_GRCh37_62SNP.tsv
#     06_final_62SNP_weighted_GRS_annotated.tsv
#     07_final_5SNP_risk_allele_score_annotated.tsv
#     08_pathway_gene_list.tsv
#     09_GO_BP_enrichment.tsv
#     10_Reactome_enrichment.tsv
#     11_Enrichr_enrichment.tsv
#     12_pathway_dotplot_GO_BP.png/pdf
#     13_pathway_dotplot_Reactome.png/pdf
#     VEP_input_62SNP_GRCh37.tsv
#     ANNOVAR_input_62SNP_GRCh37.avinput
#     FUMA_SNP2GENE_input_62SNP.tsv
#     RapidDecline_SNP_gene_pathway_annotation_YYYYMMDD.xlsx
#
# Date: 2026-07-06
# Revision: v2 fixed binary/xlsx annotation scan and UTF-8-safe text handling
###############################################################################


###############################################################################
# Module 00. Clean environment and package settings
###############################################################################

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
options(scipen = 999)

RUN_DATE <- format(Sys.Date(), "%Y%m%d")
RUN_TIMESTAMP <- format(Sys.time(), "%Y%m%d_%H%M%S")

# Set TRUE if you want the script to install missing CRAN/Bioconductor packages.
# If your analysis PC has no internet connection, install the packages manually
# and keep this FALSE.
AUTO_INSTALL_MISSING_PACKAGES <- FALSE

cran_packages_required <- c("data.table", "ggplot2", "openxlsx")
cran_packages_optional <- c("enrichR")
cran_packages_all <- unique(c(cran_packages_required, cran_packages_optional))

install_cran_if_needed <- function(pkgs) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0L && isTRUE(AUTO_INSTALL_MISSING_PACKAGES)) {
    install.packages(missing_pkgs)
  }
  invisible(missing_pkgs)
}

install_cran_if_needed(cran_packages_required)

if (!requireNamespace("data.table", quietly = TRUE)) stop("Package 'data.table' is required.")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Package 'ggplot2' is required.")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

data.table::setDTthreads(0L)
xlsx_available <- requireNamespace("openxlsx", quietly = TRUE)
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf


###############################################################################
# Module 01. User settings
###############################################################################

# You can override these paths without editing the script, e.g. in Windows CMD:
#   set KOGES_PROJECT_ROOT=C:/path/to/koges-rapid-decline-grs
#   set RAPID_DECLINE_OUTPUT_DIR=/path/to/results/koges_rapid_decline_v1_0_0
#   Rscript scripts/04_annotate_snp_gene_pathway.R

PROJECT_ROOT_DIR <- Sys.getenv(
  "KOGES_PROJECT_ROOT",
  unset = getwd()
)
PROJECT_ROOT_DIR <- normalizePath(PROJECT_ROOT_DIR, winslash = "/", mustWork = FALSE)

UPSTREAM_ROOT_DIR <- Sys.getenv(
  "RAPID_DECLINE_OUTPUT_DIR",
  unset = Sys.getenv(
    "KOGES_OUTPUT_DIR",
    unset = file.path(PROJECT_ROOT_DIR, "results", "koges_rapid_decline_v1_0_0")
  )
)
UPSTREAM_ROOT_DIR <- normalizePath(UPSTREAM_ROOT_DIR, winslash = "/", mustWork = FALSE)

OUTPUT_ROOT_DIR <- Sys.getenv(
  "RAPID_DECLINE_ANNOT_OUTPUT_DIR",
  unset = file.path(UPSTREAM_ROOT_DIR, paste0("12_rsID_gene_pathway_annotation_", RUN_DATE))
)
OUTPUT_ROOT_DIR <- normalizePath(OUTPUT_ROOT_DIR, winslash = "/", mustWork = FALSE)

# Genome build assumed for KoGES KARE/Affymetrix positions.
# Gout annotation code used GRCh37/hg19; keep this fixed unless BIM coordinates
# are confirmed to be another build.
GENOME_BUILD <- "GRCh37"
UCSC_GENOME_BUILD <- "hg19"

# Optional enrichment settings.
RUN_GO_BP_ENRICHMENT <- TRUE
RUN_REACTOME_ENRICHMENT <- TRUE
RUN_ENRICHR_ENRICHMENT <- FALSE   # online/API-dependent; set TRUE if needed.

# Use all mapped genes from 62 SNPs. To reduce broad nearest-gene noise, set a
# smaller value such as 250000 or 100000.
MAX_DISTANCE_FOR_PATHWAY_BP <- Inf

# Dot plot settings.
TOP_N_PATHWAYS_TO_PLOT <- 20L
FIGURE_DPI <- 1200

# Path candidates for rapid-decline SNP tables.
WEIGHTED_62SNP_FILE_CANDIDATES <- c(
  file.path(UPSTREAM_ROOT_DIR, "04_weights", "weights_main_62SNP_fullsample.tsv"),
  file.path(UPSTREAM_ROOT_DIR, "09_tables", "Table_62SNP_weighted_GRS_SNPs.tsv"),
  file.path(UPSTREAM_ROOT_DIR, "Figures_Tables", "Supplementary", "Supplementary_Table_62SNP_weighted_GRS_SNPs.tsv")
)

COMPACT_5SNP_FILE_CANDIDATES <- c(
  file.path(UPSTREAM_ROOT_DIR, "04_weights", "weights_compact_top5_fullsample.tsv"),
  file.path(UPSTREAM_ROOT_DIR, "09_tables", "Table_5SNP_compact_score_SNPs.tsv"),
  file.path(UPSTREAM_ROOT_DIR, "Figures_Tables", "Tables", "Table_2_top5_compact_score_SNPs.tsv")
)

GWAS_SUMMARY_FILE_CANDIDATES <- c(
  file.path(UPSTREAM_ROOT_DIR, "02_gwas", "gwas_summary.tsv")
)

SCORE_SUMMARY_FILE_CANDIDATES <- c(
  file.path(UPSTREAM_ROOT_DIR, "05_scores", "score_summary.tsv")
)

# PLINK BIM candidates used for allele/coordinate completion.
BFILE_PREFIX_CANDIDATES <- c(
  file.path(PROJECT_ROOT_DIR, "Output_20260306/qc_snps"),
  file.path(PROJECT_ROOT_DIR, "qc_snps"),
  file.path(PROJECT_ROOT_DIR, "genotype/qc_snps"),
  file.path(PROJECT_ROOT_DIR, "data/genotype/qc_snps"),
  file.path(PROJECT_ROOT_DIR, "2024-045_KARE_affy5_8840_maskingID"),
  file.path(PROJECT_ROOT_DIR, "Aff/2024-045_KARE_affy5_8840_maskingID"),
  file.path(PROJECT_ROOT_DIR, "aff/2024-045_KARE_affy5_8840_maskingID")
)

# Same annotation search policy as the Gout rsID/gene code.
AFFYMETRIX_ANNOTATION_FILE_CANDIDATES <- c(
  file.path(PROJECT_ROOT_DIR, "aff/GenomeWideSNP_5.na35.annot.csv"),
  file.path(PROJECT_ROOT_DIR, "Aff/GenomeWideSNP_5.na35.annot.csv"),
  file.path(PROJECT_ROOT_DIR, "GenomeWideSNP_5.na35.annot.csv"),
  file.path(PROJECT_ROOT_DIR, "annotation/GenomeWideSNP_5.na35.annot.csv"),
  file.path(PROJECT_ROOT_DIR, "annotations/GenomeWideSNP_5.na35.annot.csv"),
  file.path(PROJECT_ROOT_DIR, "Affy_annotation/GenomeWideSNP_5.na35.annot.csv"),
  file.path(PROJECT_ROOT_DIR, "Output_20260306/BUILD_LOCK_FROM_AFFY/affy_annotation_marker_merge.tsv.gz"),
  file.path(PROJECT_ROOT_DIR, "Output_20260306/R7_JKMS_MAIN_GRS_existingOnly_affyGRCh37Annot/ANNOT/variant_annotation_used_snps_affyGRCh37.tsv"),
  file.path(PROJECT_ROOT_DIR, "snp_annotation.tsv"),
  file.path(PROJECT_ROOT_DIR, "snp_annotation.csv"),
  file.path(PROJECT_ROOT_DIR, "Affy_GRCh37_annotation.tsv"),
  file.path(PROJECT_ROOT_DIR, "Affy_GRCh37_annotation.csv")
)

# Search only likely annotation subdirectories.
# Do NOT recursively scan PROJECT_ROOT_DIR itself; broad project scans can pull in
# binary Excel/workbook files and unrelated analysis outputs.
LOCAL_ANNOTATION_SEARCH_DIRS <- unique(c(
  file.path(PROJECT_ROOT_DIR, "aff"),
  file.path(PROJECT_ROOT_DIR, "Aff"),
  file.path(PROJECT_ROOT_DIR, "genotype"),
  file.path(PROJECT_ROOT_DIR, "data"),
  file.path(PROJECT_ROOT_DIR, "data/genotype"),
  file.path(PROJECT_ROOT_DIR, "Output_20260306"),
  file.path(PROJECT_ROOT_DIR, "annotation"),
  file.path(PROJECT_ROOT_DIR, "annotations"),
  file.path(PROJECT_ROOT_DIR, "KoGES_annotation"),
  file.path(PROJECT_ROOT_DIR, "KARE_annotation"),
  file.path(PROJECT_ROOT_DIR, "Affy_annotation")
))

# Only delimited text annotation files are scanned automatically.
# Excel workbooks are intentionally excluded because readLines()/fread() cannot
# safely parse binary .xlsx files as text.
TEXT_ANNOTATION_REGEX <- "\\.(txt|tsv|csv)(\\.gz)?$"
AUTO_DISCOVERY_NAME_REGEX <- "annotation|annot|Affy|Axiom|KARE|KoGES|SNP|snp|chip|map|marker"
EXCLUDE_ANNOTATION_PATH_REGEX <- paste(
  c("\\.xlsx$", "\\.xls$", "\\.bed$", "\\.bim$", "\\.fam$", "\\.pdf$", "\\.docx$", "\\.pptx$"),
  collapse = "|"
)

# Known lung-function/COPD-related genes are only tagged descriptively if present
# near selected loci. They are not used to define significance.
KNOWN_LUNG_COPD_GENES <- c(
  "HHIP", "FAM13A", "CHRNA3", "CHRNA5", "IREB2", "ADAM19", "AGER", "TGFB2",
  "DSP", "GSTCD", "NPNT", "HTR4", "SFTPD", "MMP12", "RIN3", "EFCAB4A",
  "SERPINA1", "TERT", "NOTCH4", "HLA-DQB1", "HLA-DQA1", "PID1", "RARB"
)
KNOWN_GENE_WINDOW_BP <- 500000L

# Output directories.
dir.create(OUTPUT_ROOT_DIR, showWarnings = FALSE, recursive = TRUE)
DIR_00_INPUT <- file.path(OUTPUT_ROOT_DIR, "00_input")
DIR_01_ANNOT <- file.path(OUTPUT_ROOT_DIR, "01_snp_annotation")
DIR_02_PATHWAY <- file.path(OUTPUT_ROOT_DIR, "02_pathway")
DIR_03_TABLES <- file.path(OUTPUT_ROOT_DIR, "03_tables")
DIR_04_FIGURES <- file.path(OUTPUT_ROOT_DIR, "04_figures")
DIR_06_XLSX <- file.path(OUTPUT_ROOT_DIR, "06_xlsx")
DIR_07_LOGS <- file.path(OUTPUT_ROOT_DIR, "07_logs")
for (dd in c(DIR_00_INPUT, DIR_01_ANNOT, DIR_02_PATHWAY, DIR_03_TABLES, DIR_04_FIGURES, DIR_06_XLSX, DIR_07_LOGS)) {
  dir.create(dd, showWarnings = FALSE, recursive = TRUE)
}


###############################################################################
# Module 02. Helper functions
###############################################################################

logmsg <- function(...) {
  cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n", sep = "")
}

safe_num <- function(x) suppressWarnings(as.numeric(x))
safe_int <- function(x) suppressWarnings(as.integer(x))

safe_write <- function(x, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  if (is.null(x)) x <- data.table(note = "NULL_object")
  if (is.data.frame(x) && ncol(x) == 0L) x <- data.table(note = "empty_table")
  data.table::fwrite(x, path, sep = "\t", quote = FALSE, na = "")
}

safe_read_table <- function(path, nrows = Inf) {
  if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
    data.table::fread(path, sep = ",", nrows = nrows, showProgress = FALSE, fill = TRUE)
  } else {
    data.table::fread(path, sep = "\t", nrows = nrows, showProgress = FALSE, fill = TRUE)
  }
}

first_existing_file <- function(x) {
  hit <- x[file.exists(x)]
  if (length(hit) == 0L) return(NA_character_)
  hit[1]
}

first_existing_bfile <- function(prefix_candidates) {
  for (prefix in prefix_candidates) {
    if (all(file.exists(paste0(prefix, c(".bed", ".bim", ".fam"))))) {
      return(normalizePath(prefix, winslash = "/", mustWork = FALSE))
    }
  }
  NA_character_
}

std_chr <- function(x) {
  x <- as.character(x)
  x <- gsub("^chr", "", x, ignore.case = TRUE)
  x <- gsub("^ch", "", x, ignore.case = TRUE)
  x[x %in% c("23", "X")] <- "X"
  x[x %in% c("24", "Y")] <- "Y"
  x[x %in% c("25", "MT", "M")] <- "MT"
  x
}

safe_utf8 <- function(x) {
  x <- as.character(x)
  y <- suppressWarnings(iconv(x, from = "", to = "UTF-8", sub = ""))
  y[is.na(y)] <- ""
  y
}

clean_text <- function(x) {
  x <- safe_utf8(x)
  x <- gsub("^\\ufeff", "", x)
  x <- gsub('^"|"$', "", x)
  trimws(x)
}

norm_name <- function(x) {
  x <- clean_text(x)
  x <- gsub('"', "", x, fixed = TRUE)
  x <- trimws(x)
  gsub("[^a-z0-9]", "", tolower(x))
}

is_text_annotation_file <- function(path) {
  !is.na(path) && grepl(TEXT_ANNOTATION_REGEX, path, ignore.case = TRUE) &&
    !grepl(EXCLUDE_ANNOTATION_PATH_REGEX, path, ignore.case = TRUE)
}

infer_sep_from_path <- function(path) {
  if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) "," else "\\t"
}

clean_rsid <- function(x) {
  x <- clean_text(x)
  x[x %in% c("", ".", "---", "--", "NA", "N/A", "na", "null", "NULL")] <- NA_character_
  x <- gsub(";", ",", x, fixed = TRUE)
  out <- vapply(strsplit(x, ",", fixed = TRUE), function(z) {
    z <- trimws(z)
    z <- z[grepl("^rs[0-9]+$", z, ignore.case = TRUE)]
    if (length(z) == 0L) return(NA_character_)
    paste0("rs", gsub("^rs", "", z[1], ignore.case = TRUE))
  }, character(1))
  out
}

clean_gene <- function(x) {
  x <- clean_text(x)
  x[x %in% c("", ".", "---", "--", "NA", "N/A", "na", "null", "NULL")] <- NA_character_
  x <- gsub(";", ",", x, fixed = TRUE)
  x <- vapply(strsplit(x, "///", fixed = TRUE), function(z) z[1], character(1))
  x <- vapply(strsplit(x, "//", fixed = TRUE), function(z) z[1], character(1))
  x <- trimws(x)
  x[x == ""] <- NA_character_
  x
}

normalize_alleles <- function(x) {
  x <- toupper(as.character(x))
  x[!(x %in% c("A", "C", "G", "T"))] <- NA_character_
  x
}

allele_compatible <- function(a1, a2, db_alleles) {
  a1 <- normalize_alleles(a1)
  a2 <- normalize_alleles(a2)
  db_alleles <- toupper(as.character(db_alleles))
  if (is.na(a1) | is.na(a2) | is.na(db_alleles) | db_alleles == "") return(NA)
  observed <- sort(unique(c(a1, a2)))
  db <- sort(unique(unlist(strsplit(gsub("/", ",", db_alleles), ",", fixed = TRUE))))
  db <- db[db %in% c("A", "C", "G", "T")]
  if (length(db) == 0L) return(NA)
  all(observed %in% db)
}

format_p <- function(p) {
  ifelse(is.na(p), "", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

format_p_sci <- function(p) {
  ifelse(is.na(p), "", formatC(p, format = "e", digits = 3))
}

ratio_to_num <- function(x) {
  x <- as.character(x)
  out <- rep(NA_real_, length(x))
  is_ratio <- grepl("/", x, fixed = TRUE)
  if (any(is_ratio)) {
    parts <- strsplit(x[is_ratio], "/", fixed = TRUE)
    out[is_ratio] <- vapply(parts, function(z) {
      if (length(z) != 2L) return(NA_real_)
      as.numeric(z[1]) / as.numeric(z[2])
    }, numeric(1))
  }
  out[!is_ratio] <- safe_num(x[!is_ratio])
  out
}

make_unique_sheet_name <- function(existing, proposed) {
  proposed <- substr(gsub("[^A-Za-z0-9_]+", "_", proposed), 1, 31)
  if (!(tolower(proposed) %in% tolower(existing))) return(proposed)
  base <- substr(proposed, 1, 27)
  i <- 1L
  repeat {
    candidate <- substr(paste0(base, "_", i), 1, 31)
    if (!(tolower(candidate) %in% tolower(existing))) return(candidate)
    i <- i + 1L
  }
}

install_bioc_if_needed <- function(pkgs) {
  missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0L && isTRUE(AUTO_INSTALL_MISSING_PACKAGES)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
    BiocManager::install(missing_pkgs, ask = FALSE, update = FALSE)
  }
  missing_after <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  invisible(missing_after)
}


###############################################################################
# Module 03. Input check and load 62-SNP / 5-SNP tables
###############################################################################

logmsg("Module 03. Input check and load SNP tables")

WEIGHTED_62SNP_FILE <- first_existing_file(WEIGHTED_62SNP_FILE_CANDIDATES)
COMPACT_5SNP_FILE <- first_existing_file(COMPACT_5SNP_FILE_CANDIDATES)
GWAS_SUMMARY_FILE <- first_existing_file(GWAS_SUMMARY_FILE_CANDIDATES)
SCORE_SUMMARY_FILE <- first_existing_file(SCORE_SUMMARY_FILE_CANDIDATES)
BFILE_PREFIX <- first_existing_bfile(BFILE_PREFIX_CANDIDATES)

input_file_check <- data.table(
  item = c("PROJECT_ROOT_DIR", "UPSTREAM_ROOT_DIR", "WEIGHTED_62SNP_FILE", "COMPACT_5SNP_FILE", "GWAS_SUMMARY_FILE", "SCORE_SUMMARY_FILE", "BFILE_PREFIX"),
  path = c(PROJECT_ROOT_DIR, UPSTREAM_ROOT_DIR, WEIGHTED_62SNP_FILE, COMPACT_5SNP_FILE, GWAS_SUMMARY_FILE, SCORE_SUMMARY_FILE, BFILE_PREFIX),
  exists = c(
    dir.exists(PROJECT_ROOT_DIR),
    dir.exists(UPSTREAM_ROOT_DIR),
    !is.na(WEIGHTED_62SNP_FILE) && file.exists(WEIGHTED_62SNP_FILE),
    !is.na(COMPACT_5SNP_FILE) && file.exists(COMPACT_5SNP_FILE),
    !is.na(GWAS_SUMMARY_FILE) && file.exists(GWAS_SUMMARY_FILE),
    !is.na(SCORE_SUMMARY_FILE) && file.exists(SCORE_SUMMARY_FILE),
    !is.na(BFILE_PREFIX) && all(file.exists(paste0(BFILE_PREFIX, c(".bed", ".bim", ".fam"))))
  )
)
safe_write(input_file_check, file.path(DIR_00_INPUT, "01_input_file_check.tsv"))

if (is.na(WEIGHTED_62SNP_FILE) || !file.exists(WEIGHTED_62SNP_FILE)) {
  stop("62-SNP weighted GRS file not found. Check UPSTREAM_ROOT_DIR and WEIGHTED_62SNP_FILE_CANDIDATES.")
}
if (is.na(COMPACT_5SNP_FILE) || !file.exists(COMPACT_5SNP_FILE)) {
  stop("5-SNP compact score file not found. Check UPSTREAM_ROOT_DIR and COMPACT_5SNP_FILE_CANDIDATES.")
}

weights62 <- safe_read_table(WEIGHTED_62SNP_FILE)
weights5 <- safe_read_table(COMPACT_5SNP_FILE)

# Standardize column names needed for annotation.
standardize_weight_table <- function(x, set_name) {
  x <- as.data.table(x)
  names(x) <- trimws(names(x))

  if (!"SNP" %in% names(x)) {
    snp_col <- names(x)[grepl("^snp$|marker|probe", names(x), ignore.case = TRUE)][1]
    if (!is.na(snp_col)) setnames(x, snp_col, "SNP")
  }
  if (!"CHR" %in% names(x)) {
    chr_col <- names(x)[grepl("^chr$|chrom", names(x), ignore.case = TRUE)][1]
    if (!is.na(chr_col)) setnames(x, chr_col, "CHR")
  }
  if (!"BP" %in% names(x)) {
    bp_col <- names(x)[grepl("^bp$|position|pos", names(x), ignore.case = TRUE)][1]
    if (!is.na(bp_col)) setnames(x, bp_col, "BP")
  }
  if (!"EFFECT_ALLELE" %in% names(x)) {
    ea_col <- intersect(c("EFFECT_ALLELE", "A1_GWAS", "A1", "effect_allele", "Allele"), names(x))[1]
    if (!is.na(ea_col)) setnames(x, ea_col, "EFFECT_ALLELE")
  }

  if (!"SNP" %in% names(x)) stop("Input weight table has no SNP column.")
  x[, SNP := as.character(SNP)]
  if ("CHR" %in% names(x)) x[, CHR := std_chr(CHR)] else x[, CHR := NA_character_]
  if ("BP" %in% names(x)) x[, BP := safe_int(BP)] else x[, BP := NA_integer_]
  if ("P" %in% names(x)) x[, P := safe_num(P)] else x[, P := NA_real_]
  if ("OR" %in% names(x)) x[, OR := safe_num(OR)] else x[, OR := NA_real_]
  if ("BETA" %in% names(x)) x[, BETA := safe_num(BETA)] else x[, BETA := NA_real_]
  if ("WEIGHT" %in% names(x)) x[, WEIGHT := safe_num(WEIGHT)] else x[, WEIGHT := BETA]
  if ("EFFECT_ALLELE" %in% names(x)) x[, EFFECT_ALLELE := normalize_alleles(EFFECT_ALLELE)] else x[, EFFECT_ALLELE := NA_character_]
  if (!"A1_BIM" %in% names(x)) x[, A1_BIM := NA_character_] else x[, A1_BIM := normalize_alleles(A1_BIM)]
  if (!"A2_BIM" %in% names(x)) x[, A2_BIM := NA_character_] else x[, A2_BIM := normalize_alleles(A2_BIM)]
  x[, GRS_SET := set_name]
  x[]
}

weights62 <- standardize_weight_table(weights62, "62SNP_weighted_GRS")
weights5 <- standardize_weight_table(weights5, "5SNP_risk_allele_score")

# Add BIM metadata if available.
bim_dt <- data.table()
if (!is.na(BFILE_PREFIX) && file.exists(paste0(BFILE_PREFIX, ".bim"))) {
  bim_dt <- fread(paste0(BFILE_PREFIX, ".bim"), header = FALSE, showProgress = FALSE)
  setnames(bim_dt, c("CHR_BIM", "SNP", "CM_BIM", "BP_BIM", "A1_BIM_BFILE", "A2_BIM_BFILE"))
  bim_dt[, SNP := as.character(SNP)]
  bim_dt[, CHR_BIM := std_chr(CHR_BIM)]
  bim_dt[, BP_BIM := safe_int(BP_BIM)]
  bim_dt[, A1_BIM_BFILE := normalize_alleles(A1_BIM_BFILE)]
  bim_dt[, A2_BIM_BFILE := normalize_alleles(A2_BIM_BFILE)]
  bim_small <- unique(bim_dt[, .(SNP, CHR_BIM, BP_BIM, A1_BIM_BFILE, A2_BIM_BFILE)])

  fill_from_bim <- function(x) {
    y <- merge(x, bim_small, by = "SNP", all.x = TRUE, sort = FALSE)
    y[is.na(CHR) | CHR == "" | CHR == "0", CHR := CHR_BIM]
    y[is.na(BP) | BP <= 0, BP := BP_BIM]
    y[is.na(A1_BIM) | A1_BIM == "", A1_BIM := A1_BIM_BFILE]
    y[is.na(A2_BIM) | A2_BIM == "", A2_BIM := A2_BIM_BFILE]
    y[, c("CHR_BIM", "BP_BIM", "A1_BIM_BFILE", "A2_BIM_BFILE") := NULL]
    y[]
  }

  weights62 <- fill_from_bim(weights62)
  weights5 <- fill_from_bim(weights5)
}

setorder(weights62, P)
setorder(weights5, P)

safe_write(weights62, file.path(DIR_00_INPUT, "02_loaded_62SNP_weighted_GRS.tsv"))
safe_write(weights5, file.path(DIR_00_INPUT, "03_loaded_5SNP_risk_score.tsv"))

run_settings <- data.table(
  setting = c(
    "RUN_DATE", "RUN_TIMESTAMP", "GENOME_BUILD", "UCSC_GENOME_BUILD",
    "RUN_GO_BP_ENRICHMENT", "RUN_REACTOME_ENRICHMENT", "RUN_ENRICHR_ENRICHMENT",
    "MAX_DISTANCE_FOR_PATHWAY_BP", "N_62SNP", "N_5SNP",
    "WEIGHTED_62SNP_FILE", "COMPACT_5SNP_FILE", "BFILE_PREFIX"
  ),
  value = c(
    RUN_DATE, RUN_TIMESTAMP, GENOME_BUILD, UCSC_GENOME_BUILD,
    as.character(RUN_GO_BP_ENRICHMENT), as.character(RUN_REACTOME_ENRICHMENT), as.character(RUN_ENRICHR_ENRICHMENT),
    as.character(MAX_DISTANCE_FOR_PATHWAY_BP), as.character(nrow(weights62)), as.character(nrow(weights5)),
    WEIGHTED_62SNP_FILE, COMPACT_5SNP_FILE, BFILE_PREFIX
  )
)
safe_write(run_settings, file.path(OUTPUT_ROOT_DIR, "00_run_settings.tsv"))


###############################################################################
# Module 04. Local Affymetrix/KoGES SNP_A -> rsID/gene annotation
###############################################################################

logmsg("Module 04. Local Affymetrix/KoGES SNP_A annotation")

target_snps <- unique(weights62$SNP)

affy_candidate_files <- AFFYMETRIX_ANNOTATION_FILE_CANDIDATES[file.exists(AFFYMETRIX_ANNOTATION_FILE_CANDIDATES)]

search_dirs_existing <- LOCAL_ANNOTATION_SEARCH_DIRS[dir.exists(LOCAL_ANNOTATION_SEARCH_DIRS)]
found_files <- character()
if (length(search_dirs_existing) > 0L) {
  for (dd in search_dirs_existing) {
    ff <- list.files(dd, recursive = TRUE, full.names = TRUE)
    ff <- ff[grepl(TEXT_ANNOTATION_REGEX, ff, ignore.case = TRUE)]
    ff <- ff[!grepl(EXCLUDE_ANNOTATION_PATH_REGEX, ff, ignore.case = TRUE)]
    ff <- ff[grepl(AUTO_DISCOVERY_NAME_REGEX, basename(ff), ignore.case = TRUE)]
    found_files <- c(found_files, ff)
  }
}
affy_candidate_files <- unique(c(affy_candidate_files, found_files))
affy_candidate_files <- affy_candidate_files[vapply(affy_candidate_files, is_text_annotation_file, logical(1))]

read_possible_affy_annotation <- function(path, target_snps) {
  status <- data.table(
    file = path,
    readable = FALSE,
    header_line = NA_integer_,
    id_col = NA_character_,
    rsid_col = NA_character_,
    gene_col = NA_character_,
    chr_col = NA_character_,
    bp_col = NA_character_,
    function_col = NA_character_,
    matched_target_n = 0L,
    valid_rsid_n = 0L,
    valid_gene_n = 0L,
    reason = NA_character_
  )
  empty <- list(mapping = data.table(), status = status)

  if (is.na(path) || !file.exists(path)) {
    status[, reason := "file_not_found"]
    return(list(mapping = data.table(), status = status))
  }

  if (!is_text_annotation_file(path)) {
    status[, reason := "skipped_unsupported_or_binary_file_extension"]
    return(list(mapping = data.table(), status = status))
  }

  file_sep <- infer_sep_from_path(path)

  header_line <- NA_integer_
  lines <- character()
  read_status <- tryCatch({
    con <- if (grepl("\\.gz$", path, ignore.case = TRUE)) gzfile(path, open = "rt", encoding = "UTF-8") else file(path, open = "rt", encoding = "UTF-8")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con, n = 5000, warn = FALSE, encoding = "UTF-8")
    TRUE
  }, error = function(e) {
    status[, reason := paste0("could_not_read_text_lines: ", conditionMessage(e))]
    FALSE
  })

  if (!isTRUE(read_status)) {
    return(list(mapping = data.table(), status = status))
  }

  if (length(lines) > 0L) {
    for (i in seq_along(lines)) {
      line_i <- clean_text(lines[i])
      line_no_comment <- sub("^#+", "", line_i)
      if (grepl("Probe Set ID", line_no_comment, fixed = TRUE) ||
          grepl("dbSNP RS ID", line_no_comment, fixed = TRUE) ||
          grepl("probeset", line_no_comment, ignore.case = TRUE)) {
        header_line <- i
        break
      }
    }
  }

  dt0 <- data.table()
  if (!is.na(header_line)) {
    try({
      dt0 <- fread(path, skip = header_line - 1L, sep = file_sep, quote = '"', nrows = 0, showProgress = FALSE, fill = TRUE)
    }, silent = TRUE)
  }
  if (ncol(dt0) == 0L) {
    try({
      if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
        dt0 <- fread(path, sep = ",", quote = '"', nrows = 0, showProgress = FALSE, fill = TRUE)
      } else {
        dt0 <- fread(path, sep = "\t", quote = '"', nrows = 0, showProgress = FALSE, fill = TRUE)
      }
    }, silent = TRUE)
  }
  if (ncol(dt0) == 0L) {
    status[, reason := "could_not_read_header"]
    return(list(mapping = data.table(), status = status))
  }

  nms <- clean_text(names(dt0))
  nms_norm <- norm_name(nms)

  find_col <- function(candidates_norm) {
    idx <- match(candidates_norm, nms_norm)
    idx <- idx[!is.na(idx)]
    if (length(idx) == 0L) return(NA_character_)
    nms[idx[1]]
  }

  possible_id_cols <- c(
    find_col(c("probesetid", "probeid", "snp", "snpid", "markername", "id", "affysnpid")),
    nms[grepl("probe.*set.*id|snp.*id|marker|affy.*snp|^snp$|^id$", nms, ignore.case = TRUE)]
  )
  possible_id_cols <- unique(possible_id_cols[!is.na(possible_id_cols)])

  rsid_col <- find_col(c("dbsnprsid", "dbsnprs", "dbsnp", "rsid", "rs", "refsnp", "refsnpid"))
  if (is.na(rsid_col)) {
    tmp <- nms[grepl("dbsnp|rsid|ref.*snp|rs id|^rs$", nms, ignore.case = TRUE)]
    if (length(tmp) > 0L) rsid_col <- tmp[1]
  }

  gene_col <- find_col(c("associatedgene", "genesymbol", "gene", "genes", "nearestgene", "symbol"))
  if (is.na(gene_col)) {
    tmp <- nms[grepl("associated.*gene|gene.*symbol|gene|symbol", nms, ignore.case = TRUE)]
    if (length(tmp) > 0L) gene_col <- tmp[1]
  }

  chr_col <- find_col(c("chromosome", "chr"))
  if (is.na(chr_col)) {
    tmp <- nms[grepl("^chr$|chromosome", nms, ignore.case = TRUE)]
    if (length(tmp) > 0L) chr_col <- tmp[1]
  }

  bp_col <- find_col(c("physicalposition", "position", "bp", "basepairposition"))
  if (is.na(bp_col)) {
    tmp <- nms[grepl("physical.*position|base.*pair|position|^bp$", nms, ignore.case = TRUE)]
    if (length(tmp) > 0L) bp_col <- tmp[1]
  }

  function_col <- find_col(c("functionalclass", "function", "variantfunction", "location", "class"))
  if (is.na(function_col)) {
    tmp <- nms[grepl("functional.*class|function|variant.*function|location|class", nms, ignore.case = TRUE)]
    if (length(tmp) > 0L) function_col <- tmp[1]
  }

  if (length(possible_id_cols) == 0L) {
    status[, readable := TRUE]
    status[, header_line := header_line]
    status[, reason := paste0("no_id_column; columns=", paste(head(nms, 20), collapse = ","))]
    return(list(mapping = data.table(), status = status))
  }

  cols_to_read <- unique(c(possible_id_cols, rsid_col, gene_col, chr_col, bp_col, function_col))
  cols_to_read <- cols_to_read[!is.na(cols_to_read) & cols_to_read != ""]

  dt <- data.table()
  if (!is.na(header_line)) {
    try({
      dt <- fread(path, skip = header_line - 1L, sep = file_sep, quote = '"', select = cols_to_read, data.table = TRUE, showProgress = TRUE, fill = TRUE)
    }, silent = TRUE)
  }
  if (nrow(dt) == 0L) {
    try({
      if (grepl("\\.csv(\\.gz)?$", path, ignore.case = TRUE)) {
        dt <- fread(path, sep = ",", quote = '"', select = cols_to_read, data.table = TRUE, showProgress = TRUE, fill = TRUE)
      } else {
        dt <- fread(path, sep = "\t", quote = '"', select = cols_to_read, data.table = TRUE, showProgress = TRUE, fill = TRUE)
      }
    }, silent = TRUE)
  }

  if (nrow(dt) == 0L || ncol(dt) == 0L) {
    status[, readable := TRUE]
    status[, header_line := header_line]
    status[, reason := "could_not_read_selected_columns"]
    return(list(mapping = data.table(), status = status))
  }

  setnames(dt, names(dt), clean_text(names(dt)))

  best_id_col <- NA_character_
  best_match_n <- -1L
  for (cc in possible_id_cols) {
    if (!(cc %in% names(dt))) next
    vals <- clean_text(dt[[cc]])
    match_n <- sum(vals %in% target_snps, na.rm = TRUE)
    if (match_n > best_match_n) {
      best_match_n <- match_n
      best_id_col <- cc
    }
  }

  if (is.na(best_id_col) || best_match_n <= 0L) {
    status[, readable := TRUE]
    status[, header_line := header_line]
    status[, id_col := ifelse(is.na(best_id_col), "", best_id_col)]
    status[, rsid_col := ifelse(is.na(rsid_col), "", rsid_col)]
    status[, gene_col := ifelse(is.na(gene_col), "", gene_col)]
    status[, chr_col := ifelse(is.na(chr_col), "", chr_col)]
    status[, bp_col := ifelse(is.na(bp_col), "", bp_col)]
    status[, function_col := ifelse(is.na(function_col), "", function_col)]
    status[, reason := "id_column_found_but_no_target_SNP_match"]
    return(list(mapping = data.table(), status = status))
  }

  map <- data.table(SNP = clean_text(dt[[best_id_col]]))
  if (!is.na(rsid_col) && rsid_col %in% names(dt)) map[, rsID_local_affy := clean_rsid(dt[[rsid_col]])] else map[, rsID_local_affy := NA_character_]
  if (!is.na(gene_col) && gene_col %in% names(dt)) map[, gene_local_affy := clean_gene(dt[[gene_col]])] else map[, gene_local_affy := NA_character_]
  if (!is.na(chr_col) && chr_col %in% names(dt)) map[, CHR_local_affy := std_chr(clean_text(dt[[chr_col]]))] else map[, CHR_local_affy := NA_character_]
  if (!is.na(bp_col) && bp_col %in% names(dt)) map[, BP_local_affy := safe_int(clean_text(dt[[bp_col]]))] else map[, BP_local_affy := NA_integer_]
  if (!is.na(function_col) && function_col %in% names(dt)) map[, function_local_affy := clean_text(dt[[function_col]])] else map[, function_local_affy := NA_character_]

  map <- map[SNP %in% target_snps]
  map <- unique(map[!is.na(SNP) & SNP != ""])
  if (nrow(map) > 0L) {
    map[, rsid_score := !is.na(rsID_local_affy) & rsID_local_affy != ""]
    map[, gene_score := !is.na(gene_local_affy) & gene_local_affy != ""]
    setorder(map, SNP, -rsid_score, -gene_score)
    map <- map[, .SD[1], by = SNP]
    map[, c("rsid_score", "gene_score") := NULL]
    map[, local_affy_source_file := path]
  }

  status <- data.table(
    file = path,
    readable = TRUE,
    header_line = header_line,
    id_col = best_id_col,
    rsid_col = ifelse(is.na(rsid_col), "", rsid_col),
    gene_col = ifelse(is.na(gene_col), "", gene_col),
    chr_col = ifelse(is.na(chr_col), "", chr_col),
    bp_col = ifelse(is.na(bp_col), "", bp_col),
    function_col = ifelse(is.na(function_col), "", function_col),
    matched_target_n = nrow(map),
    valid_rsid_n = sum(!is.na(map$rsID_local_affy) & map$rsID_local_affy != ""),
    valid_gene_n = sum(!is.na(map$gene_local_affy) & map$gene_local_affy != ""),
    reason = "parsed"
  )

  list(mapping = map, status = status)
}

candidate_scan <- data.table()
local_annotation <- data.table()
local_annotation_file_used <- NA_character_

if (length(affy_candidate_files) > 0L) {
  for (ff in affy_candidate_files) {
    logmsg("Scanning annotation candidate: ", ff)
    res <- tryCatch(
      read_possible_affy_annotation(ff, target_snps),
      error = function(e) {
        list(
          mapping = data.table(),
          status = data.table(
            file = ff, readable = FALSE, header_line = NA_integer_,
            id_col = NA_character_, rsid_col = NA_character_, gene_col = NA_character_,
            chr_col = NA_character_, bp_col = NA_character_, function_col = NA_character_,
            matched_target_n = 0L, valid_rsid_n = 0L, valid_gene_n = 0L,
            reason = paste0("scan_error: ", conditionMessage(e))
          )
        )
      }
    )
    candidate_scan <- rbind(candidate_scan, res$status, use.names = TRUE, fill = TRUE)
    if (nrow(res$mapping) > 0L) {
      if (nrow(local_annotation) == 0L ||
          sum(!is.na(res$mapping$rsID_local_affy)) > sum(!is.na(local_annotation$rsID_local_affy))) {
        local_annotation <- res$mapping
        local_annotation_file_used <- ff
      }
      if (sum(!is.na(res$mapping$rsID_local_affy) & res$mapping$rsID_local_affy != "") == length(target_snps)) {
        break
      }
    }
  }
} else {
  candidate_scan <- data.table(note = "No candidate annotation files found by path/name search.")
}

safe_write(candidate_scan, file.path(DIR_01_ANNOT, "02_local_annotation_candidates.tsv"))

if (nrow(local_annotation) > 0L) {
  safe_write(local_annotation, file.path(DIR_01_ANNOT, "03_local_affymetrix_mapping_62SNP.tsv"))
} else {
  safe_write(data.table(note = "No usable local Affymetrix/KoGES annotation file was found."), file.path(DIR_01_ANNOT, "03_local_affymetrix_mapping_62SNP.tsv"))
}


###############################################################################
# Module 05. Position-based dbSNP155 GRCh37 rsID mapping
###############################################################################

logmsg("Module 05. Position-based dbSNP155 GRCh37 rsID mapping")

position_targets <- unique(weights62[, .(SNP, CHR, BP, A1_BIM, A2_BIM)])
position_targets[, valid_autosomal_position := CHR %in% as.character(1:22) & !is.na(BP) & BP > 0]

bioc_dbsnp_packages <- c(
  "GenomicRanges", "IRanges", "GenomeInfoDb", "BSgenome", "SNPlocs.Hsapiens.dbSNP155.GRCh37"
)
missing_dbsnp_after <- install_bioc_if_needed(bioc_dbsnp_packages)

dbsnp_status <- data.table(
  dbsnp_package = "SNPlocs.Hsapiens.dbSNP155.GRCh37",
  attempted = TRUE,
  success = FALSE,
  missing_packages = paste(missing_dbsnp_after, collapse = ";"),
  message = NA_character_
)

position_rsid <- position_targets[, .(
  SNP, CHR, BP,
  rsID_dbSNP = NA_character_,
  n_rsids_at_position = NA_integer_,
  any_allele_compatible_dbSNP = NA,
  dbSNP_alleles = NA_character_
)]

if (length(missing_dbsnp_after) == 0L && nrow(position_targets[valid_autosomal_position == TRUE]) > 0L) {
  tryCatch({
    suppressPackageStartupMessages({
      library(GenomicRanges)
      library(IRanges)
      library(GenomeInfoDb)
      library(BSgenome)
      library(SNPlocs.Hsapiens.dbSNP155.GRCh37)
    })

    snpdb <- SNPlocs.Hsapiens.dbSNP155.GRCh37
    pos <- position_targets[valid_autosomal_position == TRUE]

    snp_hits <- NULL
    seq_prefix_used <- NA_character_
    for (seq_prefix in c("ch", "chr", "")) {
      target_gr <- GenomicRanges::GRanges(
        seqnames = paste0(seq_prefix, pos$CHR),
        ranges = IRanges::IRanges(start = pos$BP, width = 1),
        SNP = pos$SNP,
        A1_BIM = pos$A1_BIM,
        A2_BIM = pos$A2_BIM
      )
      snp_hits_try <- try(BSgenome::snpsByOverlaps(snpdb, target_gr), silent = TRUE)
      if (!inherits(snp_hits_try, "try-error") && length(snp_hits_try) > 0L) {
        snp_hits <- snp_hits_try
        seq_prefix_used <- seq_prefix
        break
      }
    }

    if (!is.null(snp_hits) && length(snp_hits) > 0L) {
      hit_dt <- as.data.table(snp_hits)
      hit_dt[, CHR := std_chr(as.character(seqnames))]
      hit_dt[, BP := safe_int(start)]

      rs_col <- intersect(c("RefSNP_id", "refSNP_id", "rsid", "RSID", "RefSNP"), names(hit_dt))[1]
      allele_col <- intersect(c("alleles_as_ambig", "alleles"), names(hit_dt))[1]
      if (is.na(rs_col)) rs_col <- names(hit_dt)[grepl("RefSNP|rs", names(hit_dt), ignore.case = TRUE)][1]
      if (is.na(rs_col)) stop("Could not identify rsID column from SNPlocs output.")

      if (!is.na(allele_col)) hit_dt[, dbSNP_alleles := as.character(get(allele_col))] else hit_dt[, dbSNP_alleles := NA_character_]
      hit_dt[, rsID_dbSNP := paste0("rs", gsub("^rs", "", as.character(get(rs_col))))]

      pos_key <- pos[, .(SNP, CHR, BP, A1_BIM, A2_BIM)]
      long_dt <- merge(pos_key, hit_dt[, .(CHR, BP, rsID_dbSNP, dbSNP_alleles)], by = c("CHR", "BP"), all.x = TRUE, allow.cartesian = TRUE, sort = FALSE)
      long_dt[, allele_compatible_dbSNP := mapply(allele_compatible, A1_BIM, A2_BIM, dbSNP_alleles)]
      safe_write(long_dt, file.path(DIR_01_ANNOT, "04a_dbsnp155_GRCh37_mapping_62SNP_long.tsv"))

      position_rsid_new <- long_dt[, .(
        rsID_dbSNP = paste(sort(unique(rsID_dbSNP[!is.na(rsID_dbSNP) & rsID_dbSNP != ""])), collapse = ";"),
        n_rsids_at_position = uniqueN(rsID_dbSNP[!is.na(rsID_dbSNP) & rsID_dbSNP != ""]),
        any_allele_compatible_dbSNP = ifelse(all(is.na(allele_compatible_dbSNP)), NA, any(allele_compatible_dbSNP == TRUE, na.rm = TRUE)),
        dbSNP_alleles = paste(sort(unique(dbSNP_alleles[!is.na(dbSNP_alleles) & dbSNP_alleles != ""])), collapse = ";")
      ), by = .(SNP, CHR, BP)]
      position_rsid_new[rsID_dbSNP == "", rsID_dbSNP := NA_character_]
      position_rsid_new[dbSNP_alleles == "", dbSNP_alleles := NA_character_]

      position_rsid <- merge(
        position_targets[, .(SNP, CHR, BP)],
        position_rsid_new,
        by = c("SNP", "CHR", "BP"),
        all.x = TRUE,
        sort = FALSE
      )
      dbsnp_status[, success := TRUE]
      dbsnp_status[, message := paste0("Completed; seq_prefix_used=", seq_prefix_used)]
    } else {
      dbsnp_status[, message := "No dbSNP hits returned for target positions"]
    }
  }, error = function(e) {
    dbsnp_status[, message := paste0("dbSNP mapping failed: ", conditionMessage(e))]
  })
} else {
  dbsnp_status[, message := "dbSNP mapping skipped because required Bioconductor packages are unavailable or no valid autosomal positions exist"]
}

safe_write(position_rsid, file.path(DIR_01_ANNOT, "04_dbsnp155_GRCh37_mapping_62SNP.tsv"))
safe_write(dbsnp_status, file.path(DIR_01_ANNOT, "04_dbsnp_mapping_status.tsv"))


###############################################################################
# Module 06. Gene context annotation: exonic/intronic/intergenic + distance
###############################################################################

logmsg("Module 06. GRCh37 gene context annotation")

bioc_gene_packages <- c(
  "GenomicRanges", "IRanges", "GenomeInfoDb", "GenomicFeatures", "AnnotationDbi",
  "TxDb.Hsapiens.UCSC.hg19.knownGene", "org.Hs.eg.db"
)
missing_gene_after <- install_bioc_if_needed(bioc_gene_packages)

gene_status <- data.table(
  gene_annotation_package = "TxDb.Hsapiens.UCSC.hg19.knownGene + org.Hs.eg.db",
  attempted = TRUE,
  success = FALSE,
  missing_packages = paste(missing_gene_after, collapse = ";"),
  message = NA_character_
)

gene_annotation <- position_targets[, .(
  SNP,
  CHR,
  BP,
  variant_location = NA_character_,
  overlapped_gene = NA_character_,
  overlapped_gene_entrez = NA_character_,
  nearest_gene = NA_character_,
  nearest_gene_entrez = NA_character_,
  distance_to_nearest_gene_bp = NA_integer_,
  gene_context_comment = NA_character_,
  gene_annotation_source = NA_character_
)]

if (length(missing_gene_after) == 0L && nrow(position_targets[valid_autosomal_position == TRUE]) > 0L) {
  tryCatch({
    suppressPackageStartupMessages({
      library(GenomicRanges)
      library(IRanges)
      library(GenomeInfoDb)
      library(GenomicFeatures)
      library(AnnotationDbi)
      library(TxDb.Hsapiens.UCSC.hg19.knownGene)
      library(org.Hs.eg.db)
    })

    txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene
    genes_gr <- GenomicFeatures::genes(txdb)
    GenomeInfoDb::seqlevelsStyle(genes_gr) <- "UCSC"
    genes_gr <- GenomeInfoDb::keepStandardChromosomes(genes_gr, pruning.mode = "coarse")
    genes_gr <- genes_gr[as.character(GenomicRanges::seqnames(genes_gr)) %in% paste0("chr", 1:22)]

    # Build exon GRanges with gene_id.
    exons_by_gene <- GenomicFeatures::exonsBy(txdb, by = "gene")
    exons_gr <- unlist(exons_by_gene, use.names = FALSE)
    exon_gene_id <- rep(names(exons_by_gene), lengths(exons_by_gene))
    exons_gr$gene_id <- exon_gene_id
    GenomeInfoDb::seqlevelsStyle(exons_gr) <- "UCSC"
    exons_gr <- GenomeInfoDb::keepStandardChromosomes(exons_gr, pruning.mode = "coarse")
    exons_gr <- exons_gr[as.character(GenomicRanges::seqnames(exons_gr)) %in% paste0("chr", 1:22)]

    pos <- position_targets[valid_autosomal_position == TRUE]
    target_gr <- GenomicRanges::GRanges(
      seqnames = paste0("chr", pos$CHR),
      ranges = IRanges::IRanges(start = pos$BP, width = 1),
      SNP = pos$SNP
    )

    # Nearest gene and distance.
    nearest_idx <- GenomicRanges::nearest(target_gr, genes_gr, ignore.strand = TRUE)
    distance_bp <- GenomicRanges::distance(target_gr, genes_gr[nearest_idx], ignore.strand = TRUE)
    nearest_entrez <- as.character(genes_gr$gene_id[nearest_idx])
    nearest_symbol <- AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys = nearest_entrez,
      column = "SYMBOL",
      keytype = "ENTREZID",
      multiVals = "first"
    )

    nearest_dt <- data.table(
      SNP = pos$SNP,
      nearest_gene = as.character(nearest_symbol),
      nearest_gene_entrez = nearest_entrez,
      distance_to_nearest_gene_bp = as.integer(distance_bp)
    )

    # Genic overlap.
    gene_hits <- GenomicRanges::findOverlaps(target_gr, genes_gr, ignore.strand = TRUE)
    gene_overlap_dt <- data.table(SNP = character(), overlapped_gene = character(), overlapped_gene_entrez = character())
    if (length(gene_hits) > 0L) {
      gdt <- data.table(
        query_index = S4Vectors::queryHits(gene_hits),
        subject_index = S4Vectors::subjectHits(gene_hits)
      )
      gdt[, SNP := pos$SNP[query_index]]
      gdt[, entrez := as.character(genes_gr$gene_id[subject_index])]
      gdt[, symbol := AnnotationDbi::mapIds(org.Hs.eg.db, keys = entrez, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")]
      gene_overlap_dt <- gdt[!is.na(symbol), .(
        overlapped_gene = paste(sort(unique(symbol)), collapse = ";"),
        overlapped_gene_entrez = paste(sort(unique(entrez)), collapse = ";")
      ), by = SNP]
    }

    # Exonic overlap.
    exon_hits <- GenomicRanges::findOverlaps(target_gr, exons_gr, ignore.strand = TRUE)
    exon_overlap_dt <- data.table(SNP = character(), exonic_gene = character(), exonic_gene_entrez = character())
    if (length(exon_hits) > 0L) {
      edt <- data.table(
        query_index = S4Vectors::queryHits(exon_hits),
        subject_index = S4Vectors::subjectHits(exon_hits)
      )
      edt[, SNP := pos$SNP[query_index]]
      edt[, entrez := as.character(exons_gr$gene_id[subject_index])]
      edt[, symbol := AnnotationDbi::mapIds(org.Hs.eg.db, keys = entrez, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")]
      exon_overlap_dt <- edt[!is.na(symbol), .(
        exonic_gene = paste(sort(unique(symbol)), collapse = ";"),
        exonic_gene_entrez = paste(sort(unique(entrez)), collapse = ";")
      ), by = SNP]
    }

    gene_tmp <- merge(pos[, .(SNP, CHR, BP)], nearest_dt, by = "SNP", all.x = TRUE, sort = FALSE)
    gene_tmp <- merge(gene_tmp, gene_overlap_dt, by = "SNP", all.x = TRUE, sort = FALSE)
    gene_tmp <- merge(gene_tmp, exon_overlap_dt, by = "SNP", all.x = TRUE, sort = FALSE)

    gene_tmp[, variant_location := fifelse(
      !is.na(exonic_gene) & exonic_gene != "",
      "exonic",
      fifelse(!is.na(overlapped_gene) & overlapped_gene != "", "intronic_or_genic_nonexonic", "intergenic")
    )]
    gene_tmp[variant_location == "exonic", overlapped_gene := exonic_gene]
    gene_tmp[variant_location == "exonic", overlapped_gene_entrez := exonic_gene_entrez]
    gene_tmp[, gene_context_comment := fifelse(
      variant_location == "exonic",
      paste0("exonic_overlap:", overlapped_gene),
      fifelse(variant_location == "intronic_or_genic_nonexonic", paste0("genic_nonexonic_overlap:", overlapped_gene), paste0("nearest_gene:", nearest_gene))
    )]
    gene_tmp[, gene_annotation_source := "TxDb.Hsapiens.UCSC.hg19.knownGene"]

    gene_annotation <- merge(
      gene_annotation[, .(SNP, CHR, BP)],
      gene_tmp[, .(SNP, variant_location, overlapped_gene, overlapped_gene_entrez, nearest_gene, nearest_gene_entrez, distance_to_nearest_gene_bp, gene_context_comment, gene_annotation_source)],
      by = "SNP",
      all.x = TRUE,
      sort = FALSE
    )

    gene_status[, success := TRUE]
    gene_status[, message := "Completed"]
  }, error = function(e) {
    gene_status[, message := paste0("Gene annotation failed: ", conditionMessage(e))]
  })
} else {
  gene_status[, message := "Gene annotation skipped because required Bioconductor packages are unavailable or no valid autosomal positions exist"]
}

safe_write(gene_annotation, file.path(DIR_01_ANNOT, "05_gene_context_GRCh37_62SNP.tsv"))
safe_write(gene_status, file.path(DIR_01_ANNOT, "05_gene_annotation_status.tsv"))


###############################################################################
# Module 07. Final annotated 62-SNP and 5-SNP tables
###############################################################################

logmsg("Module 07. Build final annotated 62-SNP and 5-SNP tables")

final_annotation_base <- unique(weights62[, .(SNP, CHR, BP, A1_BIM, A2_BIM)])

if (nrow(local_annotation) > 0L) {
  final_annotation_base <- merge(final_annotation_base, local_annotation, by = "SNP", all.x = TRUE, sort = FALSE)
} else {
  final_annotation_base[, rsID_local_affy := NA_character_]
  final_annotation_base[, gene_local_affy := NA_character_]
  final_annotation_base[, CHR_local_affy := NA_character_]
  final_annotation_base[, BP_local_affy := NA_integer_]
  final_annotation_base[, function_local_affy := NA_character_]
  final_annotation_base[, local_affy_source_file := NA_character_]
}

final_annotation_base <- merge(
  final_annotation_base,
  position_rsid[, .(SNP, rsID_dbSNP, n_rsids_at_position, any_allele_compatible_dbSNP, dbSNP_alleles)],
  by = "SNP", all.x = TRUE, sort = FALSE
)

final_annotation_base <- merge(
  final_annotation_base,
  gene_annotation[, .(SNP, variant_location, overlapped_gene, overlapped_gene_entrez, nearest_gene, nearest_gene_entrez, distance_to_nearest_gene_bp, gene_context_comment, gene_annotation_source)],
  by = "SNP", all.x = TRUE, sort = FALSE
)

final_annotation_base[, rsID_final := fifelse(
  !is.na(rsID_local_affy) & rsID_local_affy != "" & grepl("^rs", rsID_local_affy, ignore.case = TRUE),
  rsID_local_affy,
  fifelse(!is.na(rsID_dbSNP) & rsID_dbSNP != "", rsID_dbSNP, NA_character_)
)]

final_annotation_base[, annotation_gene_final := fifelse(
  !is.na(gene_local_affy) & gene_local_affy != "" & gene_local_affy != ".",
  gene_local_affy,
  fifelse(!is.na(overlapped_gene) & overlapped_gene != "", overlapped_gene, nearest_gene)
)]

final_annotation_base[, annotation_priority := fifelse(
  !is.na(rsID_local_affy) & rsID_local_affy != "" & grepl("^rs", rsID_local_affy, ignore.case = TRUE),
  "local_KoGES_or_Affymetrix_annotation",
  fifelse(!is.na(rsID_dbSNP) & rsID_dbSNP != "", "dbSNP155_GRCh37_position", "gene_only_no_rsID")
)]

final_annotation_base[, rsID_mapping_comment := fifelse(
  !is.na(n_rsids_at_position) & n_rsids_at_position > 1,
  "multiple_rsIDs_at_same_position_check_alleles",
  fifelse(!is.na(rsID_final) & rsID_final != "", "mapped", "unmapped_rsID")
)]

final_annotation_base[, allele_check_comment := fifelse(
  is.na(any_allele_compatible_dbSNP),
  "allele_not_checked_or_no_dbSNP_allele",
  fifelse(any_allele_compatible_dbSNP == TRUE, "BIM_alleles_compatible_with_dbSNP", "BIM_alleles_not_compatible_check_build_or_strand")
)]

final_annotation_base[, known_lung_COPD_gene_window := fifelse(
  !is.na(annotation_gene_final) & annotation_gene_final %in% KNOWN_LUNG_COPD_GENES,
  TRUE,
  FALSE
)]

make_final_table <- function(weight_dt, annotation_base) {
  out <- merge(weight_dt, annotation_base, by = c("SNP", "CHR", "BP", "A1_BIM", "A2_BIM"), all.x = TRUE, sort = FALSE)
  final_cols <- c(
    "GRS_SET", "SNP", "rsID_final", "CHR", "BP", "EFFECT_ALLELE", "A1_BIM", "A2_BIM",
    "OR", "BETA", "P", "WEIGHT",
    "variant_location", "overlapped_gene", "nearest_gene", "distance_to_nearest_gene_bp", "annotation_gene_final",
    "gene_context_comment", "rsID_local_affy", "rsID_dbSNP", "n_rsids_at_position", "dbSNP_alleles",
    "annotation_priority", "rsID_mapping_comment", "allele_check_comment", "function_local_affy",
    "local_affy_source_file", "gene_annotation_source", "known_lung_COPD_gene_window"
  )
  missing_cols <- setdiff(final_cols, names(out))
  for (cc in missing_cols) out[, (cc) := NA]
  out <- out[, ..final_cols]
  setorder(out, P, SNP)
  out[]
}

final62 <- make_final_table(weights62, final_annotation_base)
final5 <- make_final_table(weights5, final_annotation_base)

safe_write(final62, file.path(DIR_03_TABLES, "06_final_62SNP_weighted_GRS_annotated.tsv"))
safe_write(final5, file.path(DIR_03_TABLES, "07_final_5SNP_risk_allele_score_annotated.tsv"))

# Compact table versions for reporting after publication approval.
main5_reporting <- final5[, .(
  SNP_ID = SNP,
  rsID = rsID_final,
  Chromosome = CHR,
  Position_GRCh37 = BP,
  Effect_allele = EFFECT_ALLELE,
  Other_allele = fifelse(EFFECT_ALLELE == A1_BIM, A2_BIM, A1_BIM),
  OR = OR,
  Beta = BETA,
  P_value = P,
  Variant_location = variant_location,
  Overlapped_gene = overlapped_gene,
  Nearest_gene = nearest_gene,
  Distance_to_nearest_gene_bp = distance_to_nearest_gene_bp,
  Annotation_source = annotation_priority,
  Comment = rsID_mapping_comment
)]

supp62_reporting <- final62[, .(
  SNP_ID = SNP,
  rsID = rsID_final,
  Chromosome = CHR,
  Position_GRCh37 = BP,
  Effect_allele = EFFECT_ALLELE,
  Other_allele = fifelse(EFFECT_ALLELE == A1_BIM, A2_BIM, A1_BIM),
  OR = OR,
  Beta = BETA,
  P_value = P,
  Weight = WEIGHT,
  Variant_location = variant_location,
  Overlapped_gene = overlapped_gene,
  Nearest_gene = nearest_gene,
  Distance_to_nearest_gene_bp = distance_to_nearest_gene_bp,
  Gene_for_pathway = annotation_gene_final,
  Annotation_source = annotation_priority,
  Mapping_comment = rsID_mapping_comment,
  Allele_check = allele_check_comment
)]

safe_write(main5_reporting, file.path(DIR_03_TABLES, "Main_Table_5SNP_risk_allele_score_rsID_gene.tsv"))
safe_write(supp62_reporting, file.path(DIR_03_TABLES, "Supplementary_Table_62SNP_weighted_GRS_rsID_gene.tsv"))

annotation_diagnostics <- data.table(
  metric = c(
    "n_62SNP_rows", "n_5SNP_rows", "n_62SNP_with_rsID", "n_62SNP_with_gene", "n_62SNP_exonic", "n_62SNP_intronic_or_genic_nonexonic", "n_62SNP_intergenic",
    "n_5SNP_with_rsID", "n_5SNP_with_gene", "local_annotation_file_used", "gene_annotation_success", "dbsnp_mapping_success"
  ),
  value = c(
    nrow(final62), nrow(final5),
    sum(!is.na(final62$rsID_final) & final62$rsID_final != ""),
    sum(!is.na(final62$annotation_gene_final) & final62$annotation_gene_final != ""),
    sum(final62$variant_location == "exonic", na.rm = TRUE),
    sum(final62$variant_location == "intronic_or_genic_nonexonic", na.rm = TRUE),
    sum(final62$variant_location == "intergenic", na.rm = TRUE),
    sum(!is.na(final5$rsID_final) & final5$rsID_final != ""),
    sum(!is.na(final5$annotation_gene_final) & final5$annotation_gene_final != ""),
    ifelse(is.na(local_annotation_file_used), "", local_annotation_file_used),
    as.character(gene_status$success[1]),
    as.character(dbsnp_status$success[1])
  )
)
safe_write(annotation_diagnostics, file.path(DIR_01_ANNOT, "09_annotation_diagnostics.tsv"))


###############################################################################
# Module 08. External annotation input files: VEP / ANNOVAR / FUMA
###############################################################################

logmsg("Module 08. Write external annotation input files")

external_input_base <- final62[, .(
  SNP,
  rsID = rsID_final,
  CHR,
  BP,
  END = BP,
  EFFECT_ALLELE,
  A1_BIM,
  A2_BIM,
  P,
  OR,
  BETA
)]
external_input_base <- external_input_base[CHR %in% as.character(1:22) & !is.na(BP) & BP > 0]

# VEP input: uploaded allele information can be strand-sensitive. We preserve both
# BIM alleles and effect allele in extra columns. For simple VEP input, allele
# format is A1/A2.
vep_input <- external_input_base[, .(
  CHR,
  START = BP,
  END = BP,
  ALLELES = paste0(A1_BIM, "/", A2_BIM),
  STRAND = "+",
  ID = SNP,
  rsID,
  EFFECT_ALLELE,
  P,
  OR,
  BETA
)]
safe_write(vep_input, file.path(DIR_01_ANNOT, "VEP_input_62SNP_GRCh37.tsv"))

# ANNOVAR avinput: chr, start, end, ref, alt, comments. Ref/alt is unknown from
# PLINK BIM alone; A1/A2 are placed as allele1/allele2 fallback values. Review strand
# and allele before functional consequence interpretation.
annovar_input <- external_input_base[, .(
  CHR = paste0("chr", CHR),
  START = BP,
  END = BP,
  REF = A1_BIM,
  ALT = A2_BIM,
  COMMENTS = paste(SNP, rsID, EFFECT_ALLELE, P, OR, BETA, sep = ";")
)]
fwrite(annovar_input, file.path(DIR_01_ANNOT, "ANNOVAR_input_62SNP_GRCh37.avinput"), sep = "\t", quote = FALSE, col.names = FALSE, na = "")

# FUMA SNP2GENE minimum input.
fuma_input <- external_input_base[, .(
  SNP = fifelse(!is.na(rsID) & rsID != "", rsID, SNP),
  CHR,
  BP,
  P
)]
safe_write(fuma_input, file.path(DIR_01_ANNOT, "FUMA_SNP2GENE_input_62SNP.tsv"))


###############################################################################
# Module 09. Pathway gene list
###############################################################################

logmsg("Module 09. Build pathway gene list")

pathway_long <- final62[, .(
  SNP,
  rsID = rsID_final,
  CHR,
  BP,
  P,
  variant_location,
  overlapped_gene,
  nearest_gene,
  distance_to_nearest_gene_bp,
  annotation_gene_final,
  annotation_priority
)]

# Split semicolon-separated genes to one gene per row.
pathway_long[, gene_raw := annotation_gene_final]
pathway_long <- pathway_long[!is.na(gene_raw) & gene_raw != ""]
if (nrow(pathway_long) > 0L) {
  pathway_long <- pathway_long[, .(gene_symbol = unlist(strsplit(gene_raw, ";", fixed = TRUE))), by = .(
    SNP, rsID, CHR, BP, P, variant_location, overlapped_gene, nearest_gene, distance_to_nearest_gene_bp, annotation_priority
  )]
  pathway_long[, gene_symbol := trimws(gene_symbol)]
  pathway_long <- pathway_long[gene_symbol != ""]
  pathway_long <- pathway_long[is.infinite(MAX_DISTANCE_FOR_PATHWAY_BP) |
                                 is.na(distance_to_nearest_gene_bp) |
                                 distance_to_nearest_gene_bp <= MAX_DISTANCE_FOR_PATHWAY_BP |
                                 variant_location %in% c("exonic", "intronic_or_genic_nonexonic")]
}

pathway_gene_summary <- data.table()
if (nrow(pathway_long) > 0L) {
  pathway_gene_summary <- pathway_long[, .(
    n_SNPs = uniqueN(SNP),
    SNPs = paste(sort(unique(SNP)), collapse = ";"),
    rsIDs = paste(sort(unique(rsID[!is.na(rsID) & rsID != ""])), collapse = ";"),
    min_P = min(P, na.rm = TRUE),
    variant_locations = paste(sort(unique(variant_location[!is.na(variant_location)])), collapse = ";"),
    min_distance_to_gene_bp = suppressWarnings(min(distance_to_nearest_gene_bp, na.rm = TRUE)),
    max_distance_to_gene_bp = suppressWarnings(max(distance_to_nearest_gene_bp, na.rm = TRUE))
  ), by = gene_symbol]
  pathway_gene_summary[!is.finite(min_distance_to_gene_bp), min_distance_to_gene_bp := NA_real_]
  pathway_gene_summary[!is.finite(max_distance_to_gene_bp), max_distance_to_gene_bp := NA_real_]
  setorder(pathway_gene_summary, min_P, gene_symbol)
}

safe_write(pathway_long, file.path(DIR_02_PATHWAY, "08_pathway_gene_list_long_SNP_gene.tsv"))
safe_write(pathway_gene_summary, file.path(DIR_02_PATHWAY, "08_pathway_gene_list.tsv"))

pathway_genes <- unique(pathway_gene_summary$gene_symbol)
pathway_genes <- pathway_genes[!is.na(pathway_genes) & pathway_genes != ""]
writeLines(pathway_genes, con = file.path(DIR_02_PATHWAY, "08_pathway_gene_symbols.txt"), useBytes = TRUE)


###############################################################################
# Module 10. GO BP / Reactome / Enrichr enrichment
###############################################################################

logmsg("Module 10. Optional pathway enrichment")

run_status_enrichment <- data.table(
  analysis = character(), attempted = logical(), success = logical(), message = character()
)

go_bp_result <- data.table()
reactome_result <- data.table()
enrichr_result <- data.table()

# Common Entrez mapping.
entrez_map <- data.table()
if (length(pathway_genes) > 0L) {
  missing_org_after <- install_bioc_if_needed(c("AnnotationDbi", "org.Hs.eg.db"))
  if (length(missing_org_after) == 0L) {
    suppressPackageStartupMessages({
      library(AnnotationDbi)
      library(org.Hs.eg.db)
    })
    entrez_ids <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = pathway_genes, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")
    entrez_map <- data.table(gene_symbol = names(entrez_ids), ENTREZID = as.character(entrez_ids))
    entrez_map <- entrez_map[!is.na(ENTREZID) & ENTREZID != ""]
  }
}
safe_write(entrez_map, file.path(DIR_02_PATHWAY, "08_pathway_gene_symbol_to_entrez.tsv"))

# GO Biological Process.
if (isTRUE(RUN_GO_BP_ENRICHMENT) && nrow(entrez_map) > 0L) {
  missing_go_after <- install_bioc_if_needed(c("clusterProfiler", "org.Hs.eg.db"))
  if (length(missing_go_after) == 0L) {
    tryCatch({
      suppressPackageStartupMessages({
        library(clusterProfiler)
        library(org.Hs.eg.db)
      })
      ego <- clusterProfiler::enrichGO(
        gene = unique(entrez_map$ENTREZID),
        OrgDb = org.Hs.eg.db,
        keyType = "ENTREZID",
        ont = "BP",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        qvalueCutoff = 1,
        readable = TRUE
      )
      go_bp_result <- as.data.table(as.data.frame(ego))
      if (nrow(go_bp_result) > 0L) {
        if ("geneID" %in% names(go_bp_result)) setnames(go_bp_result, "geneID", "overlapped_genes")
        go_bp_result[, enrichment_source := "clusterProfiler_GO_BP"]
        go_bp_result[, GeneRatio_numeric := ratio_to_num(GeneRatio)]
      }
      run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "GO_BP", attempted = TRUE, success = TRUE, message = "Completed"))
    }, error = function(e) {
      run_status_enrichment <<- rbind(run_status_enrichment, data.table(analysis = "GO_BP", attempted = TRUE, success = FALSE, message = conditionMessage(e)))
    })
  } else {
    run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "GO_BP", attempted = TRUE, success = FALSE, message = paste("Missing packages:", paste(missing_go_after, collapse = ";"))))
  }
} else {
  run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "GO_BP", attempted = FALSE, success = FALSE, message = "Skipped or no Entrez genes"))
}

# Reactome.
if (isTRUE(RUN_REACTOME_ENRICHMENT) && nrow(entrez_map) > 0L) {
  missing_react_after <- install_bioc_if_needed(c("ReactomePA"))
  if (length(missing_react_after) == 0L) {
    tryCatch({
      suppressPackageStartupMessages({
        library(ReactomePA)
      })
      er <- ReactomePA::enrichPathway(
        gene = unique(entrez_map$ENTREZID),
        organism = "human",
        pvalueCutoff = 1,
        pAdjustMethod = "BH",
        qvalueCutoff = 1,
        readable = TRUE
      )
      reactome_result <- as.data.table(as.data.frame(er))
      if (nrow(reactome_result) > 0L) {
        if ("geneID" %in% names(reactome_result)) setnames(reactome_result, "geneID", "overlapped_genes")
        reactome_result[, enrichment_source := "ReactomePA"]
        reactome_result[, GeneRatio_numeric := ratio_to_num(GeneRatio)]
      }
      run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "Reactome", attempted = TRUE, success = TRUE, message = "Completed"))
    }, error = function(e) {
      run_status_enrichment <<- rbind(run_status_enrichment, data.table(analysis = "Reactome", attempted = TRUE, success = FALSE, message = conditionMessage(e)))
    })
  } else {
    run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "Reactome", attempted = TRUE, success = FALSE, message = paste("Missing packages:", paste(missing_react_after, collapse = ";"))))
  }
} else {
  run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "Reactome", attempted = FALSE, success = FALSE, message = "Skipped or no Entrez genes"))
}

# Enrichr. This is online/API-dependent.
if (isTRUE(RUN_ENRICHR_ENRICHMENT) && length(pathway_genes) > 0L) {
  install_cran_if_needed("enrichR")
  if (requireNamespace("enrichR", quietly = TRUE)) {
    tryCatch({
      dbs_try <- c("GO_Biological_Process_2025", "Reactome_2022")
      enrichr_raw <- enrichR::enrichr(pathway_genes, dbs_try)
      if (length(enrichr_raw) > 0L) {
        enrichr_result <- rbindlist(lapply(names(enrichr_raw), function(nm) {
          xx <- as.data.table(enrichr_raw[[nm]])
          xx[, Database := nm]
          xx
        }), use.names = TRUE, fill = TRUE)
      }
      run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "Enrichr", attempted = TRUE, success = TRUE, message = "Completed"))
    }, error = function(e) {
      run_status_enrichment <<- rbind(run_status_enrichment, data.table(analysis = "Enrichr", attempted = TRUE, success = FALSE, message = conditionMessage(e)))
    })
  } else {
    run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "Enrichr", attempted = TRUE, success = FALSE, message = "Package enrichR unavailable"))
  }
} else {
  run_status_enrichment <- rbind(run_status_enrichment, data.table(analysis = "Enrichr", attempted = FALSE, success = FALSE, message = "Skipped by RUN_ENRICHR_ENRICHMENT or no genes"))
}

safe_write(go_bp_result, file.path(DIR_02_PATHWAY, "09_GO_BP_enrichment.tsv"))
safe_write(reactome_result, file.path(DIR_02_PATHWAY, "10_Reactome_enrichment.tsv"))
safe_write(enrichr_result, file.path(DIR_02_PATHWAY, "11_Enrichr_enrichment.tsv"))
safe_write(run_status_enrichment, file.path(DIR_02_PATHWAY, "pathway_enrichment_run_status.tsv"))


###############################################################################
# Module 11. Pathway dot/bubble plots
###############################################################################

logmsg("Module 11. Create pathway dot/bubble plots")

make_pathway_dotplot <- function(dt, out_base, title_text) {
  if (is.null(dt) || nrow(dt) == 0L) {
    safe_write(data.table(note = paste0("No result rows for ", title_text)), paste0(out_base, "_not_created.tsv"))
    return(invisible(NULL))
  }
  plot_dt <- copy(dt)
  if (!"Description" %in% names(plot_dt)) {
    desc_col <- intersect(c("Term", "term", "Pathway", "pathway", "Name"), names(plot_dt))[1]
    if (is.na(desc_col)) {
      safe_write(data.table(note = "No Description/Term column found"), paste0(out_base, "_not_created.tsv"))
      return(invisible(NULL))
    }
    setnames(plot_dt, desc_col, "Description")
  }
  if (!"p.adjust" %in% names(plot_dt)) {
    padj_col <- intersect(c("Adjusted.P.value", "Adjusted.P.value.", "FDR", "P.adjust", "adj_p"), names(plot_dt))[1]
    if (!is.na(padj_col)) setnames(plot_dt, padj_col, "p.adjust") else plot_dt[, p.adjust := NA_real_]
  }
  if (!"Count" %in% names(plot_dt)) {
    if ("Overlap" %in% names(plot_dt)) {
      plot_dt[, Count := safe_int(sub("/.*$", "", Overlap))]
    } else if ("overlapped_genes" %in% names(plot_dt)) {
      plot_dt[, Count := lengths(strsplit(as.character(overlapped_genes), "/|;|,| "))]
    } else {
      plot_dt[, Count := 1L]
    }
  }
  if (!"GeneRatio_numeric" %in% names(plot_dt)) {
    if ("GeneRatio" %in% names(plot_dt)) plot_dt[, GeneRatio_numeric := ratio_to_num(GeneRatio)] else plot_dt[, GeneRatio_numeric := Count]
  }
  plot_dt[, p.adjust := safe_num(p.adjust)]
  plot_dt[, Count := safe_num(Count)]
  plot_dt <- plot_dt[!is.na(Description) & Description != ""]
  if (nrow(plot_dt) == 0L) {
    safe_write(data.table(note = "No plottable rows"), paste0(out_base, "_not_created.tsv"))
    return(invisible(NULL))
  }
  setorder(plot_dt, p.adjust, -Count)
  plot_dt <- plot_dt[seq_len(min(TOP_N_PATHWAYS_TO_PLOT, .N))]
  plot_dt[, Description_wrapped := Description]
  plot_dt[, Description_wrapped := factor(Description_wrapped, levels = rev(Description_wrapped))]
  plot_dt[, neglog10_FDR := -log10(pmax(p.adjust, .Machine$double.xmin))]

  p <- ggplot(plot_dt, aes(x = GeneRatio_numeric, y = Description_wrapped)) +
    geom_point(aes(size = Count, color = neglog10_FDR), alpha = 0.85) +
    scale_color_gradient(low = "grey70", high = "black") +
    labs(
      title = title_text,
      x = "Gene ratio / rich factor",
      y = NULL,
      size = "Overlapped\ngenes",
      color = "-log10(FDR)"
    ) +
    theme_bw(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0),
      panel.grid.minor = element_blank(),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )

  ggsave(paste0(out_base, ".png"), p, width = 8.0, height = max(4.5, 0.28 * nrow(plot_dt) + 2.0), units = "in", dpi = FIGURE_DPI, bg = "white")
  ggsave(paste0(out_base, ".pdf"), p, width = 8.0, height = max(4.5, 0.28 * nrow(plot_dt) + 2.0), units = "in", device = pdf_device, bg = "white")
  invisible(p)
}

make_pathway_dotplot(go_bp_result, file.path(DIR_04_FIGURES, "12_pathway_dotplot_GO_BP"), "GO Biological Process enrichment for 62-SNP GRS genes")
make_pathway_dotplot(reactome_result, file.path(DIR_04_FIGURES, "13_pathway_dotplot_Reactome"), "Reactome pathway enrichment for 62-SNP GRS genes")


###############################################################################
# Module 12. Text template generation removed for code-only release

# Module 13. Integrated Excel workbook
###############################################################################

logmsg("Module 13. Create integrated Excel workbook")

if (xlsx_available) {
  workbook <- openxlsx::createWorkbook()
  add_sheet <- function(wb, sheet_name, dt) {
    sheet <- make_unique_sheet_name(names(wb), sheet_name)
    openxlsx::addWorksheet(wb, sheet)
    if (is.null(dt) || !is.data.frame(dt) || ncol(dt) == 0L) dt <- data.table(note = "empty_or_unavailable")
    openxlsx::writeData(wb, sheet, dt)
    openxlsx::freezePane(wb, sheet, firstRow = TRUE)
    openxlsx::setColWidths(wb, sheet, cols = 1:ncol(dt), widths = "auto")
  }

  add_sheet(workbook, "Run_settings", run_settings)
  add_sheet(workbook, "Input_check", input_file_check)
  add_sheet(workbook, "Annotation_diagnostics", annotation_diagnostics)
  add_sheet(workbook, "Local_candidates", candidate_scan)
  add_sheet(workbook, "Local_affy_mapping", if (nrow(local_annotation) > 0L) local_annotation else data.table(note = "No local mapping"))
  add_sheet(workbook, "dbSNP_mapping", position_rsid)
  add_sheet(workbook, "Gene_context", gene_annotation)
  add_sheet(workbook, "Main_5SNP_annot", main5_reporting)
  add_sheet(workbook, "Supp_62SNP_annot", supp62_reporting)
  add_sheet(workbook, "Final_62SNP_full", final62)
  add_sheet(workbook, "Pathway_gene_list", pathway_gene_summary)
  add_sheet(workbook, "Pathway_long", pathway_long)
  add_sheet(workbook, "GO_BP", go_bp_result)
  add_sheet(workbook, "Reactome", reactome_result)
  add_sheet(workbook, "Enrichr", enrichr_result)
  add_sheet(workbook, "Enrichment_status", run_status_enrichment)

  xlsx_file <- file.path(DIR_06_XLSX, paste0("RapidDecline_SNP_gene_pathway_annotation_", RUN_DATE, ".xlsx"))
  openxlsx::saveWorkbook(workbook, xlsx_file, overwrite = TRUE)
}


###############################################################################
# Module 14. README, manifest, and session info
###############################################################################

logmsg("Module 14. README and manifest")

readme_lines <- c(
  "Rapid decline rsID/gene/pathway annotation output",
  "",
  paste0("Run timestamp: ", RUN_TIMESTAMP),
  paste0("Project root: ", PROJECT_ROOT_DIR),
  paste0("Rapid-decline upstream root: ", UPSTREAM_ROOT_DIR),
  paste0("Genome build: ", GENOME_BUILD, " / ", UCSC_GENOME_BUILD),
  "",
  "Main tables:",
  "- 03_tables/Main_Table_5SNP_risk_allele_score_rsID_gene.tsv",
  "- 03_tables/Supplementary_Table_62SNP_weighted_GRS_rsID_gene.tsv",
  "- 03_tables/06_final_62SNP_weighted_GRS_annotated.tsv",
  "- 03_tables/07_final_5SNP_risk_allele_score_annotated.tsv",
  "",
  "Pathway files:",
  "- 02_pathway/08_pathway_gene_list.tsv",
  "- 02_pathway/09_GO_BP_enrichment.tsv",
  "- 02_pathway/10_Reactome_enrichment.tsv",
  "- 04_figures/12_pathway_dotplot_GO_BP.png/pdf if GO results are available",
  "- 04_figures/13_pathway_dotplot_Reactome.png/pdf if Reactome results are available",
  "",
  "External annotation input files:",
  "- 01_snp_annotation/VEP_input_62SNP_GRCh37.tsv",
  "- 01_snp_annotation/ANNOVAR_input_62SNP_GRCh37.avinput",
  "- 01_snp_annotation/FUMA_SNP2GENE_input_62SNP.tsv",
  "",
  "Interpretation notes:",
  "1. Prefer local KoGES/Affymetrix rsID mapping when available.",
  "2. Position-based dbSNP mapping is useful but can be ambiguous when multiple rsIDs share a coordinate; check allele compatibility.",
  "3. Variant location and nearest-gene annotation are GRCh37/hg19 position-based annotations.",
  "4. Pathway enrichment is exploratory because SNP-to-gene mapping does not prove causal gene assignment.",
  "5. If Bioconductor packages are unavailable, external VEP/ANNOVAR/FUMA input files are still generated and should be used to complete annotation."
)
writeLines(readme_lines, con = file.path(OUTPUT_ROOT_DIR, "README_rsID_gene_pathway_annotation.txt"), useBytes = TRUE)

manifest <- data.table(file = list.files(OUTPUT_ROOT_DIR, recursive = TRUE))
manifest[, size_bytes := file.info(file.path(OUTPUT_ROOT_DIR, file))$size]
safe_write(manifest, file.path(OUTPUT_ROOT_DIR, "manifest.tsv"))

writeLines(capture.output(sessionInfo()), con = file.path(DIR_07_LOGS, "sessionInfo_RapidDecline_SNP_gene_pathway_annotation.txt"), useBytes = TRUE)

logmsg("DONE")
logmsg("Output root: ", normalizePath(OUTPUT_ROOT_DIR, winslash = "/", mustWork = FALSE))
logmsg("Main 5-SNP table: ", file.path(DIR_03_TABLES, "Main_Table_5SNP_risk_allele_score_rsID_gene.tsv"))
logmsg("Supplementary 62-SNP table: ", file.path(DIR_03_TABLES, "Supplementary_Table_62SNP_weighted_GRS_rsID_gene.tsv"))
if (xlsx_available) logmsg("Excel workbook: ", xlsx_file)

###############################################################################
# End of script
###############################################################################
