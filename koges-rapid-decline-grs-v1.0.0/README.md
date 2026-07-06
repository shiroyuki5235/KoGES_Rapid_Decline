# KoGES rapid FEV1 decline GRS analysis code

Version: **v1.0.0**

This repository contains the R analysis code for the KoGES rapid FEV1 decline genetic risk score workflow. It is prepared as a code-only research repository.

The repository does **not** include KoGES raw phenotype data, genotype files, local array annotation files, participant-level derived datasets, GWAS summary outputs, result tables, figures, manuscript text, or supplementary result files.

## Repository contents

```text
config/
  project_config_template.R        # Local path configuration template; copy to project_config.R
scripts/
  01_run_full_pipeline_no_validation.R
  02_make_figures_tables.R
  03_roc_auc_prediction.R
  04_annotate_snp_gene_pathway.R
requirements/
  R_packages.txt                   # R package requirements
data/
  README.md                        # Expected local data layout; no data included
run_analysis.R                     # Optional runner after configuration
AUTHORS.md
CITATION.cff
LICENSE
NEWS.md
RELEASE_NOTES.md
CHECKLIST.md
MANIFEST.tsv
```

## Analysis overview

The scripts are ordered as follows.

1. `01_run_full_pipeline_no_validation.R`: builds the AS01-AS07 rapid FEV1 decline phenotype, runs the full-sample GWAS, performs LD clumping, constructs the 62-SNP weighted GRS and the 5-SNP compact score, builds the scored analysis dataset, and runs association and ROC analyses.
2. `02_make_figures_tables.R`: generates analysis tables and figure files from the full-pipeline outputs.
3. `03_roc_auc_prediction.R`: performs ROC/AUC and paired DeLong-test analyses for rapid FEV1 decline prediction models.
4. `04_annotate_snp_gene_pathway.R`: annotates selected SNPs with rsID/gene context and prepares pathway-analysis input/output files.

## Data availability

KoGES phenotype and genotype files are controlled-access or locally maintained resources and are not redistributed in this repository. Users must obtain the required data through the appropriate data access process and place local files according to `data/README.md` or edit `config/project_config.R`.

Expected local resources include:

```text
ASAS01to10_Processed.txt.gz
HW027_KoGES2024.xlsx
qc_snps.bed / qc_snps.bim / qc_snps.fam
plink or plink.exe
GenomeWideSNP_5.na35.annot.csv, if SNP annotation is performed
```

## Configuration

Copy the template configuration file and edit local paths.

```r
file.copy("config/project_config_template.R", "config/project_config.R")
```

Then update `config/project_config.R` for your local environment. The private configuration file is excluded by `.gitignore`.

## Running the analysis

From the repository root:

```r
source("config/project_config.R")
source("scripts/01_run_full_pipeline_no_validation.R")
```

To run all analysis scripts in order after configuration:

```r
source("run_analysis.R")
```

## Output policy

Generated files are written to the configured output directory and are ignored by `.gitignore`. Do not commit generated participant-level data, PLINK files, GWAS results, score matrices, result tables, figures, manuscript text, or supplementary outputs unless disclosure is permitted.

## Reproducibility notes

The scripts are written for R and PLINK 1.9. Package requirements are listed in `requirements/R_packages.txt` and `DESCRIPTION`. PLINK must be available through `PATH` or specified in `config/project_config.R`.

## Citation

Citation metadata are provided in `CITATION.cff`.

## Authors

See `AUTHORS.md`.

## License

This code is released under the MIT License. See `LICENSE`.
