# Local data directory

This directory is intentionally empty.

Place controlled-access or local-only input files here when running the analysis on an authorized machine, or edit `config/project_config.R` to point to the appropriate local paths.

Expected local layout:

```text
data/raw/ASAS01to10_Processed.txt.gz
data/codebook/HW027_KoGES2024.xlsx
data/genotype/qc_snps.bed
data/genotype/qc_snps.bim
data/genotype/qc_snps.fam
data/annotation/GenomeWideSNP_5.na35.annot.csv
```

Do not commit controlled-access phenotype, genotype, annotation, or participant-level derived files.
