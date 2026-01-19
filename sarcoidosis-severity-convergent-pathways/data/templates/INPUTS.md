# Expected inputs (minimal)

This repo is designed to work even when not all patients have all omics.

All raw inputs should live under `data/raw/` (gitignored).

## 1) Clinical metadata (required)

File: `data/raw/clinical/meta0602ALL_with_severity_labels.csv`

Minimal required columns:

- `Patient_no` (or patient identifier)
- `severity_class` (binary severe/non-severe) OR (`severe_combined` or similar)

Recommended covariates (if available):

- `Age`, `Sex`, `Ethnicity`
- `Corticosteroids`, `ICS`, `Antibx` (for predefined sensitivities)

## 2) Microbiome

### Option A: taxa abundances (exploratory for pathways)

- `data/raw/microbiome/taxa_abundance.tsv`
  - taxa as rows, samples as columns (or vice versa, specify in script config)

### Option B: functional pathways (preferred)

- Shotgun: HUMAnN `pathabundance.tsv` (MetaCyc)
  - `data/raw/microbiome/humann/pathabundance.tsv`
- 16S: PICRUSt2 `path_abun_unstrat.tsv` (predicted pathways)
  - `data/raw/microbiome/picrust2/path_abun_unstrat.tsv`

## 3) Transcriptome (PBMC scRNA pseudobulk)

Directory: `data/raw/transcriptome/pseudobulk/`

One file per cell type, e.g.

- `CD4_T_counts.tsv`
- `Monocyte_counts.tsv`

Minimal format:

- rows: genes (SYMBOL recommended)
- columns: samples (patient IDs or sample IDs)

## 4) Metabolomics

Serum feature table:

- `data/raw/metabolomics/serum/feature_table.tsv`

Stool feature table:

- `data/raw/metabolomics/stool/feature_table.tsv`

Minimal format:

- rows: features (mz_rt IDs OK)
- columns: samples

Optional:

- `data/raw/metabolomics/annotation.tsv` (feature -> HMDB/KEGG IDs)

