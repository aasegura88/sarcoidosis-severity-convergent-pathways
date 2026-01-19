# Sarcoidosis Severity Convergent Pathways

Identify pathways with convergent evidence across:

- **Serum metabolomics**
- **Stool metabolomics**
- **PBMC scRNA-seq** (patient-level pseudobulk per cell type)
- **Stool microbiome** (taxa and, when available, functional pathways)

Primary contrast: **severe vs non-severe sarcoidosis** (binary).

## Core integration rule (pre-specified)

A “common pathway” is **not** defined as overlap of significant lists alone.

We instead:

1. Run **within-omic** differential models for severity (covariate-adjusted when possible).
2. Convert each omic’s results to **pathway-level statistics** using **one shared pathway ontology**.
3. Combine pathway evidence across omics using a **direction-aware meta-analysis** (signed Stouffer Z) and control FDR on combined results.

Default shared pathway ontology: **MetaCyc** (preferred for linking microbial functions, metabolites, and enzymes/genes).

## Data privacy

This repo is set up to **avoid committing raw data** by default.

- `data/raw/` and `results/` are gitignored.
- Put PHI/identifiable patient information only in `data/raw/` (local only).
- Commit only de-identified templates and code.

## Quickstart

### 1) Place inputs

Put your source files under `data/raw/` (local). See `data/templates/INPUTS.md` for required inputs and minimal columns.

### 2) Configure

Edit `config/params.yaml` for:

- outcome column name + positive class
- covariates
- file paths
- pathway ontology

### 3) Run

Use the Makefile targets:

```bash
make manifest
make microbiome_taxa
make transcriptome_pathways
make metabolomics_pathways
make integrate
```

Outputs land in `results/` (not tracked by git).

## Primary deliverables

1. **Master Sample Manifest** (ID linkage within each omic, covariates, severity)
2. **Per-omic pathway results** (direction + p/FDR)
3. **Pathway Evidence Table** (per-omic evidence + combined signed-Z + FDR)
4. **Integrated figure** summarizing convergent pathways + direction consistency

## Repository layout

- `data/templates/`  De-identified templates describing expected inputs
- `code/R/`          R scripts for per-omic modeling and integration
- `code/python/`     Python helpers (e.g., mummichog wrappers)
- `config/`          Parameters
- `results/`         Outputs (gitignored)
- `docs/`            Methods + analysis notes

