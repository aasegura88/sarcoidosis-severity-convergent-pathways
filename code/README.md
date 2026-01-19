# Code entrypoints

Run via the Makefile:

- `make manifest` -> `code/R/01_build_manifest.R`
- `make microbiome_taxa` -> `code/R/02_microbiome_taxa_diff.R`
- `make transcriptome_pathways` -> `code/R/03_transcriptome_pseudobulk_pathways.R`
- `make metabolomics_pathways` -> `code/R/04_metabolomics_pathways.R`
- `make integrate` -> `code/R/05_integrate_pathways.R`

Most scripts are scaffolds until raw input table formats are confirmed.
