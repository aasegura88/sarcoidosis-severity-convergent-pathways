SHELL := /bin/bash

.PHONY: help manifest microbiome_taxa transcriptome_pathways metabolomics_pathways integrate clean

help:
	@echo "Targets:"
	@echo "  make manifest"
	@echo "  make microbiome_taxa"
	@echo "  make transcriptome_pathways"
	@echo "  make metabolomics_pathways"
	@echo "  make integrate"

manifest:
	Rscript code/R/01_build_manifest.R config/params.yaml

microbiome_taxa:
	Rscript code/R/02_microbiome_taxa_diff.R config/params.yaml

transcriptome_pathways:
	Rscript code/R/03_transcriptome_pseudobulk_pathways.R config/params.yaml

metabolomics_pathways:
	Rscript code/R/04_metabolomics_pathways.R config/params.yaml

integrate:
	Rscript code/R/05_integrate_pathways.R config/params.yaml

clean:
	rm -rf results/* data/processed/*
