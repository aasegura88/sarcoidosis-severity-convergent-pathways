#!/usr/bin/env Rscript

# Taxa-level differential abundance (exploratory) for severe vs non-severe.
# Preferred functional pathway inference lives in a separate step.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: 02_microbiome_taxa_diff.R <config/params.yaml>")
cfg <- yaml::read_yaml(args[[1]])

manifest_path <- cfg$outputs$manifest
if (!file.exists(manifest_path)) stop("Manifest not found. Run: make manifest")

# Placeholder: you should provide a taxa abundance table in data/raw/microbiome/
# This script is a scaffold and will be customized once the raw taxa table format is known.
taxa_path <- cfg$inputs$microbiome$taxa_table

if (!file.exists(taxa_path)) {
  message("Taxa table not found: ", taxa_path)
  message("If you already have differential results tables, place them under data/raw/microbiome/taxa/ and skip this target.")
  quit(status = 0)
}

stop("TODO: Implement based on taxa table orientation and selected DA method (ANCOM-BC2 / ALDEx2 / MaAsLin2).")
