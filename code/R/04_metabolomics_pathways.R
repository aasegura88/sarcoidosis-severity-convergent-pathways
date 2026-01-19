#!/usr/bin/env Rscript

# Metabolomics differential + pathway enrichment.
# If you only have m/z-RT features without IDs, use a mummichog-like workflow.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(yaml)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: 04_metabolomics_pathways.R <config/params.yaml>")
cfg <- yaml::read_yaml(args[[1]])

manifest_path <- cfg$outputs$manifest
if (!file.exists(manifest_path)) stop("Manifest not found. Run: make manifest")
manifest <- readr::read_tsv(manifest_path, show_col_types = FALSE)

run_one <- function(feature_path, label) {
  if (!file.exists(feature_path)) {
    message("Metabolomics feature table not found: ", feature_path)
    return(invisible(NULL))
  }

  out_dir <- file.path("results", "metabolomics", label)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  tab <- readr::read_tsv(feature_path, show_col_types = FALSE)
  feature_col <- names(tab)[1]
  X <- as.matrix(tab[,-1])
  rownames(X) <- tab[[feature_col]]

  common <- intersect(colnames(X), manifest$patient_id)
  if (length(common) < 10) {
    stop("Too few matched samples between metabolomics table and manifest: ", length(common))
  }

  X <- X[, common, drop = FALSE]
  m <- manifest %>% filter(patient_id %in% common) %>% arrange(match(patient_id, common))

  # log-transform with pseudocount
  X <- log2(X + 1e-08)

  design <- model.matrix(~ severity_class, data = m)
  fit <- limma::lmFit(X, design)
  fit <- limma::eBayes(fit)
  tt <- limma::topTable(fit, coef = "severity_class", number = Inf, sort.by = "P")
  tt$feature <- rownames(tt)

  out_feat <- file.path(out_dir, paste0("diff_features_", label, ".tsv"))
  readr::write_tsv(tt %>% select(feature, logFC, t, P.Value, adj.P.Val), out_feat)
  message("Wrote feature-level results: ", out_feat)

  # TODO: call mummichog enrichment using python helper
  message("TODO: pathway enrichment (mummichog). See code/python/metabolomics_mummichog.py")
}

run_one(cfg$inputs$metabolomics$serum_feature_table, "serum")
run_one(cfg$inputs$metabolomics$stool_feature_table, "stool")
