#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: 01_build_manifest.R <config/params.yaml>")
cfg <- yaml::read_yaml(args[[1]])

in_path <- cfg$inputs$clinical_metadata
out_path <- cfg$outputs$manifest

if (!file.exists(in_path)) {
  stop("Clinical metadata not found: ", in_path, "\nPlace it under data/raw/clinical/ per templates.")
}

clin <- readr::read_csv(in_path, show_col_types = FALSE)

# Minimal harmonization
# Expect a patient ID column; handle common names.
patient_col <- intersect(names(clin), c("Patient_no", "Subject_no", "patient_id", "PatientID"))
if (length(patient_col) == 0) stop("No patient id column found (expected Patient_no or Subject_no)")
patient_col <- patient_col[[1]]

# Outcome column
outcome_col <- cfg$outcome$column
if (!outcome_col %in% names(clin)) {
  stop("Outcome column not found: ", outcome_col, "\nUpdate config/params.yaml outcome:column.")
}

manifest <- clin %>%
  transmute(
    patient_id = as.character(.data[[patient_col]]),
    severity_class_raw = .data[[outcome_col]],
    age = if ("Age" %in% names(clin)) as.numeric(Age) else NA_real_,
    sex = if ("Sex" %in% names(clin)) as.character(Sex) else NA_character_,
    ethnicity = if ("Ethnicity" %in% names(clin)) as.character(Ethnicity) else NA_character_,
    corticosteroids = if ("Corticosteroids" %in% names(clin)) as.integer(Corticosteroids) else NA_integer_,
    ics = if ("ICS" %in% names(clin)) as.integer(ICS) else NA_integer_,
    antibx = if ("Antibx" %in% names(clin)) as.integer(Antibx) else NA_integer_,
    notes = NA_character_
  ) %>%
  mutate(
    # Convert outcome into {0,1} if needed
    severity_class = dplyr::case_when(
      is.numeric(severity_class_raw) ~ as.integer(severity_class_raw),
      tolower(as.character(severity_class_raw)) %in% c("severe", "1", "yes", "true") ~ 1L,
      tolower(as.character(severity_class_raw)) %in% c("non-severe", "nonsevere", "mild", "0", "no", "false") ~ 0L,
      TRUE ~ NA_integer_
    )
  ) %>%
  select(-severity_class_raw)

# Add omics availability placeholders (filled later once input tables are present)
manifest <- manifest %>%
  mutate(
    omic_microbiome = NA_integer_,
    omic_metab_serum = NA_integer_,
    omic_metab_stool = NA_integer_,
    omic_scrna_pseudobulk = NA_integer_,
    microbiome_sample_id = NA_character_,
    metab_serum_sample_id = NA_character_,
    metab_stool_sample_id = NA_character_,
    scrna_patient_id = patient_id
  )

dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
readr::write_tsv(manifest, out_path)
message("Wrote manifest: ", out_path, " (n=", nrow(manifest), ")")
