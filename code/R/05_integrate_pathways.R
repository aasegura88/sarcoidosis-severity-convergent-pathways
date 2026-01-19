#!/usr/bin/env Rscript

# Combine pathway evidence across omics using a direction-aware signed Stouffer Z.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: 05_integrate_pathways.R <config/params.yaml>")
cfg <- yaml::read_yaml(args[[1]])

# Helper: signed Stouffer
signed_stouffer <- function(p, sign, w = NULL) {
  # p: numeric p-values in (0,1]
  # sign: +1 / -1, same length
  # w: optional weights
  p <- pmin(pmax(p, 1e-300), 1)
  z <- stats::qnorm(p / 2, lower.tail = FALSE) * sign
  if (is.null(w)) w <- rep(1, length(z))
  z_meta <- sum(w * z, na.rm = TRUE) / sqrt(sum(w^2, na.rm = TRUE))
  p_meta <- 2 * stats::pnorm(abs(z_meta), lower.tail = FALSE)
  list(z = z_meta, p = p_meta)
}

# Inputs (placeholders): you will point these to your per-omic pathway tables
# Expect a standard schema per omic: pathway_id, p_value, direction (+1/-1)
paths <- list(
  metabolomics = file.path("results", "metabolomics", "pathways_metabolomics.tsv"),
  microbiome   = file.path("results", "microbiome", "pathways_microbiome.tsv"),
  transcriptome= file.path("results", "transcriptome", "pathways_transcriptome.tsv")
)

available <- names(paths)[file.exists(unlist(paths))]
if (length(available) == 0) {
  message("No per-omic pathway tables found yet.")
  message("Expected (placeholders):")
  print(paths)
  quit(status = 0)
}

omic_tables <- lapply(available, function(k) {
  df <- readr::read_tsv(paths[[k]], show_col_types = FALSE)
  req <- c("pathway_id", "p_value", "direction")
  if (!all(req %in% names(df))) {
    stop("Missing required columns in ", paths[[k]], ": need ", paste(req, collapse=", "))
  }
  df %>%
    transmute(pathway_id = as.character(pathway_id),
              p_value = as.numeric(p_value),
              direction = as.integer(direction),
              omic = k)
})

all_df <- bind_rows(omic_tables)

# Union of pathways across omics
pathways_union <- sort(unique(all_df$pathway_id))

# Combine per pathway
combined <- lapply(pathways_union, function(pid) {
  sub <- all_df %>% filter(pathway_id == pid)
  res <- signed_stouffer(sub$p_value, sub$direction)
  tibble(
    pathway_id = pid,
    z_signed = res$z,
    p_combined = res$p,
    n_omics = nrow(sub)
  )
}) %>% bind_rows() %>%
  mutate(q_combined = p.adjust(p_combined, method = "BH")) %>%
  arrange(q_combined, p_combined)

out_path <- cfg$outputs$pathway_evidence_table
dir.create(dirname(out_path), showWarnings = FALSE, recursive = TRUE)
readr::write_tsv(combined, out_path)
message("Wrote integrated pathway table: ", out_path)
