#!/usr/bin/env Rscript

# Pseudobulk DE per cell type + pathway enrichment.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(yaml)
  library(limma)
  library(edgeR)
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: 03_transcriptome_pseudobulk_pathways.R <config/params.yaml>")
cfg <- yaml::read_yaml(args[[1]])

manifest_path <- cfg$outputs$manifest
if (!file.exists(manifest_path)) stop("Manifest not found. Run: make manifest")
manifest <- readr::read_tsv(manifest_path, show_col_types = FALSE)

pb_dir <- cfg$inputs$transcriptome$pseudobulk_dir
if (!dir.exists(pb_dir)) {
  message("Pseudobulk directory not found: ", pb_dir)
  message("Place per-celltype count matrices under data/raw/transcriptome/pseudobulk/ (gitignored)")
  quit(status = 0)
}

# Expect files like "<celltype>_counts.tsv" with gene rows and patient/sample columns.
files <- list.files(pb_dir, pattern = "_counts\\.tsv$", full.names = TRUE)
if (length(files) == 0) {
  message("No pseudobulk count files found in: ", pb_dir)
  quit(status = 0)
}

out_dir <- file.path("results", "transcriptome")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Simple MetaCyc/KEGG gene set mapping is dataset-dependent.
# TODO: plug in a gene->pathway mapping (e.g., KEGG via msigdbr or custom GMT).

for (fp in files) {
  celltype <- sub("_counts\\.tsv$", "", basename(fp))
  message("Processing cell type: ", celltype)

  counts <- readr::read_tsv(fp, show_col_types = FALSE)
  gene_col <- names(counts)[1]
  mat <- as.matrix(counts[,-1])
  rownames(mat) <- counts[[gene_col]]

  # Align samples to manifest
  common <- intersect(colnames(mat), manifest$patient_id)
  if (length(common) < 10) {
    message("  Skipping (too few matched samples): ", length(common))
    next
  }

  mat <- mat[, common, drop = FALSE]
  m <- manifest %>% filter(patient_id %in% common) %>% arrange(match(patient_id, common))

  y <- edgeR::DGEList(counts = mat)
  y <- edgeR::calcNormFactors(y)

  design <- model.matrix(~ severity_class, data = m)
  v <- limma::voom(y, design, plot = FALSE)
  fit <- limma::lmFit(v, design)
  fit <- limma::eBayes(fit)

  tt <- limma::topTable(fit, coef = "severity_class", number = Inf, sort.by = "P")
  tt$gene <- rownames(tt)

  out_deg <- file.path(out_dir, paste0(celltype, "_DEG.tsv"))
  readr::write_tsv(tt %>% select(gene, logFC, AveExpr, t, P.Value, adj.P.Val), out_deg)

  # TODO: pathway enrichment
  # Placeholder to prevent silent success without pathways.
  message("  Wrote DEG table: ", out_deg)
  message("  TODO: add gene set enrichment using a shared ontology (MetaCyc/KEGG mapping).")
}

