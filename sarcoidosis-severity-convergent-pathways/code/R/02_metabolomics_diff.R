#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(readr)
  library(dplyr)
  library(stringr)
  library(limma)
})

opt_list <- list(
  make_option(c("--config"), type="character", default="config/params.yaml"),
  make_option(c("--matrix"), type="character", default="serum", help="serum|stool")
)
opt <- parse_args(OptionParser(option_list = opt_list))

cfg <- yaml::read_yaml(opt$config)
mat <- opt$matrix
stopifnot(mat %in% c("serum", "stool"))

# Paths
ft_path <- if (mat == "serum") cfg$paths$metabolomics$serum_feature_table else cfg$paths$metabolomics$stool_feature_table
sm_path <- if (mat == "serum") cfg$paths$metabolomics$serum_sample_map    else cfg$paths$metabolomics$stool_sample_map

if (!file.exists(ft_path) || !file.exists(sm_path)) {
  stop("Missing metabolomics inputs for ", mat, ":\n", ft_path, "\n", sm_path, "\nSee data/templates/INPUTS.md")
}

# Load
feat <- readr::read_tsv(ft_path, show_col_types = FALSE)
sm   <- readr::read_tsv(sm_path, show_col_types = FALSE) %>% janitor::clean_names()

# Expected: first column feature_id, rest sample IDs
feature_id <- colnames(feat)[1]
X <- as.matrix(feat[,-1])
rownames(X) <- feat[[1]]

# Join clinical
clin <- readr::read_tsv("results/logs/master_manifest.tsv", show_col_types = FALSE) %>% janitor::clean_names()
sm <- sm %>% rename(sample_id = sample_id, patient_id = patient_id)

# Align samples
common_samples <- intersect(colnames(X), sm$sample_id)
if (length(common_samples) < 6) {
  stop("Too few overlapping samples between feature table columns and sample_map")
}
X <- X[, common_samples, drop=FALSE]
sm2 <- sm %>% filter(sample_id %in% common_samples)

meta <- sm2 %>%
  left_join(clin, by="patient_id")

if (any(is.na(meta$severity))) {
  stop("Severity missing for some metabolomics samples; check clinical manifest join")
}

# Design matrix
covars <- cfg$analysis$covariates
covars <- covars[covars %in% names(meta)]

# Build formula: ~ severity + covariates
fml <- as.formula(paste("~ severity", if (length(covars)>0) paste0(" + ", paste(covars, collapse=" + ")) else ""))
design <- model.matrix(fml, data = meta)

# Basic normalization: log1p and quantile normalize
Xn <- log1p(X)
Xn <- normalizeBetweenArrays(Xn, method="quantile")

fit <- lmFit(Xn, design)
fit <- eBayes(fit)

coef_name <- "severity"
if (!coef_name %in% colnames(design)) {
  # severity might be encoded as severity1 if factor; try to find
  coef_name <- grep("^severity", colnames(design), value=TRUE)[1]
}

tt <- topTable(fit, coef=coef_name, number=Inf, sort.by="P") %>%
  tibble::rownames_to_column("feature_id")

out_dir <- file.path("results", "metabolomics", mat)
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
readr::write_tsv(tt, file.path(out_dir, "diff_features.tsv"))
message("Wrote: ", file.path(out_dir, "diff_features.tsv"))

# Placeholder: pathway analysis hook (mummichog)
# Write ranked list for downstream mummichog
ranked <- tt %>%
  transmute(feature_id = feature_id, t = t, logFC = logFC, P.Value = P.Value, adj.P.Val = adj.P.Val)
readr::write_tsv(ranked, file.path(out_dir, "ranked_features.tsv"))
message("Wrote ranked list for pathway tools: ", file.path(out_dir, "ranked_features.tsv"))
