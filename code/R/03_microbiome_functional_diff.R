#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(optparse)
  library(yaml)
  library(readr)
  library(dplyr)
  library(janitor)
  library(limma)
})

opt_list <- list(
  make_option(c("--config"), type="character", default="config/params.yaml")
)
opt <- parse_args(OptionParser(option_list = opt_list))

cfg <- yaml::read_yaml(opt$config)

humann_path <- cfg$paths$microbiome$humann_pathabundance
picrust_path <- cfg$paths$microbiome$picrust2_pathways

# Prefer HUMAnN if present
path_file <- if (file.exists(humann_path)) humann_path else if (file.exists(picrust_path)) picrust_path else NA
if (is.na(path_file)) {
  stop("No functional pathway table found. Provide HUMAnN pathabundance.tsv or PICRUSt2 path_abun_unstrat.tsv")
}

# Load pathway table
# Expect first column pathway id/name, rest sample IDs (HUMAnN format)
pt <- readr::read_tsv(path_file, show_col_types = FALSE)
X <- as.matrix(pt[,-1])
rownames(X) <- pt[[1]]

# Sample map (must exist)
sm_path <- cfg$paths$microbiome$taxa_sample_map
sm <- readr::read_tsv(sm_path, show_col_types = FALSE) %>% janitor::clean_names()
clin <- readr::read_tsv("results/logs/master_manifest.tsv", show_col_types = FALSE) %>% janitor::clean_names()

common_samples <- intersect(colnames(X), sm$sample_id)
if (length(common_samples) < 6) stop("Too few overlapping samples")

X <- X[, common_samples, drop=FALSE]
meta <- sm %>% filter(sample_id %in% common_samples) %>% left_join(clin, by="patient_id")
if (any(is.na(meta$severity))) stop("Missing severity")

# log transform and limma (placeholder; compositional methods may be preferable)
Xn <- log1p(X)

covars <- cfg$analysis$covariates
covars <- covars[covars %in% names(meta)]
fml <- as.formula(paste("~ severity", if (length(covars)>0) paste0(" + ", paste(covars, collapse=" + ")) else ""))
design <- model.matrix(fml, data = meta)

fit <- eBayes(lmFit(Xn, design))
coef_name <- grep("^severity", colnames(design), value=TRUE)[1]

tt <- topTable(fit, coef=coef_name, number=Inf, sort.by="P") %>% tibble::rownames_to_column("pathway")

out_dir <- file.path("results", "microbiome", "functional")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)
readr::write_tsv(tt, file.path(out_dir, "diff_pathways.tsv"))
message("Wrote: ", file.path(out_dir, "diff_pathways.tsv"))
