# Methods (skeleton)

## Outcome
Binary severity defined per project clinical criteria (severe vs non-severe).

## Within-omic analyses
- Metabolomics (serum + stool): covariate-adjusted linear models on log-transformed intensities; pathway enrichment via metabolite-to-pathway mapping (e.g., mummichog/MetaCyc).
- Microbiome: differential abundance using compositional methods (ANCOM-BC2 / ALDEx2 / MaAsLin2). Prefer functional pathways (HUMAnN MetaCyc); taxa-only pathway claims labeled exploratory.
- scRNA-seq: pseudobulk per cell type per patient; differential expression via voom+limma; pathway enrichment using gene set tests on t-statistics; aggregate across cell types.

## Cross-omic integration
Pathway-level evidence combined using direction-aware signed Stouffer Z meta-analysis; FDR controlled on combined p-values.
