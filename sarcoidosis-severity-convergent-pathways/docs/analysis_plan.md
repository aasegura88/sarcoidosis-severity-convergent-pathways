# Analysis plan (grant-ready, reproducible)

Primary outcome: binary severity label (severe vs non-severe) derived from your clinical definition.

Integration is pathway-first:

1) Within-omic differential models for severity (covariate-adjusted where possible)
2) Pathway-level statistics in a shared ontology (MetaCyc preferred)
3) Direction-aware combination via signed Stouffer Z + FDR

## Predefined sensitivities

- Exclude antibiotic users
- Adjust for systemic steroids and inhaled corticosteroids
- Smoking (if available)

## scRNA-seq rule

- Patient-level DE per cell type on pseudobulk matrices
- Pathway enrichment on gene-level t-statistics
- Aggregate across cell types with a pre-specified rule (max evidence or meta-analysis)

## Microbiome rule

- Differential abundance should address compositionality (ANCOM-BC2 / ALDEx2 / MaAsLin2)
- Prefer functional pathways (HUMAnN MetaCyc). Taxa-only pathway claims are exploratory.

## Metabolomics rule

- If metabolite IDs exist, map to MetaCyc/KEGG
- If untargeted without IDs, use mummichog-like approach and report mapping rate

