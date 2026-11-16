# D1/D2 compartment DEG and GO

This folder contains the finalized code sources for the D1/D2 striosome-versus-matrix differential-expression and enrichment analyses. It keeps the D1/D2-specific workflow separate from the pooled D1+D2 workflow.

## Contents

- `D1D2_separate/scripts/`
  - `run_D1_D2_compartment_DEG_heatmap_0909.R`: D1 and D2 striosome-versus-matrix DEG and heatmaps.
  - `run_D1_D2_GO_BP_top200_0909.R`: direction-specific top-200 GO:BP enrichment for D1 and D2.
  - `run_D1_D2_GO_KEGG_adhesion_20261030.R`: supplementary GO:BP/KEGG and adhesion-pathway analyses based on the preceding results.
- `pooled_striosome_matrix/`: a separate D1+D2 pooled DEG and GO:BP workflow, with its own README.

## D1/D2-specific workflow

The scripts expect the original server project layout under `/home/cyf/LGE_review/hirechical_anno`:

- D1 input: `08_D1_MSN_annotation/D1_MSN_0901.rds`
- D2 input: `09_D2_MSN_annotation/D2_MSN_0901.rds`
- DEG output: `compartment_DEG_heatmap_0909_max5000/`
- GO output: `compartment_DEG_GO_BP_0909/`
- marker list: `/home/cyf/Da_Mi/code/marker_summary/`

Run in order from the original server environment:

1. `Rscript run_D1_D2_compartment_DEG_heatmap_0909.R`
2. `Rscript run_D1_D2_GO_BP_top200_0909.R`
3. Optional supplementary pathways: `Rscript run_D1_D2_GO_KEGG_adhesion_20261030.R`

The DEG script uses Seurat `FindMarkers` with Wilcoxon testing, `min.pct=0.05`, `logfc.threshold=0.10`; its reportable heatmap gene sets use adjusted p < 0.10 and up to 200 genes per direction. The GO script uses up to 200 significant direction-specific genes per D1/D2 contrast (adjusted p < 0.10), a lineage-specific expressed-gene background (detected in at least 20 cells), Entrez mapping, and clusterProfiler GO:BP enrichment.

The supplementary pathway script reuses the prior DEG/GO tables, evaluates all significant directional genes and the top-200 sensitivity sets, and includes KEGG alongside GO:BP. It does not rerun differential testing.

## Pooled workflow

`pooled_striosome_matrix/README.md` documents the separate pooled comparison, its input object, filters, and run order. It combines D1 and D2 striosome cells and compares them with combined matrix cells. Do not interpret it as the D1/D2-stratified workflow above.

## Reproducibility notes

These are source scripts from the existing analysis; they retain the original Linux server paths and expect the existing R/Bioconductor environment and input RDS files. No input data, result tables, or vendored R libraries are included here. Configure paths and package versions before running outside the original server environment.

