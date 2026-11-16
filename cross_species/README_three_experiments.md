# Cross-species mapping: three retained experiments

Source: `Z:/LGE_review/cross_species/final_20260926/`. This package collects the R scripts and available experiment READMEs for the three retained results. Scripts are copied unchanged; output RDS/figures/tables remain in the source result folders.

## Experiments

1. `01_MSN_4001_LogNormalize_k200_k5`: 4,001 mouse MSN cells; LogNormalize; 3,000 integration features plus available markers; `dims=1:30`, `k.anchor=200`, `k.filter=NA`, `k.score=30`, `k.weight=5`. Main script transfers labels and projects to the original human `umap_cca`; companion scripts produce score-profile matrices and correlation summaries.
2. `02_MSN_7890_SCT_k50_k5`: 7,890 mouse MSN cells; SCTransform v2 with 3,000 variable features; `dims=1:30`, `k.anchor=50`, `k.filter=NA`, `k.score=30`, `k.weight=5`. Main script performs label transfer and projects to the original human `umap_cca`; companion scripts generate score-profile and summary plots.
3. `03_RGC_716_LogNormalize_k5_k5`: 716 mouse RGC cells; LogNormalize; `k.anchor=5`, `k.filter=NA`, `k.score=30`, `k.weight=5`. `sweep_rgc_lognormalize_lowanchor.R` includes the selected 5/5 run along with neighboring low-anchor settings; companion scripts generate the transferred-label score-profile dot matrix. No UMAP was recomputed for this final RGC result.

## Running and dependencies

The copied scripts retain their original Linux `/home/cyf/...` input/output paths. They are an archival code collection and will not run unchanged on Windows. The analysis also requires the original reference/query Seurat objects and the R/Seurat package environment described in the experiment records. Update paths and restore those inputs before rerunning. The precomputed objects, figures, and result tables are in `Z:/LGE_review/cross_species/final_20260926/`.

The RGC final folder did not contain a standalone README or one-config mapping script; the low-anchor sweep is the preserved mapping code that includes `k.anchor=5, k.weight=5`.
