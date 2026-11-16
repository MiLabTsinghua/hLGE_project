# Pooled MSN striosome–matrix DEG and GO:BP

## Question and input

This is one pooled comparison: D1 and D2 striosome cells are combined as **striosome**, and D1 and D2 matrix cells are combined as **matrix**. The input is `/home/cyf/LGE_review/hirechical_anno/final_version_0923/MSN_annotated_0923.rds`, using `MSN_anno_strio_matrix_preMSN`; only its four terminal labels were included.

The subset contains 11,763 cells: 5,020 striosome and 6,743 matrix (2,494 D1 striosome, 2,526 D2 striosome, 3,948 D1 matrix, 2,795 D2 matrix). Cell counts by sample and GW are included in `results/`.

## DEG

RNA was re-normalized after subsetting. Seurat `FindMarkers` compared striosome (ident.1) against matrix (ident.2), using the Wilcoxon rank-sum test and `min.pct=0.10`, with no log-fold-change prefilter. Positive `avg_log2FC` means higher in striosome; negative means higher in matrix. The full tested table is `pooled_striosome_vs_matrix_DEG_all.csv`. The reportable subset uses BH-adjusted p < 0.05 and |log2FC| >= 0.25.

## GO:BP

GO over-representation was run separately for striosome-up and matrix-up genes using the reportable DEG subset. The background is the genes returned by the same DEG test (8,554 symbols), mapped to Entrez IDs. `clusterProfiler::enrichGO`, `org.Hs.eg.db`, ontology BP, BH correction, gene-set size 10–500 were used. Full terms, FDR < 0.05 terms, RDS objects, and dotplots are in `results/`; dotplots show the 15 most significant terms, while CSVs retain the full results.

This is an exploratory cell-level pooled Wilcoxon comparison, matching the earlier pooled analysis approach. It does not model sample/GW as covariates or pseudobulk biological replicates, and pooling D1/D2 can retain subtype-composition effects; interpret the GO terms accordingly.

## Reproduction

Run `code/run_pooled_DEG.R` with Seurat from `/home/cyf/miniconda3/envs/atac-prep/bin/Rscript` and the experiment-local `Rlib` (contains `presto` for faster Wilcoxon). Run `code/run_pooled_GO.R` with `R_env/bin/Rscript`; the isolated environment contains `clusterProfiler`, `org.Hs.eg.db`, and `ggplot2`. `results/*sessionInfo.txt` records package versions.

## Top-200 GO:BP analysis (requested revision)

The revised analysis uses the top 200 genes **per direction**, selected from significant DEGs after filtering to BH-adjusted p < 0.05 and |avg_log2FC| >= 0.25, then ranked by adjusted p-value (ascending; p-value and gene symbol provide deterministic tie breaks). Striosome-up and matrix-up are analyzed separately. The background remains all 8,554 genes tested in the pooled DEG comparison. The selected gene tables and reproducible script are in `results/GO_BP_Top200/` and `code/run_pooled_GO_top200.R`. This is separate from the earlier all-eligible-DEG GO results.
