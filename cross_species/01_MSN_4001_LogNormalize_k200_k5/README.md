# Cross-species MSN mapping reproduction

## Purpose

This directory records the exact reproduction of the historical mouse-to-human MSN mapping result.

The experiment uses the original 4,001-cell mouse MSN query and the 0901 human MSN reference. It does not use Harmony or any additional batch-correction method.

## Inputs

- Human MSN reference: `/home/cyf/LGE_review/hirechical_anno/final_versions_0901_real/MSN_annotation_0901.rds`
- Human D1 reference: `/home/cyf/LGE_review/hirechical_anno/final_versions_0901_real/D1_MSN_0901.rds`
- Human D2 reference: `/home/cyf/LGE_review/hirechical_anno/final_versions_0901_real/D2_MSN_0901.rds`
- Mouse query: `/home/cyf/Da_Mi/data/mouse_MSN_metalabel.RData`

The human reference contains 26,140 cells. The mouse query contains 4,001 cells.

## Mapping parameters

```text
normalization.method = "LogNormalize"
transfer features    = 3,000 integration features + available marker genes
reference PCA        = 50 components
dims                 = 1:30
reference.reduction  = "pca"
reduction            = "pcaproject"
k.anchor             = 200
k.filter             = NA
k.score              = 30
k.weight             = 5
Harmony              = not used
display coordinates   = original human umap_cca
UMAP recomputed       = no
```

The marker set used by the historical code is:

```text
DACH1, PDYN, RXRG, ID4, DRD1, DRD2, ADORA2A, PENK, TAC1,
FOXP1, FOXP2, BCL11B, EBF1, ISL1, SIX3, GSX2, PAX6, MEIS2, ZNF503
```

## Reproduction script

`scripts/run_cross_species_4001_repro_k200_k5.R`

The script is also preserved in the canonical pipeline directory:

`/home/cyf/LGE_review/basic_pipeline/05_cross_species_mapping/final_0901_umap_anchor_projection_20260918/scripts/run_cross_species_4001_repro_k200_k5.R`

## Validation

The run found 201,059 anchors and reproduced the historical label counts exactly:

```text
D1 matrix       1300
D1 striosome      35
D2 matrix        799
D2 striosome      50
D1/D2 Hybrid     378
Pre MSN 1        639
Pre MSN 2        460
Pre MSN 3        340
```

## Outputs

- `results/transferred_label_counts.tsv`
- `objects/human_reference_original_umap_cca.rds`
- `objects/mouse_transferred_original_umap_cca.rds`
- `figures/mouse_by_transferred_label_original_umap_cca.png`
- `figures/mouse_projected_original_umap_cca.png`

Do not overwrite this directory when testing new mouse data or new parameters. Use a new versioned output directory and copy this README as the starting record.
