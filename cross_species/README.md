# Cross-species final results — 2026-09-26

This directory contains the three retained cross-species mapping datasets.
Intermediate parameter sweeps and failed exploratory runs remain in their
original versioned directories and are not mixed into this final directory.

## Final datasets

| Folder | Dataset | Normalization | Mapping parameters | UMAP |
|---|---|---|---|---|
| `01_MSN_4001_LogNormalize_k200_k5` | 4,001 mouse MSN cells | LogNormalize | `k.anchor=200`, `k.weight=5`, `dims=1:30` | Projected to original human `umap_cca` |
| `02_MSN_7890_SCT_k50_k5` | 7,890 mouse MSN cells | SCTransform v2 | `k.anchor=50`, `k.weight=5`, `dims=1:30` | Projected to original human `umap_cca` |
| `03_RGC_716_LogNormalize_k5_k5` | 716 mouse RGC cells | LogNormalize | `k.anchor=5`, `k.weight=5`, `dims=1:30` | No UMAP recomputed; score-profile dot matrices retained |

All three experiments use ortholog-mapped human/mouse gene space, reference/query
anchor mapping, `k.filter=NA`, and `k.score=30`. No cross-species Harmony or
joint human–mouse batch correction was used.

## Interpretation note

The RGC final candidate is the low-anchor LogNormalize version selected for
comparison with the MSN workflow. It is retained as a reproducible mapping
result; its transferred labels and score profiles should be interpreted with
the same caution as the exploratory RGC parameter scans.

## Code

Each dataset folder contains the exact mapping and plotting scripts used for
the retained result. Original source directories and all intermediate runs are
preserved under `/home/cyf/LGE_review/cross_species/` and the corresponding
`basic_pipeline` directories.
