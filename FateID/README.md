# Hierarchical FateID for RGC and IPC

This folder contains the core scripts and selected final visualization scripts for the completed RGC/IPC FateID analysis. The core model workflow and visualizations are kept separate from the D1/D2 DEG/GO workflow.

## Version represented

The completed run used 3,203 RGC_MSN query cells and 9,935 IPC_MSN query cells. RGC_IN and IPC_IN cells were excluded. The four terminal reference classes were D1 striosome, D1 matrix, D2 striosome, and D2 matrix, using all available cells during data preparation and randomly sampling 750 pooled reference cells per terminal subtype in the FateID model; this terminal sampling is not stratified by sample.

The model pipeline was raw RNA counts → LogNormalize (scale factor 10,000) → 5,000 VST HVGs → PCA (30 components) → Harmony on batch (theta=1) → hierarchical FateID (`adapt=FALSE`). RGC and IPC queries were analyzed separately. Fate probabilities were combined from D1/D2 probability and within-lineage striosome/matrix conditional probability.

## Core scripts and run order

Run the scripts in the original Linux server environment and in this order:

1. `scripts/00_make_MSN_queries.R`
2. `scripts/01_prepare_uniform_raw.R`
3. `scripts/01b_restore_batch_metadata.R`
4. `scripts/02_harmony_theta1_PCA30.R`
5. Run `scripts/03_hierarchical_fateid.R` once for RGC and once for IPC by setting `QUERY_GROUP` and `OUTDIR`.

Example:

```bash
cd /home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/scripts
R=/home/cyf/.conda/envs/r_seurat5_metaneighbor/bin/Rscript
export FATEID_CONFIG=/path/to/FateID_RGC_IPC/scripts/config.R
$R 00_make_MSN_queries.R
$R 01_prepare_uniform_raw.R
$R 01b_restore_batch_metadata.R
$R 02_harmony_theta1_PCA30.R
QUERY_GROUP=RGC OUTDIR=/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/RGC_hierarchical $R 03_hierarchical_fateid.R
QUERY_GROUP=IPC OUTDIR=/home/cyf/LGE_review/fate_experiments_20260923/RGCMSN3203_IPCMSN9935_MSNref_harmonyTheta1_adaptFALSE/IPC_hierarchical $R 03_hierarchical_fateid.R
```

The hierarchical classifier uses `minnr=5`, `minnrh=20`, `nbfactor=5`, `confidence=0.75`, `adapt=FALSE`, `use.dist=FALSE`, and seed 12345. The 0.75 classifier confidence setting is distinct from a downstream display rule that labels cells with maximum probability below 0.75 as unassigned.

## Selected visualization scripts

`visualization_scripts/` contains selected final scripts for latent-space UMAPs, probability maps, the RGC/IPC reference overlays, age composition, and the combined probability table. These scripts consume the saved FateID outputs; they do not refit the FateID model.

## Inputs and environment

The scripts expect the existing inputs under `/home/cyf/LGE_review/hirechical_anno/final_versions_0901_real/` and the original experiment output layout under `/home/cyf/LGE_review/fate_experiments_20260923/`. They require the server's R environment with Seurat, Matrix, irlba, harmony, FateID, ggplot2, and uwot as used by the corresponding script. The input RDS files and large intermediate/result objects are intentionally not copied into this code folder.

The scripts preserve the paths used by the completed server run. For use on another machine, update those paths and pin the R/package versions before execution. Do not mix this completed 3,203/9,935 run with later failed or incomplete cell-count variants.





