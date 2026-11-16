# IPC–MSN URD lineage and regulon analysis

This repository contains the final, non-exploratory workflow used for the IPC–MSN URD tree and the SP9, FOXP2, and ISL1 regulon/RNA figures and target tables. It contains no parameter sweeps or rejected candidate analyses.

## Contents

- `R/01_urd_pseudotime.R`: derive URD labels from the source Seurat metadata, create the URD object and diffusion map, and calculate diffusion pseudotime from all GW10 IPC cells.
- `R/02_random_walks.R`: simulate the fixed 80,000 random walks using the supplied terminal-tip cell list.
- `R/03_build_tree_and_figures.R`: build the accepted tree, annotate cell type, age, layer and branch, and write the three final tree figures and cell assignments.
- `R/04_export_pyscenic_inputs.R`: export raw RNA counts, metadata and UMAP coordinates for pySCENIC and the final feature plots.
- `python/run_pyscenic.sh`: run GRNBoost2, cisTarget pruning and AUCell using caller-supplied executables and motif databases.
- `python/final_regulon_figures_tables.py`: plot AUCell and TF RNA on the supplied UMAP and export the three regulon target tables.
- `config/terminal_tip_cells.csv`: final tip-cell membership: D1 MSN, D2 MSN and D1D2 Hybrid.
- `config/allTFs_fullgene.txt`, `config/expression_genes_fullgene.txt`: the TF and gene lists used by the reported pySCENIC run.

## Software

The reported analysis used R 4.4.3, URD 1.1.1 and pySCENIC 0.12.1. The R scripts require Seurat/SeuratObject, URD, Matrix, destiny, ggplot2, data.table and parallel. The Python plotting script requires Python 3, pandas, NumPy and Matplotlib. The pySCENIC stage also requires the human cisTarget ranking database and motif annotation table; these large reference files are external inputs and are passed as arguments through environment variables.

## Inputs

Use the final MSN+IPC Seurat RDS as the source object. It must contain raw RNA counts and metadata fields `gw`, `combined_source`, `MSN_anno_v2`, and `sample`. The separate Seurat object containing the accepted Harmony theta=2 reduction is supplied to the export step. The required reduction name defaults to `umap_harmony_theta2`.

All paths are supplied at runtime. No machine-specific filesystem paths are embedded in the scripts.

## Run order

1. Build the URD pseudotime object:

   ```sh
   Rscript R/01_urd_pseudotime.R "$SOURCE_SEURAT_RDS" "$URD_DIR" 4
   ```

2. Simulate and process random walks:

   ```sh
   Rscript R/02_random_walks.R "$URD_DIR/pseudotime.rds" config/terminal_tip_cells.csv "$WALK_DIR" 4
   ```

3. Build the accepted tree and its cell-type, age and layer views:

   ```sh
   Rscript R/03_build_tree_and_figures.R "$WALK_DIR/random_walks_80000.rds" "$SOURCE_SEURAT_RDS" "$TREE_DIR"
   ```

4. Export pySCENIC inputs and UMAP coordinates:

   ```sh
   Rscript R/04_export_pyscenic_inputs.R "$SOURCE_SEURAT_RDS" "$TREE_DIR/URDTree_final.rds" "$THETA2_UMAP_SEURAT_RDS" config/allTFs_fullgene.txt config/expression_genes_fullgene.txt "$PYSCENIC_DIR"
   ```

5. Run pySCENIC. Set `PROJECT_DIR`, `PYSCENIC_BIN`, `MOTIF_RANKINGS` and `MOTIF_ANNOTATIONS`; `WORKERS` defaults to 8 and `SEED` to 123.

   ```sh
   bash python/run_pyscenic.sh
   ```

6. Create the final regulon and RNA figures and target tables:

   ```sh
   python python/final_regulon_figures_tables.py --project-dir "$PYSCENIC_DIR" --output-dir "$RESULTS_DIR"
   ```

## Fixed analysis settings

- URD labels are derived from source, gestational age and MSN annotation. Root: all 2,849 GW10 IPC cells.
- Diffusion map: 2,000 VST variable genes and 20 PCs; pseudotime uses 50 flood simulations. The cleaned script fixes the flood RNG seed at 20261012.
- Random walks: 80,000 total (26,667 / 26,667 / 26,666 across D1 / D2 / Hybrid tips), four workers, `end.visits=1`, `max.steps=5000`, logistic weighting `x0=0.0002103898`, `k=-7274.748`.
- Tree: `divergence.method=preference`, `cells.per.pseudotime.bin=90`, `bins.per.pseudotime.window=5`, `p.thresh=0.4`, `weighted.fusion=TRUE`, `minimum.visits=48`, `visit.threshold=0.8`, `min.cells.per.segment=1`, `min.pseudotime.per.segment=0.001`.
- Branch map: segment 5 → branch1; segment 4 → branch2; segment 2 → branch3; segment 3 → branch4; segment 1 → branch5. Unassigned cells remain unassigned.
- Layer map: Layer 1 = IPC; Layer 2 = Pre MSN1; Layer 3 = Pre MSN2 + Pre MSN3; Layer 4 = D1 MSN + D2 MSN + D1D2 Hybrid.
- pySCENIC: raw RNA counts; GRNBoost2 with 1,600 TFs, 29,736 branch-assigned cells, 8 workers and seed 123; cisTarget thresholds NES 3.0, rank 5,000 and AUC 0.05; AUCell covers all 39,372 cells, including 9,636 cells without a URD branch assignment.
- The target tables are RNA-only and exclude TF self-edges. GRNBoost2 importance is unsigned; motif statistics are not target-level expression significance tests. The `(+)` regulon orientation is not causal proof.

The fixed flood seed makes a fresh pseudotime run reproducible. The original historical flood step did not set a seed, so a from-scratch run may not reproduce the historical pseudotime object bit-for-bit. The final tree settings and downstream plotting definitions are fixed to the accepted result.
