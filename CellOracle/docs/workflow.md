# Workflow and run order

All commands below are intended for a Linux analysis environment. Paths in the example environment file are placeholders and must be edited for the authorized data installation.

## 1. Prepare the GW12 MSN ATAC inputs

The completed CellOracle perturbations use high-confidence MSN nuclei selected from the GW12 Cell Ranger ATAC dataset. The R scripts expect the project data tree documented in [`inputs_and_outputs.md`](inputs_and_outputs.md), including Signac-compatible fragments and the RNA reference objects.

```sh
export LGE_PROJECT_ROOT=/path/to/LGE_review
Rscript scripts/atac/atac_label_transfer_msn_per_sample.R
Rscript scripts/atac/export_msn_atac_for_cicero.R
Rscript scripts/atac/run_cicero_msn_atac.R
```

The final completed CellOracle input contains 2,249 high-confidence GW12 MSN ATAC nuclei. Do not substitute the IPC+MSN ATAC set in the completed perturbation workflow.

## 2. Configure the CellOracle notebooks

Copy and edit `config/celloracle.env.example` as `config/celloracle.env`, then export its variables into the shell before starting Jupyter. The notebook input is the annotated MSN RNA `.h5ad` plus the processed GW12 MSN ATAC/Cicero files and the hg38 genome and motif files.

Activate an environment containing CellOracle 0.20.0, Scanpy, AnnData, pybedtools/BEDTools, GimmeMotifs, `matplotlib-venn`, and the required Python scientific packages. The Cicero preparation scripts additionally require R, Monocle, Cicero, Matrix, irlba, uwot, and Biobase.

## 3. Run the five in-silico perturbations

1. Run `scripts/celloracle/01_build_base_grn_and_dach1_ko.ipynb` from top to bottom for the DACH1 base GRN and DACH1 perturbation.
2. Run `scripts/celloracle/02_perturbation_template.ipynb` for FOXP1, setting `PERTURB_GENE=FOXP1`, a unique `PROJECT_NAME`, a unique `OUTPUT_DIR`, `LINK_P_THRESHOLD=0.001`, and `LINK_TOP_N=10000`.
3. Run the batch driver for NPAS3, PBX3, and NFIB. It reuses the finalized GW12 MSN ATAC evidence and continues to the next gene if one run fails:

```sh
python scripts/celloracle/batch_celloracle_tf_perturb.py \
  --result-root /path/to/GW12_only_oracle \
  --base-model-dir /path/to/GW12_only_oracle/DACH1_MSN_annotated_0923 \
  --genes NPAS3 PBX3 NFIB
```

The batch driver uses `p < 0.01` and the top 30,000 links for these three genes. DACH1 and FOXP1 use the stricter `p < 0.001` and top 10,000 links. The recorded profiles are authoritative if a command-line environment differs.

## 4. Generate the final perturbation figures

After the five Oracle objects have been saved, draw their UMAP embedding-shift fields with shared scales:

```sh
python scripts/celloracle/plot_perturbation_umaps.py \
  --base /path/to/GW12_only_oracle \
  --genes DACH1 FOXP1 NPAS3 PBX3 NFIB
```

For the five-step state-transition matrix, run `calculate_fate_transition.py` once per gene using the corresponding saved Oracle object and a gene-specific output directory. Its default checkpoint is five steps. Then create the shared-style heatmaps:

```sh
python scripts/celloracle/plot_fate_transition_heatmaps.py \
  --base /path/to/GW12_only_oracle \
  --genes DACH1 FOXP1 NPAS3 PBX3 NFIB
```

## 5. Reproduce the compartment DEG and GO results

Run the pooled DEG script with the final `MSN_annotated_0923.rds` object, then run the pooled GO script on its output directory:

```sh
Rscript scripts/deg_go/run_pooled_DEG.R \
  /path/to/MSN_annotated_0923.rds \
  /path/to/pooled_compartment_analysis \
  "${R_LIBS_USER:-}"
Rscript scripts/deg_go/run_pooled_GO.R /path/to/pooled_compartment_analysis
```

`make_significant_adhesion_intersection.py` and `make_directional_adhesion_figures.py` are final DACH1 downstream summaries; they require the previously generated CellOracle and compartment-analysis tables described in [`inputs_and_outputs.md`](inputs_and_outputs.md).

Build the final full-DEG DACH1 overlaps and Venn figure at the primary adjusted-p cutoff, then run GO:BP over-representation using all genes tested in the pooled DEG table as the universe:

```sh
python scripts/deg_go/build_dach1_overlap_sets.py \
  --effect-table /path/to/DACH1_ALL_MSN_KO_nprop3_gene_effect.tsv \
  --deg-table /path/to/pooled_striosome_vs_matrix_DEG_all.csv \
  --output-dir /path/to/DACH1_overlap_analysis
Rscript scripts/deg_go/run_dach1_overlap_GO.R \
  /path/to/DACH1_overlap_analysis/DACH1_pooled_DEG_overlap_genes.tsv \
  /path/to/pooled_striosome_vs_matrix_DEG_all.csv \
  /path/to/DACH1_overlap_analysis/GO_BP
```

The overlap script uses the full significant pooled-DEG sets at adjusted p < 0.05; it does not apply a Top-200 cap or include alternate cutoffs. Its output overlap table is also the input to `plot_dach1_network.py`.

The DACH1 three-hop network requires the saved link object, the DACH1 `nprop=3` effect table, and the overlap table generated above. Supply these inputs to `plot_dach1_network.py`; the script writes the selected-node audit alongside the figure.

## 6. Optional: prepare the combined GW12 IPC+MSN ATAC evidence

This is a separate data-preparation branch, not a completed perturbation analysis. It combines the 2,249 selected MSN nuclei with 680 high-confidence IPC nuclei and produces a 2,929-cell ATAC evidence set.

```sh
export LGE_PROJECT_ROOT=/path/to/LGE_review
Rscript scripts/atac/prepare_ipc_msn_atac_gw12.R
export IPC_MSN_ATAC_DIR=/path/to/IPC_MSN_GW12_only
export IPC_MSN_EVIDENCE_DIR=/path/to/IPC_MSN_GW12_evidence
Rscript scripts/atac/run_cicero_ipc_msn_gw12.R
python scripts/atac/process_ipc_msn_cicero_motif.py \
  --evidence-dir "$IPC_MSN_EVIDENCE_DIR" \
  --genomes-dir /path/to/genomes \
  --motif-pfm /path/to/JASPAR_motifs_with_UN0306.1_DACH1.pfm
```

The evidence script refuses to overwrite an existing motif-output directory. This branch has not been used to produce CellOracle knockout results in the finalized analysis covered here.
