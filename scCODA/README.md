# LGE compositional analysis

Scripts for the finalized scCODA, ILR, and MELD analyses of developmental cell-type composition. Raw sequencing data and annotated Seurat objects are not included. Processed count, metadata, PCA, and UMAP tables are local inputs and are deliberately excluded from Git.

## Reproduce

Run from Bash with Conda available (Linux or WSL):

```bash
conda env create -f environment-sccoda.yml
conda env create -f environment-meld.yml
bash reproduction_code/reproduce_final.sh reproduction_output/run_001
```

Before running, restore the required input tables under the corresponding `L2/data/`, `L2/MELD/data/`, `MSN/data/`, `MSN/MELD/data/`, and `Matrix_striosome/data/` paths from the authorized project data or rebuild them from the annotated Seurat objects using the R export scripts. Those input files are not present in a fresh Git checkout. The output directory must not already exist. Set `SCODA_ENV` or `MELD_ENV` if the Conda environments use different names.

The workflow uses separate environments to preserve the versions used for the analyses: scCODA 0.1.9 / TensorFlow 2.10.1 and MELD 1.0.2. ILR analyses run in the scCODA environment. MCMC sampling can vary slightly between runs; interpret posterior estimates and credible-effect calls with that caveat.

## Contents

- `reproduction_code/`: analysis scripts and the end-to-end runner.
- `environment-*.yml`: Conda environment specifications.
- Local `data/` directories: ignored input tables required by the runner; not distributed in this repository.

## Analysis design

- Broad populations: neurogenic (MSN + IN), glial (Astrocyte + OPC), and other; scCODA and ILR compare GW26 with earlier samples, with source-adjusted primary models and unadjusted sensitivity models. MELD provides cell-level density scores, not a hypothesis test.
- MSN subtypes: D1/D2 hybrid, D1, D2, and Pre MSN1/2/3; early is GW10/GW13 and late is GW18/GW26. scCODA and ILR use sample-level count tables; MELD scores local density differences.
- Mature MSN compartments: Matrix-bound versus Striosome-bound; ILR tests the sample-level balance and MELD visualizes density differences.

The study has seven biological samples. Statistical models use samples, not individual cells, as independent replicates. `source` is included in primary models because the data were pooled across sources; source-adjusted results should be interpreted cautiously given the limited sample size and age/source structure. These analyses assess relative composition, not absolute cell numbers.

## Rebuild processed inputs

To rebuild tables from annotated Seurat objects, use the R scripts in `reproduction_code/` and pass the object and output paths as documented in each script. This requires R, Seurat/SeuratObject, and the corresponding annotated object, which is not included.

## Citation and data use

Cite the scCODA and MELD methods and the source study when using this workflow. Check the source study's data-use terms before redistributing derived tables.
