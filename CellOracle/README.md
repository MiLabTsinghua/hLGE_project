# MSN CellOracle Analysis

The bundle includes the selected GW12 MSN ATAC workflow, base-GRN and perturbation notebooks, the five completed transcription-factor perturbations, and their final downstream figures and tables, including the DACH1 DEG-overlap Venn and GO analysis. It also includes the prepared GW12 IPC+MSN ATAC evidence workflow; that combined evidence set has not yet been used to run CellOracle perturbations.

Large source datasets, CellOracle objects, generated figures, logs, and intermediate result tables are not included. All input locations are supplied through environment variables or command-line arguments. No personal account paths are embedded in the code.

## Final analysis scope

| Component | Final specification |
|---|---|
| Completed perturbation input | 27,612 annotated MSN RNA cells and 2,249 high-confidence MSN ATAC nuclei from GW12 |
| RNA representation | 3,001 genes in the saved CellOracle input; normalized log expression, with the existing `X_umap_cca` embedding |
| ATAC evidence | GW12 MSN ATAC, Cicero peak co-accessibility, and JASPAR motif evidence including DACH1 motif UN0306.1 |
| Shared evidence settings | Cicero co-accessibility >= 0.8; motif FPR 0.02; motif score threshold 10.5 |
| CellOracle settings | CellOracle 0.20.0; KNN k=100, 30 PCs, balanced KNN; GRN alpha=10; 200 bagging models; n-propagation 1, 2, and 3, with 3 as the primary depth |
| Completed perturbations | DACH1, FOXP1, NPAS3, PBX3, and NFIB |
| Link filtering | DACH1 and FOXP1: p < 0.001, top 10,000 links; NPAS3, PBX3, and NFIB: p < 0.01, top 30,000 links |
| DACH1 overlap and GO | Full pooled DEG sets at adjusted p < 0.05; GO:BP background is all genes tested in the pooled DEG table |
| Combined IPC+MSN evidence branch | 2,929 GW12 ATAC nuclei (2,249 MSN + 680 IPC); motif and peak-to-gene evidence prepared, but no perturbation result is claimed |

The gene-specific link filters are intentional and are recorded in [`metadata/celloracle_perturbation_profiles.csv`](metadata/celloracle_perturbation_profiles.csv). Do not describe the five perturbations as using identical link-filter thresholds.

## Repository layout

```text
publication_code/
├── config/
│   └── celloracle.env.example
├── docs/
│   ├── inputs_and_outputs.md
│   └── workflow.md
├── metadata/
│   ├── analysis_manifest.csv
│   └── celloracle_perturbation_profiles.csv
└── scripts/
    ├── atac/          # GW12 MSN selection and ATAC evidence preparation
    ├── celloracle/    # GRN, KO, fate-transition, UMAP, and network code
    └── deg_go/        # Compartment DEG/GO and DACH1 downstream summaries
```

## Quick start

The CellOracle notebooks were prepared for a Linux environment. Copy the example environment file, edit every path, then load it into the shell before starting Jupyter:

```sh
cp config/celloracle.env.example config/celloracle.env
${EDITOR:-vi} config/celloracle.env
set -a
. config/celloracle.env
set +a
```

See [`docs/workflow.md`](docs/workflow.md) for the complete order of operations and commands. See [`docs/inputs_and_outputs.md`](docs/inputs_and_outputs.md) for the required data files, expected counts, and output conventions.

## Interpretation notes

- CellOracle virtual-knockout outputs are model predictions, not measurements from an experimental knockout.
- The perturbation gene is set to zero in silico. It is excluded from the significant-downstream-gene lists where appropriate.
- The direction test used in the DACH1 downstream summary is a one-sided binomial test on the predicted positive-versus-negative cell fractions, followed by Benjamini-Hochberg correction. It is not a cell-level experimental differential-expression p-value.
- The five-step transition matrix is a simulated state-transition tendency. It is not observed lineage conversion and its randomized control is not a wild-type experimental baseline.
- The completed perturbations use the GW12 MSN-only ATAC evidence. The separately prepared IPC+MSN evidence branch is not interchangeable with those results.

## Release status

This directory is a code-only, reviewable package. Before making it public, complete [`docs/release_checklist.md`](docs/release_checklist.md): capture a dependency lock, verify data access and redistribution terms, add an approved license, record software citations, and run the workflow from a clean environment with the authorized input data.
