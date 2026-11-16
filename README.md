# Human LGE analysis code

## Abstract

The striatum is a structurally and functionally complex brain region that acts as the gate of telencephalic information output. Yet how human striatal cellular diversity emerges, and how its striosome-matrix compartmental architecture is developmentally assembled, remain largely unknown. We constructed a spatiotemporal atlas of the developing human lateral ganglionic eminence (hLGE)—the embryonic origin of striatal medium spiny neurons (MSNs)—by integrating single-cell/single-nucleus and spatial transcriptomics data from gestational weeks 10 to 26. We uncovered a multilayered gene network that orchestrates the hierarchical diversification of MSNs. We also revealed lineage specification molecular programs that commit neural progenitors to striosome/matrix identities, which ultimately guide the spatiotemporal assembly of striosome/matrix compartments. These lineage specification programs were also validated using a single-cell clonal assay as well as a conditional knockout mouse model. Our findings reveal the developmental mechanism driving the emergence of striosome-matrix compartments in the developing human striatum.

![hLGE study logo](images/logo.png)

This repository contains the analysis scripts used for the human developing lateral ganglionic eminence (LGE) study. The folders are independent analysis workflows; this repository is not a single end-to-end pipeline.

## Workflows

| Folder | Contents |
|---|---|
| `ATAC/` | ATAC-seq label transfer and Cicero co-accessibility workflows |
| `cellbender/` | CellBender ambient-RNA correction and Scrublet doublet-filtering scripts |
| `CellOracle/` | DACH1 perturbation, regulatory-network, and related DEG/GO analyses |
| `cross_species/` | Human–mouse label-transfer and expression-profile comparisons |
| `DEG&GO/` | D1/D2 and pooled striosome–matrix differential-expression and enrichment analyses |
| `FateID/` | Hierarchical FateID analyses for RGC and IPC, plus selected result visualizations |
| `lineage/` | URD trajectory and downstream regulon workflows |
| `module_signature/` | Striosome–matrix module-signature analysis |
| `scCODA/` | scCODA, ILR, and MELD composition analyses |
| `Tangram/` | Spatial mapping workflows for GW13, GW17, and GW25 |

Read the README in a workflow folder before running it. Where a workflow has no README yet, inspect its scripts and their input/output arguments before use.

## Data and outputs

Raw sequencing data, annotated Seurat objects, large intermediate matrices, and generated figures/results are not included in this code repository. Files under local `data/`, `results/`, `figures/`, and `logs/` folders remain on the local machine and are ignored by Git. Small analysis definitions, gene lists, environment specifications, and code manifests are retained where they are part of the reproducible workflow.

The scripts were developed in the study's Linux/server environment and several retain absolute server paths. Before running them on another machine, update input/output paths and provide the corresponding authorized study data. Check each workflow's README for its software requirements and run order; environments are workflow-specific and are not combined into one root environment.

The exploratory Tangram RGC-fate candidate and parameter-scan folder, named sweep/scan scripts, and the CellOracle perturbation template are excluded from the Git release because they are not part of a confirmed final workflow. They remain untouched in the local working folder.

## Reproducibility and use

- Use the workflow-specific instructions and environment files; do not assume that one environment supports every folder.
- Preserve the stated input data version, parameters, and random seeds for each analysis.
- Check the source study's data-use terms before adding any data to a public repository.
- Add an appropriate license and citations before public release. No license is selected in this repository yet.

## Repository

GitHub: [MiLabTsinghua/hLGE_evodevo](https://github.com/MiLabTsinghua/hLGE_evodevo)
