# Public release checklist

- [ ] Confirm every listed input file is the final manuscript-approved version and document its access terms.
- [ ] Capture the full Python, R, Bioconductor, CellOracle, Cicero, Monocle, Seurat, and Signac environment in lockfiles.
- [ ] Run each final workflow from a clean output directory with the approved input data and compare key counts and tables to the reported results.
- [ ] Confirm the five gene-specific link-filter profiles against the saved run configurations.
- [ ] Recover or confirm the generation source for the external `cell_cell_adhesion_GO_BP_terms.csv` input used by the DACH1-specific adhesion summaries.
- [ ] Add citations for CellOracle, Cicero, JASPAR, Seurat, Signac, clusterProfiler, and the genome annotation resources used.
- [ ] Select and add a license approved by the project owners.
- [ ] Remove local-only outputs and verify the public repository contains no private data, credentials, personal paths, or access tokens.
- [ ] Review all scripts, notebooks, tables, and figures for English-only public-facing content.

This code package has been organized and statically inspected. The computational analyses have not been rerun as part of this packaging task.
