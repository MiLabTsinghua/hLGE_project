# Reproduction scripts

`reproduce_final.sh` runs the finalized scCODA, ILR, and MELD analyses for all three claim groups. It locates package inputs relative to its own location and uses the Conda environment names from `environment-sccoda.yml` and `environment-meld.yml` (override with `SCODA_ENV` and `MELD_ENV`).

Run from the package root:

```bash
bash reproduction_code/reproduce_final.sh reproduction_output/run_001
```

Each standalone Python script also accepts explicit input and output paths; see `--help` in the corresponding environment. The optional R scripts export processed inputs from user-supplied annotated Seurat objects.
