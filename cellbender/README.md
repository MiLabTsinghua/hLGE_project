# CellBender and doublet filtering

This folder collects the CellBender and Scrublet code used for the LGE samples. It does not contain or move input matrices, results, or figures.

## Order

1. Run the CellBender script for the relevant batch.
2. Run `run_scrublet.sh` to score the seven CellBender-filtered samples and write the singlet-only matrices.

## Scripts

- `run_cellbender_previous.sh`: CellBender runner for previous GW10, GW13, GW18, and GW26. It uses the previous Cell Ranger raw matrices, CUDA, 150 epochs, and FPR 0.01.
- `run_cellbender_new.sh`: runner for new GW13, GW18, and GW26. Its parameters match the recorded CellBender 0.3.0 commands: CUDA, `--expected-cells 10000`, and FPR 0.01. It reuses existing outputs and places the filtered matrix where `run_scrublet.py` expects it, without overwriting a different existing matrix.
- `run_scrublet.py`: runs Scrublet for the seven previous/new samples, saves score annotations and singlet-only `.h5ad` files, and generates diagnostic figures.
- `run_scrublet.sh`: activates the `cellbender` conda environment and launches `run_scrublet.py`.

Scrublet outputs remain under `/home/cyf/LGE_review/hirechical_anno/01_remove_doublet/`. The downstream `02_qc_merge` scripts consume the singlet-only outputs from there.

The final doublet labels use a score-quantile cutoff based on the script's estimated expected doublet rate; they do not use Scrublet's automatic call as the final label. Review the doublet score plots and sample loading information before changing that policy.
