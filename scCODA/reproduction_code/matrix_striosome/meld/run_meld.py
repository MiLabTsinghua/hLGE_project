#!/usr/bin/env python
"""Run MELD for the mature MSN Matrix-versus-Striosome claim."""
from pathlib import Path
import argparse
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_name, "1")
import numpy as np
import pandas as pd
import meld


def main(input_dir, output_dir, beta):
    input_dir, output_dir = Path(input_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(input_dir / "MSN_MELD_metadata.csv").set_index("cell")
    matrix_labels = ["D1 matrix", "D2 matrix"]
    striosome_labels = ["D1 striosome", "D2 striosome"]
    keep = meta["strio_annotation"].isin(matrix_labels + striosome_labels)
    meta = meta.loc[keep].copy()
    meta["compartment"] = np.where(meta["strio_annotation"].isin(matrix_labels),
                                    "Matrix-bound", "Striosome-bound")
    pca = pd.read_csv(input_dir / "MSN_MELD_PCA30.csv").set_index("cell").loc[meta.index]
    umap = pd.read_csv(input_dir / "MSN_MELD_UMAP.csv").set_index("cell").loc[meta.index]
    densities = meld.MELD(beta=beta, sample_normalize=True).fit_transform(
        pca.to_numpy(dtype=float), meta["stage"].to_numpy()
    )
    likelihoods = meld.utils.normalize_densities(densities)
    score = np.log2((likelihoods["late"] + 1e-12) /
                    (likelihoods["early"] + 1e-12))
    per_cell = meta.reset_index().copy()
    per_cell["early_density"] = densities["early"].to_numpy()
    per_cell["late_density"] = densities["late"].to_numpy()
    per_cell["early_likelihood"] = likelihoods["early"].to_numpy()
    per_cell["late_likelihood"] = likelihoods["late"].to_numpy()
    per_cell["log2_late_vs_early"] = score
    per_cell.to_csv(output_dir / "MELD_matrix_striosome_per_cell_scores.csv", index=False)
    for col, filename in [("strio_annotation", "MELD_matrix_striosome_label_summary.csv"),
                          ("compartment", "MELD_matrix_striosome_compartment_summary.csv")]:
        group = per_cell.groupby(col)
        summary = group["log2_late_vs_early"].agg(
            n_cells="size", mean_score="mean", median_score="median", sd_score="std")
        summary["fraction_late_enriched"] = group["log2_late_vs_early"].apply(
            lambda x: float((x > 0).mean()))
        summary.reset_index().to_csv(output_dir / filename, index=False)
    sample = (per_cell.groupby(["sample", "gw", "age", "source", "stage",
                                "strio_annotation", "compartment"], as_index=False)
              ["log2_late_vs_early"].mean()
              .rename(columns={"log2_late_vs_early": "mean_meld_score"}))
    sample.to_csv(output_dir / "MELD_matrix_striosome_sample_scores.csv", index=False)
    per_cell.set_index("cell").join(umap).reset_index().to_csv(
        output_dir / "MELD_matrix_striosome_plot_coordinates.csv", index=False
    )
    (output_dir / "MELD_matrix_striosome_settings.txt").write_text(
        f"beta={beta}\ninput_space=Seurat PCA dimensions 1-30\n"
        "condition=early (GW10/GW13) versus late (GW18/GW26)\n"
        "Matrix-bound=D1 matrix+D2 matrix; Striosome-bound=D1 striosome+D2 striosome\n"
        "score=log2(late likelihood / early likelihood)\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--beta", type=float, default=60)
    args = parser.parse_args()
    main(args.input, args.output, args.beta)
