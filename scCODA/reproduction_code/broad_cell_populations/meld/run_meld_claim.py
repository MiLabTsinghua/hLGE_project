#!/usr/bin/env python
"""Run MELD for the L2 GW26 neurogenic/glial claim."""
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
    meta = pd.read_csv(input_dir / "L2_MELD_metadata.csv").set_index("cell")
    pca = pd.read_csv(input_dir / "L2_MELD_PCA30.csv").set_index("cell").loc[meta.index]
    umap = pd.read_csv(input_dir / "L2_MELD_UMAP.csv").set_index("cell").loc[meta.index]
    densities = meld.MELD(beta=beta, sample_normalize=True).fit_transform(
        pca.to_numpy(dtype=float), meta["stage"].to_numpy()
    )
    likelihoods = meld.utils.normalize_densities(densities)
    score = np.log2((likelihoods["GW26"] + 1e-12) /
                    (likelihoods["pre_GW26"] + 1e-12))
    per_cell = meta.reset_index().copy()
    per_cell["pre_GW26_density"] = densities["pre_GW26"].to_numpy()
    per_cell["GW26_density"] = densities["GW26"].to_numpy()
    per_cell["pre_GW26_likelihood"] = likelihoods["pre_GW26"].to_numpy()
    per_cell["GW26_likelihood"] = likelihoods["GW26"].to_numpy()
    per_cell["log2_GW26_vs_pre_GW26"] = score
    per_cell.to_csv(output_dir / "MELD_per_cell_scores.csv", index=False)
    ann = per_cell.groupby("L2_annotation")
    summary = ann["log2_GW26_vs_pre_GW26"].agg(
        n_cells="size", mean_score="mean", median_score="median", sd_score="std")
    summary["fraction_GW26_enriched"] = ann["log2_GW26_vs_pre_GW26"].apply(
        lambda x: float((x > 0).mean()))
    summary.reset_index().to_csv(output_dir / "MELD_L2_annotation_summary.csv", index=False)
    group = per_cell.groupby("claim_group")
    group_summary = group["log2_GW26_vs_pre_GW26"].agg(
        n_cells="size", mean_score="mean", median_score="median", sd_score="std")
    group_summary["fraction_GW26_enriched"] = group["log2_GW26_vs_pre_GW26"].apply(
        lambda x: float((x > 0).mean()))
    group_summary.reset_index().to_csv(output_dir / "MELD_L2_claim_group_summary.csv", index=False)
    sample = (per_cell.groupby(["sample", "gw", "age", "source", "stage",
                                "L2_annotation", "claim_group"], as_index=False)
              ["log2_GW26_vs_pre_GW26"].mean()
              .rename(columns={"log2_GW26_vs_pre_GW26": "mean_meld_score"}))
    sample.to_csv(output_dir / "MELD_L2_sample_annotation_scores.csv", index=False)
    per_cell.set_index("cell").join(umap).reset_index().to_csv(
        output_dir / "MELD_L2_plot_coordinates.csv", index=False
    )
    (output_dir / "MELD_L2_settings.txt").write_text(
        f"beta={beta}\ninput_space=Seurat PCA dimensions 1-30\n"
        "condition=GW26 versus pre_GW26 (GW10/GW13/GW18)\n"
        "Neurogenic=MSN+IN; Glial=Astrocyte+OPC\n"
        "score=log2(GW26 likelihood / pre_GW26 likelihood)\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--beta", type=float, default=60)
    args = parser.parse_args()
    main(args.input, args.output, args.beta)
