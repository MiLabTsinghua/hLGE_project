#!/usr/bin/env python
"""Run claim-oriented pairwise MELD analyses within MSN."""
from pathlib import Path
import argparse
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_name, "1")
import numpy as np
import pandas as pd
import meld


# Cell-type column of MSN_MELD_metadata.csv to group by.
LABEL_COL = "MSN_anno_v2"

PAIRS = {
    "D1_vs_D1D2_Hybrid": ["D1 MSN", "D1 D2 Hybrid"],
    "PreMSN3_vs_PreMSN2": ["Pre MSN 3", "Pre MSN 2"],
    "D2_vs_PreMSN1": ["D2 MSN", "Pre MSN 1"],
}


def main(input_dir, output_dir, beta):
    input_dir, output_dir = Path(input_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(input_dir / "MSN_MELD_metadata.csv").set_index("cell")
    pca = pd.read_csv(input_dir / "MSN_MELD_PCA30.csv").set_index("cell").loc[meta.index]
    all_rows = []
    for name, annotations in PAIRS.items():
        pair_dir = output_dir / name
        pair_dir.mkdir(parents=True, exist_ok=True)
        keep = meta[LABEL_COL].isin(annotations)
        m = meta.loc[keep].copy()
        X = pca.loc[m.index].to_numpy(dtype=float)
        densities = meld.MELD(beta=beta, sample_normalize=True).fit_transform(
            X, m["stage"].to_numpy()
        )
        likelihoods = meld.utils.normalize_densities(densities)
        score = np.log2((likelihoods["late"] + 1e-12) /
                        (likelihoods["early"] + 1e-12))
        out = m.reset_index().copy()
        out["early_density"] = densities["early"].to_numpy()
        out["late_density"] = densities["late"].to_numpy()
        out["early_likelihood"] = likelihoods["early"].to_numpy()
        out["late_likelihood"] = likelihoods["late"].to_numpy()
        out["log2_late_vs_early"] = score
        out.to_csv(pair_dir / "per_cell_scores.csv", index=False)
        summary = out.groupby(LABEL_COL)["log2_late_vs_early"].agg(
            n_cells="size", mean_score="mean", median_score="median", sd_score="std")
        summary["fraction_late_enriched"] = out.groupby(LABEL_COL)[
            "log2_late_vs_early"].apply(lambda x: float((x > 0).mean()))
        summary = summary.reset_index()
        summary.insert(0, "comparison", name)
        summary.to_csv(pair_dir / "annotation_summary.csv", index=False)
        sample = (out.groupby(["sample", "gw", "age", "source", "stage",
                               LABEL_COL], as_index=False)
                  ["log2_late_vs_early"].mean()
                  .rename(columns={"log2_late_vs_early": "mean_meld_score"}))
        sample.to_csv(pair_dir / "sample_annotation_scores.csv", index=False)
        all_rows.append(summary)
    pd.concat(all_rows, ignore_index=True).to_csv(
        output_dir / "MELD_claim_pair_summary.csv", index=False)
    (output_dir / "MELD_claim_pair_settings.txt").write_text(
        f"beta={beta}\ninput_space=Seurat PCA dimensions 1-30\n"
        "condition=early (GW10/GW13) versus late (GW18/GW26)\n"
        "pairs=" + "; ".join(f"{k}: {', '.join(v)}" for k, v in PAIRS.items()) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--beta", type=float, default=60)
    args = parser.parse_args()
    main(args.input, args.output, args.beta)
