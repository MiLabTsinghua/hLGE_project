#!/usr/bin/env python
"""Run exploratory MELD on the MSN PCA manifold."""
from pathlib import Path
import argparse
import os

# The remote host exposes many CPU cores; keep graph construction stable.
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import numpy as np
import pandas as pd
import meld
from scipy.stats import t as t_dist

# Cell-type column of MSN_MELD_metadata.csv to group by.
LABEL_COL = "MSN_anno_v2"


def bh_adjust(pvalues):
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.minimum(ranked, 1.0)
    return out


def ols_with_source(df, response):
    y = df[response].to_numpy(float)
    stage = (df["stage"] == "late").astype(float).to_numpy()
    source = (df["source"] == "new").astype(float).to_numpy()
    X = np.column_stack([np.ones(len(df)), stage, source])
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    residual = y - X @ beta
    dof = len(y) - X.shape[1]
    sigma2 = float((residual @ residual) / dof)
    cov = sigma2 * np.linalg.inv(X.T @ X)
    se = float(np.sqrt(cov[1, 1]))
    t_value = float(beta[1] / se)
    p_value = float(2 * t_dist.sf(abs(t_value), dof))
    ci = (float(beta[1] - t_dist.ppf(0.975, dof) * se),
          float(beta[1] + t_dist.ppf(0.975, dof) * se))
    return {"coef_stage_late": float(beta[1]), "std_err": se,
            "t_value": t_value, "p_value": p_value,
            "ci_low": ci[0], "ci_high": ci[1], "n_samples": len(df)}


def main(input_dir, output_dir, beta):
    input_dir, output_dir = Path(input_dir), Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(input_dir / "MSN_MELD_metadata.csv").set_index("cell")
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
    per_cell.to_csv(output_dir / "MELD_per_cell_scores.csv", index=False)

    ann = per_cell.groupby(LABEL_COL, dropna=False)
    ann_summary = ann["log2_late_vs_early"].agg(
        n_cells="size", mean_score="mean", median_score="median", sd_score="std")
    ann_summary["fraction_late_enriched"] = ann["log2_late_vs_early"].apply(
        lambda x: float((x > 0).mean()))
    ann_summary.reset_index().to_csv(output_dir / "MELD_annotation_summary.csv", index=False)

    sample_ann = (per_cell.groupby(["sample", "gw", "age", "source", "stage",
                                    LABEL_COL], as_index=False)
                  ["log2_late_vs_early"].mean()
                  .rename(columns={"log2_late_vs_early": "mean_meld_score"}))
    sample_ann.to_csv(output_dir / "MELD_sample_annotation_scores.csv", index=False)

    rows = []
    for annotation, sub in sample_ann.groupby(LABEL_COL):
        stats = ols_with_source(sub, "mean_meld_score")
        rows.append({LABEL_COL: annotation, **stats})
    reg = pd.DataFrame(rows)
    reg["FDR_q"] = bh_adjust(reg["p_value"])
    reg.to_csv(output_dir / "MELD_sample_level_stage_results.csv", index=False)

    plot_df = per_cell.set_index("cell").join(umap).reset_index()
    plot_df.to_csv(output_dir / "MELD_plot_coordinates.csv", index=False)
    with open(output_dir / "MELD_settings.txt", "w") as handle:
        handle.write(f"beta={beta}\n")
        handle.write("input_space=Seurat PCA dimensions 1-30\n")
        handle.write("condition=early (GW10/GW13) versus late (GW18/GW26)\n")
        handle.write("score=log2(late likelihood / early likelihood)\n")
        handle.write("sample_level_model=mean score ~ stage + source\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--beta", type=float, default=60)
    args = parser.parse_args()
    main(args.input, args.output, args.beta)
