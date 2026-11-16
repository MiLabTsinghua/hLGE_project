#!/usr/bin/env python3
"""Create a CellOracle Markov cell-state transition matrix from a saved Oracle."""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import celloracle as co


DEFAULT_ORDER = [
    "D1 matrix",
    "D1 striosome",
    "D1 D2 Hybrid",
    "D2 matrix",
    "D2 striosome",
    "Pre MSN 1",
    "Pre MSN 2",
    "Pre MSN 3",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--oracle", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gene", default="DACH1")
    parser.add_argument("--cluster-column", default="MSN_anno_strio_matrix_preMSN")
    parser.add_argument("--n-steps", type=int, default=500)
    parser.add_argument("--checkpoints", type=int, nargs="+", default=[5],
                        help="Save transition matrices at these Markov steps from one run (default: 5).")
    parser.add_argument("--n-duplication", type=int, default=5)
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument("--n-neighbors", type=int, default=200)
    return parser.parse_args()


def transition_table(
    oracle: co.Oracle, cluster_column: str, random: bool, order: list[str], endpoint_step: int = -1
) -> pd.DataFrame:
    paths = oracle.summarize_mc_results_by_cluster(
        cluster_use=cluster_column, random=random
    )
    start = paths.iloc[:, 0].astype(str).to_numpy()
    if endpoint_step >= paths.shape[1]:
        raise ValueError(f"Requested step {endpoint_step}, but only {paths.shape[1] - 1} steps were simulated")
    endpoint = paths.iloc[:, endpoint_step].astype(str).to_numpy()
    observed = list(dict.fromkeys(start.tolist() + endpoint.tolist()))
    complete_order = [label for label in order if label in observed]
    complete_order.extend(label for label in observed if label not in complete_order)
    return pd.crosstab(
        pd.Series(start, name="from_state"),
        pd.Series(endpoint, name="to_state"),
    ).reindex(index=complete_order, columns=complete_order, fill_value=0)


def plot_matrix(matrix: pd.DataFrame, gene: str, n_steps: int, path: Path) -> None:
    proportions = matrix.div(matrix.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    fig, ax = plt.subplots(figsize=(9.6, 8.2))
    image = ax.imshow(proportions.to_numpy(), cmap="viridis", vmin=0, vmax=1, aspect="equal")
    ax.set_xticks(np.arange(len(proportions.columns)))
    ax.set_yticks(np.arange(len(proportions.index)))
    ax.set_xticklabels(proportions.columns, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticklabels([f"From {label}" for label in proportions.index])
    ax.set_xlabel("Predicted endpoint state")
    ax.set_ylabel("Starting state")
    ax.set_title(f"{gene} knockout: predicted cell-state transitions\nCellOracle Markov simulation ({n_steps} steps)")
    ax.set_xticks(np.arange(-0.5, len(proportions.columns), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(proportions.index), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.0)
    ax.tick_params(which="minor", bottom=False, left=False)
    cbar = fig.colorbar(image, ax=ax, fraction=0.045, pad=0.04)
    cbar.set_label("Proportion of simulated trajectories")
    for row in range(proportions.shape[0]):
        for col in range(proportions.shape[1]):
            value = proportions.iat[row, col]
            if value >= 0.04:
                ax.text(
                    col,
                    row,
                    f"{100 * value:.0f}%",
                    ha="center",
                    va="center",
                    color="white" if value > 0.52 else "black",
                    fontsize=8,
                )
    fig.tight_layout()
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    proportions.to_csv(path.with_name(path.name + "_row_proportions.csv"))


def plot_checkpoints(matrices: dict[int, pd.DataFrame], gene: str, path: Path, delta: bool = False) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(15, 13), constrained_layout=True)
    axes = axes.ravel()
    cmap = "coolwarm" if delta else "viridis"
    vmin, vmax = (-1, 1) if delta else (0, 1)
    image = None
    for ax, (step, matrix) in zip(axes, matrices.items()):
        image = ax.imshow(matrix.to_numpy(), cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal")
        ax.set_title(f"After {step} Markov step{'s' if step != 1 else ''}")
        ax.set_xticks(np.arange(len(matrix.columns)))
        ax.set_yticks(np.arange(len(matrix.index)))
        ax.set_xticklabels(matrix.columns, rotation=45, ha="right", rotation_mode="anchor", fontsize=8)
        ax.set_yticklabels([f"From {label}" for label in matrix.index], fontsize=8)
        ax.set_xlabel("Predicted endpoint state")
        ax.set_ylabel("Starting state")
        ax.set_xticks(np.arange(-0.5, len(matrix.columns), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(matrix.index), 1), minor=True)
        ax.grid(which="minor", color="white", linewidth=0.8)
        ax.tick_params(which="minor", bottom=False, left=False)
        for row in range(matrix.shape[0]):
            for col in range(matrix.shape[1]):
                value = matrix.iat[row, col]
                should_label = abs(value) >= 0.02 if delta else value >= 0.02
                if should_label:
                    label = f"{100 * value:+.0f} pp" if delta else f"{100 * value:.0f}%"
                    ax.text(col, row, label, ha="center", va="center", fontsize=7,
                            color="white" if (value > 0.52 if not delta else abs(value) > 0.5) else "black")
    for ax in axes[len(matrices):]:
        ax.set_visible(False)
    fig.suptitle(
        f"{gene} KO: {('KO minus randomized control' if delta else 'predicted early cell-state transitions')}\n"
        "CellOracle Markov simulation",
        fontsize=14,
    )
    cbar = fig.colorbar(image, ax=axes[:len(matrices)].tolist(), fraction=0.035, pad=0.025)
    cbar.set_label("Difference in trajectory proportion" if delta else "Proportion of simulated trajectories")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if not args.oracle.exists():
        raise FileNotFoundError(args.oracle)

    print(f"CellOracle {co.__version__}; loading {args.oracle}", flush=True)
    oracle = co.load_hdf5(str(args.oracle))
    if args.cluster_column not in oracle.adata.obs:
        raise KeyError(f"Missing obs label: {args.cluster_column}")
    if getattr(oracle, "transition_prob", None) is None:
        raise RuntimeError("Saved Oracle has no perturbation transition probabilities.")
    perturbation = getattr(oracle, "perturb_condition", None)
    if perturbation is not None:
        gene_values = {str(k).upper(): float(v) for k, v in perturbation.items()}
        if args.gene.upper() not in gene_values or gene_values[args.gene.upper()] != 0:
            raise RuntimeError(f"Oracle perturbation does not match {args.gene} KO: {perturbation}")

    print(f"Loaded {oracle.adata.n_obs:,} cells; labels={oracle.adata.obs[args.cluster_column].nunique()}", flush=True)
    if args.checkpoints and any(step < 1 for step in args.checkpoints):
        raise ValueError("Checkpoints must be positive Markov steps")
    n_steps = max(args.checkpoints) if args.checkpoints else args.n_steps
    print("Running CellOracle Markov-chain simulation with randomized control...", flush=True)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        oracle.run_markov_chain_simulation(
            n_steps=n_steps,
            n_duplication=args.n_duplication,
            seed=args.seed,
            calculate_randomized=True,
        )
    for warning in caught:
        print(f"Warning: {warning.message}", flush=True)

    labels = [
        str(x)
        for x in oracle.adata.obs[args.cluster_column].astype("category").cat.categories
    ]
    labels = [x for x in DEFAULT_ORDER if x in labels] + [x for x in labels if x not in DEFAULT_ORDER]
    if args.checkpoints:
        steps = sorted(set(args.checkpoints))
        ko_by_step, random_by_step, delta_by_step = {}, {}, {}
        for step in steps:
            ko_counts = transition_table(oracle, args.cluster_column, False, labels, step)
            random_counts = transition_table(oracle, args.cluster_column, True, labels, step)
            ko_props = ko_counts.div(ko_counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
            random_props = random_counts.div(random_counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
            delta_props = ko_props.subtract(random_props, fill_value=0)
            ko_by_step[step], random_by_step[step], delta_by_step[step] = ko_props, random_props, delta_props
            stem = args.output / f"{args.gene}_step{step:02d}_nprop3"
            ko_counts.to_csv(stem.with_name(stem.name + "_KO_counts.csv"))
            random_counts.to_csv(stem.with_name(stem.name + "_random_control_counts.csv"))
            ko_props.to_csv(stem.with_name(stem.name + "_KO_row_proportions.csv"))
            random_props.to_csv(stem.with_name(stem.name + "_random_control_row_proportions.csv"))
            delta_props.to_csv(stem.with_name(stem.name + "_KO_minus_random_proportions.csv"))
        plot_checkpoints(
            ko_by_step, args.gene,
            args.output / f"{args.gene}_ALL_MSN_early_steps_nprop3_KO",
        )
        plot_checkpoints(
            delta_by_step, args.gene,
            args.output / f"{args.gene}_ALL_MSN_early_steps_nprop3_KO_minus_random",
            delta=True,
        )
        config = {
            "oracle_file": str(args.oracle), "perturbation": repr(perturbation),
            "cell_label_column": args.cluster_column, "n_cells_in_oracle": int(oracle.adata.n_obs),
            "n_propagation": 3, "n_steps_simulated": n_steps, "reported_checkpoints": steps,
            "n_duplication": args.n_duplication, "seed": args.seed,
            "n_neighbors_used_to_build_saved_transition_probabilities": args.n_neighbors,
            "transition_probabilities_reused_from_saved_oracle": True,
            "randomized_transition_control": True, "celloracle_version": co.__version__,
            "matrix_definition": "Rows are starting labels; columns are labels at the selected Markov step; each row normalized to proportions. Starting cells are the uniformly sampled UMAP-grid cells selected by CellOracle.",
            "caution": "Model-predicted state bias, not observed lineage conversion. Randomized control is not a no-perturbation WT baseline. Markov simulation API is deprecated in CellOracle 0.20.0.",
        }
        config_path = args.output / f"{args.gene}_early_steps_run_config.json"
        config_path.write_text(json.dumps(config, indent=2), encoding="utf-8")
        print(f"Saved early-step figures and tables under {args.output}", flush=True)
        primary_step = 10 if 10 in steps else steps[-1]
        print(f"Primary checkpoint ({primary_step} steps):\n"
              f"{ko_by_step[primary_step].to_string(float_format=lambda x: f'{x:.3f}')}", flush=True)
        return
    ko_counts = transition_table(oracle, args.cluster_column, random=False, order=labels)
    random_counts = transition_table(oracle, args.cluster_column, random=True, order=labels)
    ko_props = ko_counts.div(ko_counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    random_props = random_counts.div(random_counts.sum(axis=1).replace(0, np.nan), axis=0).fillna(0)
    delta_props = ko_props.subtract(random_props, fill_value=0)

    stem = args.output / f"{args.gene}_ALL_MSN_fate_transition_nprop3"
    ko_counts.to_csv(stem.with_name(stem.name + "_KO_counts.csv"))
    random_counts.to_csv(stem.with_name(stem.name + "_random_control_counts.csv"))
    ko_props.to_csv(stem.with_name(stem.name + "_KO_row_proportions.csv"))
    random_props.to_csv(stem.with_name(stem.name + "_random_control_row_proportions.csv"))
    delta_props.to_csv(stem.with_name(stem.name + "_KO_minus_random_proportions.csv"))
    plot_matrix(ko_counts, args.gene, args.n_steps, stem)

    config = {
        "oracle_file": str(args.oracle),
        "perturbation": repr(perturbation),
        "cell_label_column": args.cluster_column,
        "n_cells_in_oracle": int(oracle.adata.n_obs),
        "n_propagation": 3,
        "n_steps": args.n_steps,
        "n_duplication": args.n_duplication,
        "seed": args.seed,
        "n_neighbors_used_to_build_saved_transition_probabilities": args.n_neighbors,
        "knn_random": True,
        "sampled_fraction_for_saved_transition_probabilities": 1.0,
        "sigma_corr_for_saved_embedding_shift": 0.05,
        "transition_probabilities_reused_from_saved_oracle": True,
        "randomized_transition_control": True,
        "celloracle_version": co.__version__,
        "matrix_definition": "Rows are starting labels; columns are Markov-simulated endpoint labels; each row normalized to proportions. Markov starting cells are the uniformly sampled UMAP-grid cells selected by CellOracle.",
        "caution": "Model-predicted state bias, not observed lineage conversion; Markov simulation API is deprecated in CellOracle 0.20.0 but retained here to reproduce the documented transition-table workflow.",
    }
    (args.output / f"{args.gene}_fate_transition_run_config.json").write_text(
        json.dumps(config, indent=2), encoding="utf-8"
    )
    print(f"Saved matrix: {stem.with_suffix('.png')}", flush=True)
    print(ko_props.to_string(float_format=lambda x: f"{x:.3f}"), flush=True)


if __name__ == "__main__":
    main()
