#!/usr/bin/env python3
"""Plot the finalized five-step CellOracle state-transition heatmaps."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd


STATE_ORDER = [
    "D1 matrix", "D1 striosome", "D1 D2 Hybrid", "D2 matrix",
    "D2 striosome", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3",
]
PALETTE = LinearSegmentedColormap.from_list(
    "blue_black_gold_20_35",
    [(0.0, "#2D7FA8"), (0.20, "#2D7FA8"), (0.35, "#111111"), (1.0, "#FFC15E")],
)


def plot_one(csv_path: Path, output_dir: Path, gene: str) -> tuple[Path, Path]:
    proportions = pd.read_csv(csv_path, index_col=0)
    if proportions.shape != (8, 8):
        raise ValueError(f"Expected an 8x8 transition matrix in {csv_path}; got {proportions.shape}")
    proportions = proportions.reindex(index=STATE_ORDER, columns=STATE_ORDER)
    if proportions.isna().any().any() or (proportions.to_numpy() < 0).any():
        raise ValueError(f"Unexpected missing or negative proportions in {csv_path}")
    if not np.allclose(proportions.sum(axis=1).to_numpy(), 1.0, atol=1e-6):
        raise ValueError(f"Rows are not normalized to 1 in {csv_path}")

    output_dir.mkdir(parents=True, exist_ok=True)
    stem = output_dir / f"{gene}_step05_nprop3_KO_palette_clean_blueblack20_35"
    fig, ax = plt.subplots(figsize=(9.6, 8.2))
    image = ax.imshow(proportions.to_numpy(), cmap=PALETTE, vmin=0, vmax=1, aspect="equal")
    ax.set_xticks(np.arange(8), labels=STATE_ORDER, rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks(np.arange(8), labels=STATE_ORDER)
    ax.set_xlabel("Cell state after 5 steps")
    ax.set_ylabel("Starting cell state")
    ax.set_title(f"{gene} knockout: cell-state transition after 5 steps")
    ax.set_xticks(np.arange(-0.5, 8, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, 8, 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=1.0)
    ax.tick_params(which="minor", bottom=False, left=False)
    colorbar = fig.colorbar(image, ax=ax, fraction=0.045, pad=0.04, ticks=np.linspace(0, 1, 11))
    colorbar.ax.set_yticklabels([f"{v:.0%}" for v in np.linspace(0, 1, 11)])
    colorbar.set_label("Fraction of simulated trajectories")
    fig.tight_layout()
    fig.savefig(stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    return stem.with_suffix(".png"), stem.with_suffix(".pdf")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", type=Path, required=True, help="MSN_ATAC_GW12_only_oracle directory")
    parser.add_argument("--genes", nargs="+", required=True)
    args = parser.parse_args()
    for gene in args.genes:
        csv_path = (
            args.base / f"{gene}_MSN_annotated_0923" / "fate_transition_matrices"
            / f"{gene}_early_steps" / f"{gene}_step05_nprop3_KO_row_proportions.csv"
        )
        png, pdf = plot_one(csv_path, csv_path.parent, gene)
        print(f"{gene}: {png} | {pdf}")


if __name__ == "__main__":
    main()
