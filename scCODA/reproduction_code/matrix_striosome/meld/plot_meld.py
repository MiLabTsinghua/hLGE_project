#!/usr/bin/env python
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def main(result_dir, figure_dir):
    result_dir, figure_dir = Path(result_dir), Path(figure_dir)
    figure_dir.mkdir(parents=True, exist_ok=True)
    coords = pd.read_csv(result_dir / "MELD_matrix_striosome_plot_coordinates.csv")
    vmax = max(float(coords["log2_late_vs_early"].abs().quantile(0.98)), 0.1)
    fig, ax = plt.subplots(figsize=(7, 6))
    sc = ax.scatter(coords["UMAP1"], coords["UMAP2"], c=coords["log2_late_vs_early"],
                    cmap="coolwarm", vmin=-vmax, vmax=vmax, s=1,
                    linewidths=0, rasterized=True)
    ax.set_title("Matrix/Striosome MELD score: late versus early")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    fig.colorbar(sc, ax=ax, label="log2(late / early likelihood)")
    fig.tight_layout()
    fig.savefig(figure_dir / "MELD_Matrix_Striosome_late_vs_early_UMAP.png", dpi=300)
    fig.savefig(figure_dir / "MELD_Matrix_Striosome_late_vs_early_UMAP.pdf")
    plt.close(fig)

    comp = pd.read_csv(result_dir / "MELD_matrix_striosome_compartment_summary.csv")
    fig, ax = plt.subplots(figsize=(6, 4))
    colors = ["#3b6fb6" if x < 0 else "#c94c4c" for x in comp["mean_score"]]
    ax.bar(comp["compartment"], comp["mean_score"], color=colors)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_ylabel("Mean log2(late / early likelihood)")
    ax.set_title("Matrix/Striosome MELD summary")
    fig.tight_layout()
    fig.savefig(figure_dir / "MELD_Matrix_Striosome_summary.png", dpi=300)
    fig.savefig(figure_dir / "MELD_Matrix_Striosome_summary.pdf")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True)
    parser.add_argument("--figures", required=True)
    args = parser.parse_args()
    main(args.results, args.figures)
