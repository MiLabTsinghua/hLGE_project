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
    coords = pd.read_csv(result_dir / "MELD_L2_plot_coordinates.csv")
    vmax = max(float(coords["log2_GW26_vs_pre_GW26"].abs().quantile(0.98)), 0.1)
    fig, ax = plt.subplots(figsize=(7, 6))
    sc = ax.scatter(coords["UMAP1"], coords["UMAP2"],
                    c=coords["log2_GW26_vs_pre_GW26"], cmap="coolwarm",
                    vmin=-vmax, vmax=vmax, s=1, linewidths=0, rasterized=True)
    ax.set_title("L2 MELD score: GW26 versus pre-GW26")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    fig.colorbar(sc, ax=ax, label="log2(GW26 / pre-GW26 likelihood)")
    fig.tight_layout()
    fig.savefig(figure_dir / "MELD_L2_GW26_vs_pre_GW26_UMAP.png", dpi=300)
    fig.savefig(figure_dir / "MELD_L2_GW26_vs_pre_GW26_UMAP.pdf")
    plt.close(fig)

    ann = pd.read_csv(result_dir / "MELD_L2_annotation_summary.csv").sort_values("mean_score")
    fig, ax = plt.subplots(figsize=(7, 4.5))
    colors = ["#3b6fb6" if x < 0 else "#c94c4c" for x in ann["mean_score"]]
    ax.barh(ann["L2_annotation"], ann["mean_score"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Mean log2(GW26 / pre-GW26 likelihood)")
    ax.set_title("L2 MELD score by annotation")
    fig.tight_layout()
    fig.savefig(figure_dir / "MELD_L2_annotation_summary.png", dpi=300)
    fig.savefig(figure_dir / "MELD_L2_annotation_summary.pdf")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True)
    parser.add_argument("--figures", required=True)
    args = parser.parse_args()
    main(args.results, args.figures)
