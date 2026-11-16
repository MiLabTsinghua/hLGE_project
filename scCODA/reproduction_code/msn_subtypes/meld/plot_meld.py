#!/usr/bin/env python
"""Create compact reviewer-facing MELD figures."""
from pathlib import Path
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

# Cell-type column carried by the MELD result tables.
LABEL_COL = "MSN_anno_v2"


def main(result_dir, figure_dir):
    result_dir, figure_dir = Path(result_dir), Path(figure_dir)
    figure_dir.mkdir(parents=True, exist_ok=True)
    coords = pd.read_csv(result_dir / "MELD_plot_coordinates.csv")
    fig, ax = plt.subplots(figsize=(7, 6))
    v = max(float(coords["log2_late_vs_early"].abs().quantile(0.98)), 0.1)
    sc = ax.scatter(coords["UMAP1"], coords["UMAP2"],
                    c=coords["log2_late_vs_early"], cmap="coolwarm",
                    vmin=-v, vmax=v, s=1, linewidths=0, rasterized=True)
    ax.set_title("MELD score: late versus early MSN state density")
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    fig.colorbar(sc, ax=ax, label="log2(late / early likelihood)")
    fig.tight_layout()
    fig.savefig(figure_dir / "MELD_MSN_late_vs_early_UMAP.png", dpi=300)
    fig.savefig(figure_dir / "MELD_MSN_late_vs_early_UMAP.pdf")
    plt.close(fig)

    ann = pd.read_csv(result_dir / "MELD_annotation_summary.csv").sort_values("mean_score")
    fig, ax = plt.subplots(figsize=(8, 4.5))
    colors = ["#3b6fb6" if x < 0 else "#c94c4c" for x in ann["mean_score"]]
    ax.barh(ann[LABEL_COL], ann["mean_score"], color=colors)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_xlabel("Mean log2(late / early MELD likelihood)")
    ax.set_title("MELD score by MSN annotation")
    fig.tight_layout()
    fig.savefig(figure_dir / "MELD_MSN_annotation_summary.png", dpi=300)
    fig.savefig(figure_dir / "MELD_MSN_annotation_summary.pdf")
    plt.close(fig)

    pair_file = result_dir / "claim_pairs" / "MELD_claim_pair_summary.csv"
    if pair_file.exists():
        pair = pd.read_csv(pair_file)
        comparisons = list(pair["comparison"].drop_duplicates())
        fig, axes = plt.subplots(1, len(comparisons), figsize=(12, 4.5), sharex=False)
        if len(comparisons) == 1:
            axes = [axes]
        for ax, comparison in zip(axes, comparisons):
            sub = pair[pair["comparison"] == comparison].sort_values("mean_score")
            colors = ["#3b6fb6" if x < 0 else "#c94c4c" for x in sub["mean_score"]]
            ax.barh(sub[LABEL_COL], sub["mean_score"], color=colors)
            ax.axvline(0, color="black", linewidth=0.8)
            ax.set_title(comparison.replace("_", "\n"))
            ax.set_xlabel("Mean log2(late / early)")
        fig.suptitle("Claim-oriented pairwise MELD summaries")
        fig.tight_layout()
        fig.savefig(figure_dir / "MELD_MSN_claim_pair_summary.png", dpi=300)
        fig.savefig(figure_dir / "MELD_MSN_claim_pair_summary.pdf")
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", required=True)
    parser.add_argument("--figures", required=True)
    args = parser.parse_args()
    main(args.results, args.figures)
