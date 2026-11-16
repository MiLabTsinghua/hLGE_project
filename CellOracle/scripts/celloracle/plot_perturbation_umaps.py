import argparse
from pathlib import Path

import celloracle as co
import matplotlib.pyplot as plt
import numpy as np


GENES = ["DACH1", "FOXP1", "NPAS3", "PBX3", "NFIB"]
QUIVER_SCALE = 25
SCALE_VECTOR = 1.0
GRID_N = 40
MIN_CELLS_PER_BIN = 3

PALETTE = {
    "Pre MSN 3": "#C73E1D", "Pre MSN 2": "#9E9D24",
    "D1 D2 Hybrid": "#5C6BC0", "Pre MSN 1": "#6A4C93",
    "D1 striosome": "#00f2f7", "D1 matrix": "#9b4aff",
    "D2 striosome": "#00993e", "D2 matrix": "#e3007f",
}


def draw_one(base: Path, gene: str) -> None:
    out = base / f"{gene}_MSN_annotated_0923"
    oracle = co.load_hdf5(file_path=str(
        out / f"MSN_{gene}_CellOracle_GW12_strio_matrix_PreMSN_ALL_MSN.celloracle.oracle"
    ))
    xy = np.asarray(oracle.embedding)
    delta = np.asarray(oracle.delta_embedding)
    labels = oracle.adata.obs["MSN_anno_strio_matrix_preMSN"].astype(str).to_numpy()

    x_edges = np.linspace(xy[:, 0].min(), xy[:, 0].max(), GRID_N + 1)
    y_edges = np.linspace(xy[:, 1].min(), xy[:, 1].max(), GRID_N + 1)
    gx = np.clip(np.searchsorted(x_edges, xy[:, 0], side="right") - 1, 0, GRID_N - 1)
    gy = np.clip(np.searchsorted(y_edges, xy[:, 1], side="right") - 1, 0, GRID_N - 1)
    flat = gy * GRID_N + gx
    _, inverse = np.unique(flat, return_inverse=True)
    n_bins = int(inverse.max()) + 1
    counts = np.bincount(inverse, minlength=n_bins)
    valid = counts >= MIN_CELLS_PER_BIN

    def bin_mean(values):
        return np.bincount(inverse, weights=values, minlength=n_bins) / counts

    arrow_x = bin_mean(xy[:, 0])[valid]
    arrow_y = bin_mean(xy[:, 1])[valid]
    arrow_dx = bin_mean(delta[:, 0])[valid]
    arrow_dy = bin_mean(delta[:, 1])[valid]

    fig, ax = plt.subplots(figsize=(9, 8), dpi=220)
    for label, color in PALETTE.items():
        ix = np.flatnonzero(labels == label)
        if len(ix):
            ax.scatter(
                xy[ix, 0], xy[ix, 1], s=2.0, c=color, alpha=0.78,
                edgecolors="none", linewidths=0, rasterized=True,
                label=f"{label} (n={len(ix)})",
            )

    arrow_kwargs = dict(
        color="#202020", alpha=1.0, scale=QUIVER_SCALE, width=0.004,
        headwidth=3.2, headlength=4.8, headaxislength=4.0,
        linewidth=0, edgecolors="none", minlength=0.02,
    )
    ax.quiver(arrow_x, arrow_y, arrow_dx, arrow_dy, rasterized=True, **arrow_kwargs)
    ax.set_aspect("equal", adjustable="datalim")

    # Reference arrow uses exactly the same quiver mapping as the field arrows.
    xlim, ylim = ax.get_xlim(), ax.get_ylim()
    x0 = xlim[0] + 0.06 * (xlim[1] - xlim[0])
    y0 = ylim[0] + 0.07 * (ylim[1] - ylim[0])
    ax.quiver(x0, y0, SCALE_VECTOR, 0.0, **arrow_kwargs)
    ax.text(
        x0, y0 + 0.55, "reference: |Δembedding| = 1.0",
        fontsize=8, color="#202020", ha="left", va="bottom",
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.82, pad=2.5),
    )

    ax.set_title(f"{gene} KO predicted cell-state shift in ALL MSN, n=3")
    ax.set_xlabel("X_umap_cca_1")
    ax.set_ylabel("X_umap_cca_2")
    ax.legend(frameon=False, fontsize=7, markerscale=3, loc="best")
    fig.tight_layout()
    pdf = out / f"{gene}_ALL_MSN_KO_embedding_shift_clean_with_scale.pdf"
    png = out / f"{gene}_ALL_MSN_KO_embedding_shift_clean_with_scale.png"
    fig.savefig(pdf, bbox_inches="tight")
    fig.savefig(png, bbox_inches="tight", dpi=220)
    plt.close(fig)
    print(f"saved {gene}: {pdf} {png}; arrows={len(arrow_x)}; scale={QUIVER_SCALE}; reference={SCALE_VECTOR}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Plot the finalized GW12 MSN CellOracle embedding-shift fields.")
    parser.add_argument("--base", type=Path, required=True, help="GW12-only CellOracle result directory")
    parser.add_argument("--genes", nargs="+", default=GENES)
    args = parser.parse_args()
    for gene in args.genes:
        draw_one(args.base, gene)
