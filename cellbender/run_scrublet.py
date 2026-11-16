#!/usr/bin/env python3
"""
01_remove_doublet — Scrublet-based doublet detection & removal
===============================================================
Runs Scrublet on CellBender-filtered count matrices to identify and remove
doublets. Operates on two batches (new / previous), each containing multiple
gestational-week samples (GW10, GW13, GW18, GW26).

Input
-----
- New batch   : LGE_new_cellbender_results / GW{week} / GW{week}_cellbender_filtered.h5
- Previous batch: LGE_previous_cellbender_results / GW{week} /
                  GW{week}_cellbender_filtered.h5       (GW10 only)
                  GW{week}_cellbender.h5  → filtered on-the-fly (GW13/18/26)

Output
------
Per-sample outputs under `01_remove_doublet/data/`:
  {sample}_raw.h5ad             – AnnData with doublet_score & predicted_doublet columns
  {sample}_singlets_only.h5ad   – AnnData containing only singlet cells
Per-sample QC figures under `01_remove_doublet/figures/`:
  {sample}_doublet_histogram.pdf
  {sample}_doublet_umap.pdf

Environment: conda activate cellbender
"""

import os, sys, gc, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import scanpy as sc
import scrublet as scr

warnings.filterwarnings("ignore")

# ── Paths ──────────────────────────────────────────────────────────────────
DATA_ROOT   = Path("/home/cyf/LGE_review/data")
NEW_DIR     = DATA_ROOT / "LGE_new_cellbender_results"
PREV_DIR    = DATA_ROOT / "LGE_previous_cellbender_results"
OUTPUT_DIR  = Path("/home/cyf/LGE_review/hirechical_anno/01_remove_doublet")
DATA_OUT    = OUTPUT_DIR / "data"
FIG_OUT     = OUTPUT_DIR / "figures"
DATA_OUT.mkdir(parents=True, exist_ok=True)
FIG_OUT.mkdir(parents=True, exist_ok=True)

# ── Parameters ─────────────────────────────────────────────────────────────
# 10X doublet-rate formula: ~0.8 % per 1 000 cells loaded (10X user guide).
# Scrublet expected_doublet_rate: Bayesian prior for the doublet fraction.
# We use a linear fit from the 10X official table:
#   16 000 cells loaded → 7.6 %   |  14 400 → 6.9 %   |  12 800 → 6.1 %
# Fit: rate = 4.6875e-6 * n_cells + 0.001  (R² = 1.000)
#
# Post-CellBender data loses the ambient-RNA signal that creates the classic
# bimodal score histogram.  When the auto-threshold is unreasonable we fall
# back to the expected-rate quantile.
MIN_GENE_VARIABILITY_PCTL = 85   # keep top 85th percentile highly-variable genes
N_PRIN_COMPS = 30                # PCA components for the kNN classifier
MIN_COUNTS = 2
MIN_CELLS = 3

def compute_expected_doublet_rate(n_cells: int) -> float:
    """Linear fit from 10X official table (cells loaded → multiplet rate)."""
    rate = 4.6875e-6 * n_cells + 0.001
    return min(max(rate, 0.03), 0.20)  # clamp to [3%, 20%]
RANDOM_STATE = 42


# ── Helper: find the filtered .h5 file (handles naming variants) ──────────
def find_filtered_h5(root: Path, gw: str) -> "Path | None":
    """
    Try common naming conventions for the CellBender filtered output.
    Returns the first existing path, or None.
    """
    candidates = [
        root / gw / f"{gw}_cellbender_filtered.h5",
        root / gw / "cellbender_filtered.h5",
    ]
    for p in candidates:
        if p.exists():
            return p
    return None


def find_cellbender_h5(root: Path, gw: str) -> "Path | None":
    """Try common naming conventions for the full CellBender .h5."""
    candidates = [
        root / gw / f"{gw}_cellbender.h5",
        root / gw / "cellbender.h5",
    ]
    for p in candidates:
        if p.exists():
            return p
    return None
def load_filtered_h5(h5_path: Path) -> sc.AnnData:
    """Load a 10X-format .h5 and return raw-count AnnData."""
    print(f"    Loading {h5_path.name} ...")
    adata = sc.read_10x_h5(h5_path)
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    print(f"      {adata.n_obs} cells × {adata.n_vars} genes")
    return adata


# ── Helper: extract filtered matrix from a full cellbender.h5 ──────────────
def extract_filtered_from_cellbender_h5(cellbender_h5: Path, prob_cutoff: float = 0.5) -> sc.AnnData:
    """
    cellbender.h5 contains the full droplet × gene matrix plus latent vars.
    We subset to barcodes with cell_probability > prob_cutoff (default 0.5),
    matching the standard cellbender remove-background output.
    """
    import h5py
    from scipy import sparse

    print(f"    Extracting from {cellbender_h5.name} (prob > {prob_cutoff}) ...")
    with h5py.File(cellbender_h5, "r") as f:
        # ── 1.  Read the FULL count matrix ──
        m = f["matrix"]
        n_genes, n_total_droplets = m["shape"][:]
        data   = m["data"][:]
        indices = m["indices"][:]
        indptr  = m["indptr"][:]

        # 10X v3: CSC matrix with genes as rows, barcodes as cols
        X_full = sparse.csc_matrix(
            (data, indices, indptr),
            shape=(n_genes, n_total_droplets),
        )

        all_barcodes = m["barcodes"][:].astype(str)
        gene_ids     = m["features/id"][:].astype(str)
        gene_names   = m["features/name"][:].astype(str)

        # ── 2.  Subset to analyzed barcodes & filter by cell_prob ──
        analyzed_inds = f["metadata/barcodes_analyzed_inds"][:]    # int indices
        cell_prob     = f["droplet_latents/cell_probability"][:]   # one per analyzed
        keep_mask     = cell_prob > prob_cutoff

        filtered_inds  = analyzed_inds[keep_mask]                  # column indices
        keep_barcodes  = all_barcodes[filtered_inds]
        # Slice columns (barcodes), then transpose → cells × genes CSR
        X_filtered     = X_full[:, filtered_inds].T.tocsr()

    print(f"      {X_filtered.shape[0]} cells (prob > {prob_cutoff}) × {X_filtered.shape[1]} genes")

    adata = sc.AnnData(
        X_filtered,
        obs=pd.DataFrame(index=keep_barcodes),
        var=pd.DataFrame({"gene_ids": gene_ids}, index=gene_names),
    )
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return adata


# ── Helper: run Scrublet on one sample ─────────────────────────────────────
def run_scrublet(adata: sc.AnnData, sample_id: str) -> sc.AnnData:
    """
    Run Scrublet on raw (CellBender-filtered) counts.

    Post-CellBender data loses the ambient-RNA signal that Scrublet relies on,
    so auto-thresholds are unreliable.  We instead use a quantile cutoff:
    the expected doublet rate is computed from the 10X-table linear fit
    (16 k→7.6 %, 14.4 k→6.9 %, 12.8 k→6.1 %), and cells with scores in the
    top `expected_rate` fraction are called as doublets.

    Adds adata.obs columns:
      - doublet_score
      - predicted_doublet
    """
    n_cells = adata.n_obs

    # Expected doublet rate from 10X-table linear fit
    expected_rate = compute_expected_doublet_rate(n_cells)
    print(f"    n_cells={n_cells}, expected_doublet_rate={expected_rate:.3f} "
          f"(≈{expected_rate*n_cells:.0f} cells)")

    scrub = scr.Scrublet(
        adata.X,
        expected_doublet_rate=expected_rate,
        random_state=RANDOM_STATE,
    )

    doublet_scores, predicted_doublets = scrub.scrub_doublets(
        min_counts=MIN_COUNTS,
        min_cells=MIN_CELLS,
        min_gene_variability_pctl=MIN_GENE_VARIABILITY_PCTL,
        n_prin_comps=N_PRIN_COMPS,
    )

    # ── Quantile-based threshold (10X linear fit) ──────────────────────────
    quantile = 1.0 - expected_rate
    final_threshold = np.quantile(doublet_scores, quantile)
    predicted_doublets = doublet_scores > final_threshold
    print(f"    quantile={quantile:.3f} → threshold={final_threshold:.4f}")

    adata.obs["doublet_score"]     = doublet_scores
    adata.obs["predicted_doublet"]  = predicted_doublets.astype(bool)

    n_doublets = predicted_doublets.sum()
    pct = 100. * n_doublets / n_cells
    print(f"    Final: {n_doublets} doublets ({pct:.1f} %), "
          f"threshold={final_threshold:.4f} [quantile]")

    # ── Diagnostic plots ───────────────────────────────────────────────────
    fig, axes = plt.subplots(1, 3, figsize=(18, 4))

    # [1] Observed scores + threshold
    axes[0].hist(doublet_scores, bins=50, color="gray", edgecolor="white", alpha=0.8)
    axes[0].axvline(final_threshold, color="red", ls="--", lw=1.5,
                    label=f"quantile thr={final_threshold:.3f}")
    axes[0].set_xlabel("Doublet score"); axes[0].set_ylabel("# cells")
    axes[0].set_title(f"{sample_id} — doublet scores")
    axes[0].legend(fontsize=8)

    # [2] Observed + simulated overlay
    sim_scores = scrub.doublet_scores_sim_
    if sim_scores is not None:
        axes[1].hist(sim_scores, bins=50, color="orange", edgecolor="white",
                     alpha=0.6, label="simulated doublets")
        axes[1].hist(doublet_scores, bins=50, color="gray", edgecolor="white",
                     alpha=0.5, label="observed cells")
        axes[1].axvline(final_threshold, color="red", ls="--", lw=1.5)
        axes[1].set_xlabel("Doublet score"); axes[1].set_ylabel("# cells")
        axes[1].set_title(f"{sample_id} — obs + sim overlay")
        axes[1].legend(fontsize=8)

    # [3] Score vs total UMIs, coloured by prediction
    total_umi = np.array(adata.X.sum(axis=1)).ravel()
    is_doublet = predicted_doublets.astype(bool)
    axes[2].scatter(total_umi[~is_doublet], doublet_scores[~is_doublet],
                    c="#1f77b4", s=1, alpha=0.3, rasterized=True, label="singlet")
    axes[2].scatter(total_umi[is_doublet], doublet_scores[is_doublet],
                    c="#d62728", s=3, alpha=0.8, rasterized=True, label="doublet")
    axes[2].axhline(final_threshold, color="red", ls="--", lw=1.5)
    axes[2].set_xlabel("Total UMIs"); axes[2].set_ylabel("Doublet score")
    axes[2].set_title(f"{sample_id} — score vs UMIs")
    axes[2].legend(fontsize=8, markerscale=5)
    fig.tight_layout()
    fig.savefig(FIG_OUT / f"{sample_id}_doublet_histogram.pdf", dpi=150)
    plt.close(fig)

    return adata


# ── Helper: UMAP viz ───────────────────────────────────────────────────────
def quick_umap(adata: sc.AnnData, sample_id: str):
    """Lightweight UMAP for doublet visualisation (in-place on a copy)."""
    print(f"    Computing UMAP for {sample_id} ...")
    adata_vis = adata.copy()
    sc.pp.normalize_total(adata_vis, target_sum=1e4)
    sc.pp.log1p(adata_vis)
    sc.pp.highly_variable_genes(adata_vis, n_top_genes=3000, flavor="seurat")
    sc.pp.pca(adata_vis, n_comps=30, random_state=RANDOM_STATE)
    sc.pp.neighbors(adata_vis, random_state=RANDOM_STATE)
    sc.tl.umap(adata_vis, random_state=RANDOM_STATE)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    sc.pl.umap(adata_vis, color="doublet_score", ax=axes[0], show=False,
               title=f"{sample_id} — doublet score", cmap="viridis")
    sc.pl.umap(adata_vis, color="predicted_doublet", ax=axes[1], show=False,
               title=f"{sample_id} — predicted doublet")
    fig.tight_layout()
    fig.savefig(FIG_OUT / f"{sample_id}_doublet_umap.pdf", dpi=150)
    plt.close(fig)
    del adata_vis
    gc.collect()


# ═══════════════════════════════════════════════════════════════════════════
#  MAIN
# ═══════════════════════════════════════════════════════════════════════════
def main():
    # ── Register samples ───────────────────────────────────────────────────
    # Each entry: (batch_label, root_dir, list_of_GW_ids)
    batches = [
        ("previous", PREV_DIR, ["GW10", "GW13", "GW18", "GW26"]),
        ("new",      NEW_DIR,  ["GW13", "GW18", "GW26"]),
    ]

    all_adata = {}   # sample_id → AnnData with doublet info
    sample_list = [] # ordered sample ids
    skipped     = [] # (sample_id, reason)

    for batch_name, root, gws in batches:
        for gw in gws:
            sample_id = f"{batch_name}_{gw}"
            filtered_h5 = find_filtered_h5(root, gw)
            full_h5      = find_cellbender_h5(root, gw)

            print(f"\n{'='*60}")
            print(f"Processing {sample_id}")

            if filtered_h5 is not None:
                adata = load_filtered_h5(filtered_h5)
            elif full_h5 is not None:
                print(f"    [WARN] filtered.h5 not found — extracting from cellbender.h5")
                adata = extract_filtered_from_cellbender_h5(full_h5, prob_cutoff=0.5)
            else:
                # Check if there's at least a molecule_info.h5 (raw data ready,
                # CellBender not yet run)
                mol_info = root / gw / "molecule_info.h5"
                if mol_info.exists():
                    print(f"    [SKIP] No CellBender output yet (molecule_info.h5 present)")
                    skipped.append((sample_id, "pending CellBender"))
                else:
                    print(f"    [SKIP] No data found")
                    skipped.append((sample_id, "no data"))
                continue

            # Ensure CSR sparse for Scrublet
            from scipy.sparse import issparse, csr_matrix
            if not issparse(adata.X):
                adata.X = csr_matrix(adata.X)
            adata.X = adata.X.tocsr()

            adata.var_names_make_unique()
            adata.obs_names_make_unique()

            # Run Scrublet
            run_scrublet(adata, sample_id)

            # UMAP viz
            quick_umap(adata, sample_id)

            # Save full AnnData (raw + doublet annotations)
            raw_path = DATA_OUT / f"{sample_id}_raw.h5ad"
            adata.write(raw_path)
            print(f"    Saved → {raw_path}")

            # Save singlet-only subset
            adata_singlets = adata[~adata.obs["predicted_doublet"]].copy()
            singlet_path = DATA_OUT / f"{sample_id}_singlets_only.h5ad"
            adata_singlets.write(singlet_path)
            n_singlet = adata_singlets.n_obs
            n_total  = adata.n_obs
            print(f"    Singlets: {n_singlet} / {n_total} ({100*n_singlet/n_total:.1f} %) → {singlet_path}")

            all_adata[sample_id] = adata
            sample_list.append(sample_id)

    # ── Summary table ──────────────────────────────────────────────────────
    print(f"\n{'='*60}")
    print("SUMMARY")
    if sample_list:
        print(f"{'Sample':<20s} {'Total':>8s} {'Doublets':>10s} {'%':>8s} {'Singlets':>10s} {'Thr':>8s}")
        print("-" * 62)
        for sid in sample_list:
            ad = all_adata[sid]
            n_tot = ad.n_obs
            n_dbl = ad.obs["predicted_doublet"].sum()
            n_sgl = n_tot - n_dbl
            thr = ad.obs["doublet_score"].quantile(1 - compute_expected_doublet_rate(n_tot))
            print(f"{sid:<20s} {n_tot:>8d} {n_dbl:>10d} {100*n_dbl/n_tot:>7.1f}% {n_sgl:>10d} {thr:>8.4f}")
        print("-" * 62)
    if skipped:
        print(f"\nSkipped samples:")
        for sid, reason in skipped:
            print(f"  {sid:<20s} — {reason}")
    print("\nDone.  Figures →", FIG_OUT)
    print("        Data   →", DATA_OUT)


if __name__ == "__main__":
    main()
