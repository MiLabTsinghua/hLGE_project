#!/usr/bin/env python3
"""Create the final regulon/RNA UMAP figures and target tables from pySCENIC outputs."""
import argparse
import ast
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


TFS = ("SP9", "FOXP2", "ISL1")


def plot_umap(xy, values, cell_column, value_column, title, colorbar, output_stem):
    merged = xy.merge(values[[cell_column, value_column]], left_on="cell_id", right_on=cell_column,
                      how="left", validate="one_to_one")
    if merged[value_column].isna().any():
        raise ValueError(f"Missing {value_column} for some UMAP cells")
    cap = float(merged[value_column].quantile(0.995))
    order = np.argsort(merged[value_column].to_numpy())
    fig, ax = plt.subplots(figsize=(8, 7), constrained_layout=True)
    points = ax.scatter(merged.iloc[order].UMAP1, merged.iloc[order].UMAP2,
                        c=merged.iloc[order][value_column], cmap="magma", vmin=0, vmax=cap,
                        s=2, linewidths=0, rasterized=True)
    ax.set_title(title, fontsize=15, weight="bold", pad=12)
    ax.set_xlabel("UMAP 1")
    ax.set_ylabel("UMAP 2")
    ax.set_aspect("equal", adjustable="datalim")
    ax.spines[["top", "right"]].set_visible(False)
    fig.colorbar(points, ax=ax, fraction=0.046, pad=0.035).set_label(colorbar)
    for ext in ("png", "pdf"):
        fig.savefig(output_stem.with_suffix(f".{ext}"), dpi=300 if ext == "png" else None,
                    facecolor="white")
    plt.close(fig)
    return {"feature": value_column, "cells": len(merged), "nonzero_cells": int((merged[value_column] > 0).sum()),
            "median": float(merged[value_column].median()), "p99_5_color_cap": cap,
            "maximum": float(merged[value_column].max())}


def read_counts(count_paths):
    blocks = []
    for path in count_paths:
        for chunk in pd.read_csv(path, chunksize=256, low_memory=False):
            library_size = chunk.drop(columns="Cell").sum(axis=1).to_numpy(dtype=float)
            selected = chunk[["Cell", *TFS]].copy()
            selected["library_size"] = library_size
            blocks.append(selected)
    counts = pd.concat(blocks, ignore_index=True)
    if counts.Cell.duplicated().any():
        raise ValueError("Duplicated cell IDs in expression count inputs")
    counts["library_size"] = counts.library_size.replace(0, np.nan)
    return counts


def make_target_tables(project, out_dir):
    regulon_file = project / "03_regulons/regulons.csv"
    adjacency_file = project / "02_grn/adjacencies.tsv"
    columns = ["TF", "MotifID", "cisTarget_AUC", "cisTarget_NES", "MotifSimilarityQvalue",
               "OrthologousIdentity", "Annotation", "Context", "TargetGenes", "RankAtMax"]
    motifs = pd.read_csv(regulon_file, skiprows=3, names=columns)
    motifs = motifs[motifs.TF.isin(TFS)].copy()
    motifs["n_targets_listed"] = motifs.TargetGenes.map(lambda value: len(ast.literal_eval(value)))
    motifs.drop(columns="TargetGenes").to_csv(out_dir / "cisTarget_motif_evidence.csv", index=False)

    adjacency = pd.read_csv(adjacency_file, sep="\t")
    adjacency = adjacency[adjacency.TF.isin(TFS)].drop_duplicates(["TF", "target"])
    importance = adjacency.set_index(["TF", "target"])["importance"].to_dict()
    records = []
    for row in motifs.itertuples(index=False):
        for target, weight in ast.literal_eval(row.TargetGenes):
            if target == row.TF:
                continue
            key = (row.TF, target)
            if key not in importance:
                raise ValueError(f"Missing GRNBoost2 edge for retained target: {key}")
            records.append({"TF": row.TF, "regulon": f"{row.TF}(+)", "target_gene": target,
                            "GRNBoost2_importance": importance[key], "context_target_weight": weight,
                            "cisTarget_motif_ID": row.MotifID, "cisTarget_NES": row.cisTarget_NES,
                            "motif_similarity_qvalue": row.MotifSimilarityQvalue})
    evidence = pd.DataFrame(records)
    target_rows = []
    for (tf, gene), group in evidence.groupby(["TF", "target_gene"], sort=False):
        target_rows.append({
            "TF": tf, "regulon": f"{tf}(+)", "target_gene": gene,
            "GRNBoost2_importance": float(group.GRNBoost2_importance.iloc[0]),
            "n_supporting_motif_rows": int(len(group)),
            "supporting_motif_IDs": ";".join(sorted(group.cisTarget_motif_ID.astype(str).unique())),
            "cisTarget_NES_max": float(group.cisTarget_NES.max()),
            "motif_similarity_qvalue_min": float(group.motif_similarity_qvalue.min()),
        })
    target_table = pd.DataFrame(target_rows).sort_values(["TF", "GRNBoost2_importance"], ascending=[True, False])
    target_table.to_csv(out_dir / "regulon_target_genes_RNA_only.csv", index=False)
    summary = target_table.groupby("TF").target_gene.nunique().reindex(TFS).rename("downstream_target_genes").reset_index()
    summary["regulon"] = summary.TF + "(+)"
    summary.to_csv(out_dir / "regulon_summary.csv", index=False)
    for tf in TFS:
        target_table[target_table.TF.eq(tf)].to_csv(out_dir / f"{tf}_target_genes.csv", index=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", required=True, type=Path,
                        help="Directory containing 01_input, 02_grn, 03_regulons and 04_aucell")
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    project = args.project_dir.resolve()
    out = args.output_dir.resolve()
    auc_out, rna_out, table_out = out / "AUCell", out / "RNA", out / "targets"
    for folder in (auc_out, rna_out, table_out):
        folder.mkdir(parents=True, exist_ok=True)

    xy = pd.read_csv(project / "umap_coordinates.tsv", sep="\t")
    if xy.cell_id.nunique() != 39372:
        raise ValueError("Expected 39,372 unique UMAP cells")
    auc_paths = [project / "04_aucell/auc_mtx.csv", project / "04_aucell/auc_mtx_extra.csv"]
    auc = pd.concat([pd.read_csv(path, usecols=["Cell", *[f"{tf}(+)" for tf in TFS]])
                     for path in auc_paths], ignore_index=True)
    if auc.Cell.duplicated().any() or set(auc.Cell) != set(xy.cell_id):
        raise ValueError("Combined AUCell cell IDs do not match the UMAP coordinates")

    for tf in TFS:
        score = f"{tf}(+)"
        plot_umap(xy, auc, "Cell", score, f"{score} regulon AUCell", "AUCell score",
                  auc_out / f"{tf}_regulon_AUCell_UMAP")

    counts = read_counts([project / "01_input/expr_counts.csv", project / "01_input/expr_counts_extra.csv"])
    if set(counts.Cell) != set(xy.cell_id):
        raise ValueError("Expression count cell IDs do not match the UMAP coordinates")
    for tf in TFS:
        value = f"lognorm_{tf}"
        counts[value] = np.log1p(counts[tf] / counts.library_size * 10000)
        plot_umap(xy, counts, "Cell", value, f"{tf} RNA expression",
                  "RNA log-normalized expression [log1p(count / library size × 10,000)]",
                  rna_out / f"{tf}_RNA_expression_UMAP")

    make_target_tables(project, table_out)
    (out / "README.txt").write_text(
        "Final SP9, FOXP2 and ISL1 regulon figures and target tables.\n"
        "All feature plots use the same supplied UMAP coordinates; each color scale is capped at its 99.5th percentile.\n"
        "RNA values are per-cell log-normalized counts. Target edges are RNA-only pySCENIC output; TF self-edges are excluded.\n"
        "GRNBoost2 importance is unsigned. cisTarget motif statistics are not target-level expression tests.\n",
        encoding="utf-8")
    print(f"Wrote figures and target tables to {out}")


if __name__ == "__main__":
    main()
