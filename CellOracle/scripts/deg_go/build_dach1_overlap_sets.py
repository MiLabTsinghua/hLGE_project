#!/usr/bin/env python3
"""Build the final DACH1-KO versus pooled striosome/matrix DEG overlaps."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib_venn import venn2
from scipy.stats import binomtest


def bh_fdr(values: pd.Series) -> pd.Series:
    ordered = values.sort_values()
    ranks = pd.Series(range(1, len(ordered) + 1), index=ordered.index, dtype=float)
    adjusted = (ordered * len(ordered) / ranks).iloc[::-1].cummin().iloc[::-1].clip(upper=1.0)
    return adjusted.reindex(values.index)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--effect-table", type=Path, required=True)
    parser.add_argument("--deg-table", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--n-cells", type=int, default=27612)
    parser.add_argument("--gene", default="DACH1")
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)

    effects = pd.read_csv(args.effect_table, sep="\t")
    required_effect = {"gene", "mean_delta", "frac_delta_positive", "frac_delta_negative"}
    if not required_effect.issubset(effects.columns):
        raise ValueError(f"Effect table is missing columns: {sorted(required_effect - set(effects.columns))}")

    n_up = (effects["frac_delta_positive"] * args.n_cells).round().astype(int)
    n_down = (effects["frac_delta_negative"] * args.n_cells).round().astype(int)
    n_nonzero = n_up + n_down
    effects["sign_test_p_up"] = [
        binomtest(int(k), int(n), p=0.5, alternative="greater").pvalue if n else 1.0
        for k, n in zip(n_up, n_nonzero)
    ]
    effects["sign_test_p_down"] = [
        binomtest(int(k), int(n), p=0.5, alternative="greater").pvalue if n else 1.0
        for k, n in zip(n_down, n_nonzero)
    ]
    effects["sign_test_q_up"] = bh_fdr(effects["sign_test_p_up"])
    effects["sign_test_q_down"] = bh_fdr(effects["sign_test_p_down"])
    effects["significant_up"] = effects["mean_delta"].gt(0) & effects["sign_test_q_up"].lt(0.05)
    effects["significant_down"] = effects["mean_delta"].lt(0) & effects["sign_test_q_down"].lt(0.05)
    effects.loc[effects["gene"].str.upper().eq(args.gene.upper()), ["significant_up", "significant_down"]] = False
    effects.to_csv(args.output_dir / f"{args.gene}_nprop3_directional_effects.tsv", sep="\t", index=False)

    deg = pd.read_csv(args.deg_table)
    if "gene" not in deg.columns:
        raise ValueError("The pooled DEG table must contain a gene column")
    fc_col = "avg_log2FC" if "avg_log2FC" in deg.columns else "avg_logFC"
    if fc_col not in deg.columns or "p_val_adj" not in deg.columns:
        raise ValueError("The pooled DEG table must contain p_val_adj and avg_log2FC/avg_logFC")
    deg = deg.loc[deg["p_val_adj"].lt(0.05) & deg[fc_col].notna()].copy()
    striosome = set(deg.loc[deg[fc_col].gt(0), "gene"].astype(str).str.strip())
    matrix = set(deg.loc[deg[fc_col].lt(0), "gene"].astype(str).str.strip())
    up = set(effects.loc[effects["significant_up"], "gene"].astype(str).str.strip())
    down = set(effects.loc[effects["significant_down"], "gene"].astype(str).str.strip())

    set_pairs = [
        ("Upregulated after DACH1 KO", up, "Striosome-enriched DEG", striosome),
        ("Upregulated after DACH1 KO", up, "Matrix-enriched DEG", matrix),
        ("Downregulated after DACH1 KO", down, "Striosome-enriched DEG", striosome),
        ("Downregulated after DACH1 KO", down, "Matrix-enriched DEG", matrix),
    ]
    overlap_rows = []
    summary_rows = []
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    for ax, (ko_label, ko_set, deg_label, deg_set) in zip(axes.flat, set_pairs):
        shared = ko_set & deg_set
        venn2((ko_set, deg_set), set_labels=(ko_label, deg_label), ax=ax)
        ax.set_title(f"{ko_label} ∩ {deg_label}", fontsize=11)
        summary_rows.append({
            "DEG_p_adj_cutoff": 0.05,
            "KO_direction": ko_label,
            "pooled_DEG_direction": deg_label,
            "KO_n": len(ko_set),
            "DEG_n": len(deg_set),
            "overlap_n": len(shared),
        })
        overlap_rows.extend({
            "DEG_p_adj_cutoff": 0.05,
            "KO_direction": ko_label,
            "pooled_DEG_direction": deg_label,
            "gene": gene,
        } for gene in sorted(shared))

    fig.suptitle(f"{args.gene} knockout and pooled MSN compartment DEG overlaps", fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(args.output_dir / f"{args.gene}_pooled_striosome_matrix_DEG_overlap_padj005.pdf", bbox_inches="tight")
    fig.savefig(args.output_dir / f"{args.gene}_pooled_striosome_matrix_DEG_overlap_padj005.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    pd.DataFrame(overlap_rows, columns=[
        "DEG_p_adj_cutoff", "KO_direction", "pooled_DEG_direction", "gene"
    ]).to_csv(args.output_dir / f"{args.gene}_pooled_DEG_overlap_genes.tsv", sep="\t", index=False)
    pd.DataFrame(summary_rows).to_csv(
        args.output_dir / f"{args.gene}_pooled_DEG_overlap_summary.csv", index=False
    )
    print(f"Saved final p_adj < 0.05 overlap tables and Venn figure to {args.output_dir}")


if __name__ == "__main__":
    main()
