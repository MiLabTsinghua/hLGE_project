#!/usr/bin/env python3
"""Create direction-matched DACH1 adhesion GO bar plots."""
from pathlib import Path
import math
import textwrap
import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import binomtest, hypergeom


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--result-dir", type=Path, required=True)
parser.add_argument("--deg-dir", type=Path, required=True)
parser.add_argument("--output-dir", type=Path, required=True)
parser.add_argument("--n-cells", type=int, default=27612)
parser.add_argument("--gene", default="DACH1")
args = parser.parse_args()

BASE = args.result_dir
DEG_DIR = args.deg_dir
OUT = args.output_dir
N_CELLS = args.n_cells
PERTURBED = args.gene
COLORS = {"D1_striosome": "#1b9e77", "D2_striosome": "#d95f02"}
TERM_LABELS = {
    "cell-cell adhesion via plasma-membrane adhesion molecules": "cell-cell adhesion",
    "cell junction assembly": "cell junction assembly",
    "heterophilic cell-cell adhesion via plasma membrane cell adhesion molecules": "heterophilic cell-cell adhesion",
    "regulation of cell junction assembly": "regulation of cell junction assembly",
    "positive regulation of cell junction assembly": "positive regulation of cell junction assembly",
    "protein localization to cell junction": "protein localization to cell junction",
    "homophilic cell adhesion via plasma membrane adhesion molecules": "homophilic cell adhesion",
}
TERM_ORDER = list(TERM_LABELS)


def bh(pvalues: np.ndarray) -> np.ndarray:
    order = np.argsort(pvalues)
    ranked = pvalues[order] * len(pvalues) / np.arange(1, len(pvalues) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.minimum(ranked, 1.0)
    return out


def direction_sets() -> tuple[set[str], set[str], pd.DataFrame]:
    effect = pd.read_csv(BASE / "DACH1_ALL_MSN_KO_nprop3_gene_effect.tsv", sep="\t")
    n = (effect["frac_delta_positive"] + effect["frac_delta_negative"]).mul(N_CELLS).round().astype(int)
    pos = effect["frac_delta_positive"].mul(N_CELLS).round().astype(int)
    neg = effect["frac_delta_negative"].mul(N_CELLS).round().astype(int)
    effect["sign_test_p_up"] = [
        binomtest(int(k), int(nn), p=0.5, alternative="greater").pvalue if nn else 1.0
        for k, nn in zip(pos, n)
    ]
    effect["sign_test_p_down"] = [
        binomtest(int(k), int(nn), p=0.5, alternative="greater").pvalue if nn else 1.0
        for k, nn in zip(neg, n)
    ]
    effect["sign_test_q_up"] = bh(effect["sign_test_p_up"].to_numpy())
    effect["sign_test_q_down"] = bh(effect["sign_test_p_down"].to_numpy())
    effect["significant_up"] = (effect["mean_delta"] > 0) & (effect["sign_test_q_up"] < 0.05)
    effect["significant_down"] = (effect["mean_delta"] < 0) & (effect["sign_test_q_down"] < 0.05)
    effect.loc[effect["gene"].str.upper().eq(PERTURBED), ["significant_up", "significant_down"]] = False
    up = set(effect.loc[effect["significant_up"], "gene"].astype(str))
    down = set(effect.loc[effect["significant_down"], "gene"].astype(str))
    effect.to_csv(OUT / "DACH1_nprop3_all_genes_directional_sign_test.tsv", sep="\t", index=False)
    effect.loc[effect["significant_up"]].to_csv(OUT / "DACH1_nprop3_significant_up_gene_list.tsv", sep="\t", index=False)
    effect.loc[effect["significant_down"]].to_csv(OUT / "DACH1_nprop3_significant_down_gene_list.tsv", sep="\t", index=False)
    return up, down, effect


def term_rows() -> pd.DataFrame:
    go = pd.read_csv(DEG_DIR / "cell_cell_adhesion_GO_BP_terms.csv")
    go = go[go["analysis"].isin(COLORS) & go["Description"].isin(TERM_ORDER)].copy()
    go["term_genes"] = go["geneID"].fillna("").map(lambda value: set(str(value).split("/")))
    return go


def enrich(genes: set[str], rows: pd.DataFrame, background: set[str]) -> pd.DataFrame:
    records: list[dict] = []
    n = len(genes & background)
    m = len(background)
    for _, row in rows.iterrows():
        term_genes = row["term_genes"] & background
        overlap = genes & term_genes
        p = hypergeom.sf(len(overlap) - 1, m, len(term_genes), n) if overlap else 1.0
        records.append({
            "analysis": row["analysis"],
            "term": row["Description"],
            "label": TERM_LABELS[row["Description"]],
            "overlap": len(overlap),
            "direction_gene_count": n,
            "term_gene_count": len(term_genes),
            "overlap_genes": ",".join(sorted(overlap)),
            "p_value": p,
        })
    out = pd.DataFrame(records)
    out["p_adjust"] = bh(out["p_value"].to_numpy())
    out["neglog10_p_adjust"] = -np.log10(out["p_adjust"].clip(lower=np.finfo(float).tiny))
    return out


def plot(frame: pd.DataFrame, title: str, path_stem: Path, xmax: float) -> None:
    values = frame.pivot(index="label", columns="analysis", values="neglog10_p_adjust").reindex(TERM_LABELS.values())
    values = values.fillna(0.0)
    y = np.arange(len(values))
    fig, ax = plt.subplots(figsize=(14, 8))
    ax.barh(y, values["D1_striosome"].to_numpy(), color=COLORS["D1_striosome"], label="D1 striosome")
    ax.barh(y, values["D2_striosome"].to_numpy(), left=values["D1_striosome"].to_numpy(), color=COLORS["D2_striosome"], label="D2 striosome")
    ax.set_yticks(y)
    ax.set_yticklabels([textwrap.fill(label, width=36) for label in values.index])
    ax.invert_yaxis()
    ax.set_xlabel("-log10 adjusted p-value")
    ax.set_ylabel("")
    ax.set_xlim(0, xmax)
    ax.set_title(title, pad=15)
    ax.legend(title="Comparison", bbox_to_anchor=(1.02, 1), loc="upper left")
    fig.tight_layout(rect=[0, 0, 0.82, 1])
    fig.savefig(path_stem.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(path_stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    up, down, effect = direction_sets()
    background = set(effect["gene"].astype(str))
    rows = term_rows()
    direction_map = {
        "up": up,
        "up_down": up | down,
    }
    all_results = []
    for direction, genes in direction_map.items():
        result = enrich(genes, rows, background)
        result.insert(0, "direction", direction)
        all_results.append(result)
    results = pd.concat(all_results, ignore_index=True)
    results.to_csv(OUT / "DACH1_directional_cell_adhesion_GO_overlap.tsv", sep="\t", index=False)
    xmax = max(1.0, float(results["neglog10_p_adjust"].max()) * 1.08)
    plot(results[results["direction"] == "up"],
         "Cell adhesion and junction GO terms in DACH1-perturbation upregulated genes",
         OUT / "03_current_GW12_DACH1_upregulated_striosome_adhesion_GO_terms", xmax)
    plot(results[results["direction"] == "up_down"],
         "Cell adhesion and junction GO terms in DACH1-perturbation upregulated + downregulated genes",
         OUT / "04_current_GW12_DACH1_up_down_striosome_adhesion_GO_terms", xmax)
    readme = OUT / "README_directional_figures.txt"
    readme.write_text(
        "DACH1 directional adhesion GO figures\n\n"
        f"Input: DACH1_ALL_MSN_KO_nprop3_gene_effect.tsv; cells={N_CELLS}; background={len(background)} genes.\n"
        f"Significant up genes: {len(up)}; significant down genes: {len(down)}; union: {len(up | down)}.\n"
        "Direction was defined by mean_delta sign plus one-sided binomial direction test and BH FDR < 0.05, excluding DACH1 itself.\n"
        "For each D1/D2 striosome adhesion GO term, overlap enrichment was tested against the full 3001-gene effect table background; p-values were BH-adjusted across the displayed D1/D2 terms.\n"
        "The existing 01_current_GW12_DACH1_striosome_adhesion_GO_terms figure was preserved.\n",
        encoding="utf-8",
    )
    print(f"up={len(up)} down={len(down)} union={len(up | down)}")
    print(results[["direction", "analysis", "label", "overlap", "p_adjust", "neglog10_p_adjust"]].to_string(index=False))


if __name__ == "__main__":
    main()
