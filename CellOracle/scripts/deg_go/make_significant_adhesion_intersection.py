#!/usr/bin/env python3
"""List GW12-only DACH1-KO significant down genes overlapping prior adhesion DEGs."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--result-dir", type=Path, required=True)
parser.add_argument("--deg-dir", type=Path, required=True)
parser.add_argument("--n-cells", type=int, default=27612)
parser.add_argument("--perturbed-gene", default="DACH1")
args = parser.parse_args()

RESULT = args.result_dir
DEG_DIR = args.deg_dir
N_CELLS = args.n_cells
PERTURBED_GENE = args.perturbed_gene


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    order = np.argsort(pvalues)
    ranked = pvalues[order] * len(pvalues) / np.arange(1, len(pvalues) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    qvalues = np.empty_like(ranked)
    qvalues[order] = np.minimum(ranked, 1.0)
    return qvalues


effects = pd.read_csv(RESULT / "DACH1_ALL_MSN_KO_nprop3_gene_effect.tsv", sep="\t")
effects["positive_n"] = np.rint(effects["frac_delta_positive"] * N_CELLS).astype(int)
effects["negative_n"] = np.rint(effects["frac_delta_negative"] * N_CELLS).astype(int)
effects["sign_test_p"] = [
    binomtest(neg, n=pos + neg, p=0.5, alternative="greater").pvalue if pos + neg else 1.0
    for pos, neg in zip(effects["positive_n"], effects["negative_n"])
]
effects["sign_test_q"] = bh_fdr(effects["sign_test_p"].to_numpy())
effects["significant_down_sign_test"] = (effects["mean_delta"] < 0) & (effects["sign_test_q"] < 0.05)
effects["is_perturbed_gene"] = effects["gene"].str.upper().eq(PERTURBED_GENE)
effects = effects.sort_values("mean_delta").reset_index(drop=True)
effects["rank_mean_delta"] = np.arange(1, len(effects) + 1)
effects.to_csv(RESULT / "GW12_only_all_genes_with_sign_test.tsv", sep="\t", index=False)

down = effects[effects["significant_down_sign_test"] & ~effects["is_perturbed_gene"]].copy()
down.to_csv(RESULT / "GW12_only_significant_down_gene_list_sign_test.tsv", sep="\t", index=False)

go = pd.read_csv(DEG_DIR / "cell_cell_adhesion_GO_BP_terms.csv")
strict = go[go["Description"].str.contains(
    "cell-cell|homophilic|heterophilic|cadherin|synaptic membrane adhesion",
    case=False, regex=True, na=False,
)].copy()

source: dict[str, set[str]] = {}
for _, row in strict.iterrows():
    label = f"{row['analysis']} | {row['ID']} | {row['Description']}"
    for gene in str(row["geneID"]).split("/"):
        source.setdefault(gene, set()).add(label)

hits = down[down["gene"].isin(source)].copy()
hits["prior_cell_cell_adhesion_sources"] = hits["gene"].map(lambda g: " || ".join(sorted(source[g])))
columns = [
    "gene", "mean_delta", "median_delta", "mean_abs_delta", "frac_delta_negative",
    "sign_test_p", "sign_test_q", "rank_mean_delta", "prior_cell_cell_adhesion_sources",
]
hits = hits[columns].sort_values(["sign_test_q", "mean_delta"])
hits.to_csv(RESULT / "GW12_only_significant_down_cell_cell_adhesion_DEG_intersection.tsv", sep="\t", index=False)
(RESULT / "GW12_only_significant_down_cell_cell_adhesion_DEG_intersection.txt").write_text(
    "\n".join(hits["gene"]) + "\n", encoding="utf-8"
)

summary = [
    f"effect_table_genes={len(effects)}",
    f"significant_down_genes_excluding_{PERTURBED_GENE}={len(down)}",
    f"strict_prior_cell_cell_adhesion_DEG_genes={len(source)}",
    f"intersection_genes={len(hits)}",
    "significance=one-sided binomial direction test from CellOracle positive/negative delta fractions, BH FDR < 0.05",
    "DACH1 was excluded because it was explicitly set to zero in the virtual KO.",
]
(RESULT / "GW12_only_significant_down_cell_cell_adhesion_DEG_intersection_summary.txt").write_text("\n".join(summary) + "\n")
print("\n".join(summary))
print(hits.to_string(index=False))
