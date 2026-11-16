#!/usr/bin/env python
"""Reproduce the final L2 ILR balances and sample-level regressions."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


def fit_balance(df, balance, formula):
    fit = smf.ols(f"{balance} ~ {formula}", data=df).fit()
    term = "late_GW26"
    ci = fit.conf_int().loc[term]
    return {"balance": balance, "formula": formula,
            "coef": fit.params[term], "std_err": fit.bse[term],
            "p_value": fit.pvalues[term], "ci_low": ci.iloc[0],
            "ci_high": ci.iloc[1], "r_squared": fit.rsquared,
            "n": int(fit.nobs)}


def main(counts_file, metadata_file, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(counts_file).set_index("sample")
    meta = pd.read_csv(metadata_file).set_index("sample").loc[counts.index].copy()
    df = meta.join(counts)
    df["source"] = df.index.to_series().str.split("_").str[0].values
    for col in ["Neurogenic", "Glial", "Other"]:
        df[col] = df[col].astype(float) + 0.5
    df["Neurogenic_vs_Glial"] = np.log(df["Neurogenic"] / df["Glial"]) / np.sqrt(2)
    df["NeurogenicGlial_vs_Other"] = (
        np.log(np.sqrt(df["Neurogenic"] * df["Glial"]) / df["Other"]) * np.sqrt(2 / 3)
    )
    balances = ["Neurogenic_vs_Glial", "NeurogenicGlial_vs_Other"]
    rows = []
    for formula_name, formula in [("unadjusted", "late_GW26"),
                                  ("source_adjusted", "late_GW26 + C(source)")]:
        for balance in balances:
            row = fit_balance(df, balance, formula)
            row["model"] = formula_name
            rows.append(row)
    result = pd.DataFrame(rows)
    result["p_value_bh"] = result.groupby("model")["p_value"].transform(
        lambda p: multipletests(p, method="fdr_bh")[1]
    )
    result.to_csv(output_dir / "ILR_regression_results_reproduced.csv", index=False)
    df.to_csv(output_dir / "L2_claim_balance_values_reproduced.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    main(args.counts, args.metadata, args.output)
