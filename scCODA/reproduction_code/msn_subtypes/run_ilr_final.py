#!/usr/bin/env python
"""Reproduce the final MSN ILR balances and regressions."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


def fit_balance(df, balance, formula):
    fit = smf.ols(f"{balance} ~ {formula}", data=df).fit()
    ci = fit.conf_int().loc["stage_late"]
    return {"balance": balance, "formula": formula,
            "coef": fit.params["stage_late"], "std_err": fit.bse["stage_late"],
            "p_value": fit.pvalues["stage_late"], "ci_low": ci.iloc[0],
            "ci_high": ci.iloc[1], "r_squared": fit.rsquared, "n": int(fit.nobs)}


def main(counts_file, metadata_file, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(counts_file).set_index("sample")
    meta = pd.read_csv(metadata_file).set_index("sample").loc[counts.index].copy()
    df = meta.join(counts)
    df["stage"] = df["age"].ge(18).map({False: "early", True: "late"})
    df["stage_late"] = (df["stage"] == "late").astype(int)
    df["source"] = df.index.to_series().str.split("_").str[0].values
    for col in ["D1 D2 Hybrid", "D1 MSN", "D2 MSN", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3"]:
        df[col] = df[col].astype(float) + 0.5
    df["D1_vs_D1D2_Hybrid"] = np.log(df["D1 MSN"] / df["D1 D2 Hybrid"]) / np.sqrt(2)
    df["PreMSN3_vs_PreMSN2"] = np.log(df["Pre MSN 3"] / df["Pre MSN 2"]) / np.sqrt(2)
    df["D2_vs_PreMSN1"] = np.log(df["D2 MSN"] / df["Pre MSN 1"]) / np.sqrt(2)
    # Two components versus two components: sqrt(2*2/(2+2)) = 1.
    df["D1Hybrid_vs_Pre3Pre2"] = np.log(
        np.sqrt(df["D1 MSN"] * df["D1 D2 Hybrid"])
        / np.sqrt(df["Pre MSN 3"] * df["Pre MSN 2"])
    )
    df["D1HybridPre3Pre2_vs_D2Pre1"] = np.sqrt(4 / 3) * np.log(
        np.power(df["D1 MSN"] * df["D1 D2 Hybrid"] * df["Pre MSN 3"] * df["Pre MSN 2"], 1 / 4)
        / np.sqrt(df["D2 MSN"] * df["Pre MSN 1"])
    )
    rest_for_d2 = ["D1 D2 Hybrid", "D1 MSN", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3"]
    df["D2_vs_rest"] = np.sqrt(5 / 6) * np.log(
        df["D2 MSN"] / np.power(df[rest_for_d2].prod(axis=1), 1 / 5)
    )
    rest_for_pre1 = ["D1 D2 Hybrid", "D1 MSN", "D2 MSN", "Pre MSN 2", "Pre MSN 3"]
    df["PreMSN1_vs_rest"] = np.sqrt(5 / 6) * np.log(
        df["Pre MSN 1"] / np.power(df[rest_for_pre1].prod(axis=1), 1 / 5)
    )
    balances = ["D1_vs_D1D2_Hybrid", "PreMSN3_vs_PreMSN2", "D2_vs_PreMSN1",
                "D1Hybrid_vs_Pre3Pre2", "D1HybridPre3Pre2_vs_D2Pre1",
                "D2_vs_rest", "PreMSN1_vs_rest"]
    rows = []
    for formula_name, formula in [("unadjusted", "stage_late"),
                                  ("source_adjusted", "stage_late + C(source)")]:
        for balance in balances:
            row = fit_balance(df, balance, formula)
            row["model"] = formula_name
            rows.append(row)
    result = pd.DataFrame(rows)
    result["p_value_bh"] = result.groupby("model")["p_value"].transform(
        lambda p: multipletests(p, method="fdr_bh")[1]
    )
    result.to_csv(output_dir / "MSN_ILR_regression_results_reproduced.csv", index=False)
    df.to_csv(output_dir / "MSN_stage_balance_values_reproduced.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    main(args.counts, args.metadata, args.output)
