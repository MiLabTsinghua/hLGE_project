#!/usr/bin/env python
"""Reproduce the final mature-MSN Matrix/Striosome ILR analysis."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf


def main(counts_file, output_dir):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(counts_file)
    df["Matrix_bound"] = df["Matrix_bound"].astype(float) + 0.5
    df["Striosome_bound"] = df["Striosome_bound"].astype(float) + 0.5
    df["ILR_Matrix_vs_Striosome"] = np.log(
        df["Matrix_bound"] / df["Striosome_bound"]
    ) / np.sqrt(2)
    rows = []
    for name, formula in [("early_late_unadjusted", "stage_late"),
                          ("early_late_source_adjusted", "stage_late + C(source)")]:
        df["stage_late"] = (df["stage"] == "late").astype(int)
        fit = smf.ols(f"ILR_Matrix_vs_Striosome ~ {formula}", data=df).fit()
        term = "stage_late"
        ci = fit.conf_int().loc[term]
        rows.append({"model": name, "term": term,
                     "coef": fit.params[term], "std_err": fit.bse[term],
                     "t_value": fit.tvalues[term], "p_value": fit.pvalues[term],
                     "ci_low": ci.iloc[0], "ci_high": ci.iloc[1],
                     "r_squared": fit.rsquared, "n": int(fit.nobs)})
    pd.DataFrame(rows).to_csv(output_dir / "matrix_striosome_ilr_results_reproduced.csv", index=False)
    df.to_csv(output_dir / "matrix_striosome_ilr_values_reproduced.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    main(args.counts, args.output)
