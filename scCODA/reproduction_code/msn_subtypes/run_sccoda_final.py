#!/usr/bin/env python
"""Run the final MSN scCODA model.

Uses the scCODA 0.1.x interface: `comp_ana.CompositionalAnalysis` builds the covariate
matrix from the formula and returns a `scCODAModel`, whose `sample_hmc` returns a
`CAResult`. Importing `sccoda.model.scCODA_model.CompositionalModel` directly does not
work - that class takes raw matrices, not an AnnData.
"""
from pathlib import Path
import argparse
import pickle
import pandas as pd
import anndata as ad

from sccoda.util import comp_ana as mod


def main(counts_file, metadata_file, output_dir, unadjusted=False):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(counts_file).set_index("sample")
    metadata = pd.read_csv(metadata_file).set_index("sample").loc[counts.index].copy()
    metadata["stage"] = metadata["age"].ge(18).map({False: "early", True: "late"})
    metadata["source"] = metadata.index.to_series().str.split("_").str[0].values
    cell_types = ["D1 D2 Hybrid", "D1 MSN", "D2 MSN", "Pre MSN 1", "Pre MSN 2", "Pre MSN 3"]
    adata = ad.AnnData(X=counts[cell_types].to_numpy(dtype=float),
                       obs=metadata, var=pd.DataFrame(index=cell_types))
    formula = "stage" if unadjusted else "stage + C(source)"
    model = mod.CompositionalAnalysis(adata, formula=formula, reference_cell_type="D2 MSN")
    print(f"reference cell type: {model.cell_types[model.reference_cell_type]}", flush=True)
    result = model.sample_hmc(num_results=20000, num_burnin=5000)
    with open(output_dir / "model_result.pkl", "wb") as handle:
        pickle.dump(result, handle)
    result.effect_df.to_csv(output_dir / "effect_df_reproduced.csv")
    # credible_effects() returns a Series named "Final Parameter"; the archived tables
    # call this column "credible".
    result.credible_effects().rename("credible").to_frame().to_csv(
        output_dir / "credible_effects_reproduced.csv")
    pd.DataFrame({"reference_cell_type": [model.cell_types[model.reference_cell_type]],
                  "formula": [formula],
                  "num_results": [20000], "num_burnin": [5000]}).to_csv(
                      output_dir / "model_settings_reproduced.csv", index=False)
    print(f"wrote {output_dir}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--unadjusted", action="store_true",
                        help="omit source from the model for sensitivity analysis")
    args = parser.parse_args()
    main(args.counts, args.metadata, args.output, args.unadjusted)
