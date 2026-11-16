#!/usr/bin/env python
"""Reproduce the final L2 scCODA model.

Run in the sccoda_age environment. The archived result is kept in results/.
"""
from pathlib import Path
import argparse
import pickle
import numpy as np
import pandas as pd
import anndata as ad
from sccoda.util import comp_ana as mod


def main(counts_file, metadata_file, output_dir, unadjusted=False):
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    counts = pd.read_csv(counts_file).set_index("sample")
    metadata = pd.read_csv(metadata_file).set_index("sample").loc[counts.index].copy()
    metadata["source"] = metadata.index.to_series().str.split("_").str[0].values
    cell_types = ["Neurogenic", "Glial", "Other"]
    adata = ad.AnnData(X=counts[cell_types].to_numpy(dtype=float),
                       obs=metadata, var=pd.DataFrame(index=cell_types))
    formula = "late_GW26" if unadjusted else "late_GW26 + C(source)"
    model = mod.CompositionalAnalysis(adata, formula=formula, reference_cell_type="Other")
    print(f"reference cell type: {model.cell_types[model.reference_cell_type]}", flush=True)
    result = model.sample_hmc(num_results=20000, num_burnin=5000)
    with open(output_dir / "model_result.pkl", "wb") as handle:
        pickle.dump(result, handle)
    result.effect_df.to_csv(output_dir / "effect_df_reproduced.csv")
    result.credible_effects().rename("credible").to_frame().to_csv(
        output_dir / "credible_effects_reproduced.csv")
    pd.DataFrame({"reference_cell_type": [model.cell_types[model.reference_cell_type]],
                  "formula": [formula],
                  "num_results": [20000], "num_burnin": [5000]}).to_csv(
                      output_dir / "model_settings_reproduced.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--unadjusted", action="store_true",
                        help="omit source from the model for sensitivity analysis")
    args = parser.parse_args()
    main(args.counts, args.metadata, args.output, args.unadjusted)
