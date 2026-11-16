#!/usr/bin/env python3
"""Run the completed relaxed-filter CellOracle perturbations serially."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
from pathlib import Path


GENES = ["NPAS3", "PBX3", "NFIB"]
LINK_CACHE_FILES = [
    "processed_peak_gene_table.parquet",
    "GW12_MSN_ATAC_JASPAR_DACH1.celloracle.tfinfo",
    "GW12_MSN_ATAC_JASPAR_DACH1_TFinfo_dataframe.parquet",
    "GW12_MSN_ATAC_JASPAR_DACH1_targetgene2TFs.pkl",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result-root", type=Path, required=True,
                        help="GW12-only CellOracle output directory")
    parser.add_argument("--base-model-dir", type=Path, required=True,
                        help="Directory containing the finalized DACH1 Oracle, links, and ATAC priors")
    parser.add_argument("--template", type=Path,
                        default=Path(__file__).with_name("02_perturbation_template.ipynb"))
    parser.add_argument("--genes", nargs="+", default=GENES)
    return parser.parse_args()


def edit_notebook(template: Path, output: Path, gene: str, links: Path) -> None:
    notebook = json.loads(template.read_text(encoding="utf-8"))
    replaced = False
    for cell in notebook["cells"]:
        if cell.get("cell_type") != "code":
            continue
        source = "".join(cell.get("source", []))
        if "links=oracle.get_links(" in source or "links = oracle.get_links(" in source:
            cell["source"] = [
                "from celloracle.network_analysis.links_object import load_links\n",
                f"links = load_links(str(Path(r\"{links}\")))\n",
                "links_path = OUTPUT_DIR / f\"{PROJECT_NAME}.celloracle.links\"\n",
                "links.to_hdf5(str(links_path))\n",
                "print(\"Reused the finalized GW12 MSN base links:\", links_path)\n",
            ]
            replaced = True
        cell["outputs"] = []
        cell["execution_count"] = None
    if not replaced:
        raise RuntimeError("The template does not contain the expected CellOracle get_links call")
    output.write_text(json.dumps(notebook, indent=1) + "\n", encoding="utf-8")


def prepare_link_cache(output_dir: Path, base_model_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for name in LINK_CACHE_FILES:
        source = base_model_dir / name
        target = output_dir / name
        if not source.exists():
            raise FileNotFoundError(source)
        if not target.exists():
            target.symlink_to(source)


def main() -> None:
    args = parse_args()
    if not args.template.is_file():
        raise FileNotFoundError(args.template)
    if not args.base_model_dir.is_dir():
        raise FileNotFoundError(args.base_model_dir)

    jupyter = shutil.which("jupyter")
    if not jupyter:
        raise RuntimeError("jupyter was not found; activate the CellOracle environment first")

    args.result_root.mkdir(parents=True, exist_ok=True)
    status_path = args.result_root / "batch_tf_perturb_status.tsv"
    status_path.write_text("gene\tstatus\toutput\n", encoding="utf-8")
    environment = os.environ.copy()

    for gene in args.genes:
        output_dir = args.result_root / f"{gene}_MSN_annotated_0923"
        project_name = f"MSN_{gene}_CellOracle_GW12_strio_matrix_PreMSN_ALL_MSN"
        links = args.base_model_dir / "MSN_DACH1_CellOracle_GW12_strio_matrix_PreMSN_ALL_MSN.celloracle.links"
        notebook_path = args.result_root / f"_{gene}_MSN_annotated_0923.ipynb"
        log_path = output_dir / f"{gene}_run.log"

        prepare_link_cache(output_dir, args.base_model_dir)
        edit_notebook(args.template, notebook_path, gene, links)
        run_environment = environment.copy()
        run_environment.update({
            "PERTURB_GENE": gene,
            "PROJECT_NAME": project_name,
            "OUTPUT_DIR": str(output_dir.resolve()),
            "CELLORACLE_LINKS": str(links.resolve()),
            "LINK_P_THRESHOLD": "0.01",
            "LINK_TOP_N": "30000",
        })

        print(f"START {gene}", flush=True)
        with log_path.open("w", encoding="utf-8") as log:
            return_code = subprocess.run(
                [jupyter, "nbconvert", "--to", "notebook", "--execute", "--inplace",
                 "--ExecutePreprocessor.kernel_name=celloracle",
                 "--ExecutePreprocessor.timeout=-1", str(notebook_path)],
                stdout=log, stderr=subprocess.STDOUT, env=run_environment, check=False,
            ).returncode

        (output_dir / f"{gene}_run.exit_code").write_text(f"{return_code}\n", encoding="utf-8")
        with status_path.open("a", encoding="utf-8") as status:
            status.write(f"{gene}\t{'done' if return_code == 0 else 'failed'}\t{output_dir}\n")
        print(f"END {gene} rc={return_code}", flush=True)
        if return_code != 0:
            print(f"Continuing after failure: {gene}", flush=True)

    print("BATCH FINISHED", flush=True)


if __name__ == "__main__":
    main()
