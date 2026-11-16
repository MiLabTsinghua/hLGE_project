#!/usr/bin/env python3
import json
import os
import pickle
import argparse
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")

import pandas as pd
from celloracle import motif_analysis as ma
from gimmemotifs.motif import default_motifs, read_motifs

parser = argparse.ArgumentParser(description="Create TSS, Cicero, and motif evidence for the GW12 IPC+MSN ATAC set.")
parser.add_argument("--evidence-dir", type=Path, required=True,
                    help="Directory containing the Cicero subdirectory")
parser.add_argument("--genomes-dir", type=Path, required=True)
parser.add_argument("--motif-pfm", type=Path, required=True)
args = parser.parse_args()

ROOT = args.evidence_dir
CICERO_DIR = ROOT / "cicero"
OUT = ROOT / "peak_gene_motif"
ALL_PEAKS_CSV = CICERO_DIR / "all_peaks.csv"
CICERO_CSV = CICERO_DIR / "cicero_connections.csv"
REF_GENOME = "hg38"
GENOMES_DIR = args.genomes_dir
MOTIF_PFM = args.motif_pfm
COACCESS_THRESHOLD = 0.8
MOTIF_FPR = 0.02
MOTIF_SCORE_THRESHOLD = 10.5
MOTIF_EVIDENCE_LEVEL = "direct_and_indirect"
MOTIF_N_CPUS = 2

if OUT.exists():
    raise FileExistsError(f"Refusing to overwrite existing output: {OUT}")
for path in (ALL_PEAKS_CSV, CICERO_CSV, MOTIF_PFM, GENOMES_DIR / "hg38" / "hg38.fa"):
    if not path.exists():
        raise FileNotFoundError(path)
OUT.mkdir(parents=True)

print("Reading combined-data Cicero inputs", flush=True)
peak_raw = pd.read_csv(ALL_PEAKS_CSV, index_col=0)
if "peak" in peak_raw.columns:
    all_peaks = peak_raw["peak"].astype(str).to_numpy()
elif "x" in peak_raw.columns:
    all_peaks = peak_raw["x"].astype(str).to_numpy()
else:
    raise ValueError(f"Cannot identify peak IDs in {ALL_PEAKS_CSV}: {list(peak_raw.columns)}")

cicero_connections = pd.read_csv(CICERO_CSV, index_col=0)
if not {"coaccess", "Peak2"}.issubset(cicero_connections.columns):
    raise ValueError(f"Unexpected Cicero columns: {list(cicero_connections.columns)}")
print(f"All peaks: {len(all_peaks):,}; Cicero connections: {len(cicero_connections):,}", flush=True)

print("Annotating peaks relative to hg38 TSS", flush=True)
tss_annotated = ma.get_tss_info(peak_str_list=all_peaks, ref_genome=REF_GENOME)
tss_annotated.to_parquet(OUT / "peak_tss_annotations.parquet", index=False)
integrated = ma.integrate_tss_peak_with_cicero(
    tss_peak=tss_annotated, cicero_connections=cicero_connections
)
integrated.to_parquet(OUT / "integrated_tss_cicero_all.parquet", index=False)
if not {"coaccess", "peak_id", "gene_short_name"}.issubset(integrated.columns):
    raise ValueError(f"Unexpected integrated peak-gene columns: {list(integrated.columns)}")

supported = integrated.loc[integrated["coaccess"] >= COACCESS_THRESHOLD].copy()
supported = supported.dropna(subset=["peak_id", "gene_short_name"]).drop_duplicates()
supported.to_parquet(OUT / "peak_gene_CRE_coaccess_ge_0.8.parquet", index=False)
peaks_for_motif = supported[["peak_id", "gene_short_name"]].drop_duplicates().reset_index(drop=True)
peaks_for_motif.to_parquet(OUT / "processed_peak_gene_table.parquet", index=False)
print(
    f"TSS rows: {len(tss_annotated):,}; integrated rows: {len(integrated):,}; "
    f"coaccess >= {COACCESS_THRESHOLD}: {len(supported):,} rows, "
    f"{supported['peak_id'].nunique():,} peaks, {supported['gene_short_name'].nunique():,} genes",
    flush=True,
)

print("Preparing JASPAR/default motif collection", flush=True)
motifs = default_motifs()
jaspar_motifs = read_motifs(str(MOTIF_PFM))
dach1_motifs = [motif for motif in jaspar_motifs if motif.id == "UN0306.1_DACH1"]
if len(dach1_motifs) != 1:
    raise ValueError(f"Expected one UN0306.1_DACH1 motif, found {len(dach1_motifs)}")
motifs = motifs + dach1_motifs
print(f"Scanning {len(motifs):,} motifs including UN0306.1_DACH1", flush=True)

tfi = ma.TFinfo(peak_data_frame=peaks_for_motif, ref_genome=REF_GENOME, genomes_dir=str(GENOMES_DIR))
tfi.scan(
    fpr=MOTIF_FPR,
    n_cpus=MOTIF_N_CPUS,
    motifs=motifs,
    TF_formatting=True,
    batch_size=500,
    divide=1000,
    verbose=True,
    TF_evidence_level=MOTIF_EVIDENCE_LEVEL,
)

tfinfo_h5 = OUT / "IPC_MSN_GW12_JASPAR_DACH1.celloracle.tfinfo"
tfinfo_parquet = OUT / "IPC_MSN_GW12_JASPAR_DACH1_TFinfo_dataframe.parquet"
tfdict_pickle = OUT / "IPC_MSN_GW12_JASPAR_DACH1_targetgene2TFs.pkl"
tfi.to_hdf5(file_path=str(tfinfo_h5))
tfi.reset_filtering()
tfi.filter_motifs_by_score(threshold=MOTIF_SCORE_THRESHOLD)
tfi.make_TFinfo_dataframe_and_dictionary(verbose=True)
tfinfo = tfi.to_dataframe(verbose=True)
tfdict = tfi.to_dictionary(dictionary_type="targetgene2TFs", verbose=True)
tfinfo.to_parquet(tfinfo_parquet)
with tfdict_pickle.open("wb") as handle:
    pickle.dump(tfdict, handle)

summary = {
    "source": "GW12 IPC+MSN high-confidence ATAC subset",
    "atac_cells": 2929,
    "atac_peaks": len(all_peaks),
    "cicero_connections": len(cicero_connections),
    "tss_annotated_rows": len(tss_annotated),
    "integrated_tss_cicero_rows": len(integrated),
    "coaccess_threshold": COACCESS_THRESHOLD,
    "peak_gene_rows_at_threshold": len(supported),
    "unique_peaks_at_threshold": int(supported["peak_id"].nunique()),
    "unique_genes_at_threshold": int(supported["gene_short_name"].nunique()),
    "motif_database": str(MOTIF_PFM),
    "custom_motif_added": "UN0306.1_DACH1",
    "motifs_scanned": len(motifs),
    "motif_fpr": MOTIF_FPR,
    "motif_score_threshold": MOTIF_SCORE_THRESHOLD,
    "motif_evidence_level": MOTIF_EVIDENCE_LEVEL,
    "motif_scan_cpus": MOTIF_N_CPUS,
    "tfinfo_shape": list(tfinfo.shape),
    "tfdict_targets": len(tfdict),
    "celloracle_version": "0.20.0",
}
(OUT / "evidence_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(f"Motif matrix: {tfinfo.shape}; TFdict targets: {len(tfdict):,}", flush=True)
print(f"Evidence complete: {OUT}", flush=True)
