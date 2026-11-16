#!/usr/bin/env bash
set -euo pipefail

: "${PROJECT_DIR:?Set PROJECT_DIR to the pySCENIC working directory}"
: "${PYSCENIC_BIN:?Set PYSCENIC_BIN to the pyscenic executable}"
: "${MOTIF_RANKINGS:?Set MOTIF_RANKINGS to the human cisTarget ranking database}"
: "${MOTIF_ANNOTATIONS:?Set MOTIF_ANNOTATIONS to the motif annotation table}"
WORKERS="${WORKERS:-8}"
SEED="${SEED:-123}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

INPUT="${PROJECT_DIR}/01_input"
mkdir -p "${PROJECT_DIR}/02_grn" "${PROJECT_DIR}/03_regulons" "${PROJECT_DIR}/04_aucell"
for file in "${INPUT}/expr_counts.csv" "${INPUT}/expr_counts_extra.csv" "${INPUT}/tf_genes.txt" \
            "${MOTIF_RANKINGS}" "${MOTIF_ANNOTATIONS}"; do
  test -s "${file}" || { echo "Missing input: ${file}" >&2; exit 1; }
done
if test -e "${PROJECT_DIR}/02_grn/adjacencies.tsv" || test -e "${PROJECT_DIR}/03_regulons/regulons.csv"; then
  echo "Existing network output detected; use a new PROJECT_DIR to avoid overwriting." >&2
  exit 1
fi

"${PYSCENIC_BIN}" grn "${INPUT}/expr_counts.csv" "${INPUT}/tf_genes.txt" \
  --method grnboost2 --num_workers "${WORKERS}" --seed "${SEED}" \
  -o "${PROJECT_DIR}/02_grn/adjacencies.tsv"
"${PYSCENIC_BIN}" ctx "${PROJECT_DIR}/02_grn/adjacencies.tsv" "${MOTIF_RANKINGS}" \
  --annotations_fname "${MOTIF_ANNOTATIONS}" --expression_mtx_fname "${INPUT}/expr_counts.csv" \
  --mode custom_multiprocessing --num_workers "${WORKERS}" \
  --nes_threshold 3.0 --rank_threshold 5000 --auc_threshold 0.05 \
  --output "${PROJECT_DIR}/03_regulons/regulons.csv"
"${PYSCENIC_BIN}" aucell "${INPUT}/expr_counts.csv" "${PROJECT_DIR}/03_regulons/regulons.csv" \
  --num_workers "${WORKERS}" --seed "${SEED}" -o "${PROJECT_DIR}/04_aucell/auc_mtx.csv"
"${PYSCENIC_BIN}" aucell "${INPUT}/expr_counts_extra.csv" "${PROJECT_DIR}/03_regulons/regulons.csv" \
  --num_workers "${WORKERS}" --seed "${SEED}" -o "${PROJECT_DIR}/04_aucell/auc_mtx_extra.csv"
