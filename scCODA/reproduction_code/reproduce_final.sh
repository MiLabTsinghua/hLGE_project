#!/usr/bin/env bash
set -euo pipefail

CODE_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd -- "$CODE_DIR/.." && pwd)"
OUT="${1:?Usage: bash reproduce_final.sh OUTPUT_DIRECTORY}"
SCODA_ENV="${SCODA_ENV:-sccoda_age}"
MELD_ENV="${MELD_ENV:-meld_age}"

command -v conda >/dev/null || { echo "conda was not found; install Miniconda/Anaconda first." >&2; exit 1; }
if [[ -e "$OUT" ]]; then
  echo "Output path already exists; choose a new directory: $OUT" >&2
  exit 2
fi
mkdir -p "$(dirname -- "$OUT")"
OUT="$(cd -- "$(dirname -- "$OUT")" && pwd)/$(basename -- "$OUT")"
mkdir -p "$OUT"
exec > >(tee "$OUT/reproduction.log") 2>&1

scoda() { conda run --no-capture-output -n "$SCODA_ENV" python "$@"; }
meld()  { conda run --no-capture-output -n "$MELD_ENV" python "$@"; }

echo "Package: $ROOT"
echo "Output: $OUT"
scoda -c 'import sccoda; print("scCODA", sccoda.__version__)'
meld -c 'import meld; print("MELD", meld.__version__)'

scoda "$CODE_DIR/broad_cell_populations/run_sccoda_final.py" --counts "$ROOT/L2/data/L2_claim_counts.csv" --metadata "$ROOT/L2/data/L2_claim_metadata.csv" --output "$OUT/L2/scCODA_source_adjusted"
scoda "$CODE_DIR/broad_cell_populations/run_sccoda_final.py" --counts "$ROOT/L2/data/L2_claim_counts.csv" --metadata "$ROOT/L2/data/L2_claim_metadata.csv" --output "$OUT/L2/scCODA_unadjusted" --unadjusted
scoda "$CODE_DIR/broad_cell_populations/run_ilr_final.py" --counts "$ROOT/L2/data/L2_claim_counts.csv" --metadata "$ROOT/L2/data/L2_claim_metadata.csv" --output "$OUT/L2/ILR"
meld "$CODE_DIR/broad_cell_populations/meld/run_meld_claim.py" --input "$ROOT/L2/MELD/data" --output "$OUT/L2/MELD/results" --beta 60
meld "$CODE_DIR/broad_cell_populations/meld/plot_meld.py" --results "$OUT/L2/MELD/results" --figures "$OUT/L2/MELD/figures"

scoda "$CODE_DIR/msn_subtypes/run_sccoda_final.py" --counts "$ROOT/MSN/data/MSN_counts.csv" --metadata "$ROOT/MSN/data/MSN_metadata.csv" --output "$OUT/MSN/scCODA_source_adjusted"
scoda "$CODE_DIR/msn_subtypes/run_sccoda_final.py" --counts "$ROOT/MSN/data/MSN_counts.csv" --metadata "$ROOT/MSN/data/MSN_metadata.csv" --output "$OUT/MSN/scCODA_unadjusted" --unadjusted
scoda "$CODE_DIR/msn_subtypes/run_ilr_final.py" --counts "$ROOT/MSN/data/MSN_counts.csv" --metadata "$ROOT/MSN/data/MSN_metadata.csv" --output "$OUT/MSN/ILR"
meld "$CODE_DIR/msn_subtypes/meld/run_meld.py" --input "$ROOT/MSN/MELD/data" --output "$OUT/MSN/MELD/results" --beta 60
meld "$CODE_DIR/msn_subtypes/meld/run_meld_claim_pairs.py" --input "$ROOT/MSN/MELD/data" --output "$OUT/MSN/MELD/results/claim_pairs" --beta 60
meld "$CODE_DIR/msn_subtypes/meld/plot_meld.py" --results "$OUT/MSN/MELD/results" --figures "$OUT/MSN/MELD/figures"

scoda "$CODE_DIR/matrix_striosome/run_ilr_final.py" --counts "$ROOT/Matrix_striosome/data/matrix_striosome_counts.csv" --output "$OUT/Matrix_striosome/ILR"
meld "$CODE_DIR/matrix_striosome/meld/run_meld.py" --input "$ROOT/MSN/MELD/data" --output "$OUT/Matrix_striosome/MELD/results" --beta 60
meld "$CODE_DIR/matrix_striosome/meld/plot_meld.py" --results "$OUT/Matrix_striosome/MELD/results" --figures "$OUT/Matrix_striosome/MELD/figures"

echo "All analyses completed. Results: $OUT"
