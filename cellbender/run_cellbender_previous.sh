#!/usr/bin/env bash

set -uo pipefail
source /opt/anaconda3/etc/profile.d/conda.sh
conda activate cellbender
export LD_LIBRARY_PATH="/home/cyf/.conda/envs/cellbender/lib${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"

INPUT_ROOT="/home/cyf/LGE_review/data/LGE_previous_cellranger_results"
OUTPUT_ROOT="/home/cyf/LGE_review/data/LGE_previous_cellbender_results"

GPU_ID=0
CPU_THREADS=16

SAMPLES=(
    GW10
    GW13
    GW18
    GW26
)

mkdir -p "$OUTPUT_ROOT"

if ! command -v cellbender >/dev/null 2>&1; then
    echo "[ERROR] CellBender was not found; activate the appropriate Conda environment first."
    exit 1
fi

echo "CellBender: $(command -v cellbender)"
echo "Input root: $INPUT_ROOT"
echo "Output root: $OUTPUT_ROOT"
echo "GPU: $GPU_ID"
echo

for SAMPLE in "${SAMPLES[@]}"; do

    INPUT_FILE="${INPUT_ROOT}/${SAMPLE}_ref_cr9_local/outs/raw_feature_bc_matrix.h5"
    OUTPUT_DIR="${OUTPUT_ROOT}/${SAMPLE}"
    OUTPUT_FILE="${OUTPUT_DIR}/${SAMPLE}_cellbender.h5"
    REPORT_FILE="${OUTPUT_DIR}/${SAMPLE}_cellbender_report.html"
    LOG_FILE="${OUTPUT_DIR}/${SAMPLE}_cellbender.log"

    echo "============================================================"
    echo "[$(date '+%F %T')] Processing ${SAMPLE}"
    echo "Input:  ${INPUT_FILE}"
    echo "Output: ${OUTPUT_FILE}"

    if [[ ! -f "$INPUT_FILE" ]]; then
        echo "[ERROR] Input file does not exist; skipping: $INPUT_FILE"
        continue
    fi

    if [[ -f "$OUTPUT_FILE" && -f "$REPORT_FILE" ]]; then
        echo "[SKIP] ${SAMPLE} is already complete."
        continue
    fi

    mkdir -p "$OUTPUT_DIR"

    (
        cd "$OUTPUT_DIR" || exit 1

        CUDA_VISIBLE_DEVICES="$GPU_ID" cellbender remove-background \
            --input "$INPUT_FILE" \
            --output "$OUTPUT_FILE" \
            --cuda \
            --epochs 150 \
            --fpr 0.01 \
            --cpu-threads "$CPU_THREADS"
    ) 2>&1 | tee "$LOG_FILE"

    CELLBENDER_STATUS=${PIPESTATUS[0]}

    if [[ "$CELLBENDER_STATUS" -eq 0 ]]; then
        echo "[$(date '+%F %T')] ${SAMPLE} completed successfully."
    else
        echo "[$(date '+%F %T')] ${SAMPLE} failed with status ${CELLBENDER_STATUS}."
        echo "Please check the log: $LOG_FILE"
    fi

done

echo
echo "[$(date '+%F %T')] All samples processed."

