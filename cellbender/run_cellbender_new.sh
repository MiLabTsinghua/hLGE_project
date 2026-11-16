#!/usr/bin/env bash
set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate cellbender

DATA_ROOT="/home/cyf/LGE_review/data"
GPU_ID=0
SAMPLES=(GW13 GW18 GW26)

for SAMPLE in "${SAMPLES[@]}"; do
    OUT_DIR="${DATA_ROOT}/${SAMPLE}_LGE/outs"
    INPUT_FILE="${OUT_DIR}/raw_feature_bc_matrix.h5"
    OUTPUT_FILE="${OUT_DIR}/cellbender.h5"
    FILTERED_FILE="${OUT_DIR}/cellbender_filtered.h5"
    LOG_FILE="${OUT_DIR}/cellbender.log"
    SCRUBLET_DIR="${DATA_ROOT}/LGE_new_cellbender_results/${SAMPLE}"
    SCRUBLET_INPUT="${SCRUBLET_DIR}/cellbender_filtered.h5"

    if [[ ! -f "$INPUT_FILE" ]]; then
        echo "[ERROR] Missing input: $INPUT_FILE" >&2
        exit 1
    fi

    if [[ -s "$OUTPUT_FILE" && -s "$FILTERED_FILE" ]]; then
        echo "[SKIP] ${SAMPLE}: CellBender outputs already exist."
    else
        echo "[$(date '+%F %T')] Processing ${SAMPLE}"
        CUDA_VISIBLE_DEVICES="$GPU_ID" cellbender remove-background \
            --input "$INPUT_FILE" \
            --output "$OUTPUT_FILE" \
            --cuda \
            --expected-cells 10000 \
            --fpr 0.01 \
            2>&1 | tee "$LOG_FILE"
    fi

    if [[ ! -s "$FILTERED_FILE" ]]; then
        echo "[ERROR] Missing CellBender filtered matrix: $FILTERED_FILE" >&2
        exit 1
    fi
    mkdir -p "$SCRUBLET_DIR"
    if [[ -e "$SCRUBLET_INPUT" ]]; then
        if ! cmp -s "$FILTERED_FILE" "$SCRUBLET_INPUT"; then
            echo "[ERROR] Existing Scrublet input differs; refusing to overwrite: $SCRUBLET_INPUT" >&2
            exit 1
        fi
    else
        cp -p "$FILTERED_FILE" "$SCRUBLET_INPUT"
    fi
done

echo "[$(date '+%F %T')] CellBender finished."
