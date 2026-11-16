#!/bin/bash
# 01_remove_doublet — Scrublet doublet detection & removal
# =========================================================
# Runs on both LGE_new_cellbender_results and LGE_previous_cellbender_results.
# Environment: conda activate cellbender

set -euo pipefail

source /opt/anaconda3/etc/profile.d/conda.sh
conda activate cellbender

SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
OUTPUT_DIR="/home/cyf/LGE_review/hirechical_anno/01_remove_doublet"
mkdir -p "$OUTPUT_DIR"

echo "============================================================"
echo "01_remove_doublet — Scrublet doublet removal"
echo "Started at $(date)"
echo "Log: $OUTPUT_DIR/run.log"
echo "============================================================"

python3 "$SCRIPT_DIR/run_scrublet.py" 2>&1 | tee "$OUTPUT_DIR/run.log"

echo ""
echo "Finished at $(date)"
